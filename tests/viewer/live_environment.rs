//! Stage C live-environment pins (directive §13 + the correction: the
//! product is a persistent, continuously rendered interactive universe —
//! screenshots are diagnostics only).
//!
//! Pins w1–w8: CPU-only backend startup, continuous frame loop, live
//! simulation synchronization (step/pause/play), camera purity, object
//! selection with real records, deterministic rendering, and unplaced-record
//! handling (inspectable, never navigable). Diagnostics only.

use std::io::{Read, Write};
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use cosmogenesis_viewer::app::{App, InputEvent};
use cosmogenesis_viz::raster::project_to_screen;

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn repo_config(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

/// A valid coupled universe config with per-step cadences (u10d shape).
fn live_config(dir: &Path) -> PathBuf {
    let raw = std::fs::read_to_string(repo_config("demonstration_lattice.toml")).unwrap();
    let integrator = r#"
[integrator]
timestep_mode = "fixed_dln_a"
dln_a = 0.08
softening = 0.1
softening_unit = "grid_spacing"
gravity_solver = "ewald"
ewald_preset = "standard"
"#;
    let evolution = r#"
[universe_evolution]
structure_model = "monte_carlo_eps_merger_tree"
galaxy_model = "semi_analytic_single_zone"
planetary_model = "core_accretion_mmsn"
n_hosts = 3
base_seed = 20261218
structure_interval = 1
galaxy_interval = 1
planets_interval = 1
halo_mass_threshold_msun = 1.0e11
host_mass_msun = 1.0e12
end_redshift = 20.0
mass_resolution_msun = 1.0e10
smooth_accretion_frac = 0.02
delta_omega = 0.05
"#;
    let path = dir.join("viewer_live.toml");
    std::fs::write(&path, format!("{raw}\n{integrator}\n{evolution}")).unwrap();
    path
}

fn temp_dir(tag: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("cg-viewer-{tag}-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn live_app() -> App {
    let dir = temp_dir("app");
    let cfg = live_config(&dir);
    App::new(&cfg, None, (320, 180), 1.0e20).expect("live app startup")
}

/// w1: the CPU-only backend starts without any GPU rendering API and serves
/// the environment (manifest scan + live socket response).
#[test]
fn w1_cpu_only_backend_starts_and_serves() {
    // No banned GPU rendering dependency may appear in the renderer or the
    // application manifests (presentation stays canvas-2D pixel blitting).
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../crates");
    for name in ["cosmogenesis-viewer", "cosmogenesis-viz"] {
        let manifest = std::fs::read_to_string(crates.join(name).join("Cargo.toml")).unwrap();
        for banned in [
            "wgpu",
            "vulkano",
            "ash",
            "glow",
            "gl_generator",
            "opengl",
            "metal",
            "cuda",
            "directx",
            "direct3d",
            "winit",
            "glutin",
            "three",
            "webgl",
            "web-sys",
        ] {
            assert!(
                !manifest.to_ascii_lowercase().contains(banned),
                "{name} must not depend on GPU rendering API `{banned}`"
            );
        }
    }
    let html = cosmogenesis_viewer::www::APP_HTML.to_ascii_lowercase();
    for banned in [
        "getcontext(\"webgl",
        "getcontext('webgl",
        "getcontext(\"webgpu",
        "three.js",
    ] {
        assert!(
            !html.contains(banned),
            "the frontend must not initialize GPU renderer `{banned}`"
        );
    }
    assert!(
        cosmogenesis_viewer::www::APP_JS.contains("/api/scene"),
        "browser controller consumes structured scene data"
    );
    assert!(
        html.contains("scene-renderer.js"),
        "browser shell loads the CPU scene renderer"
    );
    assert!(
        !html.contains("/api/frame.png"),
        "live viewport is not PNG-driven"
    );
    // The server actually starts and serves the application.
    let app = live_app();
    let port = 8910 + (COUNTER.fetch_add(1, Ordering::Relaxed) as u16 % 40);
    std::thread::spawn(move || {
        let _ = cosmogenesis_viewer::server::serve(app, "127.0.0.1", port);
    });
    std::thread::sleep(std::time::Duration::from_millis(400));
    let mut stream = TcpStream::connect(("127.0.0.1", port)).expect("server listening");
    stream
        .write_all(b"GET / HTTP/1.1\r\nHost: t\r\nConnection: close\r\n\r\n")
        .unwrap();
    let mut body = String::new();
    stream.read_to_string(&mut body).unwrap();
    assert!(body.contains("200 OK"), "{body}");
    assert!(body.contains("COSMOGENESIS"), "frontend served");
}

/// w2: a paused browser client can obtain a coherent structured scene; the
/// server does not encode frames continuously in the absence of capture asks.
#[test]
fn w2_scene_snapshot_is_available_without_background_png_rendering() {
    let app = live_app();
    let port = 8960 + (COUNTER.fetch_add(1, Ordering::Relaxed) as u16 % 40);
    std::thread::spawn(move || {
        let _ = cosmogenesis_viewer::server::serve(app, "127.0.0.1", port);
    });
    std::thread::sleep(std::time::Duration::from_millis(500));
    let get_json = |path: &str| {
        let mut stream = TcpStream::connect(("127.0.0.1", port)).unwrap();
        write!(
            stream,
            "GET {path} HTTP/1.1\r\nHost: t\r\nConnection: close\r\n\r\n"
        )
        .unwrap();
        let mut body = String::new();
        stream.read_to_string(&mut body).unwrap();
        let json = body.split("\r\n\r\n").nth(1).unwrap_or("{}");
        serde_json::from_str::<serde_json::Value>(json).unwrap()
    };
    let scene = get_json("/api/scene");
    assert_eq!(scene["kind"], "snapshot");
    assert!(scene["revision"].as_u64().is_some());
    assert_eq!(scene["scene"]["revision"], scene["revision"]);
    assert!(!scene["scene"]["placed"].as_array().unwrap().is_empty());
    std::thread::sleep(std::time::Duration::from_millis(250));
    let state = get_json("/api/state");
    assert_eq!(
        state["render"]["frames"], 0,
        "no PNG capture without a capture request"
    );
}

/// w3: live simulation synchronization — advancing the simulation updates
/// step, scene epoch, and the observation state the renderer sees.
#[test]
fn w3_simulation_advances_update_the_scene() {
    let mut app = live_app();
    let before = app.export().unwrap();
    let epoch0 = app.scene.epoch;
    app.step_simulation(2).unwrap();
    let after = app.export().unwrap();
    assert_eq!(after.step, before.step + 2, "real simulation steps");
    assert_eq!(
        app.scene.meta.step, after.step,
        "scene carries the new state"
    );
    assert!(app.scene.epoch > epoch0, "scene epoch distinguishes states");
    assert_ne!(
        after.snapshot_payload_sha256, before.snapshot_payload_sha256,
        "state actually changed"
    );
}

/// w4: pause/play semantics — play evolves over ticks, pause freezes
/// physics while frames keep rendering.
#[test]
fn w4_pause_and_resume_evolution() {
    let mut app = live_app();
    app.playing = true;
    for _ in 0..31 {
        app.tick(1.0 / 30.0);
    }
    let step_played = app.export().unwrap().step;
    assert!(step_played >= 1, "play mode advances the simulation");
    app.playing = false;
    let frames0 = app.info.frames;
    for _ in 0..40 {
        app.tick(1.0 / 30.0);
    }
    assert_eq!(
        app.export().unwrap().step,
        step_played,
        "pause freezes physics"
    );
    assert_eq!(
        app.info.frames, frames0,
        "paused idle loop does not encode frames"
    );
    app.render_latest_frame();
    assert!(
        app.info.frames > frames0,
        "explicit CPU capture remains available while paused"
    );
}

/// w5: camera purity — navigation never modifies simulation state.
#[test]
fn w5_camera_movement_never_modifies_simulation_state() {
    let mut app = live_app();
    let before = serde_json::to_vec(&app.engine_snapshot().unwrap()).unwrap();
    app.enqueue(InputEvent::Look {
        dyaw: 0.5,
        dpitch: 0.2,
    });
    app.enqueue(InputEvent::Dolly { amount: 2.0 });
    app.enqueue(InputEvent::Pan {
        dx: 40.0,
        dy: -15.0,
    });
    app.enqueue(InputEvent::ScaleSpeed { factor: 3.0 });
    app.enqueue(InputEvent::ResetCamera);
    app.enqueue(InputEvent::ReturnPrevious);
    for _ in 0..5 {
        app.tick(1.0 / 30.0);
    }
    let after = serde_json::to_vec(&app.engine_snapshot().unwrap()).unwrap();
    assert_eq!(
        before, after,
        "camera and UI actions must not touch physics"
    );
}

/// w6: object selection returns the real observation record at the clicked
/// pixel; unplaced browser selection opens a record with no navigation
/// destination.
#[test]
fn w6_selection_returns_real_records() {
    let mut app = live_app();
    app.tick(1.0 / 30.0);
    // Project a placed particle to a pixel and click it.
    let target = app
        .scene
        .placed
        .iter()
        .find(|o| {
            matches!(
                o.render.source,
                cosmogenesis_viz::catalog::RecordRef::Particle { .. }
            )
        })
        .expect("particles placed");
    let (w, h) = app.render_size();
    let (w, h) = (w as f64, h as f64);
    let view = app.view_transform();
    let p = project_to_screen(&view, &target.render.position, w, h)
        .expect("particle projects into the view");
    app.enqueue(InputEvent::Click {
        x: p[0] as usize,
        y: p[1] as usize,
    });
    app.tick(1.0 / 30.0);
    let sel = app.state_json()["selection"].clone();
    assert!(sel.is_object(), "click must select an object");
    assert_eq!(sel["id"]["category"], "particle");
    assert_eq!(sel["navigable"], true);
    assert!(
        sel["properties"]["mass_kg"].is_number(),
        "real record properties"
    );
    assert_eq!(sel["provenance"], "DirectlyCalculated");

    // Unplaced record selection: full record, explicitly not navigable.
    app.enqueue(InputEvent::SelectUnplaced {
        category: "galaxy".to_owned(),
        id: 1,
    });
    app.tick(1.0 / 30.0);
    let sel = app.state_json()["selection"].clone();
    assert_eq!(sel["id"]["category"], "galaxy");
    assert_eq!(
        sel["navigable"], false,
        "unplaced records are never navigable"
    );
    assert!(
        sel["spatial"]["position_m"].is_null(),
        "no invented position"
    );
    assert!(
        sel["properties"]["stellar_mass_msun"].is_number(),
        "model properties"
    );
}

/// w7: explicit diagnostic rendering — identical state renders byte-identical
/// CPU frames; the live scene transport does not use these captures.
#[test]
fn w7_identical_state_renders_identically() {
    let mut app = live_app();
    app.tick(1.0 / 30.0);
    app.render_latest_frame();
    let a = app.latest_frame().to_vec();
    app.tick(1.0 / 30.0);
    app.render_latest_frame();
    let b = app.latest_frame().to_vec();
    assert!(!a.is_empty() && a == b, "frames must be byte-deterministic");
}

/// w8: unplaced records are listed for inspection and never placed — the
/// scene contains zero placed galaxies (they have no defensible anchor).
#[test]
fn w8_unplaced_records_listed_never_placed() {
    let app = live_app();
    let placed_galaxies = app
        .scene
        .placed
        .iter()
        .filter(|o| {
            o.record.id.category == cosmogenesis_storage::observation::ObjectCategory::Galaxy
        })
        .count();
    assert_eq!(placed_galaxies, 0, "galaxies must never be placed");
    let unplaced_galaxies = app
        .scene
        .unplaced
        .iter()
        .filter(|u| {
            u.record.id.category == cosmogenesis_storage::observation::ObjectCategory::Galaxy
        })
        .count();
    assert!(unplaced_galaxies > 0, "galaxies are inspectable records");
    let browser = app.browser_json();
    assert!(browser["unplaced"]["galaxy"].as_array().unwrap().len() >= unplaced_galaxies);
    assert!(!browser["placed"]["particle"].as_array().unwrap().is_empty());
    // The loop still renders their absence honestly (particles + domain).
    let mut app = live_app();
    app.render_latest_frame();
    assert!(app.info.drawn > 0);
}
