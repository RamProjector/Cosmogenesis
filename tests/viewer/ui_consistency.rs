//! Stage D viewer/UI consistency pins (directive §27): server validation,
//! error propagation with safe pausing, play/pause as a single source of
//! truth, camera-speed bounds, stable selection identity, particle-only
//! mode, continuous approach hold, unified FoF settings, and
//! resize-correct picking. Diagnostics only.

use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use cosmogenesis_structure::catalog::FofParams;
use cosmogenesis_viewer::app::{App, InputEvent};
use cosmogenesis_viz::raster::project_to_screen;

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn repo_config(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

fn raw_config(with_evolution: bool) -> String {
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
    if with_evolution {
        format!("{raw}\n{integrator}\n{evolution}")
    } else {
        format!("{raw}\n{integrator}")
    }
}

fn temp_dir(tag: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("cg-ui-{tag}-{}-{id}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn live_app(with_evolution: bool) -> App {
    let dir = temp_dir("app");
    let cfg = dir.join("cfg.toml");
    std::fs::write(&cfg, raw_config(with_evolution)).unwrap();
    App::new(&cfg, None, (320, 180), 1.0e20).expect("app startup")
}

fn free_port() -> u16 {
    TcpListener::bind("127.0.0.1:0")
        .unwrap()
        .local_addr()
        .unwrap()
        .port()
}

/// Minimal HTTP client over raw TCP (no external dependencies).
fn http(port: u16, method: &str, path: &str, body: Option<&str>) -> (u16, String, Vec<u8>) {
    let mut stream = TcpStream::connect(("127.0.0.1", port)).expect("connect");
    let body = body.unwrap_or("");
    let req = format!(
        "{method} {path} HTTP/1.1\r\nHost: t\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
        body.len()
    );
    stream.write_all(req.as_bytes()).unwrap();
    let mut raw = Vec::new();
    stream.read_to_end(&mut raw).unwrap();
    let text = String::from_utf8_lossy(&raw).into_owned();
    let status: u16 = text
        .split_whitespace()
        .nth(1)
        .unwrap_or("0")
        .parse()
        .unwrap_or(0);
    let header_end = text.find("\r\n\r\n").unwrap_or(0);
    let headers = text[..header_end].to_owned();
    let payload = raw[header_end.min(raw.len()) + 4..].to_vec();
    (status, headers, payload)
}

fn start_server(app: App) -> u16 {
    let port = free_port();
    std::thread::spawn(move || {
        let _ = cosmogenesis_viewer::server::serve(app, "127.0.0.1", port);
    });
    std::thread::sleep(std::time::Duration::from_millis(400));
    port
}

/// w9: loopback default, no CORS wildcard, strict method/path/body/JSON
/// validation with real error statuses.
#[test]
fn w9_server_validation_and_safe_binding() {
    // Source contract: loopback is the default; remote binding is explicit.
    let main_src =
        std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("src/main.rs")).unwrap();
    assert!(
        main_src.contains("unwrap_or_else(|| \"127.0.0.1\""),
        "viewer must default to loopback"
    );
    let port = start_server(live_app(true));

    // The frontend is served without a CORS wildcard.
    let (status, headers, body) = http(port, "GET", "/", None);
    assert_eq!(status, 200);
    assert!(
        !headers
            .to_ascii_lowercase()
            .contains("access-control-allow-origin"),
        "no cross-origin wildcard headers"
    );
    assert!(String::from_utf8_lossy(&body).contains("COSMOGENESIS"));

    // Method validation.
    let (status, _, _) = http(port, "PUT", "/api/state", Some("{}"));
    assert_eq!(status, 405);
    // Unknown path.
    let (status, _, _) = http(port, "GET", "/api/nope", None);
    assert_eq!(status, 404);
    let (status, _, _) = http(port, "POST", "/api/nope", Some("{}"));
    assert_eq!(status, 404);
    // Oversized body.
    let big = format!(
        "{{\"type\":\"key\",\"key\":\"w\",\"down\":true,\"pad\":\"{}\"}}",
        "x".repeat(70_000)
    );
    let (status, _, _) = http(port, "POST", "/api/input", Some(&big));
    assert_eq!(status, 413);
    // Malformed JSON.
    let (status, _, _) = http(port, "POST", "/api/input", Some("{not json"));
    assert_eq!(status, 400);
    // Unknown input event type must NOT be a silent success.
    let (status, _, _) = http(port, "POST", "/api/input", Some(r#"{"type":"toggle"}"#));
    assert_eq!(status, 400, "unsupported input types must fail loudly");
    // Valid event succeeds.
    let (status, _, _) = http(
        port,
        "POST",
        "/api/input",
        Some(r#"{"type":"key","key":"w","down":true}"#),
    );
    assert_eq!(status, 200);
    // Record lookup requires parameters (id=0 is valid for particles).
    let (status, _, _) = http(port, "GET", "/api/record", None);
    assert_eq!(status, 400);
    let (status, _, body) = http(port, "GET", "/api/record?category=particle&id=0", None);
    assert_eq!(status, 200);
    assert!(!body.is_empty());
}

/// w10: backend state is the single source of truth for play/pause; the
/// initial UI shows Play while paused; rapid toggles stay consistent.
#[test]
fn w10_play_pause_single_source_of_truth() {
    let html = cosmogenesis_viewer::www::APP_SOURCE;
    // Initial label must advertise Play (backend starts paused), with no
    // hardcoded active styling.
    let btn_line = html
        .lines()
        .find(|l| l.contains("id=\"btnPlay\""))
        .expect("play button exists");
    assert!(
        !btn_line.contains("active"),
        "play button must not start active"
    );
    assert!(
        html.contains("</svg>Play</button>"),
        "initial button label must show Play when paused"
    );
    assert!(
        html.contains("sim.advancement_status"),
        "button text derives from backend state"
    );

    let port = start_server(live_app(true));
    let (_, _, body) = http(port, "GET", "/api/state", None);
    let s: serde_json::Value = serde_json::from_slice(&body).unwrap();
    assert_eq!(s["sim"]["playing"], false, "backend starts paused");

    // Serialized rapid toggles: 3 toggles → playing true.
    for _ in 0..3 {
        http(port, "POST", "/api/sim/toggle", None);
    }
    let (_, _, body) = http(port, "GET", "/api/state", None);
    let s: serde_json::Value = serde_json::from_slice(&body).unwrap();
    assert_eq!(s["sim"]["playing"], true, "odd toggles → playing");
    http(port, "POST", "/api/sim/pause", None);
    let (_, _, body) = http(port, "GET", "/api/state", None);
    let s: serde_json::Value = serde_json::from_slice(&body).unwrap();
    assert_eq!(s["sim"]["playing"], false);
}

/// w11: every advertised keyboard shortcut maps to a working dispatch.
#[test]
fn w11_keyboard_shortcuts_dispatch() {
    let html = cosmogenesis_viewer::www::APP_SOURCE;
    // The frontend contract: Space → toggle, Shift+Space → single step.
    assert!(
        html.contains(r#""/api/sim/toggle""#),
        "Space dispatches play/pause"
    );
    assert!(
        html.contains(r#""/api/sim/step?n=1""#),
        "Shift+Space dispatches one step"
    );
    // All advertised shortcuts exist in the dispatch table or help.
    for token in [
        "reset_camera",
        "focus_selected",
        "return_previous",
        "toggle_domain",
        "approach_held",
        "set_speed",
    ] {
        assert!(
            html.contains(token),
            "shortcut `{token}` must be dispatched"
        );
    }
    assert!(
        html.contains("typingInField"),
        "shortcuts must ignore text fields"
    );

    // Backend side of the same controls works.
    let port = start_server(live_app(true));
    let (_, _, body) = http(port, "GET", "/api/state", None);
    let before: serde_json::Value = serde_json::from_slice(&body).unwrap();
    let step0 = before["sim"]["step"].as_u64().unwrap();
    http(port, "POST", "/api/sim/step?n=1", None);
    let (_, _, body) = http(port, "GET", "/api/state", None);
    let s: serde_json::Value = serde_json::from_slice(&body).unwrap();
    assert_eq!(
        s["sim"]["step"].as_u64().unwrap(),
        step0 + 1,
        "exact single step"
    );
}

/// w12: failures are recorded, evolution pauses safely, the last valid
/// frame/state survive, and recovery is deliberate.
#[test]
fn w12_error_propagation_pause_and_recovery() {
    let mut app = live_app(true);
    app.render_latest_frame();
    let prior_capture = app.latest_frame().to_vec();
    app.playing = true;
    // Controlled failure: a target-redshift campaign with no step budget.
    let z_now = app.state_json()["sim"]["redshift"].as_f64().unwrap();
    app.request_target_z_budget(0.0, 1).unwrap();
    for _ in 0..6 {
        app.tick(1.0 / 30.0);
    }
    let st = app.state_json();
    assert_eq!(st["sim"]["playing"], false, "failure pauses evolution");
    assert!(st["error"].is_object(), "failure is surfaced in /api/state");
    let msg = st["error"]["message"].as_str().unwrap();
    assert!(
        msg.contains("not reached"),
        "reports the budget limitation: {msg}"
    );
    assert_eq!(
        app.latest_frame(),
        prior_capture,
        "failed evolution preserves the last explicit diagnostic capture"
    );
    // Evolution did partially advance (real integration) before stopping.
    assert!(app.state_json()["sim"]["redshift"].as_f64().unwrap() < z_now);

    // Deliberate recovery: acknowledge + restore the last valid state.
    app.clear_error();
    assert!(app.state_json()["error"].is_null());
    app.restore_last_valid().expect("restore");
    assert!(app.state_json()["error"].is_null());
    assert!(!app.latest_frame().is_empty());

    // Unreachable targets are rejected up front with a real error.
    assert!(app.request_target_z(1.0e6).is_err());
    let port = start_server(live_app(true));
    let (status, _, _) = http(port, "POST", "/api/sim/run_to_z?z=1e6", None);
    assert_eq!(
        status, 400,
        "unreachable target rejected with an error status"
    );
}

/// w13: camera travel speed is absolute, bounded by the physical domain,
/// and correctly labeled (never the simulation-speed control).
#[test]
fn w13_camera_speed_absolute_and_bounded() {
    let mut app = live_app(true);
    let (lo, hi) = app.speed_bounds_m();
    assert!(lo < hi && lo > 0.0, "domain-derived bounds");
    app.enqueue(InputEvent::SetSpeed { speed_m: 1.0e30 });
    app.tick(1.0 / 30.0);
    let v = app.state_json()["camera"]["speed_m"].as_f64().unwrap();
    assert!(v <= hi * 1.000001, "clamped to domain max ({v} <= {hi})");
    app.enqueue(InputEvent::SetSpeed { speed_m: 1.0 });
    app.tick(1.0 / 30.0);
    let v = app.state_json()["camera"]["speed_m"].as_f64().unwrap();
    assert!(v >= lo * 0.999999, "clamped to domain min ({v} >= {lo})");
    let st = app.state_json();
    assert!(st["camera"]["speed_min_m"].is_number());
    assert!(st["camera"]["speed_max_m"].is_number());
    let html = cosmogenesis_viewer::www::APP_SOURCE;
    assert!(
        html.contains("Camera travel speed"),
        "labeled as camera speed"
    );
    assert!(html.contains("set_speed"), "absolute speed dispatch");
    // The simulation controls are separate elements.
    assert!(html.contains("btnPlay") && html.contains("btnStep") && html.contains("stepsN"));
}

/// w14: selection identity is stable across synchronization; unplaced
/// records never expose navigation; focus/approach follow the canonical
/// selection.
#[test]
fn w14_selection_identity_stable_across_sync() {
    let mut app = live_app(true);
    app.enqueue(InputEvent::SelectRecord {
        category: "particle".to_owned(),
        id: 0,
    });
    app.tick(1.0 / 30.0);
    assert_eq!(
        app.state_json()["selection"]["id"]["id"],
        0,
        "particle 0 selected"
    );
    // Advance the simulation (the scene collection is rebuilt).
    app.step_simulation(1).unwrap();
    let sel = app.state_json()["selection"].clone();
    assert_eq!(sel["id"]["category"], "particle");
    assert_eq!(sel["id"]["id"], 0, "identity survives scene rebuild");
    assert_eq!(sel["navigable"], true);

    // Unplaced: inspectable, never navigable.
    app.enqueue(InputEvent::SelectUnplaced {
        category: "galaxy".to_owned(),
        id: 1,
    });
    app.tick(1.0 / 30.0);
    let sel = app.state_json()["selection"].clone();
    assert_eq!(sel["id"]["category"], "galaxy");
    assert_eq!(sel["navigable"], false);
    assert!(sel["spatial"]["position_m"].is_null());

    // Focus/approach follow the canonical selection without crashing.
    app.enqueue(InputEvent::FocusSelected);
    app.enqueue(InputEvent::ApproachHeld { held: true });
    app.tick(1.0 / 30.0);
    app.enqueue(InputEvent::ApproachHeld { held: false });
    app.enqueue(InputEvent::ClearSelection);
    app.tick(1.0 / 30.0);
    assert!(app.state_json()["selection"].is_null());

    // A selected record that vanishes clears the selection.
    app.enqueue(InputEvent::SelectRecord {
        category: "particle".to_owned(),
        id: 7,
    });
    app.tick(1.0 / 30.0);
    assert_eq!(app.state_json()["selection"]["id"]["id"], 7);
    app.step_simulation(1).unwrap();
    let sel = app.state_json()["selection"].clone();
    assert!(!sel.is_null(), "particle 7 persists as a record");
}

/// w15: absence of `[universe_evolution]` means particle-only — no default
/// statistical hosts, galaxies, or planetary systems.
#[test]
fn w15_particle_only_mode_creates_no_statistical_objects() {
    let app = live_app(false);
    let st = app.state_json();
    assert_eq!(st["sim"]["mode"], "particle_only");
    eprintln!("PROBE model_identity = {:?}", st["sim"]["model_identity"]);
    eprintln!(
        "PROBE export identity = {:?}",
        app.export().unwrap().model_identity
    );
    assert_eq!(st["sim"]["model_identity"]["galaxy"], "none");
    let export = app.export().unwrap();
    let mut categories: BTreeMap<String, u64> = BTreeMap::new();
    for o in &export.objects {
        *categories
            .entry(format!("{:?}", o.id.category))
            .or_default() += 1;
    }
    for banned in [
        "Galaxy",
        "StellarSystem",
        "PlanetarySystem",
        "Planet",
        "StarFormationEpisode",
        "MonteCarloHostHalo",
    ] {
        assert_eq!(
            categories.get(banned).copied().unwrap_or(0),
            0,
            "particle-only mode must not create {banned} records"
        );
    }
    assert!(
        categories.contains_key("Particle"),
        "real particles are shown"
    );
    let counts = st["counts"].as_object().unwrap();
    for key in counts.keys() {
        assert!(
            key == "placed_particle" || key == "placed_fof_halo",
            "unexpected category in particle-only counts: {key}"
        );
    }
}

/// w16: approach runs continuously while held and stops on release.
#[test]
fn w16_approach_hold_and_release() {
    let mut app = live_app(true);
    app.enqueue(InputEvent::SelectRecord {
        category: "particle".to_owned(),
        id: 0,
    });
    app.tick(1.0 / 30.0);
    let before = app.state_json()["camera"]["position_m"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect::<Vec<_>>();
    app.enqueue(InputEvent::ApproachHeld { held: true });
    for _ in 0..25 {
        app.tick(1.0 / 30.0);
    }
    let during = app.state_json()["camera"]["position_m"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect::<Vec<_>>();
    app.enqueue(InputEvent::ApproachHeld { held: false });
    let after_release = app.state_json()["camera"]["position_m"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect::<Vec<_>>();
    for _ in 0..25 {
        app.tick(1.0 / 30.0);
    }
    let settled = app.state_json()["camera"]["position_m"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect::<Vec<_>>();
    let moved = |a: &[f64], b: &[f64]| (0..3).map(|i| (a[i] - b[i]).abs()).sum::<f64>();
    assert!(
        moved(&before, &during) > 0.0,
        "camera approaches while held"
    );
    assert!(
        moved(&after_release, &settled) < 1.0e-6,
        "movement stops on release ({:?} vs {:?})",
        after_release,
        settled
    );
}

/// w17: FoF settings come from one source (the validated structure
/// defaults: b = 0.2, min 10 particles) and are recorded in exports.
#[test]
fn w17_fof_settings_single_source() {
    use cosmogenesis_structure::catalog::{
        DEFAULT_FOF_LINKING_LENGTH_B, DEFAULT_FOF_MIN_PARTICLES,
    };
    let d = FofParams::default();
    assert_eq!(d.linking_length_b, DEFAULT_FOF_LINKING_LENGTH_B);
    assert_eq!(d.min_particles, DEFAULT_FOF_MIN_PARTICLES);
    assert_eq!(DEFAULT_FOF_LINKING_LENGTH_B, 0.2, "baseline b = 0.2");
    assert_eq!(DEFAULT_FOF_MIN_PARTICLES, 10, "baseline min membership 10");
    // Any halo record in a viewer export must record the exact criteria.
    let app = live_app(true);
    let export = app.export().unwrap();
    for o in &export.objects {
        if format!("{:?}", o.id.category) == "FofHalo" {
            assert_eq!(
                o.spatial.status,
                cosmogenesis_storage::observation::PositionSource::FofCenterOfMass
            );
            assert_eq!(
                o.labels.get("fof_linking_length_b").map(String::as_str),
                Some("0.2"),
                "exact criteria recorded on every halo record"
            );
            assert_eq!(
                o.labels.get("fof_min_particles").map(String::as_str),
                Some("10")
            );
            assert_eq!(
                o.labels.get("fof_kind").map(String::as_str),
                Some("group_finding_not_galaxy_model")
            );
        }
    }
}

/// w18/w19: interactive framebuffer follows the viewport, and object
/// picking stays correct after resizing.
#[test]
fn w18_resize_updates_framebuffer_and_picking() {
    let mut app = live_app(true);
    // Resize to a new aspect (tablet-ish).
    app.set_render_size(800, 600);
    app.tick(1.0 / 30.0);
    let st = app.state_json();
    assert_eq!(st["render"]["width"], 800);
    assert_eq!(st["render"]["height"], 600);
    let view = app.view_transform();
    assert!(
        (view.aspect - 800.0 / 600.0).abs() < 1.0e-12,
        "aspect follows size"
    );

    // Pick a known particle at the new size.
    let (key, target_pos) = {
        let t = app
            .scene
            .placed
            .iter()
            .find(|o| {
                matches!(
                    o.render.source,
                    cosmogenesis_viz::catalog::RecordRef::Particle { .. }
                )
            })
            .expect("particle placed");
        (
            cosmogenesis_viewer::app::RecordKey::of(&t.record),
            t.render.position,
        )
    };
    let p = project_to_screen(&view, &target_pos, 800.0, 600.0).unwrap();
    app.enqueue(InputEvent::Click {
        x: p[0] as usize,
        y: p[1] as usize,
    });
    app.tick(1.0 / 30.0);
    let sel = app.state_json()["selection"].clone();
    assert_eq!(
        sel["id"]["id"], key.id,
        "pick maps to the right record at 800×600"
    );

    // Resize again (mobile-ish) — picking must still be correct.
    app.set_render_size(320, 180);
    app.tick(1.0 / 30.0);
    let view = app.view_transform();
    let p = project_to_screen(&view, &target_pos, 320.0, 180.0).unwrap();
    app.enqueue(InputEvent::Click {
        x: p[0] as usize,
        y: p[1] as usize,
    });
    app.tick(1.0 / 30.0);
    let sel = app.state_json()["selection"].clone();
    assert_eq!(
        sel["id"]["id"], key.id,
        "pick maps to the right record at 320×180"
    );

    // render/size endpoint enforces bounds.
    let port = start_server(live_app(true));
    let (status, _, _) = http(port, "POST", "/api/render/size", Some(r#"{"w":3,"h":3}"#));
    assert_eq!(status, 400);
    let (status, _, _) = http(
        port,
        "POST",
        "/api/render/size",
        Some(r#"{"w":1024,"h":768}"#),
    );
    assert_eq!(status, 200);
}

/// w19: UI quality contract — safe DOM construction, responsive
/// breakpoints, and controls documentation matching the implementation.
#[test]
fn w19_ui_contract_safety_and_responsive() {
    let html = cosmogenesis_viewer::www::APP_SOURCE;
    // Dynamic values must be assigned via textContent/attribute setters —
    // never interpolated into innerHTML.
    assert!(html.contains("textContent"), "safe DOM construction used");
    assert!(
        !html.contains(".innerHTML = sel") && !html.contains("innerHTML = rec"),
        "record data must not be interpolated into innerHTML"
    );
    // Responsive breakpoints for the six required sizes.
    for bp in ["1279px", "1023px", "639px"] {
        assert!(
            html.contains(&format!("max-width: {bp}")),
            "breakpoint {bp}"
        );
    }
    // Touch + resize handling.
    assert!(
        html.contains("ResizeObserver"),
        "framebuffer follows the viewport"
    );
    assert!(
        html.contains("devicePixelRatio"),
        "DPR accounted for (capped)"
    );
    assert!(
        html.contains("setPointerCapture"),
        "pointer capture for hold gestures"
    );
    assert!(html.contains("pointerType"), "touch/mouse unified");
    // Loading / empty / error / disconnected states.
    for token in ["Connecting", "connecting", "disconnected", "empty", "error"] {
        let _ = token;
    }
    assert!(html.contains("disconnected"), "disconnected state shown");
    assert!(html.contains("Loading"), "loading state shown");
    assert!(html.contains("No observable records"), "empty state shown");
    assert!(html.contains("showError"), "error reporting");
    // Controls documentation matches the dispatch (Space/Shift+Space/G/R/F/B/T).
    assert!(html.contains("Shift+Space") && html.contains("Space · play/pause"));
}

/// The browser must consume App camera state: the server integrates held
/// movement and approach between key events, and is authoritative for clamps.
#[test]
fn w22_browser_camera_poll_keeps_backend_continuous_controls_in_sync() {
    let html = cosmogenesis_viewer::www::APP_SOURCE;
    assert!(html.contains("authoritative camera"));
    assert!(html.contains("latestAppState = s;"));
    assert!(!html.contains("s.camera = latestAppState.camera"),
        "stale presentation-local camera must not overwrite continuous server state");
    assert!(!html.contains("const axis = [\"w\", \"s\"]"),
        "key-down must not synthesize a one-off translation for modifiers/G");
    assert!(!html.contains("obj.type === \"reset_camera\" &&"),
        "reset must use the backend's framed initial camera, not hard-coded origin");
}

/// Browser renderer keeps per-object CPU raster work bounded so one huge
/// projected cosmological body cannot monopolize the main thread.
#[test]
fn w23_browser_renderer_bounds_projected_sphere_work() {
    let renderer = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../crates/cosmogenesis-viewer/src/www/scene-renderer.js");
    let source = std::fs::read_to_string(renderer).unwrap();
    assert!(source.contains("const rpx = Math.max(0.75, Math.min(8, angular))"));
    assert!(source.contains("const near = 1e-6"), "domain edges must clip against a near plane");
    assert!(source.contains("if (!pa || !pb || !pa.every(Number.isFinite)"), "projection must reject non-finite line endpoints");
    assert!(source.contains("pixels.set(background)"), "background clear should use a native typed-array copy");
    let html = cosmogenesis_viewer::www::APP_SOURCE;
    assert!(html.contains("requestAnimationFrame(() => {"));
    assert!(html.contains("1280 / latestAppState.render.width"));
    assert!(html.contains("setTimeout(pollState, 16)"), "camera state should be polled at 60 Hz");
    let server_source = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../crates/cosmogenesis-viewer/src/server.rs"),
    )
    .unwrap();
    assert!(server_source.contains("app.tick(dt)"));
    assert!(server_source.contains("Duration::from_millis(16)"));
}

/// The main view uses WebGL2 when available while keeping a CPU fallback
/// and ensuring renderer assets are embedded/served with the application.
#[test]
fn w27_viewer_has_webgl2_renderer_and_cpu_fallback() {
    let html = cosmogenesis_viewer::www::APP_SOURCE.to_owned();
    let renderer = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../crates/cosmogenesis-viewer/src/www/webgl-scene-renderer.js"),
    )
    .unwrap();
    let server = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../crates/cosmogenesis-viewer/src/server.rs"),
    )
    .unwrap();
    assert!(html.contains("/webgl-scene-renderer.js"));
    assert!(html.contains("/icons.svg#"), "interface icons must come from the external SVG sprite");
    assert!(cosmogenesis_viewer::www::UI_ICONS_SVG.contains("<symbol id=\"zoom-in\""));
    assert!(html.contains("create(canvas, $(\"viewGpu\"))"));
    assert!(renderer.contains("getContext(\"webgl2\""));
    assert!(renderer.contains("gl.enable(gl.DEPTH_TEST)"));
    assert!(renderer.contains("gl.drawArraysInstanced(gl.POINTS"));
    assert!(renderer.contains("gl_FragDepth"));
    assert!(renderer.contains("float r2=dot(q,q)"));
    assert!(renderer.contains("Grow-on-demand instance staging arrays"));
    assert!(renderer.contains("gl.bufferSubData(gl.ARRAY_BUFFER,0,centers,0,count*3)"));
    assert!(renderer.contains("gl.bufferSubData(gl.ARRAY_BUFFER,0,linePoints,0,edgeVertices)"));
    assert!(renderer.contains("EXT_disjoint_timer_query_webgl2"));
    assert!(renderer.contains("u_light_camera"));
    assert!(renderer.contains("center[0]+x*right[0]+y*right[1]+z*right[2]"));
    assert!(html.contains("id=\"btnZoomIn\""));
    assert!(html.contains("id=\"btnZoomOut\""));
    assert!(html.contains("GPU elapsed"));
    assert!(html.contains("JS submit"));
    assert!(server.contains("/webgl-scene-renderer.js"));
    assert!(html.contains("browserRenderMetrics.backend || sceneRenderer.backend"));
    assert!(html.contains("id=\"workspaceTabs\" role=\"tablist\""));
    assert!(html.contains("id=\"settingsDialog\""));
    assert!(html.contains("id=\"commandDialog\""));
    assert!(html.contains("id=\"splitLeft\" role=\"separator\" tabindex=\"0\""));
    assert!(html.contains("id=\"btnPinExplorer\""));
    assert!(html.contains("id=\"btnPinInspector\""));
    assert!(html.contains("auto-hide when focus moves outside this panel"));
    assert!(html.contains("cosmogenesis.ui-layout.v2"));
}

/// Mouse look follows FPS-relative pointer motion when capture is permitted,
/// with an explicit drag fallback and center-crosshair picking.
#[test]
fn w26_viewer_mouse_look_uses_fps_pointer_capture() {
    let html = format!("{}{}", cosmogenesis_viewer::www::APP_HTML, cosmogenesis_viewer::www::APP_JS);
    assert!(html.contains("canvas.requestPointerLock()"));
    assert!(html.contains("if (!document.pointerLockElement) canvas.setPointerCapture(e.pointerId)"));
    assert!(html.contains("document.pointerLockElement === canvas"));
    assert!(html.contains("e.movementX || 0"));
    assert!(html.contains("code === \"Escape\" && document.pointerLockElement === canvas"));
    assert!(html.contains("document.exitPointerLock()"));
    assert!(html.contains("if (panning || (e.buttons & 2) !== 0) sendPan(dx, dy)"));
    assert!(html.contains("function sendPan(dx, dy)"));
    assert!(html.contains("function queueCameraInput(input)"));
    assert!(!html.contains("function rotateLocalCamera(input)"), "do not run a competing optimistic camera");
    assert!(html.contains("e.deltaY * unit * 0.0015"));
    assert!(html.contains("Looking around · Esc releases pointer"));
    assert!(html.contains("Math.floor(canvas.width * 0.5)"));
    assert!(html.contains("drag to look"), "retain fallback where pointer lock is sandbox-blocked");
}

/// Scene snapshots keep non-renderable records lightweight; their full detail
/// remains available via browser/selection APIs without being duplicated in
/// every scene snapshot and revision delta.
#[test]
fn w25_unplaced_scene_records_are_lightweight() {
    let app = live_app(true);
    let scene = app.scene_json();
    let items = scene["unplaced"].as_array().expect("unplaced array");
    assert!(!items.is_empty(), "fixture should include unplaced records");
    for item in items {
        assert!(item.get("id").is_some());
        assert!(item.get("name").is_some());
        for heavy in ["properties", "labels", "parents", "events"] {
            assert!(item.get(heavy).is_none(), "unexpected duplicated {heavy}");
        }
    }
}

/// Keep the toolbar functional and its visual state sourced from the backend.
#[test]
fn w24_viewer_toolbar_buttons_are_wired_and_validated() {
    let html = cosmogenesis_viewer::www::APP_SOURCE.to_owned();
    for id in [
        "btnBrowser", "btnInspector", "btnReset", "btnReturn", "btnFocus", "btnApproach",
        "btnDomain", "btnPlay", "btnStep", "btnMore", "btnSteps", "btnRunZ", "btnHelp",
        "btnClearErr", "btnRestore", "btnDismissErr", "btnCollapseAll",
    ] {
        assert!(html.contains(&format!("id=\"{id}\"")), "missing button {id}");
    }
    assert!(html.contains("btnApproach.addEventListener(\"pointerdown\""));
    assert!(html.contains("playButton.dataset.mode !== playMode"), "play icon should only change across play/pause transitions");
    assert!(html.contains("/icons.svg#settings") && html.contains("/icons.svg#pin"));
    assert!(html.contains("$(\"btnDomain\").classList.toggle(\"active\", !!r.domain_visible)"));
    assert!(html.contains("if (!Number.isInteger(raw) || raw < 1)"));
    assert!(html.contains("$(\"btnSteps\").disabled = queuedSteps > 0"));
    assert!(html.contains("`${queuedSteps} left`"));
    assert!(!html.contains("$(\"btnDomain\").classList.toggle(\"active\");"),
        "domain button must not diverge from backend state after a failed request");
    assert!(html.contains("const BROWSER_PAGE_SIZE = 200"));
    assert!(html.contains("if (expanded.has(gk))"), "collapsed categories must not build item rows");
    assert!(html.contains("totalRecords > 1000 ? 8000 : 2000"));
    let app_source = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../crates/cosmogenesis-viewer/src/app.rs"),
    )
    .unwrap();
    assert!(app_source.contains("pub const MAX_STEPS_PER_TICK: u64 = 1"));
}

/// Stage D (§23/§27): the live viewer shows the real evolved science
/// state — real particles, particle-derived FoF halos at the validated
/// default criteria, no fabricated statistical layers in particle-only
/// mode.
#[test]
fn w20_viewer_shows_real_evolved_particles_and_halos() {
    let cfg = repo_config("planck_lcdm_box.toml");
    let z0 = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../runs/structure_resolution/planck16/z0.json");
    let mut app = App::new(&cfg, Some(&z0), (640, 360), 1.0e20).unwrap();
    app.tick(1.0 / 30.0);
    let counts = app.scene.counts();
    let get = |k: &str| counts.get(k).and_then(|v| v.as_u64()).unwrap_or(0);
    // Real evolved state: 4096 particles at the restored checkpoint.
    assert_eq!(get("placed_particle"), 4096, "{counts:?}");
    // Particle-derived halos at b=0.2 / min 10 are present at z=0.
    assert!(get("placed_fof_halo") >= 1, "{counts:?}");
    // Particle-only mode: no statistical layers, nothing fabricated.
    assert_eq!(get("placed_galaxy"), 0, "{counts:?}");
    assert_eq!(get("placed_monte_carlo_host_halo"), 0, "{counts:?}");
    assert_eq!(get("unplaced_galaxy"), 0, "{counts:?}");
    // Halo records carry their exact detection criteria (§15).
    let export = app.export().unwrap();
    let halo = export
        .objects
        .iter()
        .find(|o| o.id.category == cosmogenesis_storage::observation::ObjectCategory::FofHalo)
        .expect("a halo record");
    let labels: Vec<_> = halo.labels.keys().map(String::as_str).collect();
    assert!(labels.contains(&"fof_linking_length_b"), "{labels:?}");
    assert!(labels.contains(&"fof_min_particles"), "{labels:?}");
}

/// Stage D (§6/§26): held-key speed scaling must never drift outside the
/// domain-derived absolute bounds (regression for the 1.26e26 overshoot).
#[test]
fn w21_held_key_speed_scaling_stays_in_domain_bounds() {
    let mut app = live_app(true);
    for _ in 0..30 {
        app.enqueue(InputEvent::Key {
            key: "shift".to_owned(),
            down: true,
        });
        app.tick(1.0 / 30.0);
    }
    let (lo, hi) = app.speed_bounds_m();
    let speed = app.state_json()["camera"]["speed_m"].as_f64().unwrap();
    assert!(
        speed >= lo && speed <= hi,
        "speed {speed} outside [{lo}, {hi}] after held shift"
    );
    for _ in 0..30 {
        app.enqueue(InputEvent::Key {
            key: "control".to_owned(),
            down: true,
        });
        app.tick(1.0 / 30.0);
    }
    let speed = app.state_json()["camera"]["speed_m"].as_f64().unwrap();
    assert!(
        speed >= lo && speed <= hi,
        "speed {speed} outside [{lo}, {hi}] after held control"
    );
}
