//! COSMOGENESIS live universe environment (Stage C).
//!
//! A browser-served interactive application over the real Rust simulation.
//! The live browser renderer consumes structured scene snapshots and rasterizes
//! them in software on Canvas ImageData; no GPU rendering API is required.
//! The Rust CPU rasterizer remains available for explicit diagnostic captures.
//!
//! Usage:
//! ```sh
//! cosmogenesis-viewer --config configs/u10d.toml [--from checkpoint.json] \
//!     [--host 127.0.0.1] [--port 8801] [--width 640] [--height 360]
//!
//! Binds loopback by default. `--host 0.0.0.0` (or any non-loopback address)
//! is an explicit remote-binding choice and prints a security warning.
//! ```

use cosmogenesis_viewer::app;
use cosmogenesis_viewer::server;

use std::path::PathBuf;

fn arg(name: &str) -> Option<String> {
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        if a == name {
            return args.next();
        }
        if let Some(v) = a.strip_prefix(&format!("{name}=")) {
            return Some(v.to_owned());
        }
    }
    None
}

fn main() {
    let config = arg("--config").unwrap_or_else(|| {
        eprintln!("usage: cosmogenesis-viewer --config <universe.toml> [--from <snapshot.json>] [--halo-lineage <lineage.json> --path-a-galaxies <history.json>] [--host H] [--port P] [--width W] [--height H] [--speed M_S]");
        std::process::exit(2);
    });
    let from = arg("--from").map(PathBuf::from);
    let halo_lineage = arg("--halo-lineage").map(PathBuf::from);
    let path_a_galaxies = arg("--path-a-galaxies").map(PathBuf::from);
    // Stage D §3: loopback by default; remote binding is explicit opt-in.
    // Part IV §5: standard environment overrides between the CLI and the
    // default — `--host`/`--port` (explicit CLI) > `COSMOGENESIS_VIEWER_HOST`/
    // `PORT` (hosted deployments) > `127.0.0.1:8801` (local default). Binding
    // `0.0.0.0` is always an explicit configuration choice.
    let host = arg("--host")
        .or_else(|| {
            std::env::var("COSMOGENESIS_VIEWER_HOST")
                .ok()
                .filter(|v| !v.trim().is_empty())
        })
        .unwrap_or_else(|| "127.0.0.1".to_owned());
    let port: u16 = arg("--port")
        .and_then(|v| v.parse().ok())
        .or_else(|| std::env::var("PORT").ok().and_then(|v| v.parse().ok()))
        .unwrap_or(8801);
    let width: usize = arg("--width").and_then(|v| v.parse().ok()).unwrap_or(640);
    let height: usize = arg("--height").and_then(|v| v.parse().ok()).unwrap_or(360);
    let speed: f64 = arg("--speed")
        .and_then(|v| v.parse().ok())
        .unwrap_or(1.0e20);

    let app = app::App::new_with_path_a(
        &PathBuf::from(config),
        from.as_deref(),
        (width.max(64), height.max(64)),
        speed,
        halo_lineage.as_deref(),
        path_a_galaxies.as_deref(),
    )
    .unwrap_or_else(|e| {
        eprintln!("startup failed: {e}");
        std::process::exit(1);
    });
    eprintln!(
        "scene: {} | step {} | objects placed+unplaced synced (epoch {})",
        app.scene.meta.simulation_name, app.scene.meta.step, app.scene.epoch
    );
    if let Err(e) = server::serve(app, &host, port) {
        eprintln!("server failed: {e}");
        std::process::exit(1);
    }
}
