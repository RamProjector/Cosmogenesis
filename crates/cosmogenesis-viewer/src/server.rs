//! Minimal HTTP server + continuous render loop (Stages C–D).
//!
//! The loop thread ticks the [`App`] at a fixed cadence for as long as the
//! process lives — frames are produced continuously, whether or not a
//! client is connected. The thin web frontend only blits the CPU-rendered
//! pixels (`<canvas>` 2D) and forwards input; it contains no WebGL/WebGPU.
//!
//! Stage D §3 hardening: strict method/path validation, bounded request
//! bodies, structured error statuses (never a silent 200 on failure), no
//! cross-origin wildcard, and failures surfaced as JSON error payloads.

use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use crate::app::{App, InputEvent, MAX_STEPS_PER_TICK};

type Shared = Arc<Mutex<App>>;

/// Maximum accepted request body (bytes).
pub const MAX_BODY_BYTES: usize = 65 * 1024;

/// Runs the render loop and serves the environment until the process is
/// killed.
///
/// # Errors
///
/// Returns when the socket cannot bind.
pub fn serve(app: App, host: &str, port: u16) -> Result<(), String> {
    let shared: Shared = Arc::new(Mutex::new(app));
    let frame_generation = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos()
        .to_string();
    // Continuous render loop (the application's frame loop).
    {
        let shared = Arc::clone(&shared);
        std::thread::spawn(move || {
            let mut previous = Instant::now();
            loop {
                let now = Instant::now();
                // Keep camera/input responsive at 60 Hz and use elapsed wall
                // time so a busy tick does not silently slow camera travel.
                let dt = (now - previous).as_secs_f64().clamp(1.0 / 240.0, 0.1);
                previous = now;
                {
                    let mut app = shared.lock().expect("app mutex");
                    app.tick(dt);
                }
                std::thread::sleep(Duration::from_millis(16));
            }
        });
    }
    let listener = TcpListener::bind((host, port)).map_err(|e| format!("bind: {e}"))?;
    eprintln!(
        "COSMOGENESIS VIEWER (CPU software rendering): listening on {host}:{port} -> http://{host}:{port}/"
    );
    if host != "127.0.0.1" && host != "localhost" && host != "::1" {
        eprintln!(
            "WARNING: binding to non-loopback address {host} exposes the live simulation \
             control API on all interfaces. Remote binding is explicit (the --host flag); \
             this deployment has no authentication layer."
        );
    }
    for stream in listener.incoming() {
        let Ok(stream) = stream else { continue };
        let shared = Arc::clone(&shared);
        let generation = frame_generation.clone();
        std::thread::spawn(move || {
            let _ = handle(stream, &shared, &generation);
        });
    }
    Ok(())
}

fn handle(mut stream: TcpStream, shared: &Shared, frame_generation: &str) -> std::io::Result<()> {
    stream.set_read_timeout(Some(Duration::from_secs(5)))?;
    let mut buf = vec![0_u8; MAX_BODY_BYTES + 8192];
    let mut n = 0;
    // Read until the header terminator (small requests only).
    while n < buf.len() {
        let k = stream.read(&mut buf[n..])?;
        if k == 0 {
            break;
        }
        n += k;
        if buf[..n].windows(4).any(|w| w == b"\r\n\r\n") {
            break;
        }
    }
    let req = String::from_utf8_lossy(&buf[..n]).into_owned();
    let mut lines = req.lines();
    let request_line = lines.next().unwrap_or_default().to_owned();
    let mut parts = request_line.split_whitespace();
    let method = parts.next().unwrap_or_default().to_owned();
    let target = parts.next().unwrap_or_default().to_owned();
    if method.is_empty() || target.is_empty() {
        return respond(
            &mut stream,
            "400 Bad Request",
            "application/json",
            b"{\"error\":\"malformed request line\"}",
        );
    }
    // Body (Content-Length), strictly bounded (§3).
    let content_length: usize = lines
        .clone()
        .find_map(|l| {
            l.to_ascii_lowercase()
                .strip_prefix("content-length:")
                .map(|v| v.trim().parse::<usize>().unwrap_or(usize::MAX))
        })
        .unwrap_or(0);
    if content_length > MAX_BODY_BYTES {
        return respond(
            &mut stream,
            "413 Payload Too Large",
            "application/json",
            format!("{{\"error\":\"request body exceeds {MAX_BODY_BYTES} bytes\"}}").as_bytes(),
        );
    }
    let header_end = req.find("\r\n\r\n").map(|i| i + 4).unwrap_or(n);
    let mut body = req.as_bytes()[header_end.min(req.len())..].to_vec();
    while body.len() < content_length {
        let mut chunk = vec![0_u8; 4096];
        let k = stream.read(&mut chunk)?;
        if k == 0 {
            break;
        }
        body.extend_from_slice(&chunk[..k]);
    }
    body.truncate(MAX_BODY_BYTES);
    if method == "GET" && target.split('?').next() == Some("/api/scene") {
        let client_generation = frame_generation_from_target(&target);
        let after = (client_generation == Some(frame_generation))
            .then(|| frame_after_revision(&target))
            .flatten();
        let app = shared.lock().expect("app mutex");
        let revision = app.scene.epoch;
        let (status, payload) =
            if frame_is_unchanged(after, client_generation, revision, frame_generation) {
                ("304 Not Modified", Vec::new())
            } else {
                (
                    "200 OK",
                    app.scene_sync_since(after).to_string().into_bytes(),
                )
            };
        drop(app);
        return respond_versioned(
            &mut stream,
            status,
            "application/json",
            &payload,
            "X-Scene-Revision",
            "X-Scene-Generation",
            revision,
            frame_generation,
        );
    }
    if method == "GET" && target.split('?').next() == Some("/api/frame.png") {
        let after = frame_after_revision(&target);
        let client_generation = frame_generation_from_target(&target);
        let mut app = shared.lock().expect("app mutex");
        // Explicit screenshot/debug endpoint: capture lazily, never in the
        // continuous simulation tick.
        app.render_latest_frame();
        let revision = app.info.frames;
        let (status, payload) =
            if frame_is_unchanged(after, client_generation, revision, frame_generation) {
                ("304 Not Modified", Vec::new())
            } else if app.latest_frame().is_empty() {
                (
                    "503 Service Unavailable",
                    b"{\"error\":\"no frame available yet\"}".to_vec(),
                )
            } else {
                ("200 OK", app.latest_frame().to_vec())
            };
        drop(app);
        return respond_frame(&mut stream, status, &payload, revision, frame_generation);
    }
    let (status, content_type, payload) = route(&method, &target, &body, shared);
    respond(&mut stream, status, content_type, &payload)
}

fn frame_after_revision(target: &str) -> Option<u64> {
    target.split_once('?')?.1.split('&').find_map(|part| {
        let (key, value) = part.split_once('=')?;
        if key == "after" {
            value.parse::<u64>().ok()
        } else {
            None
        }
    })
}

fn frame_is_unchanged(
    after: Option<u64>,
    client_generation: Option<&str>,
    revision: u64,
    generation: &str,
) -> bool {
    revision > 0 && after == Some(revision) && client_generation == Some(generation)
}

fn frame_generation_from_target(target: &str) -> Option<&str> {
    target.split_once('?')?.1.split('&').find_map(|part| {
        let (key, value) = part.split_once('=')?;
        (key == "generation").then_some(value)
    })
}

fn respond_frame(
    stream: &mut TcpStream,
    status: &str,
    payload: &[u8],
    revision: u64,
    generation: &str,
) -> std::io::Result<()> {
    let content_type = if status == "200 OK" || status == "304 Not Modified" {
        "image/png"
    } else {
        "application/json"
    };
    respond_versioned(
        stream,
        status,
        content_type,
        payload,
        "X-Frame-Id",
        "X-Frame-Generation",
        revision,
        generation,
    )
}

fn respond_versioned(
    stream: &mut TcpStream,
    status: &str,
    content_type: &str,
    payload: &[u8],
    revision_header: &str,
    generation_header: &str,
    revision: u64,
    generation: &str,
) -> std::io::Result<()> {
    let response = format!(
        "HTTP/1.1 {status}\r\nContent-Type: {content_type}\r\nContent-Length: {}\r\n{revision_header}: {revision}\r\n{generation_header}: {generation}\r\nCache-Control: no-store\r\nConnection: close\r\n\r\n",
        payload.len()
    );
    stream.write_all(response.as_bytes())?;
    stream.write_all(payload)?;
    stream.flush()
}

fn respond(
    stream: &mut TcpStream,
    status: &str,
    content_type: &str,
    payload: &[u8],
) -> std::io::Result<()> {
    let response = format!(
        "HTTP/1.1 {status}\r\nContent-Type: {content_type}\r\nContent-Length: {}\r\nCache-Control: no-store\r\nConnection: close\r\n\r\n",
        payload.len()
    );
    stream.write_all(response.as_bytes())?;
    stream.write_all(payload)?;
    stream.flush()
}

fn json_err(status: &'static str, msg: &str) -> (&'static str, &'static str, Vec<u8>) {
    (
        status,
        "application/json",
        serde_json::json!({ "error": msg }).to_string().into_bytes(),
    )
}

fn route(
    method: &str,
    target: &str,
    body: &[u8],
    shared: &Shared,
) -> (&'static str, &'static str, Vec<u8>) {
    let (path, query) = match target.split_once('?') {
        Some((p, q)) => (p, q),
        None => (target, ""),
    };
    let q: std::collections::HashMap<&str, &str> = query
        .split('&')
        .filter_map(|kv| kv.split_once('='))
        .collect();
    let qnum = |k: &str| -> Option<f64> { q.get(k).and_then(|v| v.parse::<f64>().ok()) };
    let qint = |k: &str| -> Option<u64> { q.get(k).and_then(|v| v.parse::<u64>().ok()) };

    // ---- GET routes -----------------------------------------------------
    if method == "GET" {
        return match path {
            "/healthz" => ("200 OK", "application/json", br#"{"status":"ok"}"#.to_vec()),
            "/" | "/index.html" => (
                "200 OK",
                "text/html; charset=utf-8",
                crate::www::APP_HTML.as_bytes().to_vec(),
            ),
            "/icons.svg" => (
                "200 OK",
                "image/svg+xml; charset=utf-8",
                crate::www::UI_ICONS_SVG.as_bytes().to_vec(),
            ),
            "/ui/tokens.css" => (
                "200 OK",
                "text/css; charset=utf-8",
                crate::www::UI_TOKENS_CSS.as_bytes().to_vec(),
            ),
            "/ui/dom.js" => (
                "200 OK",
                "application/javascript; charset=utf-8",
                crate::www::UI_DOM_JS.as_bytes().to_vec(),
            ),
            "/ui/format.js" => (
                "200 OK",
                "application/javascript; charset=utf-8",
                crate::www::UI_FORMAT_JS.as_bytes().to_vec(),
            ),
            "/app.css" => (
                "200 OK",
                "text/css; charset=utf-8",
                crate::www::APP_CSS.as_bytes().to_vec(),
            ),
            "/app.js" => (
                "200 OK",
                "application/javascript; charset=utf-8",
                crate::www::APP_JS.as_bytes().to_vec(),
            ),
            "/scene-renderer.js" => (
                "200 OK",
                "application/javascript; charset=utf-8",
                crate::www::SCENE_RENDERER_JS.as_bytes().to_vec(),
            ),
            "/webgl-scene-renderer.js" => (
                "200 OK",
                "application/javascript; charset=utf-8",
                crate::www::WEBGL_SCENE_RENDERER_JS.as_bytes().to_vec(),
            ),
            "/api/frame.png" => {
                let app = shared.lock().expect("app mutex");
                // Avoid repeatedly copying/transmitting the same PNG while the
                // scene is unchanged. `after` is the last displayed frame id.
                if qint("after").is_some_and(|id| id == app.info.frames) {
                    return ("304 Not Modified", "image/png", Vec::new());
                }
                let f = app.latest_frame();
                if f.is_empty() {
                    json_err(
                        "503 Service Unavailable",
                        "no frame available yet (rendering has not produced a valid frame)",
                    )
                } else {
                    ("200 OK", "image/png", f.to_vec())
                }
            }
            "/api/scene" => {
                let app = shared.lock().expect("app mutex");
                (
                    "200 OK",
                    "application/json",
                    app.scene_json().to_string().into_bytes(),
                )
            }
            "/api/state" => {
                let app = shared.lock().expect("app mutex");
                (
                    "200 OK",
                    "application/json",
                    app.state_json().to_string().into_bytes(),
                )
            }
            "/api/browser" => {
                let app = shared.lock().expect("app mutex");
                (
                    "200 OK",
                    "application/json",
                    app.browser_json().to_string().into_bytes(),
                )
            }
            "/api/record" => {
                let app = shared.lock().expect("app mutex");
                let category = q.get("category").copied().unwrap_or("");
                let id = match q.get("id").and_then(|v| v.parse::<u64>().ok()) {
                    Some(id) => id,
                    None => {
                        return json_err(
                            "400 Bad Request",
                            "record lookup requires category and id",
                        );
                    }
                };
                if category.is_empty() {
                    return json_err("400 Bad Request", "record lookup requires category and id");
                }
                let rec = app.record_by_id(category, id);
                if rec.is_null() {
                    json_err("404 Not Found", "no such record")
                } else {
                    ("200 OK", "application/json", rec.to_string().into_bytes())
                }
            }
            "/api/trajectory" => {
                let app = shared.lock().expect("app mutex");
                let category = q.get("category").copied().unwrap_or("");
                let Some(id) = q.get("id").and_then(|v| v.parse::<u64>().ok()) else {
                    return json_err(
                        "400 Bad Request",
                        "trajectory lookup requires category and id",
                    );
                };
                if category != "galaxy" {
                    return json_err(
                        "400 Bad Request",
                        "only Path A galaxy trajectories are available",
                    );
                }
                let result = app.path_a_trajectory_json(id);
                if result.is_null() {
                    json_err(
                        "404 Not Found",
                        "no saved Path A trajectory for this galaxy",
                    )
                } else {
                    (
                        "200 OK",
                        "application/json",
                        result.to_string().into_bytes(),
                    )
                }
            }
            "/api/project" => {
                let app = shared.lock().expect("app mutex");
                let category = q.get("category").copied().unwrap_or("");
                let id = match qint("id") {
                    Some(id) => id,
                    None => {
                        return json_err("400 Bad Request", "projection requires category and id");
                    }
                };
                if category.is_empty() {
                    return json_err("400 Bad Request", "projection requires category and id");
                }
                let (rw, rh) = app.render_size();
                let w = qnum("w").unwrap_or(rw as f64);
                let h = qnum("h").unwrap_or(rh as f64);
                if !(16.0..=4096.0).contains(&w) || !(16.0..=4096.0).contains(&h) {
                    return json_err(
                        "400 Bad Request",
                        "projection size out of range (16..4096 per axis)",
                    );
                }
                match app.project_record(category, id, w, h) {
                    Some([x, y, depth]) => {
                        // Inspectability of the pick layer: which record a
                        // click at the projected pixel center would select
                        // (the exact computation `pick` uses).
                        let cx = (x + 0.5).floor().max(0.0) as usize;
                        let cy = (y + 0.5).floor().max(0.0) as usize;
                        let click_selects = match app.pick_resolution_at(cx, cy) {
                            Some(k) => serde_json::json!({
                                "category": k.category,
                                "id": k.id,
                            }),
                            None => serde_json::Value::Null,
                        };
                        (
                            "200 OK",
                            "application/json",
                            serde_json::json!({
                                "category": category,
                                "id": id,
                                "x_px": x,
                                "y_px": y,
                                "depth_m": depth,
                                "width_px": w,
                                "height_px": h,
                                "visible": x >= 0.0 && x <= w && y >= 0.0 && y <= h,
                                "click_selects": click_selects,
                            })
                            .to_string()
                            .into_bytes(),
                        )
                    }
                    None => json_err(
                        "404 Not Found",
                        "record is unknown, unplaced, or projects behind the camera",
                    ),
                }
            }
            "/api/render" => {
                let app = shared.lock().expect("app mutex");
                let w: usize = q.get("w").and_then(|v| v.parse().ok()).unwrap_or(1280);
                let h: usize = q.get("h").and_then(|v| v.parse().ok()).unwrap_or(720);
                if !(16..=4096).contains(&w) || !(16..=4096).contains(&h) {
                    return json_err(
                        "400 Bad Request",
                        "render size out of range (16..4096 per axis)",
                    );
                }
                match app.render_diagnostic(w, h) {
                    Ok(png) => ("200 OK", "image/png", png),
                    Err(e) => json_err("500 Internal Server Error", &format!("render failed: {e}")),
                }
            }
            _ => {
                if path.starts_with("/api/") {
                    json_err("404 Not Found", "unknown API endpoint")
                } else {
                    ("404 Not Found", "text/plain", b"not found".to_vec())
                }
            }
        };
    }

    // ---- POST routes ----------------------------------------------------
    if method == "POST" {
        return match path {
            "/api/input" => {
                let mut app = shared.lock().expect("app mutex");
                let v: serde_json::Value = match serde_json::from_slice(body) {
                    Ok(v) => v,
                    Err(e) => return json_err("400 Bad Request", &format!("invalid JSON: {e}")),
                };
                match parse_input(&v) {
                    Some(ev) => {
                        app.enqueue(ev);
                        ("200 OK", "application/json", b"{}".to_vec())
                    }
                    None => json_err(
                        "400 Bad Request",
                        "unknown, malformed, or unsupported input event",
                    ),
                }
            }
            "/api/sim/step" | "/api/sim/steps" => {
                let mut app = shared.lock().expect("app mutex");
                let n: u64 = qint("n").unwrap_or(1).clamp(1, 1_000_000);
                if path.ends_with("steps") {
                    app.queue_steps(n);
                    (
                        "200 OK",
                        "application/json",
                        serde_json::json!({ "queued_steps": n })
                            .to_string()
                            .into_bytes(),
                    )
                } else {
                    // Explicit single-step batches (bounded like the loop).
                    let n = n.min(MAX_STEPS_PER_TICK.max(1) * 50);
                    app.pause();
                    match app.step_simulation(n) {
                        Ok(()) => ("200 OK", "application/json", b"{}".to_vec()),
                        Err(e) => {
                            json_err("500 Internal Server Error", &format!("step failed: {e}"))
                        }
                    }
                }
            }
            "/api/sim/play" => {
                let mut app = shared.lock().expect("app mutex");
                app.play();
                ("200 OK", "application/json", b"{}".to_vec())
            }
            "/api/sim/pause" => {
                let mut app = shared.lock().expect("app mutex");
                app.pause();
                ("200 OK", "application/json", b"{}".to_vec())
            }
            "/api/sim/toggle" => {
                let mut app = shared.lock().expect("app mutex");
                if app.has_pending_advancement() {
                    app.pause();
                } else {
                    app.play();
                }
                (
                    "200 OK",
                    "application/json",
                    serde_json::json!({ "playing": app.playing, "status": app.advancement_status() })
                        .to_string()
                        .into_bytes(),
                )
            }
            "/api/sim/run_to_z" => {
                let mut app = shared.lock().expect("app mutex");
                let budget = qint("max_steps").unwrap_or(2_000_000);
                match qnum("z") {
                    Some(z) => match app.request_target_z_budget(z, budget) {
                        Ok(()) => (
                            "200 OK",
                            "application/json",
                            serde_json::json!({ "target_z": z })
                                .to_string()
                                .into_bytes(),
                        ),
                        Err(e) => json_err("400 Bad Request", &e),
                    },
                    None => json_err("400 Bad Request", "run_to_z requires ?z=<target redshift>"),
                }
            }
            "/api/sim/clear_error" => {
                let mut app = shared.lock().expect("app mutex");
                app.clear_error();
                ("200 OK", "application/json", b"{}".to_vec())
            }
            "/api/sim/restore" => {
                let mut app = shared.lock().expect("app mutex");
                match app.restore_last_valid() {
                    Ok(()) => ("200 OK", "application/json", b"{}".to_vec()),
                    Err(e) => {
                        json_err("500 Internal Server Error", &format!("restore failed: {e}"))
                    }
                }
            }
            "/api/render/size" => {
                let mut app = shared.lock().expect("app mutex");
                let v: serde_json::Value = match serde_json::from_slice(body) {
                    Ok(v) => v,
                    Err(e) => return json_err("400 Bad Request", &format!("invalid JSON: {e}")),
                };
                let w = v.get("w").and_then(|x| x.as_u64()).unwrap_or(0) as usize;
                let h = v.get("h").and_then(|x| x.as_u64()).unwrap_or(0) as usize;
                if !(64..=2048).contains(&w) || !(64..=2048).contains(&h) {
                    return json_err(
                        "400 Bad Request",
                        "render size out of range (64..2048 per axis)",
                    );
                }
                app.set_render_size(w, h);
                (
                    "200 OK",
                    "application/json",
                    serde_json::json!({ "width": w, "height": h })
                        .to_string()
                        .into_bytes(),
                )
            }
            _ => json_err("404 Not Found", "unknown API endpoint"),
        };
    }

    // ---- other methods --------------------------------------------------
    json_err("405 Method Not Allowed", "only GET and POST are supported")
}

#[cfg(test)]
#[path = "frame_revision_tests.rs"]
mod frame_revision_tests;

fn parse_input(v: &serde_json::Value) -> Option<InputEvent> {
    let ty = v.get("type")?.as_str()?;
    let f = |k: &str| v.get(k).and_then(|x| x.as_f64()).unwrap_or(0.0);
    let finite = |x: f64| if x.is_finite() { Some(x) } else { None };
    match ty {
        "look" => Some(InputEvent::Look {
            dyaw: finite(f("dyaw"))?,
            dpitch: finite(f("dpitch"))?,
        }),
        "key" => Some(InputEvent::Key {
            key: v.get("key")?.as_str()?.to_ascii_lowercase(),
            down: v.get("down")?.as_bool()?,
        }),
        "pan" => Some(InputEvent::Pan {
            dx: finite(f("dx"))?,
            dy: finite(f("dy"))?,
        }),
        "dolly" => Some(InputEvent::Dolly {
            amount: finite(f("amount"))?,
        }),
        "scale_speed" => {
            let factor = finite(f("factor"))?;
            (factor > 0.0).then_some(InputEvent::ScaleSpeed { factor })
        }
        "set_speed" => Some(InputEvent::SetSpeed {
            speed_m: finite(f("speed_m"))?,
        }),
        "click" => {
            let x = v.get("x")?.as_f64()?;
            let y = v.get("y")?.as_f64()?;
            if x.is_finite() && y.is_finite() && x >= 0.0 && y >= 0.0 {
                Some(InputEvent::Click {
                    x: x as usize,
                    y: y as usize,
                })
            } else {
                None
            }
        }
        "reset_camera" => Some(InputEvent::ResetCamera),
        "return_previous" => Some(InputEvent::ReturnPrevious),
        "focus_selected" => Some(InputEvent::FocusSelected),
        "approach" => Some(InputEvent::Approach { dt: f("dt") }),
        "approach_held" => Some(InputEvent::ApproachHeld {
            held: v.get("held")?.as_bool()?,
        }),
        "toggle_domain" => Some(InputEvent::ToggleDomain),
        "select_record" | "select_unplaced" => Some(InputEvent::SelectRecord {
            category: v.get("category")?.as_str()?.to_owned(),
            id: v.get("id")?.as_u64()?,
        }),
        "clear_selection" => Some(InputEvent::ClearSelection),
        _ => None,
    }
}
