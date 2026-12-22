//! Render a real snapshot to deterministic SVG views (demo utility).
//!
//! Loads a verified snapshot, builds the 1:1 observation catalog from its
//! state only (no invented objects), and writes several observation
//! distances as byte-deterministic SVG files. Run:
//!
//! Optionally pass an observation-export JSON (produced by
//! `cosmogenesis observation`) to render the unresolved-records footer
//! (never invented positions).
//!
//! ```sh
//! cargo run --release --example render_demo -- runs/demo/mid.json runs/demo [export.json]
//! ```

use std::path::Path;

use cosmogenesis_storage::io::load_snapshot;
use cosmogenesis_structure::catalog::FofParams;
use cosmogenesis_viz::catalog::ObservationCatalog;
use cosmogenesis_viz::octree::{OctreeParams, SceneOctree};
use cosmogenesis_viz::position::WorldPosition;
use cosmogenesis_viz::quat::Quat64;
use cosmogenesis_viz::render::{Viewport, render_frame, render_svg};
use cosmogenesis_viz::transform::{DepthMapping, ViewTransform};

fn main() {
    let mut args = std::env::args().skip(1);
    let snapshot_path = args
        .next()
        .expect("usage: render_demo <snapshot.json> <out_dir>");
    let out_dir = args
        .next()
        .expect("usage: render_demo <snapshot.json> <out_dir> [observation_export.json]");
    let export_path = args.next();

    let snap = load_snapshot(Path::new(&snapshot_path)).expect("load snapshot");
    let fof = FofParams {
        linking_length_b: 0.2,
        explicit_linking_length_m: None,
        min_particles: 10,
        min_mass_kg: 0.0,
        virial_overdensity: 200.0,
        softening_m: 1.0e3,
        bound_only: false,
        include_member_ids: false,
        binding_exact_limit: 64,
    };
    let catalog = ObservationCatalog::from_snapshot(&snap, &fof).expect("catalog");
    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());

    // Frame the catalog: approximate its center from real object positions.
    let origin = WorldPosition::origin();
    let n = catalog.objects.len().max(1) as f64;
    let mut center = [0.0_f64; 3];
    for o in &catalog.objects {
        let p = o.position.to_relative_m(&origin);
        for (c, v) in center.iter_mut().zip(p) {
            *c += v / n;
        }
    }

    // Unplaced footer from a real observation export (if provided).
    let mut unplaced_notes = Vec::new();
    if let Some(path) = &export_path {
        let text = std::fs::read_to_string(path).expect("read observation export");
        let export =
            cosmogenesis_storage::ObservationExportV1::from_json(&text).expect("parse export");
        let ext = cosmogenesis_viz::catalog::ExtendedCatalog::from_observation(&export);
        unplaced_notes = ext.unplaced_notes();
    }

    std::fs::create_dir_all(&out_dir).expect("out dir");
    // Three observation distances derived from the real box size.
    let box_size = snap.payload.state.box_size_m.unwrap_or(1.0e24);
    let distances = [
        ("overview", 3.0 * box_size),
        ("mid", 1.2 * box_size),
        ("close", 0.35 * box_size),
    ];
    for (label, dist) in distances {
        let camera = WorldPosition::origin()
            .offset_by_m([center[0], center[1], center[2] + dist])
            .expect("camera offset");
        let view = ViewTransform {
            camera_pos: camera,
            orientation: Quat64::identity(),
            fov_y_rad: 1.0,
            aspect: 16.0 / 9.0,
            near_m: 1.0,
            far_m: 1.0e30,
            depth: DepthMapping::ReversedZ,
        };
        let mut frame =
            render_frame(&catalog, &octree, &view, &Viewport::default()).expect("render");
        frame.unplaced_notes.clone_from(&unplaced_notes);
        let svg = render_svg(&frame);
        let path = format!("{out_dir}/universe_{label}.svg");
        std::fs::write(&path, svg).expect("write svg");
        println!("{path}: {} draws (real records only)", frame.draws.len());
    }
}
