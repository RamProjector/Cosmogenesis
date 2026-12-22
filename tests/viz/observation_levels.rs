//! Phase 10 acceptance-gate pins (distant observation & visualization).
//!
//! Pins v10–v15 map to the Phase 10 gate (ROADMAP) and CORE_REQUIREMENTS
//! §9 criteria 5 (observe at different spatial scales) and 10 (visualization
//! accurately reflects simulation state): 1:1 render-to-record mapping
//! (v10), zero engine→viz dependency (v11), camera/zoom purity over live
//! simulation state (v12), 8-level observation coverage (v13), octree LOD
//! behavior (v14), and projection accuracy + deterministic SVG (v15).
//! Diagnostics only — no habitability claims.

use std::path::{Path, PathBuf};

use cosmogenesis_engine::simulation::Simulation;
use cosmogenesis_storage::config::load_and_validate_config;
use cosmogenesis_structure::catalog::FofParams;
use cosmogenesis_viz::catalog::{
    CatalogObject, ExtendedCatalog, GalaxyRecord, Geometry, ObservationCatalog, PlanetRecord, PlanetarySystemRecord,
    RecordRef, StarSynthesis, StarViewRecord, StellarSystemRecord,
};
use cosmogenesis_viz::lod::{ObservationLevel, level_for_view};
use cosmogenesis_viz::octree::{LodParams, OctreeParams, SceneOctree};
use cosmogenesis_viz::position::WorldPosition;
use cosmogenesis_viz::quat::Quat64;
use cosmogenesis_viz::render::{Viewport, render_frame, render_svg};
use cosmogenesis_viz::transform::{DepthMapping, ViewTransform};

fn repo_config(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

fn fof_params() -> FofParams {
    FofParams {
        linking_length_b: 0.2,
        explicit_linking_length_m: Some(1.0e12),
        min_particles: 2,
        min_mass_kg: 0.0,
        virial_overdensity: 200.0,
        softening_m: 1.0e3,
        bound_only: false,
        include_member_ids: false,
        binding_exact_limit: 64,
    }
}

fn loaded_snapshot() -> cosmogenesis_storage::SnapshotEnvelopeV1 {
    let cfg = load_and_validate_config(&repo_config("kepler_two_body.toml")).unwrap();
    let sim = Simulation::from_config(&cfg, None).unwrap();
    sim.to_snapshot(None).unwrap()
}

fn extended() -> ExtendedCatalog {
    ExtendedCatalog {
        galaxies: vec![GalaxyRecord {
            id: 1,
            position_m: [1.0e16, 2.0e16, -1.0e16],
            radius_m: 1.0e19,
        }],
        stellar_systems: vec![StellarSystemRecord {
            id: 1,
            position_m: [1.0e16, 2.0e16, -1.0e16],
            radius_m: 1.0e13,
        }],
        planetary_systems: vec![PlanetarySystemRecord {
            id: 11,
            host_system_id: 1,
            position_m: [1.0e16, 2.0e16, -1.0e16],
            radius_m: 1.0e12,
        }],
        syntheses: vec![StarSynthesis {
            id: 1,
            galaxy_id: 1,
            formed_mass_msun: 1.0e10,
            view_count: 2,
        }],
        star_views: vec![
            StarViewRecord {
                synthesis_id: 1,
                index: 0,
                position_m: [1.0e16, 2.0e16, -1.0e16],
                radius_m: 7.0e8,
            },
            StarViewRecord {
                synthesis_id: 1,
                index: 1,
                position_m: [1.2e16, 2.0e16, -1.0e16],
                radius_m: 7.0e8,
            },
        ],
        planets: vec![PlanetRecord {
            id: 1,
            host_system_id: 1,
            semi_major_axis_m: 1.5e11,
            radius_m: 6.4e6,
        }],
        unplaced: Vec::new(),
    }
}

fn view_at(distance_m: f64) -> ViewTransform {
    ViewTransform {
        camera_pos: WorldPosition::from_meters([0.0, 0.0, distance_m]).unwrap(),
        orientation: Quat64::identity(),
        fov_y_rad: 1.0,
        aspect: 16.0 / 9.0,
        near_m: 1.0,
        far_m: 1.0e30,
        depth: DepthMapping::ReversedZ,
    }
}

fn full_catalog() -> ObservationCatalog {
    let snap = loaded_snapshot();
    let mut catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();
    catalog.extend(&extended()).unwrap();
    catalog
}

/// v10 GATE: every rendered object maps 1-to-1 to a real record in the
/// loaded snapshot/history sources — no invented objects, no duplicates.
#[test]
fn v10_every_draw_maps_one_to_one_to_a_real_record() {
    let snap = loaded_snapshot();
    let mut catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();
    catalog.extend(&extended()).unwrap();
    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let frame = render_frame(&catalog, &octree, &view_at(5.0e16), &Viewport::default()).unwrap();
    assert!(
        !frame.draws.is_empty(),
        "the frame must contain real records"
    );

    let n_particles = snap.payload.particles.len();
    let halo_ids: Vec<u64> = catalog
        .objects
        .iter()
        .filter_map(|o| match o.source {
            RecordRef::Halo { id } => Some(id),
            _ => None,
        })
        .collect();
    let mut seen = std::collections::HashSet::new();
    for d in &frame.draws {
        assert!(
            seen.insert(d.source),
            "draw source duplicated: {:?}",
            d.source
        );
        match d.source {
            RecordRef::Background => {}
            RecordRef::Particle { index } => {
                assert!(
                    (index as usize) < n_particles,
                    "particle index out of range"
                )
            }
            RecordRef::Halo { id } => assert!(halo_ids.contains(&id), "unknown halo id {id}"),
            RecordRef::Galaxy { id } => assert_eq!(id, 1),
            RecordRef::StellarSystem { id } => assert_eq!(id, 1),
            RecordRef::PlanetarySystem { id } => assert_eq!(id, 11),
            RecordRef::StarView {
                synthesis_id,
                index,
            } => {
                assert_eq!(synthesis_id, 1);
                assert!(index < 2);
            }
            RecordRef::Planet { id } => assert_eq!(id, 1),
        }
    }
}

/// v11 GATE: `cosmogenesis-engine` (and its dependency closure) has zero
/// dependency on `cosmogenesis-viz` — observation never leaks into physics.
#[test]
fn v11_engine_has_zero_dependency_on_viz() {
    let crates_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../crates");
    let closure = [
        "cosmogenesis-engine",
        "cosmogenesis-core",
        "cosmogenesis-cosmology",
        "cosmogenesis-gravity",
        "cosmogenesis-initial-conditions",
        "cosmogenesis-storage",
        "cosmogenesis-structure",
        "cosmogenesis-matter",
    ];
    for name in closure {
        let manifest = std::fs::read_to_string(crates_dir.join(name).join("Cargo.toml")).unwrap();
        assert!(
            !manifest.contains("cosmogenesis-viz"),
            "{name} must not depend on cosmogenesis-viz"
        );
    }
}

/// v12 GATE: camera/zoom/LOD changes leave the simulation state
/// byte-identical, and object existence is camera-independent
/// (observation is a pure read).
#[test]
fn v12_camera_and_zoom_are_pure_reads_over_live_simulation() {
    let cfg = load_and_validate_config(&repo_config("kepler_two_body.toml")).unwrap();
    let sim = Simulation::from_config(&cfg, None).unwrap();
    let before = serde_json::to_vec(&sim.to_snapshot(None).unwrap()).unwrap();

    let snap = sim.to_snapshot(None).unwrap();
    let catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();
    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let objects_before = catalog.objects.clone();

    let mut selected_counts = Vec::new();
    for distance in [1.0e11, 1.0e14, 1.0e17, 1.0e20] {
        let frame =
            render_frame(&catalog, &octree, &view_at(distance), &Viewport::default()).unwrap();
        selected_counts.push(frame.draws.len());
        let _svg = render_svg(&frame);
    }

    let after = serde_json::to_vec(&sim.to_snapshot(None).unwrap()).unwrap();
    assert_eq!(
        before, after,
        "camera/zoom must leave simulation state byte-identical"
    );
    assert_eq!(
        objects_before, catalog.objects,
        "object existence must be camera-independent"
    );
    let _ = selected_counts;
}

/// v13: the eight observation levels are covered by real records and the
/// level selection spans them (criterion 5).
#[test]
fn v13_eight_observation_levels_covered() {
    let catalog = full_catalog();
    for level in [
        ObservationLevel::Universe,
        ObservationLevel::CosmicWeb,
        ObservationLevel::GalaxyCluster,
        ObservationLevel::Galaxy,
        ObservationLevel::StellarSystem,
        ObservationLevel::Star,
        ObservationLevel::PlanetarySystem,
        ObservationLevel::Planet,
    ] {
        let n = catalog.count_at_level(level);
        assert!(n >= 1, "level {level:?} must have at least one real record");
    }
    // Level selection is monotone across scales (smallest span → Planet).
    assert_eq!(level_for_view(1.0e7, 1.0), ObservationLevel::Planet);
    assert_eq!(level_for_view(1.0e21, 1.0), ObservationLevel::Galaxy);
    assert_eq!(level_for_view(1.0e25, 1.0), ObservationLevel::CosmicWeb);
}

/// v14: octree LOD selection is deterministic, respects the density cap,
/// and refines toward the camera (closer views select at least as much).
#[test]
fn v14_octree_lod_is_deterministic_capped_and_refines_when_close() {
    let catalog = full_catalog();
    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let lod = LodParams {
        tau_px: 1.0,
        viewport_height_px: 720.0,
        fov_y_rad: 1.0,
        cap_objects_per_node: 10_000,
    };
    let a = octree.select(&view_at(1.0e15), &lod);
    let b = octree.select(&view_at(1.0e15), &lod);
    assert_eq!(a, b, "LOD selection must be deterministic");

    // Density cap respected (flat cap observable on a single-node tree).
    let flat = SceneOctree::build(
        &catalog.objects,
        &OctreeParams {
            max_depth: 0,
            split_threshold: 1_000,
        },
    );
    let capped = LodParams {
        cap_objects_per_node: 3,
        ..lod
    };
    let s = flat.select(&view_at(1.0e15), &capped);
    assert!(
        s.len() <= 3,
        "per-node cap must bound selections, got {}",
        s.len()
    );

    // Refinement is view-driven: closer nodes refine to children, selecting
    // more objects than the far view (which merges at coarse nodes).
    let far = octree.select(&view_at(1.0e30), &lod);
    let near = octree.select(&view_at(1.0e12), &lod);
    assert!(
        near.len() >= far.len(),
        "closer views must select at least as many objects ({} < {})",
        near.len(),
        far.len()
    );
}

#[test]
fn v16_octree_frustum_culls_behind_camera_without_mutating_records() {
    let catalog = full_catalog();
    let before = catalog.clone();
    let tree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let mut view = view_at(1.0e30);
    view.orientation = Quat64::from_axis_angle([0.0, 1.0, 0.0], std::f64::consts::PI).unwrap();
    let lod = LodParams { tau_px: 1.0, viewport_height_px: 720.0,
        fov_y_rad: view.fov_y_rad, cap_objects_per_node: usize::MAX };
    assert!(tree.select(&view, &lod).is_empty(), "all scene nodes are behind this camera");
    assert_eq!(catalog, before, "visibility selection must be a read-only view operation");
}

/// v15: the visualization accurately reflects the simulation state —
/// drawn pixel coordinates equal the projection of the source record
/// positions (independently recomputed), and the SVG is deterministic
/// (criterion 10).
#[test]
fn v17_single_octant_cluster_refines_enough_for_conservative_frustum_culling() {
    let mut objects = Vec::new();
    for i in 0..128_u64 {
        objects.push(CatalogObject {
            level: ObservationLevel::Galaxy,
            position: WorldPosition::from_meters([0.0, 0.0, 0.0]).unwrap(),
            radius_m: 0.0,
            geometry: Geometry::Celestial,
            source: RecordRef::Galaxy { id: i },
        });
    }
    for i in 0..128_u64 {
        objects.push(CatalogObject {
            level: ObservationLevel::Galaxy,
            position: WorldPosition::from_meters([1.0e6, 0.0, 0.0]).unwrap(),
            radius_m: 0.0,
            geometry: Geometry::Celestial,
            source: RecordRef::Galaxy { id: 128 + i },
        });
    }
    let catalog = ObservationCatalog { objects };
    let tree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let view = view_at(10.0);
    let lod = LodParams { tau_px: 1.0, viewport_height_px: 720.0,
        fov_y_rad: view.fov_y_rad, cap_objects_per_node: usize::MAX };
    let selected = tree.select(&view, &lod);
    assert_eq!(selected.len(), 128, "visible coincident cluster should remain fully represented");
    assert!(selected.iter().all(|index| *index < 128), "offscreen single-octant cluster must be culled");
}

#[test]
fn v15_draws_match_independent_projection_and_svg_is_deterministic() {
    let catalog = full_catalog();
    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let view = view_at(5.0e16);
    let viewport = Viewport::default();
    let frame = render_frame(&catalog, &octree, &view, &viewport).unwrap();

    for d in &frame.draws {
        // Find the source object and re-project independently.
        let obj = catalog
            .objects
            .iter()
            .find(|o| o.source == d.source)
            .expect("draw source exists in catalog");
        let p = view.project(&obj.position).unwrap().expect("in frustum");
        let x_px = 0.5 * (p.x_ndc + 1.0) * viewport.width_px;
        let y_px = 0.5 * (1.0 - p.y_ndc) * viewport.height_px;
        assert!(
            (d.x_px - x_px).abs() <= 1.0e-9,
            "x drifted for {:?}",
            d.source
        );
        assert!(
            (d.y_px - y_px).abs() <= 1.0e-9,
            "y drifted for {:?}",
            d.source
        );
        assert!(d.r_px >= 0.5, "sub-pixel floor must hold");
    }

    let svg_a = render_svg(&frame);
    let svg_b = render_svg(&frame);
    assert_eq!(svg_a, svg_b, "SVG must be byte-deterministic");
    assert!(svg_a.starts_with("<svg"), "valid SVG header");
    assert!(
        svg_a.contains("data-source=\"particle:"),
        "provenance attributes required"
    );
}
