//! Stage B rendering-correction pins (directive §6): the simulation domain
//! is not a celestial object; particles and halos remain visible; camera
//! movement never modifies simulation data; rendering is deterministic; and
//! spatially unplaced records are listed, never placed at invented
//! locations.
//!
//! Pins v16–v21. Diagnostics only — no habitability claims.

use std::path::{Path, PathBuf};

use cosmogenesis_engine::simulation::Simulation;
use cosmogenesis_storage::observation::{
    CosmologyIdentity, ModelIdentity, ObjectCategory, ObjectId, ObjectRecord, ObservationExportV1,
    ProvenanceClass, ResolutionClass, SpatialInfo,
};
use cosmogenesis_structure::catalog::FofParams;
use cosmogenesis_viz::catalog::{
    ExtendedCatalog, Geometry, ObservationCatalog, RecordRef, UnplacedReason,
};
use cosmogenesis_viz::octree::{OctreeParams, SceneOctree};
use cosmogenesis_viz::position::WorldPosition;
use cosmogenesis_viz::quat::Quat64;
use cosmogenesis_viz::render::{MIN_R_PX, Viewport, render_frame, render_svg};
use cosmogenesis_viz::transform::{DepthMapping, ViewTransform};

fn repo_config(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

fn fof_params() -> FofParams {
    // Documented box-scale detection for the evolved 512-particle lattice
    // (`b = 0.5`, ≥2 members): at step 24 this finds the real collapsed
    // groups (b = 0.2 finds none — the lattice is still lightly clumped).
    FofParams {
        linking_length_b: 0.5,
        explicit_linking_length_m: None,
        min_particles: 2,
        min_mass_kg: 0.0,
        virial_overdensity: 200.0,
        softening_m: 1.0e3,
        bound_only: false,
        include_member_ids: false,
        binding_exact_limit: 64,
    }
}

/// The Stage A lattice evolved 24 steps (directive: render against ACTUAL
/// evolved checkpoints; at step 0 the lattice is unbound and FoF finds no
/// halos).
fn perturbed_snapshot() -> cosmogenesis_storage::SnapshotEnvelopeV1 {
    let cfg = perturbed_config();
    let mut sim = Simulation::from_config(&cfg, None).unwrap();
    sim.advance_by_steps(24).unwrap();
    sim.to_snapshot(None).unwrap()
}

/// The Stage A lattice with explicit integrator settings (the repo file is
/// IC-only; values match `tests/universe/cli_integrated_chain.rs`).
fn perturbed_config() -> cosmogenesis_storage::config::ValidatedUniverseConfig {
    let raw = std::fs::read_to_string(repo_config("demonstration_lattice.toml")).unwrap();
    let text = format!(
        "{raw}\n[integrator]\ntimestep_mode = \"fixed_dln_a\"\ndln_a = 0.08\nsoftening = 0.1\nsoftening_unit = \"grid_spacing\"\ngravity_solver = \"ewald\"\newald_preset = \"standard\"\n"
    );
    cosmogenesis_storage::config::parse_and_validate_config(&text, "v16-lattice").unwrap()
}

fn view_at(pos_m: [f64; 3]) -> ViewTransform {
    ViewTransform {
        camera_pos: WorldPosition::from_meters(pos_m).unwrap(),
        orientation: Quat64::identity(),
        fov_y_rad: 1.0,
        aspect: 16.0 / 9.0,
        near_m: 1.0,
        far_m: 1.0e30,
        depth: DepthMapping::ReversedZ,
    }
}

/// v16: the simulation domain cannot cover the universe — the background
/// record is a domain-boundary wireframe with zero radius, and the SVG has
/// no filled circle for it (directive §6 regression A).
#[test]
fn v16_domain_boundary_is_wireframe_not_a_covering_circle() {
    let snap = perturbed_snapshot();
    let catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();

    let backgrounds: Vec<_> = catalog
        .objects
        .iter()
        .filter(|o| o.source == RecordRef::Background)
        .collect();
    assert_eq!(backgrounds.len(), 1, "exactly one domain record");
    let bg = backgrounds[0];
    let box_size = snap.payload.state.box_size_m.unwrap();
    assert_eq!(bg.radius_m, 0.0, "the domain is not a radius-bearing body");
    match bg.geometry {
        Geometry::DomainBoundary { half_extent_m } => {
            assert_eq!(half_extent_m.to_bits(), (box_size / 2.0).to_bits());
        }
        Geometry::Celestial => panic!("the domain must not be a celestial body"),
    }

    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let frame = render_frame(
        &catalog,
        &octree,
        &view_at([0.5 * box_size, 0.5 * box_size, 3.0 * box_size]),
        &Viewport::default(),
    )
    .unwrap();
    let svg = render_svg(&frame);

    // No filled circle may carry the background record.
    for element in svg.split("<circle").skip(1) {
        assert!(
            !element.contains(r#"data-source="background""#),
            "the domain must never be a filled circle"
        );
    }
    // The wireframe is present with its 12 edges and a domain label.
    assert!(svg.contains(r#"data-geometry="domain_boundary""#), "{svg}");
    assert_eq!(
        svg.matches("<line ").count(),
        12,
        "wireframe box has 12 edges"
    );
    assert!(
        svg.contains("domain boundary"),
        "clear domain boundary label"
    );
}

/// v17: particles and FoF halos from the real snapshot are visible — they
/// appear in the frame with sub-pixel floors and halo draws project their
/// source-record centers (directive §6 regression B).
#[test]
fn v17_particles_and_halos_remain_visible() {
    let snap = perturbed_snapshot();
    let catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();
    let n_particles = snap.payload.particles.len();
    assert!(n_particles > 0);
    let halo_ids: Vec<u64> = catalog
        .objects
        .iter()
        .filter_map(|o| match o.source {
            RecordRef::Halo { id } => Some(id),
            _ => None,
        })
        .collect();
    assert!(
        !halo_ids.is_empty(),
        "perturbed lattice must yield FoF halos"
    );

    let box_size = snap.payload.state.box_size_m.unwrap();
    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let frame = render_frame(
        &catalog,
        &octree,
        &view_at([0.5 * box_size, 0.5 * box_size, 3.0 * box_size]),
        &Viewport::default(),
    )
    .unwrap();
    let particle_draws = frame
        .draws
        .iter()
        .filter(|d| matches!(d.source, RecordRef::Particle { .. }))
        .count();
    let halo_draws = frame
        .draws
        .iter()
        .filter(|d| matches!(d.source, RecordRef::Halo { .. }))
        .count();
    assert!(particle_draws > 0, "particles must be visible");
    assert!(halo_draws > 0, "FoF halos must be visible");
    for d in &frame.draws {
        assert!(d.r_px >= MIN_R_PX, "sub-pixel floor must hold");
    }
}

/// v18: camera movement across scales never modifies simulation data and
/// never changes which records exist (directive §6 regression C).
#[test]
fn v18_camera_movement_does_not_modify_simulation_data() {
    let cfg = perturbed_config();
    let sim = Simulation::from_config(&cfg, None).unwrap();
    let before = serde_json::to_vec(&sim.to_snapshot(None).unwrap()).unwrap();

    let snap = sim.to_snapshot(None).unwrap();
    let catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();
    let objects_before = catalog.objects.clone();
    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let box_size = snap.payload.state.box_size_m.unwrap();
    for k in [0.5_f64, 3.0, 50.0, 200.0] {
        let frame = render_frame(
            &catalog,
            &octree,
            &view_at([0.5 * box_size, 0.5 * box_size, k * box_size]),
            &Viewport::default(),
        )
        .unwrap();
        let _ = render_svg(&frame);
    }
    let after = serde_json::to_vec(&sim.to_snapshot(None).unwrap()).unwrap();
    assert_eq!(before, after, "camera movement must not touch sim state");
    assert_eq!(
        objects_before, catalog.objects,
        "camera movement must not change record existence"
    );
}

/// v19: the same state and camera produce byte-identical renders, at
/// multiple scales and across catalog rebuilds (directive §6 regression D,
/// §7 determinism).
#[test]
fn v19_same_state_renders_deterministically() {
    let snap = perturbed_snapshot();
    let box_size = snap.payload.state.box_size_m.unwrap();
    for k in [0.5_f64, 3.0, 50.0] {
        let build = || {
            let catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();
            let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
            let frame = render_frame(
                &catalog,
                &octree,
                &view_at([0.5 * box_size, 0.5 * box_size, k * box_size]),
                &Viewport::default(),
            )
            .unwrap();
            render_svg(&frame)
        };
        assert_eq!(build(), build(), "renders must be byte-identical");
    }
}

/// v20: no fabricated background objects — exactly one domain record exists
/// and `extend()` never duplicates it (directive §6 regression E).
#[test]
fn v20_no_fabricated_background_objects() {
    let snap = perturbed_snapshot();
    let mut catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();
    catalog.extend(&ExtendedCatalog::default()).unwrap();
    let n_bg = catalog
        .objects
        .iter()
        .filter(|o| o.source == RecordRef::Background)
        .count();
    assert_eq!(n_bg, 1, "the domain record is unique and never duplicated");
    // Every other object is a real snapshot record.
    for o in &catalog.objects {
        if o.source == RecordRef::Background {
            continue;
        }
        assert!(
            matches!(
                o.source,
                RecordRef::Particle { .. } | RecordRef::Halo { .. }
            ),
            "unexpected record outside snapshot sources: {:?}",
            o.source
        );
    }
}

/// v21: spatially unplaced records are carried for inspection and NEVER
/// placed at invented locations (directive §3/§9).
#[test]
fn v21_unplaced_records_are_listed_never_placed() {
    fn record(id: ObjectId, labels: &[(&str, &str)]) -> ObjectRecord {
        ObjectRecord {
            id,
            name: String::new(),
            model: "semi_analytic_single_zone".to_owned(),
            provenance: ProvenanceClass::ModelDerived,
            resolution: ResolutionClass::UnresolvedModel,
            spatial: SpatialInfo::unplaced(),
            parents: Vec::new(),
            events: Vec::new(),
            properties: [("stellar_mass_msun".to_owned(), 1.0e10)]
                .into_iter()
                .collect(),
            labels: labels
                .iter()
                .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
                .collect(),
        }
    }
    let export = ObservationExportV1 {
        schema_version: 1,
        simulation_name: "v21".to_owned(),
        config_sha256: "0".repeat(64),
        snapshot_payload_sha256: "1".repeat(64),
        step: 12,
        scale_factor: 0.5,
        redshift: 1.0,
        cosmic_time_s: Some(1.0),
        cosmology: CosmologyIdentity {
            h0_km_s_mpc: 67.4,
            omega_m: 0.3,
            omega_lambda: 0.7,
            omega_k: 0.0,
        },
        model_identity: ModelIdentity::default(),
        objects: vec![
            record(
                ObjectId {
                    category: ObjectCategory::Galaxy,
                    id: 3,
                },
                &[("spatial_note", "semi_analytic_galaxy_no_spatial_anchor")],
            ),
            record(
                ObjectId {
                    category: ObjectCategory::Planet,
                    id: 7,
                },
                &[("spatial_note", "host_unplaced_no_orbital_anchor")],
            ),
        ],
    };
    export.validate().unwrap();

    let ext = ExtendedCatalog::from_observation(&export);
    assert_eq!(ext.unplaced.len(), 2);
    assert_eq!(ext.unplaced[0].category, ObjectCategory::Galaxy);
    assert_eq!(ext.unplaced[0].reason, UnplacedReason::NoDefensibleAnchor);
    assert_eq!(ext.unplaced[1].category, ObjectCategory::Planet);
    assert_eq!(ext.unplaced[1].reason, UnplacedReason::HostUnplaced);
    assert!(
        ext.unplaced[0]
            .properties
            .iter()
            .any(|(k, v)| k == "stellar_mass_msun" && *v > 0.0)
    );

    // Extending a catalog with unplaced-only records places NOTHING.
    let snap = perturbed_snapshot();
    let mut catalog = ObservationCatalog::from_snapshot(&snap, &fof_params()).unwrap();
    let n_before = catalog.objects.len();
    catalog.extend(&ext).unwrap();
    assert_eq!(catalog.objects.len(), n_before, "no invented placements");
    assert_eq!(
        catalog.count_at_level(cosmogenesis_viz::lod::ObservationLevel::Galaxy),
        0
    );

    // The renderer communicates unresolvable records via the footer.
    let octree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
    let box_size = snap.payload.state.box_size_m.unwrap();
    let mut frame = render_frame(
        &catalog,
        &octree,
        &view_at([0.5 * box_size, 0.5 * box_size, 3.0 * box_size]),
        &Viewport::default(),
    )
    .unwrap();
    frame.unplaced_notes = ext.unplaced_notes();
    let svg = render_svg(&frame);
    assert!(svg.contains(r#"data-unplaced="true""#), "unplaced footer");
    assert!(svg.contains("galaxy:3"), "unplaced entries are named");
    assert!(svg.contains("planet:7"), "unplaced entries are named");
}
