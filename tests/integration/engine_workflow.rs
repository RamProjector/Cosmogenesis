//! Integration tests for `cosmogenesis-engine` (Phase 3 — Slice 3C):
//! - Benchmark `G11`: 0-ULP bit-identical checkpoint resume for isolated Kepler
//!   (50 + 50 vs. 100 steps), comoving fixed `Δln a`, and comoving adaptive CFL.
//! - Real condition-triggered events (`Initialized`, `EpochTransition`,
//!   `TimestepClamped`, `SofteningBreached`, `CheckpointSaved`,
//!   `SimulationPaused`, `SimulationCompleted`).
//! - Backward-compatible `schema_version = 1` config digest preservation for
//!   `default_universe.toml` and `demonstration_lattice.toml`.

use std::{
    fs,
    path::PathBuf,
    sync::atomic::{AtomicU64, Ordering},
};

use cosmogenesis_core::{Redshift, ScaleFactor, constants::GYR_S};
use cosmogenesis_engine::{
    ComovingSolverConfig, DIAGNOSTICS_CSV_HEADER, EngineConfig, EngineError, EventKind,
    PeriodicCheckpoint, RunTarget, Simulation, SimulationStatus, SofteningSpec, TimestepController,
};
use cosmogenesis_initial_conditions::generate_initial_conditions;
use cosmogenesis_storage::{
    SofteningUnit, WritePolicy, load_and_validate_config, load_snapshot, parse_and_validate_config,
};

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir =
        std::env::temp_dir().join(format!("cg-engine-test-{tag}-{}-{id}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn repo_config(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

fn assert_snapshots_bit_identical(
    a: &cosmogenesis_storage::SnapshotEnvelopeV1,
    b: &cosmogenesis_storage::SnapshotEnvelopeV1,
) {
    assert_eq!(a.payload.state.step, b.payload.state.step);
    assert_eq!(
        a.payload.state.scale_factor.get().to_bits(),
        b.payload.state.scale_factor.get().to_bits()
    );
    assert_eq!(
        a.payload
            .state
            .cosmic_time
            .map(|t| t.as_seconds().to_bits()),
        b.payload
            .state
            .cosmic_time
            .map(|t| t.as_seconds().to_bits())
    );
    assert_eq!(a.payload.state.code_units_si, b.payload.state.code_units_si);
    assert_eq!(a.payload.rng, b.payload.rng);
    let pa = &a.payload.particles;
    let pb = &b.payload.particles;
    assert_eq!(pa.len(), pb.len());
    for i in 0..pa.len() {
        assert_eq!(pa.ids[i], pb.ids[i]);
        assert_eq!(
            pa.masses_kg[i].as_kg().to_bits(),
            pb.masses_kg[i].as_kg().to_bits()
        );
        let ra = pa.positions_m[i].to_array();
        let rb = pb.positions_m[i].to_array();
        let va = pa.velocities_m_s[i].to_array();
        let vb = pb.velocities_m_s[i].to_array();
        for k in 0..3 {
            assert_eq!(ra[k].to_bits(), rb[k].to_bits(), "pos mismatch i={i} k={k}");
            assert_eq!(va[k].to_bits(), vb[k].to_bits(), "vel mismatch i={i} k={k}");
        }
    }
    assert_eq!(a.payload.metadata, b.payload.metadata);
    assert_eq!(a.payload_sha256, b.payload_sha256);
}

#[test]
fn preserves_existing_config_and_init_snapshot_hashes() {
    let def = load_and_validate_config(&repo_config("default_universe.toml")).unwrap();
    assert_eq!(
        def.config_sha256,
        "58be3c2d40a23910898242c9133f4d205c3d5180d326783a439ed7dc08aee37e"
    );
    assert!(def.integrator.is_none());
    assert!(def.output.is_none());

    let stage_a = load_and_validate_config(&repo_config("demonstration_lattice.toml")).unwrap();
    assert_eq!(
        stage_a.config_sha256,
        "4f1bc80c554b878f3426b8f727169a14b6f71f1ce6caaacc917e4bdc2e4d5e9b"
    );
    let ic = generate_initial_conditions(&stage_a).unwrap();
    assert_eq!(
        ic.snapshot.payload_sha256,
        "3f90dd83e1c4bded9df07d3098ac8d1771047c8f11da6aceea62e649789dc6f4"
    );
    assert!(ic.snapshot.payload.state.code_units_si.is_none());

    // New Milestone 1 configs must also validate cleanly and keep exact Phase 3C hashes.
    let kep = load_and_validate_config(&repo_config("kepler_two_body.toml")).unwrap();
    assert!(kep.integrator.is_some());
    assert_eq!(
        kep.config_sha256,
        "d2c7d91dcf049b55afc554c92e86b38bf26c6143cd398e84bddb9f3bc3bac524"
    );
    let first = load_and_validate_config(&repo_config("first_cosmology.toml")).unwrap();
    assert!(first.integrator.is_some());
    assert_eq!(
        first.config_sha256,
        "4a6dd65ac05658fab1bea1d59c23154d5084a5c24dc5db3e0e616d2bdde3d840"
    );
}

#[test]
fn g11_isolated_kepler_resume_50_plus_50_is_bit_identical() {
    let dir = temp_dir("g11-iso");
    let cfg = load_and_validate_config(&repo_config("kepler_two_body.toml")).unwrap();

    // Uninterrupted 100 steps (moves from perihelion 0.25 au past 0.5 au, changing floor_pow2(max_r)!).
    let mut full = Simulation::from_config(&cfg, None).unwrap();
    let sum_full = full.run(RunTarget::Steps(100), None, |_| {}).unwrap();
    assert_eq!(sum_full.steps_executed, 100);
    assert_eq!(sum_full.status, SimulationStatus::Completed);
    let snap_full = full.to_snapshot(None).unwrap();
    assert!(snap_full.payload.state.code_units_si.is_some());

    // 50 steps -> save -> load -> 50 steps.
    let mut part1 = Simulation::from_config(&cfg, None).unwrap();
    part1.run(RunTarget::Steps(50), None, |_| {}).unwrap();
    let mid_path = dir.join("mid.json");
    part1
        .save_checkpoint(&mid_path, WritePolicy::CreateNew, true, None)
        .unwrap();
    let loaded = load_snapshot(&mid_path).unwrap();

    let ecfg = EngineConfig::from_validated_config(&cfg).unwrap();
    let mut part2 = Simulation::from_snapshot(&loaded, ecfg, true).unwrap();
    let sum_p2 = part2.run(RunTarget::Steps(50), None, |_| {}).unwrap();
    assert_eq!(sum_p2.final_step, 100);
    let snap_split = part2.to_snapshot(None).unwrap();

    assert_snapshots_bit_identical(&snap_full, &snap_split);
    assert_eq!(
        snap_full.payload.particles.ids, snap_split.payload.particles.ids,
        "ParticleIds must survive checkpoint save/load and resumed integration"
    );

    // Check CSV export header & row count (100 steps / diagnostics_every=10 -> init + 10 rows = 11).
    let csv = String::from_utf8(full.diagnostics().to_csv_bytes()).unwrap();
    let lines: Vec<&str> = csv.lines().collect();
    assert_eq!(lines[0], DIAGNOSTICS_CSV_HEADER);
    assert_eq!(lines.len(), 12); // header + 11 rows

    let _ = fs::remove_dir_all(&dir);
}

fn small_comoving_config_toml() -> &'static str {
    r#"
schema_version = 1
[universe]
name = "comoving_small_8"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018
[timeline]
initial_redshift = 1.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 20.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = 2
seed = 77
displacement_sigma_grid = 0.1
velocity_sigma_km_s = 25.0
[integrator]
timestep_mode = "fixed_dln_a"
dln_a = 0.05
softening = 0.15
softening_unit = "grid_spacing"
gravity_solver = "ewald"
ewald_preset = "standard"
"#
}

#[test]
fn g11_comoving_fixed_and_adaptive_resume_plus_epoch_transition() {
    let dir = temp_dir("g11-com");
    let cfg = parse_and_validate_config(small_comoving_config_toml(), "small8").unwrap();

    // 1. Fixed dln_a: uninterrupted 10 steps vs 5 + 5, spanning a = 0.5 -> 0.5*exp(0.5) ≈ 0.824 (crosses a_mL ≈ 0.7717!).
    let mut full = Simulation::from_config(&cfg, None).unwrap();
    full.run(RunTarget::Steps(10), None, |_| {}).unwrap();
    let snap_full = full.to_snapshot(None).unwrap();

    let has_epoch = full.events().events().iter().any(|e| {
        matches!(
            &e.event,
            EventKind::EpochTransition { label, .. } if label == "matter_lambda_equality"
        )
    });
    assert!(has_epoch, "expected matter_lambda_equality EpochTransition");

    let mut p1 = Simulation::from_config(&cfg, None).unwrap();
    let pc = PeriodicCheckpoint {
        dir: &dir,
        every_steps: 5,
        policy: WritePolicy::CreateNew,
        pretty: false,
        rotation: None,
    };
    let s1 = p1.run(RunTarget::Steps(5), Some(&pc), |_| {}).unwrap();
    assert_eq!(s1.periodic_checkpoints_saved, 1);
    let mid_env = load_snapshot(&dir.join("checkpoint_step_000005.json")).unwrap();
    let mut p2 = Simulation::from_snapshot(
        &mid_env,
        EngineConfig::from_validated_config(&cfg).unwrap(),
        true,
    )
    .unwrap();
    p2.run(RunTarget::Steps(5), None, |_| {}).unwrap();
    let snap_split = p2.to_snapshot(None).unwrap();
    assert_snapshots_bit_identical(&snap_full, &snap_split);

    // 2. Adaptive CFL resume: 3 + 3 vs 6 steps must also be 0-ULP bit-identical!
    let mut acfg = EngineConfig::from_validated_config(&cfg).unwrap();
    acfg.timestep = TimestepController::AdaptiveCfl {
        eta: 0.025,
        min_dt_s: 1.0e-4 * GYR_S,
        max_dt_s: 0.25 * GYR_S,
        min_dln_a: None,
        max_dln_a: Some(0.04),
        error_on_min_dt: false,
    };
    let mut afull = Simulation::from_config(&cfg, Some(acfg.clone())).unwrap();
    afull.run(RunTarget::Steps(6), None, |_| {}).unwrap();
    assert!(afull.events().events().iter().any(|e| matches!(
        e.event,
        EventKind::Initialized {
            symplectic: false,
            ..
        }
    )));

    let mut ap1 = Simulation::from_config(&cfg, Some(acfg.clone())).unwrap();
    ap1.run(RunTarget::Steps(3), None, |_| {}).unwrap();
    let amid_path = dir.join("adapt_mid.json");
    ap1.save_checkpoint(&amid_path, WritePolicy::CreateNew, true, None)
        .unwrap();
    let amid = load_snapshot(&amid_path).unwrap();
    let mut ap2 = Simulation::from_snapshot(&amid, acfg, true).unwrap();
    ap2.run(RunTarget::Steps(3), None, |_| {}).unwrap();
    assert_snapshots_bit_identical(
        &afull.to_snapshot(None).unwrap(),
        &ap2.to_snapshot(None).unwrap(),
    );

    // 3. Exact target redshift stop (`to_z = 0.0` -> `a = 1.0`).
    let mut to_z = Simulation::from_config(&cfg, None).unwrap();
    to_z.run(
        RunTarget::Redshift(Redshift::new(0.0).unwrap()),
        None,
        |_| {},
    )
    .unwrap();
    assert_eq!(to_z.scale_factor(), ScaleFactor::PRESENT);
    assert!(to_z.events().events().iter().any(|e| matches!(
        &e.event,
        EventKind::TimestepClamped { bound, .. } if bound == "target_stop"
    )));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn adaptive_clamping_min_dt_error_pause_and_softening_breach() {
    let cfg = parse_and_validate_config(small_comoving_config_toml(), "clamp").unwrap();

    // Force min_dt to be huge so adaptive dt_acc < min_dt -> error_on_min_dt = true errors.
    let mut err_cfg = EngineConfig::from_validated_config(&cfg).unwrap();
    err_cfg.timestep = TimestepController::AdaptiveCfl {
        eta: 1.0e-8,
        min_dt_s: 1.0 * GYR_S,
        max_dt_s: 2.0 * GYR_S,
        min_dln_a: None,
        max_dln_a: Some(0.1),
        error_on_min_dt: true,
    };
    let mut sim_err = Simulation::from_config(&cfg, Some(err_cfg.clone())).unwrap();
    assert!(matches!(
        sim_err.step(None),
        Err(EngineError::TimestepBelowMin { .. })
    ));

    // With error_on_min_dt = false, emits TimestepClamped("min_dt").
    if let TimestepController::AdaptiveCfl {
        ref mut error_on_min_dt,
        ..
    } = err_cfg.timestep
    {
        *error_on_min_dt = false;
    }
    let mut sim_clamp = Simulation::from_config(&cfg, Some(err_cfg)).unwrap();
    sim_clamp.step(None).unwrap();
    assert!(sim_clamp.events().events().iter().any(|e| matches!(
        &e.event,
        EventKind::TimestepClamped { bound, .. } if bound == "min_dt"
    )));

    // Pause mid-run on max_steps when chasing a far target.
    let mut pause_cfg = EngineConfig::from_validated_config(&cfg).unwrap();
    pause_cfg.max_steps = Some(2);
    let mut sim_p = Simulation::from_config(&cfg, Some(pause_cfg)).unwrap();
    let sum = sim_p
        .run(RunTarget::ScaleFactor(ScaleFactor::PRESENT), None, |_| {})
        .unwrap();
    assert_eq!(sum.status, SimulationStatus::Paused);
    assert_eq!(sum.steps_executed, 2);
    assert!(sim_p.events().events().iter().any(|e| matches!(
        &e.event,
        EventKind::SimulationPaused { reason } if reason == "max_steps"
    )));

    // Explicit softening breach (two isolated particles closer than eps = 1.0 au).
    let kep = load_and_validate_config(&repo_config("kepler_two_body.toml")).unwrap();
    let mut big_eps = EngineConfig {
        softening: SofteningSpec {
            value: 1.0,
            unit: SofteningUnit::Au,
            allow_zero: false,
        },
        timestep: TimestepController::FixedDt { dt_s: 10_000.0 },
        comoving_solver: ComovingSolverConfig::default(),
        max_steps: None,
        diagnostics_every_steps: 1,
        write_policy: WritePolicy::CreateNew,
        pretty_snapshots: true,
        expected_config_sha256: Some(kep.config_sha256.clone()),
    };
    let mut sim_b = Simulation::from_config(&kep, Some(big_eps.clone())).unwrap();
    sim_b.run(RunTarget::Steps(3), None, |_| {}).unwrap();
    // Should emit SofteningBreached ONCE for the continuous breach episode, while tracking 3 breach steps.
    let breach_events = sim_b
        .events()
        .events()
        .iter()
        .filter(|e| matches!(e.event, EventKind::SofteningBreached { .. }))
        .count();
    assert_eq!(breach_events, 1);

    // Mismatch check between kepler config and comoving snapshot.
    big_eps.softening.value = 0.01;
    let com_snap = sim_p.to_snapshot(None).unwrap();
    assert!(matches!(
        Simulation::verify_config_compatible_with_snapshot(&kep, &com_snap),
        Err(EngineError::SnapshotMismatch(_))
    ));
}

#[test]
fn g11_comoving_50_plus_50_pause_and_code_units_validation() {
    let dir = temp_dir("g11-com-50");
    let cfg = parse_and_validate_config(small_comoving_config_toml(), "small50").unwrap();
    let mut ecfg = EngineConfig::from_validated_config(&cfg).unwrap();
    ecfg.timestep = TimestepController::FixedDlnA { dln_a: 0.005 };

    // 50 + 50 vs 100 steps comoving, 0-ULP bit-identical.
    let mut full = Simulation::from_config(&cfg, Some(ecfg.clone())).unwrap();
    full.run(RunTarget::Steps(100), None, |_| {}).unwrap();
    let mut p1 = Simulation::from_config(&cfg, Some(ecfg.clone())).unwrap();
    p1.run(RunTarget::Steps(50), None, |_| {}).unwrap();
    let mid_path = dir.join("mid50.json");
    p1.save_checkpoint(&mid_path, WritePolicy::CreateNew, false, None)
        .unwrap();
    let loaded = load_snapshot(&mid_path).unwrap();
    let mut p2 = Simulation::from_snapshot(&loaded, ecfg.clone(), true).unwrap();
    p2.run(RunTarget::Steps(50), None, |_| {}).unwrap();
    assert_snapshots_bit_identical(
        &full.to_snapshot(None).unwrap(),
        &p2.to_snapshot(None).unwrap(),
    );

    // Explicit `pause()` invoked before `run()` stops cleanly after 0 steps,
    // and `pause_handle()` stops mid-run after 2 steps and resumes cleanly.
    let mut paused = Simulation::from_snapshot(&loaded, ecfg, true).unwrap();
    paused.pause();
    let psum = paused.run(RunTarget::Steps(10), None, |_| {}).unwrap();
    assert_eq!(psum.status, SimulationStatus::Paused);
    assert_eq!(psum.steps_executed, 0);
    assert_eq!(paused.step_count().get(), 50);

    let handle = paused.pause_handle();
    let mid_sum = paused
        .run(RunTarget::Steps(10), None, |s| {
            if s.step == 52 {
                handle.store(true, Ordering::Release);
            }
        })
        .unwrap();
    assert_eq!(mid_sum.status, SimulationStatus::Paused);
    assert_eq!(mid_sum.steps_executed, 2);
    assert_eq!(paused.step_count().get(), 52);

    let rest = paused.run(RunTarget::Steps(48), None, |_| {}).unwrap();
    assert_eq!(rest.status, SimulationStatus::Completed);
    assert_snapshots_bit_identical(
        &full.to_snapshot(None).unwrap(),
        &paused.to_snapshot(None).unwrap(),
    );

    // Invalid `code_units_si` (zero / negative / subnormal) must be rejected on seal/validate.
    let mut bad_payload = loaded.payload.clone();
    bad_payload.state.code_units_si = Some([0.0, 1.0, 1.0]);
    assert!(cosmogenesis_storage::SnapshotEnvelopeV1::seal(bad_payload).is_err());

    let mut neg_payload = loaded.payload.clone();
    neg_payload.state.code_units_si = Some([1.0, -2.0, 1.0]);
    assert!(cosmogenesis_storage::SnapshotEnvelopeV1::seal(neg_payload).is_err());

    let mut sub_payload = loaded.payload;
    sub_payload.state.code_units_si = Some([f64::MIN_POSITIVE * 0.5, 1.0, 1.0]);
    assert!(cosmogenesis_storage::SnapshotEnvelopeV1::seal(sub_payload).is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn p4c_engine_detect_halos_emits_reproducible_events() {
    use cosmogenesis_core::{
        CoordinateFrame, CosmicTime, HubbleRate, InitialConditionClass, Mass, MatterKind,
        ModelKind, ParticleId, ScaleFactor, StepCount, Vec3,
        constants::{MEGAPARSEC_M, NOMINAL_SOLAR_MASS_KG},
    };
    use cosmogenesis_cosmology::CosmologyParams;
    use cosmogenesis_engine::{ComovingSolverConfig, EventKind, SofteningSpec, TimestepController};
    use cosmogenesis_gravity::{PmGradient, PmParams};
    use cosmogenesis_storage::{
        ParticleSetV1, RngStateV1, SnapshotEnvelopeV1, SnapshotMetadataV1, SnapshotPayloadV1,
        SnapshotStateV1, SofteningUnit, VelocityConventionV1,
    };
    use cosmogenesis_structure::FofParams;

    let box_l = 100.0 * MEGAPARSEC_M;
    let m = 2.0e12 * NOMINAL_SOLAR_MASS_KG;
    let mut ids = Vec::new();
    let mut pos = Vec::new();
    let mut id = 0u64;
    // Dense 8-particle bound clump near (20, 20, 20) Mpc + 8 isolated particles far apart.
    for ix in 0..2 {
        for iy in 0..2 {
            for iz in 0..2 {
                ids.push(ParticleId::new(id));
                id += 1;
                pos.push(
                    Vec3::try_new(
                        (20.0 + 0.05 * ix as f64) * MEGAPARSEC_M,
                        (20.0 + 0.05 * iy as f64) * MEGAPARSEC_M,
                        (20.0 + 0.05 * iz as f64) * MEGAPARSEC_M,
                    )
                    .unwrap(),
                );
            }
        }
    }
    for ix in 0..2 {
        for iy in 0..2 {
            for iz in 0..2 {
                ids.push(ParticleId::new(id));
                id += 1;
                pos.push(
                    Vec3::try_new(
                        (55.0 + 30.0 * ix as f64) * MEGAPARSEC_M,
                        (55.0 + 30.0 * iy as f64) * MEGAPARSEC_M,
                        (55.0 + 30.0 * iz as f64) * MEGAPARSEC_M,
                    )
                    .unwrap(),
                );
            }
        }
    }
    let snap = SnapshotEnvelopeV1::seal(SnapshotPayloadV1 {
        metadata: SnapshotMetadataV1 {
            subgrid_states: Vec::new(),
            subgrid_pending_s_bits: Vec::new(),
            universe_name: "halo_event_test".to_owned(),
            config_sha256: "0".repeat(64),
            initial_condition_class: InitialConditionClass::AnalyticBenchmark,
            model_kinds: std::collections::BTreeMap::from([(
                "gravity".to_owned(),
                ModelKind::Dynamical,
            )]),
            notes: None,
        },
        cosmology: CosmologyParams::einstein_de_sitter(HubbleRate::from_km_s_mpc(70.0).unwrap())
            .unwrap(),
        state: SnapshotStateV1 {
            step: StepCount::new(0),
            cosmic_time: Some(CosmicTime::from_seconds(2.0e17).unwrap()),
            scale_factor: ScaleFactor::new(0.5).unwrap(),
            coordinate_frame: CoordinateFrame::ComovingPeriodic,
            box_size_m: Some(box_l),
            velocity_convention: VelocityConventionV1::CanonicalComoving,
            code_units_si: None,
            softening_breach_active: false,
            softening_breach_steps: 0,
        },
        rng: RngStateV1::chacha20([0u8; 32], 0, 0, Some(0)),
        particles: ParticleSetV1::new(
            ids,
            vec![Mass::from_kg(m).unwrap(); 16],
            pos,
            vec![Vec3::ZERO; 16],
            vec![MatterKind::CombinedMatter; 16],
            Some(box_l),
        )
        .unwrap(),
        events_state: Vec::new(),
    })
    .unwrap();

    let cfg = EngineConfig {
        softening: SofteningSpec {
            value: 0.1,
            unit: SofteningUnit::GridSpacing,
            allow_zero: false,
        },
        timestep: TimestepController::FixedDlnA { dln_a: 0.01 },
        comoving_solver: ComovingSolverConfig::Pm(
            PmParams::new(8, PmGradient::FourthOrderFd, 0.0, false).unwrap(),
        ),
        max_steps: None,
        diagnostics_every_steps: 1,
        write_policy: cosmogenesis_storage::WritePolicy::CreateNew,
        pretty_snapshots: false,
        expected_config_sha256: None,
    };
    let fof = FofParams {
        linking_length_b: 0.2,
        min_particles: 6,
        softening_m: 1.0e-3 * MEGAPARSEC_M,
        ..FofParams::default()
    };
    let mut sim1 = Simulation::from_snapshot(&snap, cfg.clone(), false).unwrap();
    let mut sim2 = Simulation::from_snapshot(&snap, cfg, false).unwrap();
    // Must match offline detection on the same snapshot bit-for-bit. Capture
    // the snapshot BEFORE detection: `detect_halos` records halo events into
    // the history, and the history is part of the snapshot payload.
    let snap_now = sim1.to_snapshot(None).unwrap();
    let offline = cosmogenesis_structure::find_halos_in_snapshot(&snap_now, &fof).unwrap();
    let c1 = sim1.detect_halos(&fof).unwrap();
    let c2 = sim2.detect_halos(&fof).unwrap();
    assert_eq!(c1.catalog_sha256, c2.catalog_sha256);
    assert_eq!(c1.payload.halos.len(), 1);
    assert_eq!(c1.payload.halos[0].is_bound, Some(true));
    assert_eq!(c1, offline);

    let sim1_events = sim1.events().events();
    let halo_events: Vec<_> = sim1_events
        .iter()
        .filter(|e| matches!(e.event, EventKind::HaloDetected { .. }))
        .collect();
    assert_eq!(halo_events.len(), 1);
    if let EventKind::HaloDetected {
        halo_id,
        particle_count,
        is_bound,
        ..
    } = halo_events[0].event
    {
        assert_eq!(halo_id.get(), 0);
        assert_eq!(particle_count, 8);
        assert_eq!(is_bound, Some(true));
    }
}

#[test]
fn periodic_halo_detection_and_planck_box_digest_pin() {
    use cosmogenesis_core::constants::NOMINAL_SOLAR_MASS_KG;
    use cosmogenesis_core::{CoordinateFrame, Mass, MatterKind, ParticleId, Vec3};
    use cosmogenesis_engine::{PeriodicHaloDetection, Simulation};
    use cosmogenesis_initial_conditions::generate_initial_conditions;
    use cosmogenesis_storage::{
        ParticleSetV1, VelocityConventionV1, WritePolicy, load_and_validate_config,
    };
    use cosmogenesis_structure::{FofParams, load_halo_catalog};
    use std::path::PathBuf;

    // 1. Pin planck_lcdm_box.toml config SHA-256 and deterministic init payload SHA-256.
    let cfg_path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/planck_lcdm_box.toml");
    let cfg = load_and_validate_config(&cfg_path).unwrap();
    assert_eq!(
        cfg.config_sha256,
        "561249201b8ba013dafd02a1536b6731d24e37e3073dd700eee46d9059174767"
    );
    let ic1 = generate_initial_conditions(&cfg).unwrap();
    let ic2 = generate_initial_conditions(&cfg).unwrap();
    assert_eq!(
        ic1.snapshot.payload_sha256,
        "cb2c7eb29d4fe871295290f5234622bf0633d2fa916156f719f8e3617fb7c0bf"
    );
    assert_eq!(ic1.snapshot.payload_sha256, ic2.snapshot.payload_sha256);

    // 2. Live periodic halo detection during `Simulation::run` with a tight 8-particle cluster.
    let dir = std::env::temp_dir().join(format!("cg-periodic-halos-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let dir1 = dir.join("run1");
    let dir2 = dir.join("run2");
    std::fs::create_dir_all(&dir1).unwrap();
    std::fs::create_dir_all(&dir2).unwrap();

    // Load kepler_two_body as base isolated template and replace particles with 8-body cluster.
    let base_cfg_path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/kepler_two_body.toml");
    let base_cfg = load_and_validate_config(&base_cfg_path).unwrap();
    let mut env = generate_initial_conditions(&base_cfg).unwrap().snapshot;
    let offsets = [
        [-1.0, -1.0, -1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, 1.0],
        [-1.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
    ];
    let r0 = 1.0e11;
    let m = 1.0 * NOMINAL_SOLAR_MASS_KG;
    env.payload.particles = ParticleSetV1::new(
        (0..8u64).map(ParticleId::new).collect(),
        vec![Mass::from_kg(m).unwrap(); 8],
        offsets
            .iter()
            .map(|o| Vec3::try_new(o[0] * r0, o[1] * r0, o[2] * r0).unwrap())
            .collect(),
        vec![Vec3::ZERO; 8],
        vec![MatterKind::CombinedMatter; 8],
        None,
    )
    .unwrap();
    assert_eq!(
        env.payload.state.coordinate_frame,
        CoordinateFrame::IsolatedCartesian
    );
    assert_eq!(
        env.payload.state.velocity_convention,
        VelocityConventionV1::Proper
    );
    env = cosmogenesis_storage::SnapshotEnvelopeV1::seal(env.payload).unwrap();

    let fof = FofParams {
        explicit_linking_length_m: Some(5.0 * r0),
        min_particles: 6,
        softening_m: 0.1 * r0,
        ..FofParams::default()
    };
    let mut ecfg = EngineConfig::from_validated_config(&base_cfg).unwrap();
    ecfg.softening = SofteningSpec {
        value: 0.1 * r0,
        unit: cosmogenesis_storage::SofteningUnit::M,
        allow_zero: false,
    };

    // Reject every_steps = 0.
    let mut sim_bad = Simulation::from_snapshot(&env, ecfg.clone(), false).unwrap();
    assert!(
        sim_bad
            .set_periodic_halos(Some(PeriodicHaloDetection {
                every_steps: 0,
                params: fof.clone(),
                dir: None,
                policy: WritePolicy::CreateNew,
                pretty: false,
            }))
            .is_err()
    );

    let mut sim1 = Simulation::from_snapshot(&env, ecfg.clone(), false).unwrap();
    sim1.set_periodic_halos(Some(PeriodicHaloDetection {
        every_steps: 2,
        params: fof.clone(),
        dir: Some(dir1.clone()),
        policy: WritePolicy::CreateNew,
        pretty: false,
    }))
    .unwrap();
    let sum1 = sim1.run(RunTarget::Steps(4), None, |_| {}).unwrap();
    assert_eq!(sum1.steps_executed, 4);
    assert_eq!(sum1.halo_catalogs_saved, 2);
    assert_eq!(sum1.total_halos_detected, 2);

    let ev_steps: Vec<u64> = sim1
        .events()
        .events()
        .iter()
        .filter(|e| matches!(e.event, EventKind::HaloDetected { .. }))
        .map(|e| e.step)
        .collect();
    assert_eq!(ev_steps, vec![2, 4]);

    let cat1_s2 = load_halo_catalog(&dir1.join("halos_step_000002.json")).unwrap();
    let cat1_s4 = load_halo_catalog(&dir1.join("halos_step_000004.json")).unwrap();
    assert_eq!(cat1_s2.payload.halos.len(), 1);
    assert_eq!(cat1_s4.payload.halos.len(), 1);

    // Identical repeat run produces bit-identical saved catalogs.
    let mut sim2 = Simulation::from_snapshot(&env, ecfg, false).unwrap();
    sim2.set_periodic_halos(Some(PeriodicHaloDetection {
        every_steps: 2,
        params: fof,
        dir: Some(dir2.clone()),
        policy: WritePolicy::CreateNew,
        pretty: false,
    }))
    .unwrap();
    let sum2 = sim2.run(RunTarget::Steps(4), None, |_| {}).unwrap();
    assert_eq!(sum1.halo_catalogs_saved, sum2.halo_catalogs_saved);
    assert_eq!(
        std::fs::read(dir1.join("halos_step_000004.json")).unwrap(),
        std::fs::read(dir2.join("halos_step_000004.json")).unwrap()
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn g13_adaptive_kepler_step_sequence_is_time_reversible() {
    //! Time-reversible adaptive stepping (Binney & Tremaine §3.4; Dehnen 2022):
    //! an eccentric Kepler orbit stepped adaptively with the symmetric step-size
    //! equation must retrace exactly (to floating-point roundoff) when the final
    //! state has its velocities reversed and the recorded step sequence is
    //! replayed in reverse; and walking the trajectory backwards, the same
    //! symmetric equation must regenerate the reversed step sequence exactly.
    use cosmogenesis_core::{MatterKind, ParticleId, StepCount};
    use cosmogenesis_engine::TimestepController;
    use cosmogenesis_engine::timestep::{propose_isolated_step, solve_reversible_step};
    use cosmogenesis_gravity::{
        CodeUnits, GravState, IsolatedDirectSolver, PlummerSoftening, step_kdk_isolated,
    };

    fn unit_g_units() -> CodeUnits {
        CodeUnits::with_unit_g(1.0, 1.0).unwrap()
    }
    fn equal_mass_kepler_state(e: f64) -> GravState {
        let r_p = 1.0 - e;
        let v_p = ((1.0 + e) / (1.0 - e)).sqrt();
        GravState::from_code_units(
            unit_g_units(),
            0.0,
            StepCount::new(0),
            vec![ParticleId::new(0), ParticleId::new(1)],
            vec![MatterKind::Baryonic, MatterKind::Baryonic],
            vec![0.5, 0.5],
            &[[-0.5 * r_p, 0.0, 0.0], [0.5 * r_p, 0.0, 0.0]],
            &[[0.0, -0.5 * v_p, 0.0], [0.0, 0.5 * v_p, 0.0]],
        )
        .unwrap()
    }

    let eta = 0.005_f64;
    let controller = TimestepController::AdaptiveCfl {
        eta,
        min_dt_s: 1.0e-9,
        max_dt_s: 0.5,
        min_dln_a: None,
        max_dln_a: None,
        error_on_min_dt: false,
    };
    let solver = IsolatedDirectSolver::new(PlummerSoftening::unsoftened());
    let mut state = equal_mass_kepler_state(0.5);
    let p0 = [state.position(0), state.position(1)];
    let v0 = [state.velocity(0), state.velocity(1)];
    let n_steps = 200usize;

    // Analytic force report at periapsis (G = 1, m = 0.5 + 0.5, r = 0.5):
    // a_max = G m / r^2 = 2 per body; min pair distance = 0.5.
    let mut max_a = Some(2.0_f64);
    let mut min_d = Some(0.5_f64);
    let mut prev_dt: Option<f64> = None;
    let mut seq: Vec<f64> = Vec::with_capacity(n_steps);
    let mut force_at: Vec<(f64, f64)> = Vec::with_capacity(n_steps);
    for _ in 0..n_steps {
        let prop =
            propose_isolated_step(controller, 0.0, None, 0.0, max_a, min_d, prev_dt).unwrap();
        assert!(
            prop.clamps.is_empty(),
            "clamps must not fire in the reversibility benchmark: {:?}",
            prop.clamps
        );
        let d = prop.dt_s;
        seq.push(d);
        force_at.push((max_a.unwrap(), min_d.unwrap()));
        let rep = step_kdk_isolated(&mut state, d, &solver).unwrap();
        max_a = rep.force.max_acceleration;
        min_d = rep.force.min_pair_distance;
        prev_dt = Some(d);
    }

    // 1. Reverse the final state's velocities and replay the reversed step
    //    sequence: the trajectory must return to the initial state to roundoff.
    let mut back = GravState::from_code_units(
        unit_g_units(),
        0.0,
        StepCount::new(0),
        vec![ParticleId::new(0), ParticleId::new(1)],
        vec![MatterKind::Baryonic, MatterKind::Baryonic],
        vec![0.5, 0.5],
        &[state.position(0), state.position(1)],
        &[
            [
                -state.velocity(0)[0],
                -state.velocity(0)[1],
                -state.velocity(0)[2],
            ],
            [
                -state.velocity(1)[0],
                -state.velocity(1)[1],
                -state.velocity(1)[2],
            ],
        ],
    )
    .unwrap();
    for &d in seq.iter().rev() {
        step_kdk_isolated(&mut back, d, &solver).unwrap();
    }
    for i in 0..2 {
        let p = back.position(i);
        let v = back.velocity(i);
        for k in 0..3 {
            assert!(
                (p[k] - p0[i][k]).abs() <= 1.0e-10 * p0[i][k].abs().max(1.0),
                "round-trip position mismatch particle {i} axis {k}: {} vs {}",
                p[k],
                p0[i][k]
            );
            assert!(
                (v[k] + v0[i][k]).abs() <= 1.0e-10 * v0[i][k].abs().max(1.0),
                "round-trip velocity mismatch particle {i} axis {k}: {} vs {}",
                v[k],
                v0[i][k]
            );
        }
    }

    // 2. Walking the trajectory backwards, the symmetric step-size equation
    //    u(h_next, h_prev) = τ(x) regenerates the reversed sequence exactly.
    for k in 1..n_steps {
        let (a_max, min_pair) = force_at[k];
        let length_scale = min_pair;
        let tau = (2.0 * eta * length_scale / a_max).sqrt();
        let r = solve_reversible_step(Some(seq[k]), tau).unwrap();
        assert!(r.symmetrized);
        assert!(
            (r.dt_s - seq[k - 1]).abs() <= 1.0e-12 * seq[k - 1],
            "backward solve at step {k}: got {} want {}",
            r.dt_s,
            seq[k - 1]
        );
    }
}

#[test]
fn i4_checkpoint_rotation_keeps_recent_and_milestones() {
    // [I4] two-level rotation: level 1 `recent/` keeps the newest K periodic
    // checkpoints; level 2 `milestones/` keeps milestone copies (newest M).
    use cosmogenesis_engine::checkpoints::{
        CheckpointRotation, MILESTONE_SUBDIR, RECENT_SUBDIR, checkpoint_step_from_filename,
    };

    let dir = temp_dir("i4-rotate");
    let cfg = load_and_validate_config(&repo_config("kepler_two_body.toml")).unwrap();
    let mut sim = Simulation::from_config(&cfg, None).unwrap();
    let rotation = CheckpointRotation {
        recent_keep: 2,
        milestone_every: 10,
        milestone_keep: 2,
    };
    let pc = PeriodicCheckpoint {
        dir: &dir,
        every_steps: 5,
        policy: WritePolicy::CreateNew,
        pretty: false,
        rotation: Some(rotation),
    };
    let sum = sim.run(RunTarget::Steps(40), Some(&pc), |_| {}).unwrap();
    assert_eq!(sum.steps_executed, 40);
    // 8 periodic saves (steps 5..=40 by 5).
    assert_eq!(sum.periodic_checkpoints_saved, 8);

    let list = |sub: &str| -> Vec<u64> {
        let mut v: Vec<u64> = std::fs::read_dir(dir.join(sub))
            .unwrap()
            .map(|e| {
                checkpoint_step_from_filename(&e.unwrap().file_name().to_string_lossy()).unwrap()
            })
            .collect();
        v.sort();
        v
    };
    // Rolling window: exactly the newest 2 of {5,10,15,20,25,30,35,40}.
    assert_eq!(list(RECENT_SUBDIR), vec![35, 40]);
    // Milestones at 10,20,30,40 pruned to the newest 2.
    assert_eq!(list(MILESTONE_SUBDIR), vec![30, 40]);
    // Legacy flat layout is not used under rotation.
    assert!(!dir.join("checkpoint_step_000040.json").exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn i4_resume_latest_is_bit_identical() {
    // [I4] `find_latest_checkpoint` scans both rotation levels (plus legacy
    // flat files) and resuming from it reproduces an uninterrupted run with
    // 0-ULP bit-identical state (G11 standard).
    use cosmogenesis_engine::checkpoints::{CheckpointRotation, find_latest_checkpoint};

    let dir = temp_dir("i4-latest");
    let cfg = load_and_validate_config(&repo_config("kepler_two_body.toml")).unwrap();

    let mut full = Simulation::from_config(&cfg, None).unwrap();
    full.run(RunTarget::Steps(60), None, |_| {}).unwrap();
    let snap_full = full.to_snapshot(None).unwrap();

    let mut p1 = Simulation::from_config(&cfg, None).unwrap();
    let pc = PeriodicCheckpoint {
        dir: &dir,
        every_steps: 5,
        policy: WritePolicy::CreateNew,
        pretty: false,
        rotation: Some(CheckpointRotation {
            recent_keep: 4,
            milestone_every: 15,
            milestone_keep: 4,
        }),
    };
    p1.run(RunTarget::Steps(40), Some(&pc), |_| {}).unwrap();

    let latest = find_latest_checkpoint(&dir).unwrap().unwrap();
    // Highest step overall: 40 (in recent/ or milestones/).
    assert!(
        latest
            .display()
            .to_string()
            .contains("checkpoint_step_000040"),
        "{}",
        latest.display()
    );
    let loaded = load_snapshot(&latest).unwrap();
    let ecfg = EngineConfig::from_validated_config(&cfg).unwrap();
    let mut p2 = Simulation::from_snapshot(&loaded, ecfg, true).unwrap();
    p2.run(RunTarget::Steps(20), None, |_| {}).unwrap();
    let snap_split = p2.to_snapshot(None).unwrap();

    assert_snapshots_bit_identical(&snap_full, &snap_split);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn i4_find_latest_checkpoint_prefers_highest_step_deterministically() {
    use cosmogenesis_engine::checkpoints::find_latest_checkpoint;

    let dir = temp_dir("i4-find");
    let recent = dir.join("recent");
    let milestones = dir.join("milestones");
    fs::create_dir_all(&recent).unwrap();
    fs::create_dir_all(&milestones).unwrap();
    fs::write(recent.join("checkpoint_step_000010.json"), b"{}").unwrap();
    fs::write(milestones.join("checkpoint_step_000020.json"), b"{}").unwrap();
    fs::write(dir.join("checkpoint_step_000005.json"), b"{}").unwrap();

    let best = find_latest_checkpoint(&dir).unwrap().unwrap();
    assert!(
        best.display()
            .to_string()
            .contains("checkpoint_step_000020"),
        "{}",
        best.display()
    );

    // Tie on the step number resolves deterministically (lexicographically
    // greatest path: recent/ wins over milestones/).
    fs::write(recent.join("checkpoint_step_000020.json"), b"{}").unwrap();
    let best = find_latest_checkpoint(&dir).unwrap().unwrap();
    assert!(
        best.display().to_string().contains("recent"),
        "{}",
        best.display()
    );

    // Empty directory -> None.
    let empty = dir.join("empty");
    fs::create_dir_all(&empty).unwrap();
    assert!(find_latest_checkpoint(&empty).unwrap().is_none());

    let _ = fs::remove_dir_all(&dir);
}
