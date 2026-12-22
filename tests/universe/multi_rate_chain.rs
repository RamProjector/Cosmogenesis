//! Phase 9 acceptance-gate pins (multi-rate scheduler & long-term
//! checkpointing).
//!
//! Pins u9a–u9f map to the Phase 9 gate (ROADMAP): multi-epoch causal
//! sensitivity (u9b ACCEPT), restartability across every epoch boundary
//! (u9c ACCEPT), large-jump semantics bitwise-identical to manual stepping
//! across epoch boundaries (u9d ACCEPT), full event history with citation
//! chains (u9e), operator-state round-trip (u9f), and determinism/cadence
//! (u9a). Diagnostics only — no habitability claims.

use std::path::{Path, PathBuf};

use cosmogenesis_core::CosmicTime;
use cosmogenesis_engine::EngineConfig;
use cosmogenesis_engine::events::EventKind;
use cosmogenesis_engine::simulation::{RunTarget, Simulation};
use cosmogenesis_storage::config::{ValidatedUniverseConfig, load_and_validate_config};
use cosmogenesis_universe::{CouplerConfig, UniverseCoupler, main_progenitor_mass_at_z};

fn repo_config(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

fn base_cfg() -> ValidatedUniverseConfig {
    load_and_validate_config(&repo_config("first_cosmology.toml")).unwrap()
}

/// Base config with a different (Ω_m, Ω_Λ) model identity (u9b).
fn cfg_with_omega(omega_m: f64, omega_lambda: f64) -> ValidatedUniverseConfig {
    let raw = std::fs::read_to_string(repo_config("first_cosmology.toml")).unwrap();
    let mut parsed: cosmogenesis_storage::config::UniverseConfigFile =
        toml::from_str(&raw).unwrap();
    // Shift Omega_Lambda by exactly the Omega_m change so the closure sum
    // (including the config's radiation term) is preserved exactly.
    parsed.cosmology.omega_lambda += parsed.cosmology.omega_m - omega_m;
    parsed.cosmology.omega_m = omega_m;
    let _ = omega_lambda;
    let text = toml::to_string(&parsed).unwrap();
    cosmogenesis_storage::config::parse_and_validate_config(&text, "u9b-omega-variant").unwrap()
}

fn engine_cfg(cfg: &ValidatedUniverseConfig) -> EngineConfig {
    EngineConfig::from_validated_config(cfg).unwrap()
}

fn coupler_cfg() -> CouplerConfig {
    CouplerConfig {
        n_hosts: 3,
        base_seed: 2024,
        structure_interval: 2,
        galaxy_interval: 2,
        planets_interval: 4,
        ..CouplerConfig::default()
    }
}

/// Single-source model identity (Phase 1 M-A2): the coupler's declared
/// identity must track the validated cosmology of the run under test —
/// `UniverseCoupler::new` rejects mismatches by design.
fn with_identity(cfg: &ValidatedUniverseConfig, mut ccfg: CouplerConfig) -> CouplerConfig {
    ccfg.omega_m = cfg.cosmology.omega_m().get();
    ccfg.omega_lambda = cfg.cosmology.omega_lambda().get();
    ccfg
}

fn make_coupler(cfg: &ValidatedUniverseConfig, ccfg: &CouplerConfig) -> UniverseCoupler {
    let sim = Simulation::from_config(cfg, None).unwrap();
    UniverseCoupler::new(sim, engine_cfg(cfg), with_identity(cfg, ccfg.clone())).unwrap()
}

/// Drives `n` steps and returns (snapshot bytes, events count).
fn drive(c: &mut UniverseCoupler, n: u64) -> Vec<u8> {
    c.step_n(n).unwrap();
    serde_json::to_vec(&c.sim().to_snapshot(None).unwrap()).unwrap()
}

/// u9a: the coupled chain is bitwise deterministic, and operator executions
/// follow their declared cadence (events only at galaxy-cadence steps).
#[test]
fn u9a_coupled_chain_is_deterministic_with_declared_cadence() {
    let cfg = base_cfg();
    let ccfg = coupler_cfg();
    let mut a = make_coupler(&cfg, &ccfg);
    let mut b = make_coupler(&cfg, &ccfg);
    let snap_a = drive(&mut a, 24);
    let snap_b = drive(&mut b, 24);
    assert_eq!(snap_a, snap_b, "coupled run must be bitwise deterministic");
    let ev = a.sim().events().events();
    assert!(!ev.is_empty(), "the chain must record real events");
    for e in ev {
        if matches!(
            e.event,
            EventKind::GalaxyStarFormation { .. } | EventKind::EnrichmentApplied { .. }
        ) {
            assert_eq!(
                e.step % ccfg.galaxy_interval,
                0,
                "galaxy events must follow the galaxy cadence"
            );
        }
    }
}

/// u9b ACCEPT: varying Ω_m alters collapse epoch, halo masses, star
/// formation, and enrichment through the real chain (merger trees →
/// `evolve_galaxy` → metals).
#[test]
fn u9b_accept_cosmology_sensitivity_through_the_real_chain() {
    let cfg_a = cfg_with_omega(0.25, 0.75);
    let cfg_b = cfg_with_omega(0.35, 0.65);
    let mut ccfg_a = coupler_cfg();
    let mut ccfg_b = coupler_cfg();
    ccfg_a.omega_m = 0.25;
    ccfg_a.omega_lambda = 0.75;
    ccfg_b.omega_m = 0.35;
    ccfg_b.omega_lambda = 0.65;

    let mut a = make_coupler(&cfg_a, &ccfg_a);
    let mut b = make_coupler(&cfg_b, &ccfg_b);
    a.step_n(24).unwrap();
    b.step_n(24).unwrap();

    // Halo-mass trajectories differ (structure layer).
    let obs_a = a.observables().unwrap();
    let obs_b = b.observables().unwrap();
    assert_ne!(
        obs_a.total_formed_msun.to_bits(),
        obs_b.total_formed_msun.to_bits(),
        "star formation must respond to Omega_m"
    );
    assert_ne!(
        obs_a.total_enriched_msun.to_bits(),
        obs_b.total_enriched_msun.to_bits(),
        "enrichment must respond to Omega_m"
    );

    // Halo counts at a fixed mass threshold: the collapse-epoch vector
    // (first crossing of a mass scale sitting between the two models'
    // assembled masses at z*) differs between the cosmologies.
    // Direct sensitivity of the tree layer to Omega_m (same seeds):
    let ta = cosmogenesis_structure::merger_tree::MergerTreeConfig {
        omega_m: 0.25,
        omega_lambda: 0.75,
        ..cosmogenesis_structure::merger_tree::MergerTreeConfig::default()
    };
    let tb = cosmogenesis_structure::merger_tree::MergerTreeConfig {
        omega_m: 0.35,
        omega_lambda: 0.65,
        ..cosmogenesis_structure::merger_tree::MergerTreeConfig::default()
    };
    use rand_chacha::ChaCha20Rng;
    use rand_chacha::rand_core::SeedableRng;
    let tree_a = cosmogenesis_structure::merger_tree::generate_merger_tree(
        &ta,
        &mut ChaCha20Rng::seed_from_u64(2024),
    )
    .unwrap();
    let tree_b = cosmogenesis_structure::merger_tree::generate_merger_tree(
        &tb,
        &mut ChaCha20Rng::seed_from_u64(2024),
    )
    .unwrap();
    // Halo-mass history across the epoch grid must respond to Omega_m
    // somewhere (structure layer), and the collapse epoch derived from the
    // first differing point must then differ by construction.
    let grid = [0.5_f64, 1.0, 2.0, 3.0, 4.0, 5.0];
    let hist_a: Vec<f64> = grid
        .iter()
        .map(|&z| main_progenitor_mass_at_z(&tree_a, z))
        .collect();
    let hist_b: Vec<f64> = grid
        .iter()
        .map(|&z| main_progenitor_mass_at_z(&tree_b, z))
        .collect();
    assert_ne!(hist_a, hist_b, "halo-mass history must depend on Omega_m");
    let z_star = grid
        .iter()
        .zip(hist_a.iter().zip(hist_b.iter()))
        .find(|(_, (ma, mb))| ma.to_bits() != mb.to_bits())
        .map(|(z, _)| *z)
        .expect("some differing epoch");
    let ma = main_progenitor_mass_at_z(&tree_a, z_star);
    let mb = main_progenitor_mass_at_z(&tree_b, z_star);
    let threshold = 0.5 * (ma + mb);
    let cross = |tree: &cosmogenesis_structure::merger_tree::MergerTree| -> f64 {
        // Smallest redshift where the main progenitor first exceeds the
        // threshold scanning from high z toward the root (epoch of collapse).
        let mut zs: Vec<f64> = Vec::new();
        let mut idx = tree.root;
        loop {
            zs.push(tree.nodes[idx].redshift);
            match tree.nodes[idx].progenitors.first() {
                Some(&p) => idx = p,
                None => break,
            }
        }
        for z in zs.into_iter().rev() {
            if main_progenitor_mass_at_z(tree, z) >= threshold {
                return z;
            }
        }
        f64::NAN
    };
    let ca = cross(&tree_a);
    let cb = cross(&tree_b);
    let differs = if ca.is_nan() && cb.is_nan() {
        false
    } else {
        ca != cb
    };
    assert!(
        differs,
        "collapse epoch must differ between Omega_m models (got {ca} vs {cb})"
    );
}

/// u9c ACCEPT: checkpoints restore bit-exactly across epoch boundaries —
/// restart at every operator synchronization boundary and rejoin the
/// unbroken run bitwise.
#[test]
fn u9c_accept_restart_is_bitwise_across_epoch_boundaries() {
    let cfg = base_cfg();
    let ccfg = coupler_cfg();
    let mut full = make_coupler(&cfg, &ccfg);
    let snap_full = drive(&mut full, 24);

    for k in [2_u64, 4, 6, 8, 12, 16] {
        // k chosen to land on structure/galaxy (interval 2) and planets
        // (interval 4) synchronization boundaries.
        let mut head = make_coupler(&cfg, &ccfg);
        head.step_n(k).unwrap();
        let ckpt = head.checkpoint(None).unwrap();
        let mut resumed =
            UniverseCoupler::restore(&ckpt, engine_cfg(&cfg), with_identity(&cfg, ccfg.clone()))
                .unwrap();
        resumed.step_n(24 - k).unwrap();
        let snap = serde_json::to_vec(&resumed.sim().to_snapshot(None).unwrap()).unwrap();
        assert_eq!(
            snap, snap_full,
            "restart at step {k} (epoch boundary) must be bitwise identical"
        );
    }
}

/// u9d ACCEPT: `advance_by_duration` is bitwise-identical to manual stepping
/// across epoch boundaries (same steps, same operator syncs, same events).
#[test]
fn u9d_accept_large_jumps_match_manual_stepping_bitwise() {
    let cfg = base_cfg();
    let ccfg = coupler_cfg();

    // X: one large duration jump across several scheduler epoch boundaries.
    let mut x = make_coupler(&cfg, &ccfg);
    let t0 = x.sim().current_time_s().unwrap().unwrap();
    let span = 2.0e16; // ~0.63 Gyr: many engine steps, crossing all cadences.
    let out_x = x.sim_mut().advance_by_duration(span).unwrap();
    let snap_x = serde_json::to_vec(&x.sim().to_snapshot(None).unwrap()).unwrap();

    // Y: manual stepping to the same absolute time.
    let mut y = make_coupler(&cfg, &ccfg);
    let t_end = CosmicTime::from_seconds(t0 + span).unwrap();
    let mut steps_y = 0_u64;
    loop {
        let o = y
            .sim_mut()
            .step(Some(RunTarget::CosmicTime(t_end)))
            .unwrap();
        steps_y += 1;
        if o.reached_target {
            break;
        }
        assert!(steps_y < 100_000, "manual stepping did not converge");
    }
    let snap_y = serde_json::to_vec(&y.sim().to_snapshot(None).unwrap()).unwrap();
    assert_eq!(out_x.steps_executed, steps_y, "step counts must match");
    assert_eq!(
        snap_x, snap_y,
        "large jump must equal manual stepping bitwise"
    );

    // Z: advance_to_time to the same absolute time must match bitwise.
    let mut z = make_coupler(&cfg, &ccfg);
    z.sim_mut().advance_to_time(t0 + span).unwrap();
    let snap_z = serde_json::to_vec(&z.sim().to_snapshot(None).unwrap()).unwrap();
    assert_eq!(snap_x, snap_z, "advance_to_time must match bitwise too");
}

/// u9e: every planet event cites its star-formation cause (real data chain),
/// and no planet forms without a physical trigger.
#[test]
fn u9e_event_citation_chains_are_real() {
    let cfg = base_cfg();
    let ccfg = coupler_cfg();
    let mut c = make_coupler(&cfg, &ccfg);
    c.step_n(32).unwrap();
    let log = c.sim().events();
    let events = log.events();
    let mut planet_events = 0_usize;
    for e in &events {
        if let EventKind::PlanetFormed { .. } = &e.event {
            planet_events += 1;
            assert!(
                e.context
                    .trigger
                    .as_deref()
                    .is_some_and(|t| t.starts_with("formation_pathway:")),
                "planet events need a physical trigger"
            );
            assert!(
                !e.context.cites.is_empty(),
                "planet events must cite their star-formation cause"
            );
            for id in &e.context.cites {
                let src = events
                    .iter()
                    .find(|x| &x.id == id)
                    .expect("cited event exists");
                assert!(
                    matches!(
                        src.event,
                        EventKind::GalaxyStarFormation { .. } | EventKind::EnrichmentApplied { .. }
                    ),
                    "cited cause must be a star-formation/enrichment event"
                );
                assert!(src.step <= e.step, "causes must precede effects");
            }
        }
    }
    assert!(planet_events > 0, "the chain must actually form planets");
}

/// u9f: subgrid operator states round-trip through checkpoints and produce
/// bit-identical continuations.
#[test]
fn u9f_operator_state_round_trip_is_bitwise() {
    let cfg = base_cfg();
    let ccfg = coupler_cfg();
    let mut ref_run = make_coupler(&cfg, &ccfg);
    ref_run.step_n(10).unwrap();
    let snap_ref = serde_json::to_vec(&ref_run.sim().to_snapshot(None).unwrap()).unwrap();

    // Checkpoint at step 4, restore, continue to 10 — must match the
    // unbroken reference bitwise (operator states included).
    let mut head = make_coupler(&cfg, &ccfg);
    head.step_n(4).unwrap();
    let ckpt = head.checkpoint(None).unwrap();
    assert!(
        !ckpt.envelope.payload.metadata.subgrid_states.is_empty(),
        "checkpoint must carry subgrid operator states"
    );
    let mut resumed =
        UniverseCoupler::restore(&ckpt, engine_cfg(&cfg), with_identity(&cfg, ccfg.clone()))
            .unwrap();
    resumed.step_n(6).unwrap();
    let snap = serde_json::to_vec(&resumed.sim().to_snapshot(None).unwrap()).unwrap();
    assert_eq!(snap, snap_ref, "operator state round-trip must be bitwise");
}

/// u10c (Stage B §4): individual calculated planet outcomes are preserved in
/// the persistent planetary state, agree with the `PlanetFormed` event
/// records, and survive checkpoint/restore bit-exactly (with identifier
/// continuity). Pre-Stage-B checkpoints migrate without fabrication.
#[test]
fn u10c_planet_outcomes_survive_checkpoint_restore_and_match_events() {
    use cosmogenesis_universe::{PlanetaryOperatorState, SampledSystem};

    let cfg = base_cfg();
    let ccfg = coupler_cfg();
    let mut c = make_coupler(&cfg, &ccfg);
    c.step_n(16).unwrap();

    // 1. The planetary operator state carries individual outcomes.
    let states = c.sim().operators().export_states();
    let blob = states
        .iter()
        .find(|s| s.kind == "planets")
        .expect("planets subgrid state present");
    let pst: PlanetaryOperatorState = serde_json::from_slice(&blob.state).unwrap();
    assert!(
        pst.sampled.iter().any(|s| !s.planets.is_empty()),
        "individual planet outcomes must be preserved (not just counts)"
    );

    // 2. Every preserved outcome agrees with its PlanetFormed event record.
    let log = c.sim().events();
    let log_events = log.events();
    for sys in &pst.sampled {
        assert_eq!(sys.n_planets, sys.planets.len());
        for p in &sys.planets {
            let ev = log_events
                .iter()
                .find(|e| matches!(&e.event, EventKind::PlanetFormed { planet_id, .. } if *planet_id == p.planet_id))
                .unwrap_or_else(|| panic!("planet {} must have a PlanetFormed event", p.planet_id));
            if let EventKind::PlanetFormed {
                mass_mearth,
                semi_major_axis_au,
                pathway,
                ..
            } = &ev.event
            {
                assert_eq!(mass_mearth.to_bits(), p.mass_mearth.to_bits());
                assert_eq!(semi_major_axis_au.to_bits(), p.a_au.to_bits());
                assert_eq!(pathway, &p.pathway);
                // The event cites its star-formation cause.
                assert!(!ev.context.cites.is_empty());
            }
        }
    }

    // 3. Checkpoint/restore preserves outcomes bit-exactly and continues
    //    planet identifiers without reuse.
    let ck = c.checkpoint(None).unwrap();
    let restored = cosmogenesis_universe::UniverseCoupler::restore(
        &ck,
        engine_cfg(&cfg),
        with_identity(&cfg, ccfg.clone()),
    )
    .unwrap();
    let states2 = restored.sim().operators().export_states();
    let blob2 = states2
        .iter()
        .find(|s| s.kind == "planets")
        .expect("planets subgrid state present");
    let pst2: PlanetaryOperatorState = serde_json::from_slice(&blob2.state).unwrap();
    assert_eq!(
        pst.sampled, pst2.sampled,
        "outcomes must round-trip exactly"
    );
    assert_eq!(pst.next_planet_id, pst2.next_planet_id);

    let mut r = restored;
    r.step_n(8).unwrap();
    let states3 = r.sim().operators().export_states();
    let blob3 = states3.iter().find(|s| s.kind == "planets").unwrap();
    let pst3: PlanetaryOperatorState = serde_json::from_slice(&blob3.state).unwrap();
    for sys in &pst3.sampled {
        for p in &sys.planets {
            assert!(
                p.planet_id < pst3.next_planet_id,
                "planet ids stay below the counter"
            );
        }
    }
    // Old ids preserved: every pre-restore outcome still present unchanged.
    for sys in &pst.sampled {
        let again = pst3
            .sampled
            .iter()
            .find(|s| s.sf_ordinal == sys.sf_ordinal)
            .expect("pre-restore system preserved");
        assert_eq!(again.planets, sys.planets);
    }

    // 4. Migration: a pre-Stage-B `SampledSystem` (no `planets` field)
    //    deserializes without fabrication — the count is preserved and the
    //    individual outcomes are honestly empty (export marks them
    //    unavailable; nothing is invented).
    let old = r#"{"sf_ordinal": 7, "cold_z": 0.01, "n_planets": 3}"#;
    let migrated: SampledSystem = serde_json::from_str(old).unwrap();
    assert_eq!(migrated.n_planets, 3);
    assert!(migrated.planets.is_empty(), "no outcomes may be fabricated");
}

/// u10e (Stage B §3/§5/§8): the read-only observation export carries the
/// REAL coupler outputs — galaxy properties match the galaxy operator state
/// exactly, planet records match their `PlanetFormed` events, parent
/// references are complete, model objects are spatially unplaced (never
/// invented coordinates), and the JSON is deterministic across export and
/// checkpoint/restore.
#[test]
fn u10e_observation_export_matches_operator_and_event_data() {
    use cosmogenesis_storage::ModelIdentity;
    use cosmogenesis_storage::observation::{ObjectCategory, PositionSource};
    use cosmogenesis_structure::catalog::FofParams;
    use cosmogenesis_universe::GalaxyOperatorState;

    let identity = ModelIdentity {
        structure_model: "monte_carlo_eps_merger_tree".to_owned(),
        galaxy_model: "semi_analytic_single_zone".to_owned(),
        planetary_model: "core_accretion_mmsn".to_owned(),
    };
    let cfg = base_cfg();
    let ccfg = coupler_cfg();
    let mut c = make_coupler(&cfg, &ccfg);
    c.step_n(12).unwrap();

    let export = c
        .observation_export(&identity, Some(&FofParams::default()))
        .unwrap();
    export.validate().unwrap();

    // Identity fields trace to the snapshot/config.
    assert_eq!(export.snapshot_payload_sha256.len(), 64);
    assert_eq!(export.config_sha256.len(), 64);
    assert_eq!(export.model_identity, identity);
    assert!(export.cosmic_time_s.is_some());

    let counts = export.counts_by_category();
    assert_eq!(
        counts[&ObjectCategory::Particle],
        512,
        "all particles exported"
    );
    assert_eq!(counts[&ObjectCategory::MonteCarloHostHalo], 3);
    assert_eq!(counts[&ObjectCategory::Galaxy], 3);
    // (A uniform lattice has no FoF halos at the default linking length;
    // halo-placement assertions below hold vacuously here and are exercised
    // on the perturbed-lattice e2e.)

    // Galaxy properties are the real operator outputs (bitwise).
    let states = c.sim().operators().export_states();
    let blob = states.iter().find(|s| s.kind == "star_formation").unwrap();
    let gst: GalaxyOperatorState = serde_json::from_slice(&blob.state).unwrap();
    for g in &gst.galaxies {
        let rec = export
            .objects
            .iter()
            .find(|o| o.id.category == ObjectCategory::Galaxy && o.id.id == g.galaxy_id)
            .unwrap();
        assert_eq!(
            rec.properties["stellar_mass_msun"].to_bits(),
            g.stellar_mass_msun.to_bits(),
            "galaxy stellar mass must be the operator output"
        );
        assert_eq!(
            rec.properties["cold_gas_msun"].to_bits(),
            g.cold_gas_msun.to_bits()
        );
        assert_eq!(
            rec.properties["smbh_mass_msun"].to_bits(),
            g.smbh_mass_msun.to_bits()
        );
        // Parent integrity: host Monte-Carlo halo exists (identity link is
        // the documented host index — never a fabricated position).
        for p in &rec.parents {
            assert!(
                export.objects.iter().any(|q| q.id == *p),
                "parent {:?} must exist",
                p
            );
        }
        // Spatial honesty: semi-analytic galaxies are unplaced.
        assert_eq!(rec.spatial.status, PositionSource::Unplaced);
        assert!(rec.spatial.position_m.is_none());
    }

    // Planet records match their events and are unplaced (host unplaced).
    for o in &export.objects {
        if o.id.category == ObjectCategory::Planet {
            assert_eq!(o.spatial.status, PositionSource::Unplaced);
        }
        if o.id.category == ObjectCategory::StarFormationEpisode {
            assert!(!o.events.is_empty(), "episodes cite their real events");
            assert!(
                o.parents
                    .iter()
                    .all(|p| export.objects.iter().any(|q| q.id == *p))
            );
        }
    }

    // Particles and FoF halos are placed with real coordinates.
    for o in &export.objects {
        match o.id.category {
            ObjectCategory::Particle => {
                assert_eq!(o.spatial.status, PositionSource::SnapshotParticle);
                assert!(o.spatial.position_m.is_some());
            }
            ObjectCategory::FofHalo => {
                assert_eq!(o.spatial.status, PositionSource::FofCenterOfMass);
                assert!(o.spatial.position_m.is_some());
            }
            _ => {}
        }
    }

    // Determinism: identical JSON on repeat export and after restore.
    let json_a = export.to_json().unwrap();
    let export2 = c
        .observation_export(&identity, Some(&FofParams::default()))
        .unwrap();
    assert_eq!(export2.to_json().unwrap(), json_a);
    let ck = c.checkpoint(None).unwrap();
    let r = cosmogenesis_universe::UniverseCoupler::restore(
        &ck,
        engine_cfg(&cfg),
        with_identity(&cfg, ccfg.clone()),
    )
    .unwrap();
    let export3 = r
        .observation_export(&identity, Some(&FofParams::default()))
        .unwrap();
    assert_eq!(
        export3.to_json().unwrap(),
        json_a,
        "restored export must match"
    );
}

/// s10 (Phase 1 milestone M-A2): the tree mass-variance model is the
/// realized-IC Eisenstein & Hu (1998) σ₈-normalized `S(M)` with identity
/// sourced from the validated cosmology — not the former
/// `PowerLawVariance{σ₈², slope 1.0}` placeholder. For this lattice config
/// (no baryon split in `[cosmology]`) the documented reference-input
/// fallback applies and is recorded in the identity.
#[test]
fn s10_tree_variance_is_eh98_from_validated_cosmology() {
    use cosmogenesis_structure::merger_tree::VarianceModel;
    use cosmogenesis_structure::variance::MassVariance;
    use cosmogenesis_universe::REFERENCE_OMEGA_B;

    let cfg = base_cfg();
    let ccfg = coupler_cfg();
    let c = make_coupler(&cfg, &ccfg);
    let id = c.tree_variance_identity();

    // Identity tracks the validated cosmology (single source).
    assert_eq!(id.omega_m, cfg.cosmology.omega_m().get());
    assert_eq!(id.n_s, ccfg.n_s);
    assert_eq!(id.sigma8, ccfg.sigma8);
    assert_eq!(id.transfer_model, "eh98_bao");
    let h = cfg.cosmology.h0().as_km_s_mpc() / 100.0;
    assert_eq!(id.h, h);

    // first_cosmology declares no omega_b: the documented demonstration
    // fallback must be visible in the identity, never silent.
    assert!(id.used_reference_inputs);
    assert_eq!(id.omega_b, REFERENCE_OMEGA_B);

    // The model in use is the EH98-derived tabulated variance.
    match c.tree_variance_model() {
        VarianceModel::Tabulated(v) => {
            // S(M) decreases with mass and is finite/positive across the
            // tree mass range.
            let lo = v.s_of_m(1.0e10);
            let hi = v.s_of_m(1.0e15);
            assert!(lo.is_finite() && hi.is_finite() && lo > hi && hi > 0.0);
        }
        other => panic!("tree variance must be EH98-tabulated, got {other:?}"),
    }

    // A declared identity that disagrees with the validated cosmology is
    // rejected (one PhysicalModelConfig source).
    let mut bad = ccfg.clone();
    bad.omega_m = 0.5;
    assert!(
        bad.resolve_tree_variance(&cfg.cosmology).is_err(),
        "identity mismatch must be rejected"
    );
}
