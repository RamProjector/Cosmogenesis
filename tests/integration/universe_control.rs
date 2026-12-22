//! Integration tests for the universe control plane (Phase 6B —
//! CORE_REQUIREMENTS §2, §5, §6, §8):
//!
//! - `u1` physical-model configuration: frozen reference constants with
//!   explicit structured refusals (SED-ML-inspired model/simulation layering);
//! - `u2` event-envelope v2 (VOEvent-inspired what/where/when/why/how/
//!   citations) with v1 JSON backward compatibility;
//! - `u3`–`u4` condition-triggered star-formation / Ia / enrichment events
//!   computed from *real* `cosmogenesis-stars` physics, with causal citations;
//! - `u5`–`u6` large time jumps decompose into model-appropriate sub-steps
//!   (no timestep inflation) and are bitwise-deterministic;
//! - `u7` structured time-jump refusals (FMI-style accept/reject preflight);
//! - `u8` `UniverseDiagnostics` matches live engine state.

use std::path::PathBuf;

use cosmogenesis_core::constants::NOMINAL_SOLAR_MASS_KG;
use cosmogenesis_core::{CoreError, ModelKind};
use cosmogenesis_engine::{
    EngineError, EventContext, EventKind, EventLog, ModelLabel, ModelRegistry, ModelSpec,
    ObjectRef, Simulation,
};
use cosmogenesis_stars::formation::{
    FormationOutcome, GasReservoir, StarFormationParams, form_stars, jeans_mass_kg,
};
use cosmogenesis_stars::yields::{
    TYPE_IA_EFFICIENCY_PER_MSUN_CLUSTER, ia_event_delays_with_efficiency_s, returned_mass_msun,
};
use cosmogenesis_storage::SnapshotEnvelopeV1;
use cosmogenesis_storage::{load_and_validate_config, parse_and_validate_config};
use rand_chacha::ChaCha8Rng;
use rand_chacha::rand_core::SeedableRng;

fn repo_config(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

fn kepler_sim() -> Simulation {
    let cfg = load_and_validate_config(&repo_config("kepler_two_body.toml")).unwrap();
    Simulation::from_config(&cfg, None).unwrap()
}

fn kepler_dt_s() -> f64 {
    31558.196020
}

fn assert_bit_identical(a: &SnapshotEnvelopeV1, b: &SnapshotEnvelopeV1) {
    assert_eq!(a.payload.state.step, b.payload.state.step);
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
    assert_eq!(a.payload.rng, b.payload.rng);
    let pa = &a.payload.particles;
    let pb = &b.payload.particles;
    assert_eq!(pa.len(), pb.len());
    for i in 0..pa.len() {
        let ra = pa.positions_m[i].to_array();
        let rb = pb.positions_m[i].to_array();
        let va = pa.velocities_m_s[i].to_array();
        let vb = pb.velocities_m_s[i].to_array();
        for k in 0..3 {
            assert_eq!(ra[k].to_bits(), rb[k].to_bits(), "pos mismatch i={i} k={k}");
            assert_eq!(va[k].to_bits(), vb[k].to_bits(), "vel mismatch i={i} k={k}");
        }
    }
}

const MINIMAL_TOML: &str = r#"
schema_version = 1

[universe]
name = "control_plane_probe"
initial_condition_class = "demonstration"
description = "Minimal probe universe for physical-model configuration validation."

[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018

[timeline]
initial_redshift = 50.0
final_redshift = 0.0
"#;

/// u1 — `[physical_model]` (CORE_REQUIREMENTS §2): the reference model is
/// accepted and participates in the config digest; every deviation (constants,
/// universe kind, hypothetical physics) is an explicit structured refusal.
#[test]
fn u1_physical_model_config_is_frozen_and_refuses_deviations() {
    // Reference declaration is accepted and changes the model identity digest.
    let with_pm = MINIMAL_TOML.to_owned()
        + r#"
[physical_model]
universe_kind = "reference"
"#;
    let a = parse_and_validate_config(MINIMAL_TOML, "minimal").unwrap();
    let b = parse_and_validate_config(&with_pm, "with_pm").unwrap();
    assert_ne!(
        a.config_sha256, b.config_sha256,
        "physical-model declaration must participate in model identity"
    );
    assert_eq!(
        b.physical_model.as_ref().unwrap().universe_kind,
        "reference"
    );

    // Explicit reference constants are accepted bit-for-bit.
    let ok_constants = MINIMAL_TOML.to_owned()
        + r#"
[physical_model.constants]
G = 6.67430e-11
c = 299792458.0
"#;
    parse_and_validate_config(&ok_constants, "ok_constants").unwrap();

    // A single deviating constant is refused with the full explanation.
    let bad_constants = MINIMAL_TOML.to_owned()
        + r#"
[physical_model.constants]
G = 6.674e-11
"#;
    match parse_and_validate_config(&bad_constants, "bad_constants") {
        Err(cosmogenesis_storage::StorageError::AlternativeConstantsUnsupported {
            constant,
            requested,
            reference,
        }) => {
            assert_eq!(constant, "G");
            assert_eq!(requested, 6.674e-11);
            assert_eq!(reference, 6.674_30e-11);
        }
        other => panic!("expected AlternativeConstantsUnsupported, got {other:?}"),
    }

    // Unknown constant names are refused.
    let unknown = MINIMAL_TOML.to_owned()
        + r#"
[physical_model.constants]
midichlorians = 1.0
"#;
    assert!(matches!(
        parse_and_validate_config(&unknown, "unknown"),
        Err(cosmogenesis_storage::StorageError::UnknownPhysicalConstant { .. })
    ));

    // Alternative universes and hypothetical physics are explicit refusals.
    let alt = MINIMAL_TOML.to_owned()
        + r#"
[physical_model]
universe_kind = "strong_g_1.1"
"#;
    assert!(matches!(
        parse_and_validate_config(&alt, "alt"),
        Err(cosmogenesis_storage::StorageError::UnsupportedUniverseKind { .. })
    ));
    let hyp = MINIMAL_TOML.to_owned()
        + r#"
[physical_model]
hypothetical = ["fifth_force_yukawa"]
"#;
    assert!(matches!(
        parse_and_validate_config(&hyp, "hyp"),
        Err(cosmogenesis_storage::StorageError::HypotheticalPhysicsUnsupported { .. })
    ));
}

/// u2 — event envelope v2 (VOEvent-inspired semantics) round-trips, keeps
/// chronological order and monotonic ids, and still parses v1 documents.
#[test]
fn u2_event_envelope_v2_round_trips_and_parses_v1() {
    let mut log = EventLog::new();
    let star_id = log.record_with(
        3,
        1.0,
        Some(1.0e13),
        EventKind::StarFormed {
            count: 4,
            total_mass_kg: 2.0e30,
            mean_metallicity_z: 0.0134,
        },
        EventContext::full(
            ObjectRef::Region {
                label: "reservoir_0".to_owned(),
            },
            "jeans_and_density_criteria_met",
            ModelLabel {
                kind: ModelKind::SemiAnalytic,
                name: "criteria_star_formation".to_owned(),
            },
            Vec::new(),
        ),
    );
    let sn_id = log.record_with(
        5,
        1.0,
        Some(2.0e13),
        EventKind::SupernovaIa {
            delay_s: 4.0e15,
            ejecta_mass_kg: 1.4 * NOMINAL_SOLAR_MASS_KG,
        },
        EventContext::full(
            ObjectRef::Universe,
            "type_ia_dtd_quantile_reached",
            ModelLabel {
                kind: ModelKind::EmpiricalFit,
                name: "maoz_graur_2017_dtd".to_owned(),
            },
            vec![star_id],
        ),
    );
    assert!(star_id.get() < sn_id.get());

    // Round-trip preserves every envelope field.
    let bytes = log.to_json_bytes(true).unwrap();
    let back = EventLog::from_json_bytes(&bytes).unwrap();
    assert_eq!(back, log);
    let back_events = back.events();
    let sn = &back_events[1];
    assert_eq!(sn.context.cites, vec![star_id]);
    assert_eq!(
        sn.context.trigger.as_deref(),
        Some("type_ia_dtd_quantile_reached")
    );
    assert!(matches!(sn.context.object_ref, Some(ObjectRef::Universe)));

    // Range query (chronological, inclusive bounds).
    let in_range = log.events_in_time_range(1.5e13, 3.0e13);
    assert_eq!(in_range.len(), 1);
    assert_eq!(in_range[0].id, sn_id);
    let counts = log.event_counts_by_kind();
    assert_eq!(counts.get("star_formed"), Some(&1));
    assert_eq!(counts.get("supernova_ia"), Some(&1));

    // v1 document (no context fields) still parses with an empty envelope.
    let v1 = br#"{
  "format_version": 1,
  "events": [
    {"id": 0, "step": 0, "scale_factor": 1.0, "cosmic_time_s": 1.0e13,
     "event": {"kind": "simulation_paused", "reason": "step_limit"}}
  ]
}"#;
    let parsed = EventLog::from_json_bytes(v1).unwrap();
    assert_eq!(parsed.len(), 1);
    let parsed_events = parsed.events();
    assert!(parsed_events[0].context.is_default());
}

/// u3 — star-formation events are condition-triggered from real formation
/// results: no criteria met, no events (CORE_REQUIREMENTS R1).
#[test]
fn u3_star_formation_events_are_condition_triggered() {
    let params = StarFormationParams::default();
    let mut log = EventLog::new();

    // Below Jeans mass: real `form_stars` forms nothing -> no events.
    let starved = GasReservoir {
        mass_kg: 0.2 * NOMINAL_SOLAR_MASS_KG,
        metallicity_z: 0.01,
        temperature_k: 20.0,
        volume_m3: 1.0e48,
    };
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let out = form_stars(&mut rng, &starved, &params, 0.0, 0).unwrap();
    assert!(out.population.stars.is_empty());
    if !out.population.stars.is_empty() {
        log.record_with(
            1,
            1.0,
            Some(0.0),
            EventKind::StarFormed {
                count: out.population.stars.len(),
                total_mass_kg: out.consumed_mass_kg,
                mean_metallicity_z: 0.01,
            },
            EventContext::default(),
        );
    }
    assert_eq!(log.event_counts_by_kind().get("star_formed"), None);

    // Ready reservoir: real formation results become real events.
    let density = 4.0e-18;
    let m_jeans = jeans_mass_kg(20.0, density);
    let ready = GasReservoir {
        mass_kg: 1.2 * m_jeans,
        metallicity_z: 0.0134,
        temperature_k: 20.0,
        volume_m3: 1.2 * m_jeans / density,
    };
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let out: FormationOutcome = form_stars(&mut rng, &ready, &params, 1.0e13, 0).unwrap();
    assert!(!out.population.stars.is_empty());
    let mean_z = out
        .population
        .stars
        .iter()
        .map(|s| s.initial_mass_msun * s.metallicity_z)
        .sum::<f64>()
        / out
            .population
            .stars
            .iter()
            .map(|s| s.initial_mass_msun)
            .sum::<f64>();
    log.record_with(
        1,
        1.0,
        Some(1.0e13),
        EventKind::StarFormed {
            count: out.population.stars.len(),
            total_mass_kg: out.consumed_mass_kg,
            mean_metallicity_z: mean_z,
        },
        EventContext::full(
            ObjectRef::Region {
                label: "reservoir_ready".to_owned(),
            },
            "jeans_and_density_criteria_met",
            ModelLabel {
                kind: ModelKind::SemiAnalytic,
                name: "criteria_star_formation".to_owned(),
            },
            Vec::new(),
        ),
    );
    let counts = log.event_counts_by_kind();
    assert_eq!(counts.get("star_formed"), Some(&1));
    let log_events0 = log.events();
    let ev = &log_events0[0];
    assert_eq!(
        ev.context.trigger.as_deref(),
        Some("jeans_and_density_criteria_met")
    );
    assert!(matches!(
        ev.event,
        EventKind::StarFormed { count, .. } if count == out.population.stars.len()
    ));
}

/// u4 — causal citation chains from real physics: formation → DTD supernovae
/// → enrichment, each event citing its predecessors.
#[test]
fn u4_event_citations_form_causal_chains() {
    let params = StarFormationParams::default();
    let density = 4.0e-18;
    let m_jeans = jeans_mass_kg(20.0, density);
    let ready = GasReservoir {
        mass_kg: 10.0 * m_jeans,
        metallicity_z: 0.0134,
        temperature_k: 20.0,
        volume_m3: 10.0 * m_jeans / density,
    };
    let mut rng = ChaCha8Rng::seed_from_u64(42);
    let out = form_stars(&mut rng, &ready, &params, 1.0e13, 0).unwrap();
    let mut log = EventLog::new();
    let formed_id = log.record_with(
        1,
        1.0,
        Some(1.0e13),
        EventKind::StarFormed {
            count: out.population.stars.len(),
            total_mass_kg: out.consumed_mass_kg,
            mean_metallicity_z: 0.0134,
        },
        EventContext::full(
            ObjectRef::Region {
                label: "reservoir_chain".to_owned(),
            },
            "jeans_and_density_criteria_met",
            ModelLabel {
                kind: ModelKind::SemiAnalytic,
                name: "criteria_star_formation".to_owned(),
            },
            Vec::new(),
        ),
    );

    // Real DTD quantiles for the formed mass -> Type Ia events citing birth
    // (cluster-environment efficiency, Maoz & Graur 2017).
    let formed_msun = out.consumed_mass_kg / NOMINAL_SOLAR_MASS_KG;
    let delays =
        ia_event_delays_with_efficiency_s(formed_msun, TYPE_IA_EFFICIENCY_PER_MSUN_CLUSTER);
    assert!(
        delays.len() >= 2,
        "formed {formed_msun} M_sun -> only {} Ia events",
        delays.len()
    );
    let mut last_sn = formed_id;
    for (i, &delay_s) in delays.iter().enumerate() {
        last_sn = log.record_with(
            2 + i as u64,
            1.0,
            Some(1.0e13 + delay_s),
            EventKind::SupernovaIa {
                delay_s,
                ejecta_mass_kg: 1.4 * NOMINAL_SOLAR_MASS_KG,
            },
            EventContext::full(
                ObjectRef::Universe,
                "type_ia_dtd_quantile_reached",
                ModelLabel {
                    kind: ModelKind::EmpiricalFit,
                    name: "maoz_graur_2017_dtd".to_owned(),
                },
                vec![formed_id],
            ),
        );
    }

    // Real yield-table return -> enrichment citing formation and the last SN.
    let mean_mass_msun = formed_msun / out.population.stars.len() as f64;
    let returned_kg = returned_mass_msun(mean_mass_msun, 0.0134) * NOMINAL_SOLAR_MASS_KG;
    let enrich_id = log.record_with(
        99,
        1.0,
        Some(1.0e13 + delays.last().copied().unwrap() + 1.0),
        EventKind::EnrichmentApplied {
            returned_mass_kg: returned_kg,
            new_metallicity_z: 0.02,
        },
        EventContext::full(
            ObjectRef::Region {
                label: "reservoir_chain".to_owned(),
            },
            "stellar_ejecta_mixed_into_reservoir",
            ModelLabel {
                kind: ModelKind::EmpiricalFit,
                name: "kobayashi_karakas_yield_tables".to_owned(),
            },
            vec![formed_id, last_sn],
        ),
    );

    // Citations link the chain.
    let log_events = log.events();
    let enrich = log_events.iter().find(|e| e.id == enrich_id).unwrap();
    assert_eq!(enrich.context.cites, vec![formed_id, last_sn]);
    let sn0 = &log_events[1];
    assert_eq!(sn0.context.cites, vec![formed_id]);

    // Time-range query sees exactly the SNe whose delays fall inside.
    let lo = 1.0e13 + delays[0] - 1.0;
    let hi = 1.0e13 + delays[0] + 1.0;
    let in_range = log.events_in_time_range(lo, hi);
    assert_eq!(in_range.len(), 1);
    assert!(matches!(in_range[0].event, EventKind::SupernovaIa { .. }));
}

/// u5 — a large jump decomposes into the engine's physical step schedule
/// (fixed-dt Kepler: one step per configured dt), landing exactly on target.
#[test]
fn u5_advance_by_duration_decomposes_without_inflating_the_timestep() {
    let mut sim = kepler_sim();
    let dt = kepler_dt_s();
    let span = 4.0 * dt;
    let mut registry = ModelRegistry::baseline(false);
    registry.register(ModelSpec {
        label: ModelLabel {
            kind: ModelKind::Dynamical,
            name: "newtonian_nbody".to_owned(),
        },
        max_step_s: dt,
        valid_until_s: None,
        domain_note: "fixed-dt Kepler benchmark".to_owned(),
    });
    registry.set_max_steps_per_jump(1000);
    sim.set_model_registry(registry);

    let t0 = sim.current_time_s().unwrap().unwrap();
    let out = sim.advance_by_duration(span).unwrap();
    assert!(out.reached_target);
    // No timestep inflation: at least one physical step per dt of span.
    assert!(
        out.steps_executed >= 4,
        "expected >= 4 physical steps, got {}",
        out.steps_executed
    );
    // Deterministic schedule: exactly the fixed-dt step count (4 or 5 when the
    // final landing needs a clipped closing step).
    assert!(out.steps_executed <= 5, "got {}", out.steps_executed);
    let t_end = out.final_time_s.unwrap();
    assert!(
        (t_end - (t0 + span)).abs() <= 1.0e-6 * span,
        "t_end = {t_end}"
    );
}

/// u6 — time control is deterministic and decomposable bitwise.
#[test]
fn u6_advance_by_is_bitwise_deterministic_and_decomposable() {
    // Step-based decomposition: 2 + 2 steps == 4 steps, bit for bit.
    let mut a = kepler_sim();
    let mut b = kepler_sim();
    a.advance_by_steps(2).unwrap();
    a.advance_by_steps(2).unwrap();
    b.advance_by_steps(4).unwrap();
    let sa = a.to_snapshot(None).unwrap();
    let sb = b.to_snapshot(None).unwrap();
    assert_bit_identical(&sa, &sb);

    // Duration-based jumps are pure functions of (state, span).
    let mut c = kepler_sim();
    let mut d = kepler_sim();
    let out_c = c.advance_by_duration(4.0 * kepler_dt_s()).unwrap();
    let out_d = d.advance_by_duration(4.0 * kepler_dt_s()).unwrap();
    assert_eq!(out_c.steps_executed, out_d.steps_executed);
    let sc = c.to_snapshot(None).unwrap();
    let sd = d.to_snapshot(None).unwrap();
    assert_bit_identical(&sc, &sd);
}

/// u7 — FMI-style accept/reject preflight: jumps a model cannot cover are
/// refused with a structured explanation, never silently shortened (§5).
#[test]
fn u7_time_jump_refusals_are_structured_and_specific() {
    let mut sim = kepler_sim();
    let mut registry = ModelRegistry::baseline(false);
    registry.register(ModelSpec {
        label: ModelLabel {
            kind: ModelKind::EmpiricalFit,
            name: "demo_stellar_tracks".to_owned(),
        },
        max_step_s: 100.0,
        valid_until_s: Some(1000.0),
        domain_note: "demo tracks validated to t = 1000 s only".to_owned(),
    });
    registry.set_max_steps_per_jump(10);
    sim.set_model_registry(registry);

    // Horizon refusal (required_steps = 0, reason names the horizon).
    match sim.advance_by_duration(5000.0) {
        Err(EngineError::TimeJumpRefused {
            requested_span_s,
            blocked_by,
            reason,
            required_steps,
            step_budget,
        }) => {
            assert_eq!(requested_span_s, 5000.0);
            assert_eq!(blocked_by, "demo_stellar_tracks");
            assert!(reason.contains("valid"), "reason: {reason}");
            assert_eq!(required_steps, 0);
            assert_eq!(step_budget, 10);
        }
        other => panic!("expected TimeJumpRefused, got {other:?}"),
    }

    // Budget refusal: 5000 s at a 100 s cadence needs 50 sub-steps > 10.
    let mut registry = ModelRegistry::baseline(false);
    registry.register(ModelSpec {
        label: ModelLabel {
            kind: ModelKind::EmpiricalFit,
            name: "demo_stellar_tracks".to_owned(),
        },
        max_step_s: 100.0,
        valid_until_s: None,
        domain_note: "cadence-limited demo model".to_owned(),
    });
    registry.set_max_steps_per_jump(10);
    sim.set_model_registry(registry);
    match sim.advance_by_duration(5000.0) {
        Err(EngineError::TimeJumpRefused {
            blocked_by,
            required_steps,
            step_budget,
            reason,
            ..
        }) => {
            assert_eq!(blocked_by, "demo_stellar_tracks");
            assert_eq!(required_steps, 50);
            assert_eq!(step_budget, 10);
            assert!(reason.contains("inflated"), "reason: {reason}");
        }
        other => panic!("expected TimeJumpRefused, got {other:?}"),
    }

    // Invalid spans are domain errors, not refusals.
    assert!(matches!(
        sim.advance_by_duration(-1.0),
        Err(EngineError::Core(CoreError::OutOfRange { .. }))
    ));
    assert!(matches!(
        sim.advance_by_duration(f64::NAN),
        Err(EngineError::Core(CoreError::OutOfRange { .. }))
    ));
}

/// u8 — `UniverseDiagnostics` reflects actual simulation state (§8).
#[test]
fn u8_universe_diagnostics_matches_engine_state() {
    let mut sim = kepler_sim();
    sim.advance_by_steps(3).unwrap();
    let d = sim.universe_diagnostics();
    assert_eq!(d.current_step, sim.step_count().get());
    assert_eq!(d.particle_count, sim.particle_count());
    assert_eq!(d.scale_factor, sim.scale_factor().get());
    assert_eq!(d.redshift, 0.0); // isolated Kepler: a = 1
    assert_eq!(d.cosmic_time_s, sim.current_time_s().unwrap());
    assert_eq!(d.event_total, sim.events().len());
    assert_eq!(d.current_dt_s, sim.last_dt_s());
    assert_eq!(d.softening_breach_steps, sim.softening_breach_steps());
    assert!(
        d.event_counts
            .keys()
            .all(|k| sim.events().event_counts_by_kind().contains_key(k))
    );
    // Registered models are reported with their declared domains.
    let d2 = {
        let mut registry = ModelRegistry::baseline(false);
        registry.register(ModelSpec {
            label: ModelLabel {
                kind: ModelKind::EmpiricalFit,
                name: "demo_stellar_tracks".to_owned(),
            },
            max_step_s: 100.0,
            valid_until_s: Some(1.0e30),
            domain_note: "demo".to_owned(),
        });
        sim.set_model_registry(registry);
        sim.universe_diagnostics()
    };
    assert!(
        d2.active_models
            .iter()
            .any(|m| m.label.name == "demo_stellar_tracks" && m.valid_until_s == Some(1.0e30))
    );
    // Kepler run at step 3: no warnings expected.
    assert!(d.warnings.is_empty(), "warnings: {:?}", d.warnings);
}
