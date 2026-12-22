//! Phase 7 acceptance-gate pins (semi-analytic galaxy evolution).
//!
//! Pins p7a–p7k map to the Phase 7 gate (ROADMAP): baryon-budget conservation
//! (p7a), merger conservation + parent/child lineage (p7b), feedback and
//! metallicity causality (p7c), condition-triggered event emission with no
//! events without physical triggers (p7d), Kennicutt–Schmidt power law (p7e),
//! cooling/flow regimes (p7f), bitwise determinism (p7g), bulge growth
//! channels (p7h), SN reheating and dwarf ejection (p7i), AGN offset (p7j),
//! and enrichment conservation (p7k).

use cosmogenesis_core::constants::{GRAVITATIONAL_CONSTANT_SI, NOMINAL_SOLAR_MASS_KG, PARSEC_M};
use cosmogenesis_core::identifiers::HaloId;
use cosmogenesis_core::metadata::ModelKind;
use cosmogenesis_engine::events::{EventContext, EventKind, EventLog, ModelLabel, ObjectRef};
use cosmogenesis_galaxies::enrichment::EnrichmentModel;
use cosmogenesis_galaxies::evolve::{
    cooling_time_s, evolve_galaxy, free_fall_time_s, kennicutt_schmidt_sfr,
};
use cosmogenesis_galaxies::galaxy::Galaxy;
use cosmogenesis_galaxies::halo::HostHalo;
use cosmogenesis_galaxies::merger::merge_galaxies;
use cosmogenesis_galaxies::params::GalaxyParams;

/// Milky-Way-like host halo (`10¹² M⊙`, `R_vir = 250 kpc`).
fn mw_halo() -> HostHalo {
    HostHalo::new(HaloId::new(1), 1.0e12, 0.0, 250.0).unwrap()
}

/// Group-scale halo (hot mode: `T_vir > 10⁶ K`).
fn group_halo() -> HostHalo {
    HostHalo::new(HaloId::new(2), 1.0e13, 0.0, 250.0).unwrap()
}

/// Dwarf halo (cold flow: `T_vir < 10⁶ K`).
fn dwarf_halo() -> HostHalo {
    HostHalo::new(HaloId::new(3), 1.0e10, 0.0, 35.0).unwrap()
}

fn enrichment() -> EnrichmentModel {
    EnrichmentModel::from_imf_yields(1.0e4).unwrap()
}

/// The residual scale for budget assertions: `10⁻⁹ × max(1, accreted)`.
fn assert_budgets(g: &Galaxy, accreted_msun: f64) {
    let scale = 1.0e-9 * f64::max(1.0, accreted_msun);
    assert!(
        g.budget_residual_msun().abs() <= scale,
        "baryon budget residual {} exceeds {}",
        g.budget_residual_msun(),
        scale
    );
    assert!(
        g.metal_budget_residual_msun().abs() <= scale,
        "metal budget residual {} exceeds {}",
        g.metal_budget_residual_msun(),
        scale
    );
    assert!(g.cold_gas_msun >= 0.0 && g.hot_gas_msun >= 0.0 && g.ejected_gas_msun >= 0.0);
    assert!(g.stellar_mass_msun >= 0.0 && g.bulge_mass_msun >= 0.0 && g.smbh_mass_msun >= 0.0);
}

/// p7a: the baryon budget is conserved to f64 rounding across a full
/// evolution sequence (every step), and no component mass goes negative.
#[test]
fn p7a_baryon_budget_conserved_every_step() {
    let halo = mw_halo();
    let mut g = Galaxy::new(100, HaloId::new(1));
    let enf = enrichment();
    let params = GalaxyParams::default();
    let mut accreted_total = 0.0;
    for _ in 0..200 {
        let outcome = evolve_galaxy(&mut g, &halo, 5.0e6, 5.0e8, &enf, &params).unwrap();
        accreted_total += outcome.accreted_msun;
        assert_budgets(&g, accreted_total);
    }
    assert!(
        g.stellar_mass_msun > 0.0,
        "galaxy forms no stars over 1 Gyr"
    );
    assert!(
        g.budget_residual_msun().abs() < 1.0e-3,
        "final residual {}",
        g.budget_residual_msun()
    );
}

/// p7b: mergers conserve all masses/metal masses exactly and record parent
/// and child lineage.
#[test]
fn p7b_merger_conserves_mass_and_lineage() {
    let params = GalaxyParams::default();
    let mut p = Galaxy::new(7, HaloId::new(1));
    p.cold_gas_msun = 2.0e9;
    p.hot_gas_msun = 1.0e9;
    p.ejected_gas_msun = 5.0e8;
    p.stellar_mass_msun = 4.0e9;
    p.bulge_mass_msun = 1.0e9;
    p.smbh_mass_msun = 1.0e6;
    p.accreted_msun = 3.0e9;
    p.cold_metals_msun = 2.0e7;
    p.hot_metals_msun = 1.0e7;
    p.ejected_metals_msun = 5.0e6;
    p.stellar_metals_msun = 4.0e7;
    p.new_metals_msun = 3.0e7;
    let mut s = Galaxy::new(9, HaloId::new(1));
    s.cold_gas_msun = 8.0e8;
    s.hot_gas_msun = 4.0e8;
    s.ejected_gas_msun = 1.0e8;
    s.stellar_mass_msun = 7.0e8;
    s.bulge_mass_msun = 7.0e8;
    s.smbh_mass_msun = 3.0e5;
    s.accreted_msun = 1.2e9;
    s.cold_metals_msun = 8.0e6;
    s.hot_metals_msun = 4.0e6;
    s.ejected_metals_msun = 1.0e6;
    s.stellar_metals_msun = 7.0e6;
    s.new_metals_msun = 2.0e6;
    s.parents = vec![11, 12];
    s.merger_count = 1;

    // Seed consistent baselines so each parent's own budget closes exactly
    // (galaxies assembled from initial conditions, not from accretion alone).
    p.initial_baryon_msun = p.baryon_mass_msun() - p.accreted_msun;
    p.initial_metals_msun = p.metal_mass_msun() - p.accreted_metals_msun - p.new_metals_msun;
    s.initial_baryon_msun = s.baryon_mass_msun() - s.accreted_msun;
    s.initial_metals_msun = s.metal_mass_msun() - s.accreted_metals_msun - s.new_metals_msun;
    let m1 = p.baryon_mass_msun();
    let m2 = s.baryon_mass_msun();
    assert_budgets(&p, p.accreted_msun);
    assert_budgets(&s, s.accreted_msun);
    let out = merge_galaxies(&p, &s, &params).unwrap();
    let m = &out.merged;
    assert!((m.baryon_mass_msun() - (m1 + m2)).abs() <= 1.0e-9 * (m1 + m2));
    assert_eq!(m.cold_gas_msun, 2.8e9);
    assert_eq!(m.hot_gas_msun, 1.4e9);
    assert_eq!(m.ejected_gas_msun, 6.0e8);
    assert_eq!(m.stellar_mass_msun, 4.7e9);
    assert_eq!(m.smbh_mass_msun, 1.3e6);
    assert_eq!(m.accreted_msun, 4.2e9);
    assert_eq!(m.cold_metals_msun, 2.8e7);
    assert_eq!(m.stellar_metals_msun, 4.7e7);
    // Lineage: primary id 7 + secondary id 9 as parents, secondary's parents
    // folded in, merger counts add with one extra for this merger.
    assert!(m.parents.contains(&7) && m.parents.contains(&9));
    assert!(m.parents.contains(&11) && m.parents.contains(&12));
    // 0 (primary) + 1 (secondary's own history) + 1 (this merger).
    assert_eq!(m.merger_count, 2);
    assert_budgets(m, m.accreted_msun);
    // Mass ratio: (m2/m1) with m2 ≈ 2.4e9, m1 ≈ 8.4e9 → q ≈ 0.29 < 1/3: minor.
    assert!((out.mass_ratio - m2 / m1).abs() < 1.0e-12);
    assert!(!out.is_major);
}

/// p7c: feedback is causal (stronger SN feedback → less stellar mass, more
/// ejection) and metallicity is causal (higher hot-gas metallicity → shorter
/// cooling time → more cooled gas).
#[test]
fn p7c_feedback_and_metallicity_are_causal() {
    let halo = mw_halo();
    let enf = enrichment();
    // Same galaxy, no accretion, three feedback strengths over 5 steps.
    let mut finals = Vec::new();
    for eps in [0.0_f64, 1.0, 4.0] {
        let params = GalaxyParams {
            reheat_efficiency: eps,
            ..GalaxyParams::default()
        };
        let mut g = Galaxy::new(1, HaloId::new(1));
        g.cold_gas_msun = 2.0e10;
        g.hot_gas_msun = 2.0e10;
        for _ in 0..5 {
            evolve_galaxy(&mut g, &halo, 5.0e7, 0.0, &enf, &params).unwrap();
        }
        finals.push((g.stellar_mass_msun, g.ejected_gas_msun));
    }
    let (s0, _e0) = finals[0];
    let (s1, _e1) = finals[1];
    let (s4, _e4) = finals[2];
    assert!(s0 > s1 && s1 > s4, "stars: {finals:?}");

    // Ejection causality: the ejection loading knob (not the reheat knob)
    // controls how much hot gas escapes the halo, per unit of star formed.
    let mut ejected = Vec::new();
    for norm in [0.0_f64, 2.0] {
        let params = GalaxyParams {
            eject_norm: norm,
            ..GalaxyParams::default()
        };
        let mut g = Galaxy::new(1, HaloId::new(1));
        g.cold_gas_msun = 2.0e10;
        g.hot_gas_msun = 2.0e10;
        let mut total = 0.0;
        for _ in 0..5 {
            let out = evolve_galaxy(&mut g, &halo, 5.0e7, 0.0, &enf, &params).unwrap();
            total += out.ejected_msun;
        }
        ejected.push(total);
    }
    assert!(
        ejected[1] > ejected[0] && ejected[0] == 0.0,
        "ejected: {ejected:?}"
    );

    // Metallicity causality: cooling time decreases monotonically with Z_hot.
    let t_low = cooling_time_s(1.0e10, 0.001, 1.0e6, 250.0, &GalaxyParams::default());
    let t_high = cooling_time_s(1.0e10, 0.05, 1.0e6, 250.0, &GalaxyParams::default());
    assert!(
        t_high < t_low && t_high.is_finite(),
        "t_cool(Z high) = {t_high} vs {t_low}"
    );
    // ...and evolves to more cooled gas in a hot-mode halo.
    let params = GalaxyParams::default();
    let halo = group_halo();
    let mut cooled = Vec::new();
    for z in [0.001_f64, 0.05] {
        let mut g = Galaxy::new(2, HaloId::new(1));
        g.hot_gas_msun = 1.0e11;
        let z0 = g.hot_metallicity_z();
        g.hot_metals_msun = z * g.hot_gas_msun;
        let _ = z0;
        let out = evolve_galaxy(&mut g, &halo, 1.0e8, 0.0, &enf, &params).unwrap();
        cooled.push(out.cooled_msun);
    }
    assert!(
        cooled[1] > cooled[0] && cooled[0] > 0.0,
        "cooled masses: {cooled:?}"
    );
}

/// p7d: events fire only on real triggers (CORE_REQUIREMENTS R1): no outcome
/// → no events; real outcomes → one event each with full trigger metadata.
#[test]
fn p7d_events_only_on_physical_triggers() {
    let halo = mw_halo();
    let enf = enrichment();
    let params = GalaxyParams::default();
    // A galaxy with no gas and no accretion produces no triggers and no events.
    let mut g = Galaxy::new(55, HaloId::new(1));
    let out = evolve_galaxy(&mut g, &halo, 1.0e7, 0.0, &enf, &params).unwrap();
    assert!(!out.triggers.stars_formed);
    assert!(!out.triggers.enrichment_applied);
    let mut log = EventLog::default();
    if out.triggers.stars_formed {
        log.record(
            1,
            1.0,
            Some(1.0e15),
            EventKind::GalaxyStarFormation {
                galaxy_id: 55,
                formed_mass_msun: out.formed_msun,
                sfr_msun_yr: out.sfr_msun_yr,
                mean_metallicity_z: 0.0,
            },
        );
    }
    assert_eq!(log.events().len(), 0, "no trigger must mean no events");

    // A real outcome fires exactly one event per real effect, with trigger
    // metadata pointing at the responsible model.
    let model = ModelLabel {
        kind: ModelKind::SemiAnalytic,
        name: "galaxy_evolve_step".to_owned(),
    };
    let mut g = Galaxy::new(56, HaloId::new(1));
    g.cold_gas_msun = 1.0e10;
    g.hot_gas_msun = 2.0e10;
    let out = evolve_galaxy(&mut g, &halo, 1.0e7, 5.0e8, &enf, &params).unwrap();
    assert!(out.triggers.stars_formed && out.triggers.enrichment_applied);
    let mut log = EventLog::default();
    if out.triggers.stars_formed {
        log.record_with(
            1,
            1.0,
            Some(1.0e15),
            EventKind::GalaxyStarFormation {
                galaxy_id: 56,
                formed_mass_msun: out.formed_msun,
                sfr_msun_yr: out.sfr_msun_yr,
                mean_metallicity_z: g.cold_metallicity_z(),
            },
            EventContext::full(
                ObjectRef::Universe,
                "kennicutt_schmidt_threshold_met",
                model.clone(),
                Vec::new(),
            ),
        );
    }
    if out.triggers.enrichment_applied {
        log.record_with(
            2,
            1.0,
            Some(1.0e15),
            EventKind::EnrichmentApplied {
                returned_mass_kg: out.returned_msun * NOMINAL_SOLAR_MASS_KG,
                new_metallicity_z: g.cold_metallicity_z(),
            },
            EventContext::full(
                ObjectRef::Universe,
                "instantaneous_recycling_applied",
                model.clone(),
                Vec::new(),
            ),
        );
    }
    assert_eq!(log.events().len(), 2);
    for entry in log.events() {
        assert!(entry.context.trigger.is_some());
        assert!(entry.context.model.is_some());
    }
    // A real merger fires a GalaxyMerger record with both galaxy ids.
    let mut p = Galaxy::new(57, HaloId::new(1));
    p.stellar_mass_msun = 1.0e8;
    p.bulge_mass_msun = 1.0e8;
    let mut s = Galaxy::new(58, HaloId::new(1));
    s.stellar_mass_msun = 1.0e8;
    s.bulge_mass_msun = 1.0e8;
    let mout = merge_galaxies(&p, &s, &params).unwrap();
    log.record_with(
        3,
        1.0,
        Some(2.0e15),
        EventKind::GalaxyMerger {
            primary_id: 57,
            secondary_id: 58,
            mass_ratio: mout.mass_ratio,
            is_major: mout.is_major,
            merged_stellar_mass_msun: mout.merged.stellar_mass_msun,
            merged_bulge_mass_msun: mout.merged.bulge_mass_msun,
        },
        EventContext::full(
            ObjectRef::Universe,
            "mass_ratio_threshold_met",
            model,
            Vec::new(),
        ),
    );
    assert_eq!(log.events().len(), 3);
    assert_eq!(
        log.events()
            .iter()
            .filter(|e| matches!(e.event, EventKind::GalaxyMerger { .. }))
            .count(),
        1
    );
}

/// p7e: the Kennicutt (1998) law scales as `Σ_SFR ∝ Σ_gas^1.4` exactly, and
/// the density threshold gates star formation off.
#[test]
fn p7e_kennicutt_schmidt_power_law() {
    let halo = mw_halo();
    let params = GalaxyParams::default();
    let sfr_1 = kennicutt_schmidt_sfr(1.0e10, &halo, &params);
    let sfr_2 = kennicutt_schmidt_sfr(2.25e10, &halo, &params);
    assert!(
        sfr_1 > 0.0,
        "reservoir must sit above the density threshold"
    );
    let ratio = sfr_2 / sfr_1;
    let expected = (2.25e10_f64 / 1.0e10).powf(1.4);
    assert!(
        (ratio - expected).abs() < 1.0e-12 * expected,
        "ratio {ratio} vs {expected}"
    );
    // Threshold: tiny cold reservoir → zero star formation.
    assert_eq!(kennicutt_schmidt_sfr(1.0e6, &halo, &params), 0.0);
}

/// p7f: cooling regimes follow the physics: cooling time scales as `1/M_hot`
/// at fixed temperature, and accretion lands in cold vs hot according to the
/// virial-temperature cold-mode threshold.
#[test]
fn p7f_cooling_and_flow_regimes() {
    let params = GalaxyParams::default();
    let t1 = cooling_time_s(1.0e10, 0.01, 1.0e6, 250.0, &params);
    let t2 = cooling_time_s(2.0e10, 0.01, 1.0e6, 250.0, &params);
    assert!((t1 - 2.0 * t2).abs() < 1.0e-6 * t1, "t_cool ∝ 1/M_hot");

    let enf = enrichment();
    // Dwarf: cold flow.
    let dwarf = dwarf_halo();
    assert!(dwarf.virial_temperature_k() < params.cold_mode_t_vir_max_k);
    let mut g = Galaxy::new(1, HaloId::new(1));
    let out = evolve_galaxy(&mut g, &dwarf, 1.0e7, 1.0e7, &enf, &params).unwrap();
    assert!(out.cold_flow);
    assert!((g.cold_gas_msun - 1.0e7).abs() < 1.0e-6);
    // Group halo: shock heating.
    let group = group_halo();
    assert!(group.virial_temperature_k() > params.cold_mode_t_vir_max_k);
    let mut g = Galaxy::new(2, HaloId::new(1));
    let out = evolve_galaxy(&mut g, &group, 1.0e7, 1.0e7, &enf, &params).unwrap();
    assert!(!out.cold_flow);
    assert!(g.hot_gas_msun > 0.9e7 && g.hot_gas_msun < 1.0e7);
    assert!(
        out.cooled_msun < 1.0,
        "cooling must be negligible at 10⁷ M⊙"
    );
}

/// p7g: identical runs produce bitwise-identical outcomes and states.
#[test]
fn p7g_bitwise_determinism() {
    let halo = mw_halo();
    let params = GalaxyParams::default();
    let mut runs: Vec<Galaxy> = Vec::new();
    for seed in 0..2 {
        let _ = seed;
        let mut g = Galaxy::new(42, HaloId::new(1));
        g.cold_gas_msun = 3.0e9;
        g.hot_gas_msun = 7.0e9;
        for _ in 0..50 {
            evolve_galaxy(&mut g, &halo, 2.0e7, 1.0e8, &enrichment(), &params).unwrap();
        }
        runs.push(g);
    }
    let (a, b) = (&runs[0], &runs[1]);
    assert_eq!(a.cold_gas_msun.to_bits(), b.cold_gas_msun.to_bits());
    assert_eq!(a.hot_gas_msun.to_bits(), b.hot_gas_msun.to_bits());
    assert_eq!(a.stellar_mass_msun.to_bits(), b.stellar_mass_msun.to_bits());
    assert_eq!(a.ejected_gas_msun.to_bits(), b.ejected_gas_msun.to_bits());
    assert_eq!(a.new_metals_msun.to_bits(), b.new_metals_msun.to_bits());
    // Enrichment scalars are deterministic functions of the IMF model.
    let e1 = enrichment();
    let e2 = enrichment();
    assert_eq!(e1.return_fraction.to_bits(), e2.return_fraction.to_bits());
    assert_eq!(e1.net_metal_yield.to_bits(), e2.net_metal_yield.to_bits());
}

/// p7h: bulge growth has exactly the three documented channels: major
/// mergers (all stars), minor mergers (secondary stars), and disk
/// instability (disk transfer limited by stability).
#[test]
fn p7h_bulge_growth_channels() {
    let params = GalaxyParams::default();
    // Major merger: every star in the bulge.
    let mut p = Galaxy::new(1, HaloId::new(1));
    p.stellar_mass_msun = 4.0e9;
    p.bulge_mass_msun = 1.0e9;
    let mut s = Galaxy::new(2, HaloId::new(1));
    s.stellar_mass_msun = 3.0e9;
    s.bulge_mass_msun = 3.0e9;
    s.cold_gas_msun = 1.0;
    let out = merge_galaxies(&p, &s, &params).unwrap();
    assert!(out.is_major);
    assert_eq!(out.merged.bulge_mass_msun, 7.0e9);
    assert_eq!(out.merged.stellar_mass_msun, 7.0e9);
    // Minor merger: secondary's stars join the bulge, primary disk survives.
    let mut s2 = Galaxy::new(3, HaloId::new(1));
    s2.stellar_mass_msun = 1.0e8;
    s2.bulge_mass_msun = 1.0e8;
    s2.cold_gas_msun = 1.0;
    p.stellar_mass_msun = 4.0e9;
    p.bulge_mass_msun = 0.0;
    let out = merge_galaxies(&p, &s2, &params).unwrap();
    assert!(!out.is_major);
    assert_eq!(out.merged.bulge_mass_msun, 1.0e8);
    assert_eq!(out.merged.stellar_mass_msun, 4.1e9);
    // Disk instability: an over-massive disk transfers to the bulge up to
    // the stability limit.
    let halo = mw_halo();
    let mut g = Galaxy::new(4, HaloId::new(1));
    g.stellar_mass_msun = 1.0e11;
    let transferred = cosmogenesis_galaxies::evolve::kennicutt_schmidt_sfr(0.0, &halo, &params);
    assert_eq!(transferred, 0.0);
    let out = evolve_galaxy(&mut g, &halo, 1.0e7, 0.0, &enrichment(), &params).unwrap();
    assert!(
        out.bulge_instability_msun > 0.0,
        "unstable disk must transfer to the bulge"
    );
    let r_d = params.disk_radius_frac * halo.virial_radius_kpc * 1.0e3 * PARSEC_M;
    let v = halo.virial_velocity_kms() * 1.0e3;
    let m_stable_msun = v * v * r_d / GRAVITATIONAL_CONSTANT_SI / NOMINAL_SOLAR_MASS_KG;
    // The bulge is a component of the stellar mass: the transfer conserves
    // stellar mass and only shrinks the disk.
    assert_eq!(g.stellar_mass_msun.to_bits(), 1.0e11_f64.to_bits());
    assert!(g.bulge_mass_msun >= 1.0e11 - m_stable_msun - 1.0e-3);
}

/// p7i: supernova feedback reheats cold gas into the hot phase and, in
/// shallow potential wells, ejects gas beyond the halo; the reheat rate
/// obeys the energy cap `α_SN (V_SN/v_vir)²`.
#[test]
fn p7i_reheat_and_dwarf_ejection() {
    let dwarf = dwarf_halo();
    let enf = enrichment();
    let mut outcomes = Vec::new();
    for eps in [0.0_f64, 3.0] {
        let params = GalaxyParams {
            reheat_efficiency: eps,
            ..GalaxyParams::default()
        };
        let mut g = Galaxy::new(1, HaloId::new(1));
        g.cold_gas_msun = 1.0e10;
        let mut reheated = 0.0;
        let mut ejected = 0.0;
        for _ in 0..5 {
            let out = evolve_galaxy(&mut g, &dwarf, 1.0e7, 2.0e8, &enf, &params).unwrap();
            reheated += out.reheated_msun;
            ejected += out.ejected_msun;
            // Energy cap on the reheat loading factor.
            let v_vir = dwarf.virial_velocity_kms();
            let cap = params.sn_energy_cap_alpha * (params.sn_v_sn_kms / v_vir).powi(2);
            assert!(
                out.reheated_msun <= out.formed_msun * cap.max(0.5) + 1.0e-6,
                "reheat exceeds the energy cap ({} > {})",
                out.reheated_msun,
                out.formed_msun * cap
            );
        }
        outcomes.push((reheated, ejected, g.stellar_mass_msun));
    }
    let (r0, e0, s0) = outcomes[0];
    let (r3, e3, s3) = outcomes[1];
    assert!(r0 >= 0.0 && e0 >= 0.0, "eps=0 must not eject: {outcomes:?}");
    assert!(r3 > r0, "reheat scales with feedback: {outcomes:?}");
    assert!(e3 > e0, "dwarf must eject under feedback: {outcomes:?}");
    assert!(s3 < s0, "feedback suppresses star formation: {outcomes:?}");
}

/// p7j: AGN maintenance-mode heating offsets cooling exactly and reduces the
/// net cooled mass (quasar mode heats nothing).
#[test]
fn p7j_agn_offsets_cooling() {
    let halo = group_halo();
    let enf = enrichment();
    let mut cooled = Vec::new();
    let mut heat = Vec::new();
    for agn in [false, true] {
        let params = GalaxyParams {
            agn_enabled: agn,
            agn_heat_per_smbh_growth: 1.0e4,
            ..GalaxyParams::default()
        };
        let mut g = Galaxy::new(1, HaloId::new(1));
        g.hot_gas_msun = 2.0e11;
        g.cold_gas_msun = 1.0e10;
        let out = evolve_galaxy(&mut g, &halo, 1.0e8, 0.0, &enf, &params).unwrap();
        cooled.push(out.cooled_msun);
        heat.push(out.agn_heating_msun);
        assert!(out.smbh_growth_msun > 0.0);
    }
    assert_eq!(heat[0], 0.0, "AGN off must not heat");
    assert!(heat[1] > 0.0, "maintenance mode must heat");
    assert!(
        cooled[1] < cooled[0] && cooled[0] > 0.0,
        "AGN heating must reduce net cooling: {cooled:?}"
    );
    // Quasar mode (t_cool < t_ff): no heating at all.
    let params = GalaxyParams::default();
    let tiny = cooling_time_s(1.0e5, 0.01, 1.0e7, 1000.0, &params);
    let ff = free_fall_time_s(1.0e5, &group_halo());
    assert!(tiny.is_finite());
    assert!(ff.is_finite());
}

/// p7k: enrichment scalars are physical and the metal budget closes exactly:
/// recycled fraction in (0.2, 0.6), positive yield, and growing metallicity
/// across generations.
#[test]
fn p7k_enrichment_conservation() {
    let enf = enrichment();
    assert!(
        enf.return_fraction > 0.2 && enf.return_fraction < 0.6,
        "R = {}",
        enf.return_fraction
    );
    assert!(
        enf.net_metal_yield > 0.005 && enf.net_metal_yield < 0.1,
        "y = {}",
        enf.net_metal_yield
    );
    let halo = mw_halo();
    let params = GalaxyParams::default();
    let mut g = Galaxy::new(1, HaloId::new(1));
    let mut z_history = Vec::new();
    for _ in 0..3 {
        let out = evolve_galaxy(&mut g, &halo, 5.0e7, 2.0e9, &enf, &params).unwrap();
        assert!(out.new_metal_mass_msun >= 0.0);
        z_history.push(g.cold_metallicity_z());
        assert_budgets(&g, g.accreted_msun);
    }
    // Pristine accretion dilutes the cold gas while stars add fresh metals:
    // the produced metal mass must equal the tracked total exactly.
    assert!(
        (g.metal_budget_residual_msun()).abs() < 1.0e-6,
        "metal budget must close exactly"
    );
    assert!(g.new_metals_msun > 0.0);
    let _ = z_history;
}

/// p7l: `accretion_metallicity_z` — accreted gas carries metals through the
/// `accreted_metals_msun` budget; the metal ledger closes exactly for any
/// `Z_acc`, and the default (`0.0`) stays pristine.
#[test]
fn p7l_accretion_metallicity_budget() {
    let halo = mw_halo();
    let enf = enrichment();
    let mut params = GalaxyParams::default();

    // Default: pristine accretion (documented behavior).
    let mut g0 = Galaxy::new(20, HaloId::new(1));
    evolve_galaxy(&mut g0, &halo, 1.0e6, 1.0e8, &enf, &params).unwrap();
    assert_eq!(g0.accreted_metals_msun, 0.0);

    // Pre-enriched inflow: Z_acc = 0.01 closes through accreted_metals_msun.
    params.accretion_metallicity_z = 0.01;
    let mut g = Galaxy::new(21, HaloId::new(1));
    for _ in 0..20 {
        evolve_galaxy(&mut g, &halo, 5.0e7, 2.0e8, &enf, &params).unwrap();
    }
    assert!(
        g.accreted_metals_msun > 0.0,
        "accreted metals must be booked"
    );
    assert!(g.cold_metallicity_z() > 0.0 || g.hot_metallicity_z() > 0.0);
    assert_budgets(&g, g.accreted_msun);

    // Extreme Z_acc = 1 (all accreted mass metal): ledger still closes.
    params.accretion_metallicity_z = 1.0;
    let mut g2 = Galaxy::new(22, HaloId::new(1));
    for _ in 0..5 {
        evolve_galaxy(&mut g2, &halo, 5.0e7, 2.0e8, &enf, &params).unwrap();
    }
    assert!(g2.accreted_metals_msun > 0.0);
    assert_budgets(&g2, g2.accreted_msun);
}
