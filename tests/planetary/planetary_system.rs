//! Phase 8 planetary-formation pins (p8a–p8h) — ROADMAP M12 acceptance gate.
//!
//! Acceptance criteria mapped: disk metallicity → solid budget (p8b),
//! orbital stability screening (p8e), host-star luminosity evolution feeds
//! equilibrium temperature (p8f), energy/mass bounds (p8g), condition-
//! triggered `PlanetFormed` events (p8d).

use cosmogenesis_core::constants::GYR_S;
use cosmogenesis_core::metadata::ModelKind;
use cosmogenesis_engine::events::{EventContext, EventKind, EventLog, ModelLabel, ObjectRef};
use cosmogenesis_planetary::disk::mearth_kg;
use cosmogenesis_planetary::{
    DiskConfig, EscapeRegime, FormationConfig, Planet, PlanetKind, ProtoplanetaryDisk,
    check_hill_stability, critical_core_mass_check, energy_limited_escape_rate_kg_s,
    equilibrium_temperature_k, form_planetary_system, isolation_mass_mearth,
    jeans_escape_rate_kg_s, jeans_parameter, mutual_hill_radius_au, regime_for_lambda,
    surface_temperature_k,
};
use cosmogenesis_stars::SOLAR_METALLICITY_Z;
use cosmogenesis_stars::tracks::ms_luminosity_lsun;

fn solar_disk(age_s: f64) -> ProtoplanetaryDisk {
    ProtoplanetaryDisk::from_star(1.0, SOLAR_METALLICITY_Z, age_s, DiskConfig::default()).unwrap()
}

/// p8a: disk structure — MMSN normalization, Hayashi snow line, f_ice jump,
/// literature solid-mass anchors (Hayashi 1981).
#[test]
fn p8a_disk_structure_and_snow_line() {
    let disk = solar_disk(0.0);
    assert_eq!(disk.luminosity_lsun(), 1.0);
    assert!((disk.temperature_k(1.0) - 280.0).abs() < 1.0e-12);
    // Snow line where T = 170 K: a = (280/170)² ≈ 2.7076 AU.
    let a_snow = disk.snow_line_au();
    assert!((a_snow - (280.0_f64 / 170.0).powi(2)).abs() < 1.0e-12);
    assert!((disk.temperature_k(a_snow) - 170.0).abs() < 1.0e-9);
    assert_eq!(disk.sigma_gas_cgs(1.0), 1700.0);
    assert_eq!(disk.sigma_solid_cgs(1.0), 7.0);
    assert_eq!(disk.f_ice(1.0), 1.0);
    assert_eq!(disk.f_ice(a_snow + 1.0), 4.2);
    // Ice jump of exactly 4.2 across the snow line.
    let ratio = disk.sigma_solid_cgs(a_snow + 1.0e-9) / disk.sigma_solid_cgs(a_snow - 1.0e-9);
    assert!((ratio - 4.2).abs() < 1.0e-6);

    // Literature anchor: 3.3 M⊕ of solids inside 1 AU (Hayashi 1981).
    let m_in_1au = disk.solid_mass_mearth(0.0, 1.0);
    assert!(
        (m_in_1au - 3.3).abs() / 3.3 < 0.02,
        "solids inside 1 AU = {m_in_1au}"
    );
    // Within-10-AU solid budget (source quotes 25.5 M⊕ at a_snow = 3 AU;
    // ours uses the luminosity-derived 2.71 AU — documented band).
    let m10 = disk.solid_mass_mearth(0.0, 10.0);
    assert!(m10 > 22.0 && m10 < 30.0, "solids within 10 AU = {m10}");
}

/// M0-03 dimensional contract (non-zero-age host): the third `from_star`
/// argument is the host star age in SECONDS; the disk preserves it verbatim
/// and DERIVES the luminosity from (mass, Z, age) — a luminosity-in-age-slot
/// call would record an O(1) "age" instead of a real stellar age in seconds.
#[test]
fn m0_from_star_age_seconds_nonzero_host() {
    let zams = solar_disk(0.0);
    assert_eq!(zams.star_age_s, 0.0);
    let age_s = 4.5 * GYR_S; // ≈4.5 Gyr host
    let aged = solar_disk(age_s);
    assert_eq!(
        aged.star_age_s, age_s,
        "age argument must be preserved verbatim in seconds"
    );
    let derived = ms_luminosity_lsun(1.0, SOLAR_METALLICITY_Z, age_s).unwrap();
    assert!(
        (aged.luminosity_lsun() - derived).abs() < 1.0e-12,
        "luminosity must be derived from (mass, Z, age)"
    );
    assert!(
        (aged.luminosity_lsun() - zams.luminosity_lsun()).abs() > 1.0e-6,
        "the selected track model evolves luminosity with age"
    );
    assert!(
        age_s > 1.0e15,
        "sanity: a real stellar age in seconds is >> 1"
    );
}

/// p8b (ACCEPTANCE): disk metallicity controls the solid mass budget —
/// exactly linear in `Z`, while the gas budget is `Z`-independent.
#[test]
fn p8b_metallicity_controls_solid_budget() {
    let cfg = DiskConfig {
        disk_mass_frac: 2.0,
        ..DiskConfig::default()
    };
    let base = ProtoplanetaryDisk::from_star(1.0, SOLAR_METALLICITY_Z, 0.0, cfg).unwrap();
    let mut poor_cfg = cfg;
    poor_cfg.metallicity_z = 0.5 * SOLAR_METALLICITY_Z;
    let poor = ProtoplanetaryDisk::from_star(1.0, SOLAR_METALLICITY_Z, 0.0, poor_cfg).unwrap();
    let mut rich_cfg = cfg;
    rich_cfg.metallicity_z = 2.0 * SOLAR_METALLICITY_Z;
    let rich = ProtoplanetaryDisk::from_star(1.0, SOLAR_METALLICITY_Z, 0.0, rich_cfg).unwrap();

    let b = base.solid_mass_mearth(0.1, 30.0);
    let p = poor.solid_mass_mearth(0.1, 30.0);
    let r = rich.solid_mass_mearth(0.1, 30.0);
    assert!((b / p - 2.0).abs() < 1.0e-12, "halved Z must halve solids");
    assert!(
        (r / b - 2.0).abs() < 1.0e-12,
        "doubled Z must double solids"
    );
    // Gas is untouched by metallicity.
    assert_eq!(
        base.gas_mass_msun(0.1, 30.0).to_bits(),
        poor.gas_mass_msun(0.1, 30.0).to_bits()
    );
    assert_eq!(
        base.gas_mass_msun(0.1, 30.0).to_bits(),
        rich.gas_mass_msun(0.1, 30.0).to_bits()
    );
}

/// p8c: Kokubo & Ida (2000) isolation mass — normalization, `a³` scaling,
/// and the `f_ice^(3/2)` jump at the snow line.
#[test]
fn p8c_isolation_mass_law() {
    // Normalization: Σ = 10 g/cm², a = 1 AU, M* = 1 M⊙, β̃ = 10 → 0.16 M⊕.
    let m = isolation_mass_mearth(10.0, 1.0, 1.0, 10.0);
    assert!((m - 0.16).abs() < 1.0e-12);
    // ∝ a³.
    let m3 = isolation_mass_mearth(10.0, 3.0, 1.0, 10.0);
    assert!((m3 / m - 27.0).abs() < 1.0e-12);
    // Snow-line jump: (f_ice)^(3/2) = 4.2^1.5.
    let jump =
        isolation_mass_mearth(42.0, 5.0, 1.0, 10.0) / isolation_mass_mearth(10.0, 5.0, 1.0, 10.0);
    assert!((jump - 4.2_f64.powf(1.5)).abs() < 1.0e-12);
    // Hayashi (1985) gas-giant condition as data.
    assert!(critical_core_mass_check(15.0, 10.0, 1.0e5, 3.0e6));
    assert!(!critical_core_mass_check(5.0, 10.0, 1.0e5, 3.0e6));
    assert!(!critical_core_mass_check(15.0, 10.0, 5.0e7, 3.0e6));
}

/// p8d (ACCEPTANCE): formation outcome + condition-triggered `PlanetFormed`
/// events with full causal context (CORE_REQUIREMENTS §6).
#[test]
fn p8d_formation_outcome_and_planet_formed_events() {
    // A metal-rich massive disk forms gas giants beyond the snow line.
    let dcfg = DiskConfig {
        disk_mass_frac: 3.0,
        metallicity_z: 2.0 * SOLAR_METALLICITY_Z,
        ..DiskConfig::default()
    };
    let disk = ProtoplanetaryDisk::from_star(1.0, SOLAR_METALLICITY_Z, 0.0, dcfg).unwrap();
    let fcfg = FormationConfig::default();
    let out = form_planetary_system(&disk, &fcfg).unwrap();
    assert!(out.planets.len() >= 3, "system must have structure");
    // Solid mass ledger: never exceeds the available budget.
    assert!(out.solid_used_mearth <= out.solid_budget_mearth * (1.0 + 1.0e-12));
    assert!(out.solid_budget_mearth > 0.0);

    let giant = out
        .planets
        .iter()
        .find(|p| p.kind == PlanetKind::GasGiant)
        .expect("metal-rich 3x disk must form a gas giant beyond the snow line");
    assert!(giant.a_au > disk.snow_line_au());
    assert!(giant.gas_mearth > 0.0);
    assert!((giant.mass_mearth - (giant.solid_mearth + giant.gas_mearth)).abs() < 1.0e-12);

    // Every formed planet has exactly one condition trigger; record events.
    assert_eq!(out.triggers.len(), out.planets.len());
    let mut log = EventLog::default();
    let model = ModelLabel {
        kind: ModelKind::SemiAnalytic,
        name: "core_accretion_isolation_mass".to_string(),
    };
    for t in &out.triggers {
        log.record_with(
            7,
            1.0,
            Some(1.0e15),
            EventKind::PlanetFormed {
                planet_id: t.planet_id,
                mass_mearth: out.planets[t.planet_id as usize].mass_mearth,
                semi_major_axis_au: out.planets[t.planet_id as usize].a_au,
                pathway: t.pathway.to_string(),
            },
            EventContext::full(
                ObjectRef::Planet {
                    planet_id: t.planet_id,
                },
                "isolation_mass_reached".to_string(),
                model.clone(),
                Vec::new(),
            ),
        );
    }
    assert_eq!(log.events().len(), out.planets.len());
    // The giant's event carries the gas-accretion pathway.
    let giant_evts = log
        .events()
        .iter()
        .filter(|e| {
            matches!(
                &e.event,
                EventKind::PlanetFormed { pathway, .. } if pathway == "critical_core_gas_accretion"
            )
        })
        .count();
    assert!(giant_evts > 0);

    // No formation condition → no events (a nearly empty disk registers
    // nothing above 0.5 M⊕).
    let thin = DiskConfig {
        metallicity_z: 0.02 * SOLAR_METALLICITY_Z,
        disk_mass_frac: 0.05,
        ..DiskConfig::default()
    };
    let thin_disk = ProtoplanetaryDisk::from_star(1.0, SOLAR_METALLICITY_Z, 0.0, thin).unwrap();
    let fcfg2 = FormationConfig {
        min_solid_mearth: 0.5,
        ..FormationConfig::default()
    };
    let out2 = form_planetary_system(&thin_disk, &fcfg2).unwrap();
    assert!(out2.planets.is_empty() && out2.triggers.is_empty());
}

/// p8e (ACCEPTANCE): orbital stability screening works — the oligarchic
/// isolation-mass skeleton is Hill-stable, gas-giant envelopes (whose mass
/// grows *after* the spacing is set) are correctly flagged by the screen,
/// and a squeezed pair is flagged.
#[test]
fn p8e_hill_stability_screening() {
    let dcfg = DiskConfig {
        disk_mass_frac: 3.0,
        metallicity_z: 2.0 * SOLAR_METALLICITY_Z,
        ..DiskConfig::default()
    };
    let disk = ProtoplanetaryDisk::from_star(1.0, SOLAR_METALLICITY_Z, 0.0, dcfg).unwrap();
    let out = form_planetary_system(&disk, &FormationConfig::default()).unwrap();

    // (1) The isolation-mass skeleton (solid masses only) is Hill-stable
    // under β̃ = 10 spacing: equal-mass sep = 10/2^(1/3) ≈ 7.9 > 2√3.
    let skeleton: Vec<Planet> = out
        .planets
        .iter()
        .map(|p| Planet {
            mass_mearth: p.solid_mearth,
            gas_mearth: 0.0,
            ..p.clone()
        })
        .collect();
    let skel_report = check_hill_stability(&skeleton, 1.0).unwrap();
    assert!(
        skel_report.all_stable,
        "isolation-mass skeleton must be stable"
    );
    assert_eq!(skel_report.pairs.len(), out.planets.len().saturating_sub(1));
    for pair in &skel_report.pairs {
        assert!(pair.separation_in_mutual_hill > 3.46);
    }

    // (2) The full system (with envelopes) must be *screened*: at least one
    // giant-neighbour pair is flagged when envelopes dominate the mutual
    // Hill radius — the check's purpose is to catch exactly this.
    let report = check_hill_stability(&out.planets, 1.0).unwrap();
    assert_eq!(report.pairs.len(), out.planets.len().saturating_sub(1));
    if out.planets.iter().any(|p| p.kind == PlanetKind::GasGiant) {
        // Envelope mass grows after the spacing is set: at least one giant
        // pair must trip the screen (this is the check's purpose).
        assert!(
            report.pairs.iter().any(|q| !q.stable),
            "giant envelopes must trip the Hill screen"
        );
        for pair in &report.pairs {
            assert!(
                pair.separation_in_mutual_hill.is_finite() && pair.separation_in_mutual_hill > 0.0
            );
        }
    }

    // Squeezed pair: 10 M⊕ at 1.00 and 1.01 AU → below 2√3 → unstable.
    let squeezed = vec![
        Planet {
            id: 0,
            a_au: 1.0,
            mass_mearth: 10.0,
            solid_mearth: 10.0,
            gas_mearth: 0.0,
            isolation_mearth: 10.0,
            kind: PlanetKind::Rocky,
        },
        Planet {
            id: 1,
            a_au: 1.01,
            mass_mearth: 10.0,
            solid_mearth: 10.0,
            gas_mearth: 0.0,
            isolation_mearth: 10.0,
            kind: PlanetKind::Rocky,
        },
    ];
    let bad = check_hill_stability(&squeezed, 1.0).unwrap();
    assert!(!bad.all_stable);
    assert!(!bad.pairs[0].stable);
    // Mutual Hill sanity: two Earths at 1 and 2 AU around the Sun:
    // ((2 M⊕)/(3·332946 M⊕))^(1/3) · 1.5 AU ≈ 0.0189 AU.
    let r_h = mutual_hill_radius_au(1.0, 1.0, 2.0, 1.0, 1.0);
    assert!((r_h - 0.0189).abs() < 0.0001, "R_H = {r_h}");
}

/// p8f (ACCEPTANCE): host-star luminosity evolution (Phase 6 track law)
/// feeds equilibrium temperature and the snow line.
#[test]
fn p8f_luminosity_evolution_feeds_equilibrium_temperature() {
    // Gough-law anchors: L(0) = L_zams; the exact implementation contract
    // is L(u)/L_zams = 1.6/(1.6 − u), and the solar check L(4.57 Gyr) must
    // match the literature "30% fainter young Sun" to 0.1%.
    let l0 = ms_luminosity_lsun(1.0, SOLAR_METALLICITY_Z, 0.0).unwrap();
    assert!((l0 - 1.0).abs() < 1.0e-12);
    let l_now = ms_luminosity_lsun(1.0, SOLAR_METALLICITY_Z, 4.57 * GYR_S).unwrap();
    let u = 4.57 / 10.0;
    assert!(
        (l_now - 1.6 / (1.6 - u)).abs() < 1.0e-12,
        "law exact: {l_now}"
    );
    assert!(
        (l_now - 1.4).abs() < 1.0e-3,
        "solar anchor: L(4.57 Gyr) = {l_now}"
    );
    assert!(ms_luminosity_lsun(1.0, SOLAR_METALLICITY_Z, 10.1 * GYR_S).is_err());
    // Monotone brightening.
    let mut prev = 0.0;
    for i in 0..=5 {
        let l = ms_luminosity_lsun(1.0, SOLAR_METALLICITY_Z, (i as f64) * 0.2 * GYR_S).unwrap();
        assert!(l > prev);
        prev = l;
    }

    // T_eq: zero-albedo fast-rotator Earth at 1 AU ≈ 278.6 K (literature).
    let t_earth = equilibrium_temperature_k(1.0, 1.0, 0.0, 1.0).unwrap();
    assert!((t_earth - 278.6).abs() < 1.0, "T_eq = {t_earth}");
    // T_eq ∝ L^(1/4) exactly.
    let t_half = equilibrium_temperature_k(0.5, 1.0, 0.0, 1.0).unwrap();
    assert!((t_half / t_earth - 0.5_f64.powf(0.25)).abs() < 1.0e-12);

    // The same evolution moves the snow line: brighter star → snow line out.
    let young = solar_disk(0.0);
    let old = solar_disk(4.57 * GYR_S);
    assert!(old.snow_line_au() > young.snow_line_au());
    assert!((old.snow_line_au() / young.snow_line_au() - (l_now / l0).sqrt()).abs() < 1.0e-12);
    // ...and raises planet equilibrium temperature at fixed orbit.
    let t_y = equilibrium_temperature_k(young.luminosity_lsun(), 1.0, 0.3, 1.0).unwrap();
    let t_o = equilibrium_temperature_k(old.luminosity_lsun(), 1.0, 0.3, 1.0).unwrap();
    assert!(t_o > t_y);
}

/// p8g (ACCEPTANCE): energy/mass bounds of atmospheric escape.
#[test]
fn p8g_escape_energy_and_mass_bounds() {
    let m_earth = mearth_kg();
    let r_earth = 6.371e6;
    // Energy-limited: exactly linear in F_XUV, zero at zero flux.
    let r1 = energy_limited_escape_rate_kg_s(1.0, m_earth, r_earth, 0.15, 1.0).unwrap();
    let r2 = energy_limited_escape_rate_kg_s(2.0, m_earth, r_earth, 0.15, 1.0).unwrap();
    assert!((r2 / r1 - 2.0).abs() < 1.0e-12);
    assert_eq!(
        energy_limited_escape_rate_kg_s(0.0, m_earth, r_earth, 0.15, 1.0).unwrap(),
        0.0
    );
    // Energy bound: mechanical power of the loss ≤ ε × absorbed XUV power.
    let f = 30.0; // W/m² young-star XUV
    let rate = energy_limited_escape_rate_kg_s(f, m_earth, r_earth, 0.15, 1.0).unwrap();
    let mech_power =
        rate * cosmogenesis_core::constants::GRAVITATIONAL_CONSTANT_SI * m_earth / r_earth;
    let absorbed = 0.15 * std::f64::consts::PI * r_earth * r_earth * f;
    assert!(
        mech_power <= absorbed * (1.0 + 1.0e-12),
        "{mech_power} > {absorbed}"
    );
    // Mass bound over a 100 Myr episode: cumulative loss ≤ ε E/(GM/R).
    let t = 1.0e8 * 3.15576e7;
    let lost = rate * t;
    let e_budget = 0.15 * std::f64::consts::PI * r_earth.powi(2) * f * t;
    let max_mass =
        e_budget / (cosmogenesis_core::constants::GRAVITATIONAL_CONSTANT_SI * m_earth / r_earth);
    assert!(lost <= max_mass * (1.0 + 1.0e-12));
    assert!(lost.is_finite() && lost > 0.0);

    // Jeans: λ-regime thresholds exactly at 1.5 / 15.
    assert_eq!(regime_for_lambda(30.0), EscapeRegime::Bound);
    assert_eq!(regime_for_lambda(15.0), EscapeRegime::Bound);
    assert_eq!(regime_for_lambda(14.9), EscapeRegime::Active);
    assert_eq!(regime_for_lambda(1.5), EscapeRegime::Active);
    assert_eq!(regime_for_lambda(1.49), EscapeRegime::BlowOff);
    // λ = GMm/(kTR) is finite and positive for a warm Neptune.
    let lambda = jeans_parameter(0.05 * m_earth, 4.0 * r_earth, 2000.0, 1.67e-27);
    assert!(lambda.is_finite() && lambda > 0.0);
    // Escape flux dies exponentially with λ.
    let big_lambda = jeans_escape_rate_kg_s(1.0e15, 2000.0, 1.67e-27, 10.0 * m_earth, r_earth);
    let small_lambda = jeans_escape_rate_kg_s(1.0e15, 2000.0, 1.67e-27, 0.1 * m_earth, r_earth);
    assert!(small_lambda > big_lambda);
}

/// p8h: greenhouse surface temperature (diagnostic only — the crate makes
/// no habitability claim) and input validation.
#[test]
fn p8h_greenhouse_and_validation() {
    let t_eq = 278.6;
    let t0 = surface_temperature_k(t_eq, 0.0).unwrap();
    assert!((t0 - t_eq).abs() < 1.0e-12);
    let t9 = surface_temperature_k(t_eq, 0.75).unwrap();
    // (1−0.75)^(−1/4) = √2.
    assert!((t9 / t_eq - 2.0_f64.sqrt()).abs() < 1.0e-12);
    assert!(surface_temperature_k(t_eq, 1.0).is_err());
    assert!(surface_temperature_k(t_eq, -0.1).is_err());
    assert!(equilibrium_temperature_k(1.0, 1.0, 1.0, 1.0).is_err());
    assert!(equilibrium_temperature_k(1.0, 1.0, -0.1, 1.0).is_err());
    assert!(equilibrium_temperature_k(1.0, 1.0, 0.3, 2.0).is_err());
    assert!(equilibrium_temperature_k(-1.0, 1.0, 0.3, 1.0).is_err());
}
