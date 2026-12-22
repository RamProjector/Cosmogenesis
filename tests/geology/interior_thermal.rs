//! Phase 8 geology pins (p8g1–p8g6) — ROADMAP M13 acceptance gate:
//! energy/mass bounds of interior cooling, radiogenic heating, and
//! differentiation. Never makes habitability claims.

use cosmogenesis_core::constants::{GRAVITATIONAL_CONSTANT_SI, GYR_S};
use cosmogenesis_geology::{
    DENSITY_CORE_KG_M3, DENSITY_MANTLE_KG_M3, InteriorConfig, LayeredPlanet, RadiogenicModel,
    ThermalMaterial, ThermalState, differentiation_energy_j, evolve_thermal_step,
    luminosity_internal_w, radiogenic_heating_w, shell_binding_energy_j,
};

fn earth() -> LayeredPlanet {
    LayeredPlanet::new(5.972e24, InteriorConfig::default()).unwrap()
}

/// p8g1: layered mass-radius — uncompressed additive volumes; water raises
/// the radius; radius scales as `M^(1/3)` exactly.
#[test]
fn p8g1_mass_radius_layered() {
    let e = earth();
    // Closed form: V = 0.32M/8000 + 0.68M/4500.
    let m = 5.972e24;
    let v = 0.32 * m / DENSITY_CORE_KG_M3 + 0.68 * m / DENSITY_MANTLE_KG_M3;
    let r_expected = (3.0 * v / (4.0 * std::f64::consts::PI)).cbrt();
    assert!((e.radius_m() - r_expected).abs() / r_expected < 1.0e-12);
    // Uncompressed Earth lands near the real radius (compression ignored —
    // documented).
    assert!(
        e.radius_m() > 6.2e6 && e.radius_m() < 6.8e6,
        "R = {}",
        e.radius_m()
    );

    // Water layer (0.2) must inflate the radius at fixed mass.
    let cfg = InteriorConfig {
        core_mass_frac: 0.3,
        mantle_mass_frac: 0.5,
        water_mass_frac: 0.2,
    };
    cfg.validate().unwrap();
    let ocean = LayeredPlanet::new(m, cfg).unwrap();
    assert!(ocean.radius_m() > e.radius_m());
    assert!(ocean.bulk_density_kg_m3() < e.bulk_density_kg_m3());

    // Exact M^(1/3) scaling (uncompressed volumes are linear in mass).
    let big = LayeredPlanet::new(2.0 * m, InteriorConfig::default()).unwrap();
    assert!((big.radius_m() / e.radius_m() - 2.0_f64.cbrt()).abs() < 1.0e-12);
}

/// p8g2: central pressure scale `P_c ≈ 3GM²/(8πR⁴)` — Earth-like TPa band,
/// exact formula, `M²/R⁴` scaling.
#[test]
fn p8g2_central_pressure_scale() {
    let e = earth();
    let r = e.radius_m();
    let expected = 3.0 * GRAVITATIONAL_CONSTANT_SI * 5.972e24_f64.powi(2)
        / (8.0 * std::f64::consts::PI * r.powi(4));
    assert!((e.central_pressure_pa() - expected).abs() / expected < 1.0e-12);
    // Order-of-magnitude band for an Earth-mass body (documented estimate:
    // not a structure solve — real Earth P_c ≈ 360 GPa).
    let p_gpa = e.central_pressure_pa() / 1.0e9;
    assert!(p_gpa > 50.0 && p_gpa < 1000.0, "P_c = {p_gpa} GPa");
    // Self-similar scaling: R ∝ M^(1/3) → P_c ∝ M²/R⁴ = M^(2/3).
    let half = LayeredPlanet::new(2.986e24, InteriorConfig::default()).unwrap();
    let ratio = e.central_pressure_pa() / half.central_pressure_pa();
    assert!(
        (ratio - 2.0_f64.powf(2.0 / 3.0)).abs() < 1.0e-12,
        "M^(2/3) scaling: ratio = {ratio}"
    );
}

/// p8g3 (ACCEPTANCE: energy bounds): thermal ledger closes exactly —
/// `ΔU = (H − L)Δt`; pure cooling is monotone; surface = max(T_eq, T_int).
#[test]
fn p8g3_thermal_ledger_exact() {
    let e = earth();
    let model = RadiogenicModel::default();
    let mut state = ThermalState {
        internal_temp_k: 4000.0,
    };
    let cv = 1200.0;
    let dt = 1.0e6 * 3.15576e7; // 1 Myr
    let mut total_u = 0.0;
    let mut total_h = 0.0;
    let mut total_r = 0.0;
    for i in 0..100 {
        let t_before = state.internal_temp_k;
        let material = ThermalMaterial {
            cv_j_per_kg_k: cv,
            emissivity: 1.0e-9,
        };
        let rep = evolve_thermal_step(
            &e,
            &mut state,
            &model,
            &material,
            (i as f64) * 1.0e6 * 3.15576e7,
            dt,
            255.0,
        )
        .unwrap();
        // Ledger identity: the report's ΔU IS (H − L)Δt exactly.
        assert_eq!(rep.delta_u_j, rep.heating_j - rep.radiated_j);
        // Re-derived from the state change: rounding-bounded agreement.
        let rederived = cv * e.mass_kg * (rep.internal_temp_k - t_before);
        assert!(
            (rederived - rep.delta_u_j).abs() <= 1.0e-9 * rep.delta_u_j.abs().max(1.0),
            "re-derived ΔU mismatch"
        );
        total_u += rep.delta_u_j;
        total_h += rep.heating_j;
        total_r += rep.radiated_j;
        // Surface temperature is the diagnostic max.
        assert_eq!(rep.surface_temp_k, rep.internal_temp_k.max(255.0));
    }
    assert!((total_u - (total_h - total_r)).abs() / total_u.abs().max(1.0) < 1.0e-12);

    // Pure cooling (no heating): monotone decrease.
    let mut cold = ThermalState {
        internal_temp_k: 3000.0,
    };
    let inert = RadiogenicModel {
        present_heating_w_per_kg: 0.0,
        k40_frac: 1.0 / 3.0,
        u238_frac: 1.0 / 3.0,
        th232_frac: 1.0 / 3.0,
    };
    let mut t_prev = cold.internal_temp_k;
    for i in 0..10 {
        let material = ThermalMaterial {
            cv_j_per_kg_k: cv,
            emissivity: 1.0e-9,
        };
        let rep = evolve_thermal_step(
            &e,
            &mut cold,
            &inert,
            &material,
            (i as f64) * 1.0e8 * 3.15576e7,
            1.0e8 * 3.15576e7,
            2.7,
        )
        .unwrap();
        assert!(rep.internal_temp_k < t_prev);
        assert!(rep.internal_temp_k > 0.0);
        t_prev = rep.internal_temp_k;
    }
    // Internal luminosity: L = ε4πR²σT⁴ exactly.
    let l = luminosity_internal_w(r_earth_like(), 3000.0, 0.9);
    let l_expected = 0.9
        * 4.0
        * std::f64::consts::PI
        * r_earth_like().powi(2)
        * 5.670_374_419_184_429_4e-8
        * 3000.0_f64.powi(4);
    assert!((l - l_expected).abs() / l_expected < 1.0e-12);
}

fn r_earth_like() -> f64 {
    earth().radius_m()
}

/// p8g4 (ACCEPTANCE: energy bounds): radiogenic decay — isotope half-life
/// anchors exact; cumulative heat bounded by `H(0)·M·t`.
#[test]
fn p8g4_radiogenic_decay_bounds() {
    let k_only = RadiogenicModel {
        present_heating_w_per_kg: 1.0e-10,
        k40_frac: 1.0,
        u238_frac: 0.0,
        th232_frac: 0.0,
    };
    assert!((k_only.decay_factor(0.0) - 1.0).abs() < 1.0e-12);
    let half_k = k_only.decay_factor(1.248 * GYR_S);
    assert!((half_k - 0.5).abs() < 1.0e-12, "K-40 half-life: {half_k}");
    let u_only = RadiogenicModel {
        present_heating_w_per_kg: 1.0e-10,
        k40_frac: 0.0,
        u238_frac: 1.0,
        th232_frac: 0.0,
    };
    assert!((u_only.decay_factor(4.468 * GYR_S) - 0.5).abs() < 1.0e-12);
    let th_only = RadiogenicModel {
        present_heating_w_per_kg: 1.0e-10,
        k40_frac: 0.0,
        u238_frac: 0.0,
        th232_frac: 1.0,
    };
    assert!((th_only.decay_factor(14.05 * GYR_S) - 0.5).abs() < 1.0e-12);
    // Monotone decay.
    let model = RadiogenicModel::default();
    let mut prev = f64::INFINITY;
    for i in 0..=10 {
        let f = model.decay_factor((i as f64) * GYR_S);
        assert!(f < prev);
        prev = f;
    }
    // Mass/energy bound: total radiogenic heat over 14 Gyr ≤ H(0)·M·t.
    let m_sil = 5.972e24 * 0.9;
    let h0 = radiogenic_heating_w(&model, m_sil, 0.0);
    let mut total = 0.0;
    let dt = 0.1 * GYR_S;
    for i in 0..140 {
        total += radiogenic_heating_w(&model, m_sil, (i as f64) * dt) * dt;
    }
    let bound = h0 * 14.0 * GYR_S;
    assert!(total <= bound * (1.0 + 1.0e-12), "{total} > {bound}");
    assert!(total > 0.0);
}

/// p8g5 (ACCEPTANCE: energy bounds): differentiation energy — zero for a
/// homogeneous body, positive for layered ones, converges with shell count,
/// and the shell quadrature reproduces `−(3/5)GM²/R` for uniform density.
#[test]
fn p8g5_differentiation_energy() {
    // Homogeneous (single layer): mixed == separated → E = 0 exactly.
    let homo = InteriorConfig {
        core_mass_frac: 1.0,
        mantle_mass_frac: 0.0,
        water_mass_frac: 0.0,
    };
    let e0 = differentiation_energy_j(5.972e24, &homo, 400).unwrap();
    assert!(e0.abs() < 1.0e-6, "homogeneous E_diff = {e0}");

    // Earth-like layered: strictly positive (separating lowers U).
    let e = differentiation_energy_j(5.972e24, &InteriorConfig::default(), 1000).unwrap();
    assert!(e > 0.0, "E_diff must be positive");

    // Convergence: doubling the shells changes E by < 0.5%.
    let e2 = differentiation_energy_j(5.972e24, &InteriorConfig::default(), 2000).unwrap();
    assert!((e2 - e).abs() / e2 < 5.0e-3, "convergence: {e} vs {e2}");

    // Uniform-sphere quadrature check: U → −(3/5)GM²/R.
    let m = 5.972e24;
    let rho = 5515.0;
    let r = (3.0 * m / (4.0 * std::f64::consts::PI * rho)).cbrt();
    let profile = vec![rho; 2000];
    let u_num = shell_binding_energy_j(&profile, m, r).unwrap();
    let u_exact = -0.6 * GRAVITATIONAL_CONSTANT_SI * m * m / r;
    assert!(
        (u_num / u_exact - 1.0).abs() < 0.01,
        "shell quadrature: {} vs {}",
        u_num,
        u_exact
    );
}

/// p8g6 (ACCEPTANCE: mass bounds): layer masses sum exactly; all outputs
/// finite/positive over a long coupled run.
#[test]
fn p8g6_mass_bounds_and_finiteness() {
    let e = earth();
    let sum = e.core_mass_kg() + e.mantle_mass_kg() + e.water_mass_kg();
    assert_eq!(sum.to_bits(), e.mass_kg.to_bits());
    // Validation rejects mis-summed fractions and bad masses.
    assert!(LayeredPlanet::new(-1.0, InteriorConfig::default()).is_err());
    assert!(
        LayeredPlanet::new(
            1.0e24,
            InteriorConfig {
                core_mass_frac: 0.5,
                mantle_mass_frac: 0.4,
                water_mass_frac: 0.3,
            }
        )
        .is_err()
    );
    // Long coupled thermal run stays finite and positive.
    let model = RadiogenicModel::default();
    let mut state = ThermalState {
        internal_temp_k: 5000.0,
    };
    for i in 0..200 {
        let material = ThermalMaterial {
            cv_j_per_kg_k: 1200.0,
            emissivity: 1.0e-9,
        };
        let rep = evolve_thermal_step(
            &e,
            &mut state,
            &model,
            &material,
            (i as f64) * 5.0e7 * 3.15576e7,
            5.0e7 * 3.15576e7,
            255.0,
        )
        .unwrap();
        assert!(rep.internal_temp_k.is_finite() && rep.internal_temp_k > 0.0);
        assert!(rep.delta_u_j.is_finite());
        assert!(rep.heating_j.is_finite() && rep.radiated_j.is_finite());
    }
}
