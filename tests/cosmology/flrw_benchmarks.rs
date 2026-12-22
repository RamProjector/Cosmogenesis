//! Integration tests covering Phase 1 FLRW validation benchmarks `C1–C11`
//! (see `docs/VALIDATION.md`).

use core::f64::consts::FRAC_PI_2;

use cosmogenesis_core::{
    CosmicTime, DensityParameter, HubbleRate, Redshift, ScaleFactor, TimeDelta,
    constants::SPEED_OF_LIGHT_M_S,
};
use cosmogenesis_cosmology::{
    CosmologyConfig, CosmologyError, CosmologyParams, DEFAULT_CLOSURE_TOLERANCE, comoving_distance,
    cosmic_age, density_parameters_at, elapsed_time, hubble_rate, lookback_time,
    matter_lambda_equality, matter_radiation_equality, redshift, scale_factor,
    scale_factor_after_elapsed, scale_factor_at_time,
};

fn assert_rel_close(label: &str, actual: f64, expected: f64, rel_tol: f64) {
    let diff = (actual - expected).abs();
    let scale = expected.abs().max(f64::MIN_POSITIVE);
    let rel = diff / scale;
    assert!(
        rel <= rel_tol,
        "{label}: actual={actual:.16e}, expected={expected:.16e}, rel_err={rel:.3e} > {rel_tol:.3e}"
    );
}

#[test]
fn c1_scale_factor_and_redshift_invertibility() {
    assert_eq!(
        redshift::from_scale_factor(ScaleFactor::PRESENT).unwrap(),
        Redshift::PRESENT
    );
    assert_eq!(
        scale_factor::from_redshift(Redshift::PRESENT).unwrap(),
        ScaleFactor::PRESENT
    );

    for &av in &[1e-8, 1e-4, 1e-2, 0.1, 0.5, 0.999_999, 1.0, 1.5, 10.0, 100.0] {
        let a = ScaleFactor::new(av).unwrap();
        let z = redshift::from_scale_factor(a).unwrap();
        let back = scale_factor::from_redshift(z).unwrap();
        assert_rel_close(&format!("a={av}"), back.get(), av, 1e-13);
    }
}

#[test]
fn c2_friedmann_identity_and_omega_sum() {
    let p = CosmologyParams::planck_2018_flat_reference().unwrap();
    let h_now = hubble_rate(&p, ScaleFactor::PRESENT).unwrap();
    assert_rel_close(
        "H(1)=H0",
        h_now.as_inv_seconds(),
        p.h0().as_inv_seconds(),
        1e-13,
    );

    for &av in &[1e-10, 1e-4, 1e-2, 0.25, 1.0, 2.5, 100.0] {
        let a = ScaleFactor::new(av).unwrap();
        let omegas = density_parameters_at(&p, a).unwrap();
        assert_rel_close(&format!("sum Omega(a={av})"), omegas.sum(), 1.0, 1e-13);
    }
}

#[test]
fn c3_radiation_dominated_exact() {
    let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();
    let p = CosmologyParams::radiation_only(h0).unwrap();
    let h0_s = h0.as_inv_seconds();

    for &av in &[1e-6, 1e-3, 0.1, 1.0, 3.0] {
        let a = ScaleFactor::new(av).unwrap();
        let h = hubble_rate(&p, a).unwrap().as_inv_seconds();
        assert_rel_close(&format!("H_rad(a={av})"), h, h0_s / (av * av), 1e-13);

        let t = cosmic_age(&p, a).unwrap().as_seconds();
        let expected_t = (av * av) / (2.0 * h0_s);
        assert_rel_close(&format!("t_rad(a={av})"), t, expected_t, 1e-10);

        let a_back = scale_factor_at_time(&p, CosmicTime::non_negative(expected_t).unwrap())
            .unwrap()
            .get();
        assert_rel_close(&format!("a_rad(t) at a={av}"), a_back, av, 1e-10);
    }
}

#[test]
fn c4_einstein_de_sitter_exact() {
    let h0 = HubbleRate::positive_km_s_mpc(67.4).unwrap();
    let p = CosmologyParams::einstein_de_sitter(h0).unwrap();
    let h0_s = h0.as_inv_seconds();

    for &av in &[1e-6, 1e-3, 0.2, 1.0, 4.0] {
        let a = ScaleFactor::new(av).unwrap();
        let t = cosmic_age(&p, a).unwrap().as_seconds();
        let expected_t = (2.0 / (3.0 * h0_s)) * av.powf(1.5);
        assert_rel_close(&format!("t_EdS(a={av})"), t, expected_t, 1e-10);
    }

    for &zv in &[0.01, 0.5, 1.0, 5.0, 100.0] {
        let z = Redshift::new(zv).unwrap();
        let chi = comoving_distance(&p, z).unwrap().as_meters();
        let expected_chi = (2.0 * SPEED_OF_LIGHT_M_S / h0_s) * (1.0 - (1.0 + zv).powf(-0.5));
        assert_rel_close(&format!("chi_EdS(z={zv})"), chi, expected_chi, 1e-10);
    }
}

#[test]
fn c5_flat_lambda_matter_exact() {
    let h0 = HubbleRate::positive_km_s_mpc(67.4).unwrap();
    let om = 0.315;
    let ol = 1.0 - om;
    let p = CosmologyParams::flat_lambda_matter(h0, om).unwrap();
    let h0_s = h0.as_inv_seconds();

    for &av in &[1e-6, 1e-3, 0.1, 0.5, 1.0, 2.0, 10.0] {
        let a = ScaleFactor::new(av).unwrap();
        let t = cosmic_age(&p, a).unwrap().as_seconds();
        let expected_t =
            (2.0 / (3.0 * h0_s * ol.sqrt())) * ((ol / om).sqrt() * av.powf(1.5)).asinh();
        assert_rel_close(&format!("t_flat_Lm(a={av})"), t, expected_t, 1e-10);
    }
}

#[test]
fn c6_de_sitter_exact() {
    let h0 = HubbleRate::positive_km_s_mpc(72.0).unwrap();
    let p = CosmologyParams::de_sitter(h0).unwrap();
    let h0_s = h0.as_inv_seconds();

    assert!(matches!(
        cosmic_age(&p, ScaleFactor::PRESENT),
        Err(CosmologyError::NoFiniteBigBang)
    ));

    let a1 = ScaleFactor::new(0.1).unwrap();
    let a2 = ScaleFactor::new(5.0).unwrap();
    let dt = elapsed_time(&p, a1, a2).unwrap();
    let expected = (5.0_f64 / 0.1).ln() / h0_s;
    assert_rel_close("dt_dS", dt.as_seconds(), expected, 1e-12);

    let a_back = scale_factor_after_elapsed(&p, a1, dt).unwrap();
    assert_rel_close("a_after_dt_dS", a_back.get(), 5.0, 1e-12);

    let a_rev = scale_factor_after_elapsed(&p, a2, dt.negated()).unwrap();
    assert_rel_close("a_before_dt_dS", a_rev.get(), 0.1, 1e-12);
}

#[test]
fn c7_milne_and_closed_matter_exact() {
    let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();
    let h0_s = h0.as_inv_seconds();
    let milne = CosmologyParams::milne(h0).unwrap();

    for &av in &[1e-6, 0.05, 1.0, 3.0] {
        let a = ScaleFactor::new(av).unwrap();
        let t = cosmic_age(&milne, a).unwrap().as_seconds();
        assert_rel_close(&format!("t_Milne(a={av})"), t, av / h0_s, 1e-10);
    }
    let z = Redshift::new(2.0).unwrap();
    let chi = comoving_distance(&milne, z).unwrap().as_meters();
    assert_rel_close(
        "chi_Milne(z=2)",
        chi,
        (SPEED_OF_LIGHT_M_S / h0_s) * 3.0_f64.ln(),
        1e-10,
    );

    // Closed matter-only universe: Ω_m = 2, Ω_k = -1, turnaround at a = 2.
    // Parametric solution: a = 1 - cos(theta), t = (theta - sin(theta)) / H_0.
    // At a = 1 -> theta = pi/2 -> t = (pi/2 - 1) / H_0.
    let closed = CosmologyParams::new(
        h0,
        DensityParameter::ZERO,
        DensityParameter::non_negative(2.0).unwrap(),
        DensityParameter::new(-1.0).unwrap(),
        DensityParameter::ZERO,
        DEFAULT_CLOSURE_TOLERANCE,
    )
    .unwrap();
    let t_closed = cosmic_age(&closed, ScaleFactor::PRESENT)
        .unwrap()
        .as_seconds();
    assert_rel_close("t_closed(a=1)", t_closed, (FRAC_PI_2 - 1.0) / h0_s, 1e-10);
    assert!(cosmic_age(&closed, ScaleFactor::new(2.05).unwrap()).is_err());

    // Inversion on the valid expanding branch strictly before turnaround (a = 1.8 < 2.0).
    let t_18 = cosmic_age(&closed, ScaleFactor::new(1.8).unwrap()).unwrap();
    let a_18 = scale_factor_at_time(&closed, t_18).unwrap();
    assert_rel_close("a_closed(t(1.8))", a_18.get(), 1.8, 1e-10);
    // Past turnaround (t_turn = pi / H_0) must be rejected cleanly.
    let t_past = CosmicTime::non_negative((core::f64::consts::PI + 0.1) / h0_s).unwrap();
    let res = scale_factor_at_time(&closed, t_past);
    assert!(
        matches!(res, Err(CosmologyError::TimeInversionOutOfRange { .. })),
        "expected TimeInversionOutOfRange, got {res:?}"
    );
}

#[test]
fn c8_equality_epochs() {
    let p = CosmologyParams::planck_2018_flat_reference().unwrap();
    let a_eq = matter_radiation_equality(&p).unwrap().unwrap().get();
    assert_rel_close("a_eq", a_eq, p.omega_r().get() / p.omega_m().get(), 1e-13);

    let a_ml = matter_lambda_equality(&p).unwrap().unwrap().get();
    assert_rel_close(
        "a_mL",
        a_ml,
        (p.omega_m().get() / p.omega_lambda().get()).cbrt(),
        1e-13,
    );

    let eds = CosmologyParams::einstein_de_sitter(p.h0()).unwrap();
    assert!(matter_radiation_equality(&eds).unwrap().is_none());
    assert!(matter_lambda_equality(&eds).unwrap().is_none());
}

#[test]
fn c9_inverse_scale_factor_and_lookback_consistency() {
    let p = CosmologyParams::planck_2018_flat_reference().unwrap();
    let age_now = cosmic_age(&p, ScaleFactor::PRESENT).unwrap().as_seconds();

    for &av in &[1e-6, 1e-4, 1e-3, 0.01, 0.1, 0.5, 1.0, 1.5, 2.0] {
        let a = ScaleFactor::new(av).unwrap();
        let t = cosmic_age(&p, a).unwrap();
        let a_back = scale_factor_at_time(&p, t).unwrap();
        assert_rel_close(&format!("a(t(a)) at a={av}"), a_back.get(), av, 1e-10);

        let z = redshift::from_scale_factor(a).unwrap();
        let lb = lookback_time(&p, z).unwrap().as_seconds();
        assert_rel_close(
            &format!("t(a) + lb(z) == t0 at a={av}"),
            t.as_seconds() + lb,
            age_now,
            1e-11,
        );
    }

    // Exercise scale_factor_after_elapsed on LCDM across an epoch transition.
    let a_init = ScaleFactor::new(0.02).unwrap();
    let dt = TimeDelta::from_gyr(5.0).unwrap();
    let a_next = scale_factor_after_elapsed(&p, a_init, dt).unwrap();
    let dt_back = elapsed_time(&p, a_init, a_next).unwrap();
    assert_rel_close(
        "elapsed round-trip",
        dt_back.as_seconds(),
        dt.as_seconds(),
        1e-10,
    );
}

#[test]
fn c10_planck_2018_reference_age() {
    let p = CosmologyParams::planck_2018_flat_reference().unwrap();
    let age_gyr = cosmic_age(&p, ScaleFactor::PRESENT).unwrap().as_gyr();
    // Planck 2018 Table 2 (TT,TE,EE+lowE+lensing, with Sigma m_nu = 0.06 eV):
    // 13.797 ± 0.023 Gyr. Massless-neutrino approximation yields ~13.7907 Gyr.
    assert!(
        (age_gyr - 13.797).abs() < 0.05,
        "computed age_gyr = {age_gyr:.6} Gyr (Planck 2018 ref: 13.797 ± 0.023 Gyr)"
    );
    assert_rel_close("planck_massless_age", age_gyr, 13.790_687, 1e-5);
}

#[test]
fn c11_invalid_parameters_and_bounce_rejected() {
    let make_cfg = |h0, om, or, ok, ol| CosmologyConfig {
        h0_km_s_mpc: h0,
        omega_m: om,
        omega_b: None,
        omega_c: None,
        omega_r: Some(or),
        omega_lambda: ol,
        omega_k: ok,
        t_cmb_0_k: None,
        n_eff: None,
        closure_tolerance: None,
    };

    assert!(make_cfg(0.0, 0.3, 0.0, 0.0, 0.7).validate().is_err());
    assert!(make_cfg(-67.4, 0.3, 0.0, 0.0, 0.7).validate().is_err());
    assert!(make_cfg(f64::NAN, 0.3, 0.0, 0.0, 0.7).validate().is_err());
    assert!(
        make_cfg(f64::INFINITY, 0.3, 0.0, 0.0, 0.7)
            .validate()
            .is_err()
    );
    assert!(make_cfg(67.4, -0.1, 0.0, 0.0, 1.1).validate().is_err());
    assert!(make_cfg(67.4, 0.3, -1e-4, 0.0, 0.7001).validate().is_err());
    assert!(make_cfg(67.4, 0.3, 0.0, 0.0, 0.71).validate().is_err());

    // Bouncing closed cosmology has valid local closure at a = 1,
    // but cosmic_age must reject the E(a)^2 <= 0 gap in (0, 1).
    let bounce = make_cfg(70.0, 0.01, 0.0, -1.01, 2.0).validate().unwrap();
    assert!(matches!(
        cosmic_age(&bounce, ScaleFactor::PRESENT),
        Err(CosmologyError::InvalidExpansionRegime { .. })
    ));

    // Negative and zero cosmic time inversion rejected.
    let eds = CosmologyParams::einstein_de_sitter(bounce.h0()).unwrap();
    assert!(scale_factor_at_time(&eds, CosmicTime::ZERO).is_err());
    assert!(scale_factor_at_time(&eds, CosmicTime::from_seconds(-1.0).unwrap()).is_err());

    // Extreme tolerance rejected.
    let mut bad_tol = make_cfg(67.4, 0.3, 0.0, 0.0, 0.7);
    bad_tol.closure_tolerance = Some(0.5);
    assert!(bad_tol.validate().is_err());

    // Unknown TOML/JSON field rejected.
    let json_unknown =
        r#"{"h0_km_s_mpc":70,"omega_m":1,"omega_r":0,"omega_lambda":0,"omega_k":0,"bogus":1}"#;
    assert!(serde_json::from_str::<CosmologyConfig>(json_unknown).is_err());
}
