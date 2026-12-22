//! s10 variance-model checks (Phase 1 milestone M-A2).
//!
//! 1. `s10_wired_tree_variance_matches_independent_eh98_quadrature`: the
//!    variance model wired into the Monte-Carlo EPS generator (realized-IC
//!    Eisenstein & Hu (1998), σ₈-normalized) is compared against an
//!    independent dense quadrature of the same transfer function — the
//!    residual is table interpolation error only.
//! 2. `s10_bbks_characterization_documented_deviation`: records why the
//!    BBKS shortcut was rejected — a measured 23 % shape deviation from
//!    EH98 near M ≈ 3×10¹⁰ M☉ (characterization pin; two deterministic
//!    models, stable across platforms).

use cosmogenesis_initial_conditions::transfer::{EisensteinHu98, TransferModel, tophat_window};
use cosmogenesis_storage::config::{InitialConditionsConfig, load_and_validate_config};
use cosmogenesis_structure::variance::{BbksParams, BbksVariance, MassVariance};

fn repo_config(name: &str) -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

/// Independent reference σ²(R) = (1/2π²) ∫ k² k^{n_s} T²(k) W²(kR) dk over a
/// dense trapezoid grid in ln k (deliberately a different quadrature grid
/// from the builder's fixed 4096-sample integral).
fn sigma_sq_eh98(t: &EisensteinHu98, model: TransferModel, r_mpc: f64, n_s: f64) -> f64 {
    let n = 16_384_usize;
    let ln_lo = (1.0e-5_f64).ln();
    let ln_hi = (1.0e3_f64).ln();
    let dln = (ln_hi - ln_lo) / n as f64;
    let mut total = 0.0;
    let mut prev = 0.0;
    for i in 0..=n {
        let ln_k = ln_lo + dln * i as f64;
        let k = ln_k.exp();
        let tr = t.evaluate_scalar(k, model);
        let w = k * k * (k.powf(n_s) * tr * tr) * tophat_window(k * r_mpc).powi(2) * k;
        if i > 0 {
            total += 0.5 * (prev + w) * dln;
        }
        prev = w;
    }
    total / (2.0 * std::f64::consts::PI * std::f64::consts::PI)
}

/// Mean matter density today in M☉/Mpc³ (ρ_c0 = 2.775e11 h² M☉/Mpc³).
fn rho_bar_msun_mpc3(omega_m: f64, h: f64) -> f64 {
    omega_m * 2.775e11 * h * h
}

fn planck16_parts() -> (
    cosmogenesis_cosmology::CosmologyParams,
    f64,
    f64,
    bool,
    TransferModel,
) {
    let cfg =
        load_and_validate_config(&repo_config("planck_lcdm_box.toml")).expect("planck16 config");
    let (n_s, sigma8, no_wiggle) = match &cfg.initial_conditions {
        Some(InitialConditionsConfig::GaussianZeldovich3D {
            n_s,
            sigma_8,
            no_wiggle,
            ..
        }) => (*n_s, *sigma_8, *no_wiggle),
        other => panic!("planck16 must declare gaussian_zeldovich_3d, got {other:?}"),
    };
    let model = if no_wiggle {
        TransferModel::EisensteinHu98NoWiggle
    } else {
        TransferModel::EisensteinHu98Bao
    };
    (cfg.cosmology, n_s, sigma8, no_wiggle, model)
}

#[test]
fn s10_wired_tree_variance_matches_independent_eh98_quadrature() {
    use cosmogenesis_structure::merger_tree::VarianceModel;
    use cosmogenesis_universe::CouplerConfig;

    let (cosmology, n_s, sigma8, no_wiggle, model) = planck16_parts();
    let omega_m = cosmology.omega_m().get();
    let omega_b = cosmology
        .omega_b()
        .expect("planck16 carries explicit omega_b (realized-IC path)")
        .get();
    let h = cosmology.h0().as_km_s_mpc() / 100.0;

    // The wired path: exactly what UniverseCoupler::new builds.
    let ccfg = CouplerConfig {
        omega_m,
        omega_lambda: cosmology.omega_lambda().get(),
        n_s,
        sigma8,
        no_wiggle,
        ..CouplerConfig::default()
    };
    let (id, model_wired) = ccfg
        .resolve_tree_variance(&cosmology)
        .expect("identity resolves");
    assert!(
        !id.used_reference_inputs,
        "planck16 must not fall back to reference inputs"
    );
    assert_eq!(id.omega_b, omega_b);
    assert_eq!(id.n_s, n_s);
    assert_eq!(id.sigma8, sigma8);
    assert_eq!(
        id.transfer_model,
        if no_wiggle {
            "eh98_no_wiggle"
        } else {
            "eh98_bao"
        }
    );

    let wired = match model_wired {
        VarianceModel::Tabulated(v) => v,
        other => panic!("wired model must be the EH98 tabulated variance, got {other:?}"),
    };

    // Independent quadrature of the same realized transfer model.
    let eh = EisensteinHu98::from_cosmology(&cosmology).expect("eh98 builds");
    let r8 = 8.0 / h;
    let s8_unnorm = sigma_sq_eh98(&eh, model, r8, n_s);
    assert!(s8_unnorm > 0.0);
    let amp = (sigma8 * sigma8) / s8_unnorm;
    let rho_bar = rho_bar_msun_mpc3(omega_m, h);

    // The wired table must reproduce σ₈ exactly at the pivot radius and the
    // independent shape to within table interpolation over 10^10…10^15 M☉.
    let mut max_dev = 0.0_f64;
    let mut max_at = 0.0_f64;
    for i in 0..=25 {
        let ln_m = (1.0e10_f64).ln() + (i as f64 / 25.0) * ((1.0e15_f64).ln() - (1.0e10_f64).ln());
        let m = ln_m.exp();
        let r_mpc = (3.0 * m / (4.0 * std::f64::consts::PI * rho_bar)).cbrt();
        let s_wired = wired.s_of_m(m);
        let s_exact = amp * sigma_sq_eh98(&eh, model, r_mpc, n_s);
        assert!(
            s_wired.is_finite() && s_exact.is_finite() && s_wired > 0.0 && s_exact > 0.0,
            "variances must be positive at M = {m}"
        );
        let dev = (s_wired / s_exact - 1.0).abs();
        if dev > max_dev {
            max_dev = dev;
            max_at = m;
        }
    }
    eprintln!("s10 wired-vs-independent: max rel dev = {max_dev:.6} at M = {max_at:.3e} M_sun");
    // Interpolation-level agreement on a 256-point log-M table (measured on
    // first execution; tightened from the 10% provisional).
    const MAX_INTERP_DEVIATION: f64 = 0.01;
    assert!(
        max_dev < MAX_INTERP_DEVIATION,
        "wired EH98 variance deviates {max_dev:.6} from the independent quadrature at M = {max_at:.3e}"
    );
}

/// Characterization record: BBKS (with Sugiyama shape) vs the realized EH98
/// variance — the measured reason the BBKS shortcut was rejected in M-A2.
/// Two fully deterministic models; the band documents the first-execution
/// measurement (0.2297 at M = 3.16e10 M☉) with modest headroom.
#[test]
fn s10_bbks_characterization_documented_deviation() {
    let (cosmology, n_s, sigma8, _no_wiggle, model) = planck16_parts();
    let omega_m = cosmology.omega_m().get();
    let omega_b = cosmology.omega_b().unwrap().get();
    let h = cosmology.h0().as_km_s_mpc() / 100.0;

    let bbks = BbksVariance::new(BbksParams {
        omega_m,
        omega_b,
        h,
        n_s,
        sigma8,
    })
    .expect("bbks builds");
    let eh = EisensteinHu98::from_cosmology(&cosmology).expect("eh98 builds");
    let r8 = 8.0 / h;
    let amp = (sigma8 * sigma8) / sigma_sq_eh98(&eh, model, r8, n_s);
    let rho_bar = rho_bar_msun_mpc3(omega_m, h);

    let mut max_dev = 0.0_f64;
    let mut max_at = 0.0_f64;
    for i in 0..=25 {
        let ln_m = (3.162_277_660_168_379_5e10_f64).ln()
            + (i as f64 / 25.0)
                * ((3.162_277_660_168_379_5e15_f64).ln() - (3.162_277_660_168_379_5e10_f64).ln());
        let m = ln_m.exp();
        let r_mpc = (3.0 * m / (4.0 * std::f64::consts::PI * rho_bar)).cbrt();
        let s_bbks = bbks.s_of_m(m);
        let s_eh98 = amp * sigma_sq_eh98(&eh, model, r_mpc, n_s);
        let dev = (s_bbks / s_eh98 - 1.0).abs();
        if dev > max_dev {
            max_dev = dev;
            max_at = m;
        }
    }
    eprintln!(
        "s10 BBKS-vs-EH98 characterization: max |S_BBKS/S_EH98 - 1| = {max_dev:.4} at M = {max_at:.3e} M_sun"
    );
    const BBKS_CHARACTERIZED_BAND: f64 = 0.25;
    assert!(
        max_dev < BBKS_CHARACTERIZED_BAND,
        "BBKS deviation {max_dev:.4} at M = {max_at:.3e} outside the characterized band"
    );
}

/// Manual timing probe (P14 performance validation for this module; not a
/// correctness gate). Run:
/// `cargo test -p cosmogenesis-cli --test variance_model --release -- --ignored --nocapture`.
#[test]
#[ignore]
fn timing_tree_variance_build_and_lookup() {
    use cosmogenesis_structure::merger_tree::VarianceModel;
    use cosmogenesis_universe::CouplerConfig;

    let (cosmology, n_s, sigma8, no_wiggle, _) = planck16_parts();
    let ccfg = CouplerConfig {
        omega_m: cosmology.omega_m().get(),
        omega_lambda: cosmology.omega_lambda().get(),
        n_s,
        sigma8,
        no_wiggle,
        ..CouplerConfig::default()
    };
    let t0 = std::time::Instant::now();
    let (_id, model) = ccfg.resolve_tree_variance(&cosmology).unwrap();
    let build = t0.elapsed();
    let VarianceModel::Tabulated(v) = model else {
        panic!("expected tabulated model")
    };
    let t1 = std::time::Instant::now();
    let mut acc = 0.0;
    for i in 0..1_000_000_u64 {
        acc += v.s_of_m(1.0e10 * (1.0 + (i % 997) as f64 * 1.0e-3));
    }
    let look = t1.elapsed();
    eprintln!(
        "tree variance build (256 M x 4096 k): {build:?}; 1e6 s_of_m lookups: {look:?} ({} ns/lookup), checksum {acc}",
        look.as_nanos() / 1_000_000
    );
}
