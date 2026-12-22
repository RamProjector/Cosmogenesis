//! Stage D science pins (directive §27): resolution accounting, FoF
//! threshold stability, linear-growth validation, diagnostic controls,
//! conservation, and IC reproducibility. Assertions read the committed
//! real-run artifacts (`runs/structure_resolution/`) produced by
//! `reports/science/run_planck16.sh` and `run_resolution_batch.sh`.

use std::path::{Path, PathBuf};

use cosmogenesis_structure::resolution;

fn repo(rel: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
}

fn artifact(rel: &str) -> serde_json::Value {
    let raw = std::fs::read_to_string(repo(rel))
        .unwrap_or_else(|e| panic!("missing artifact {rel}: {e}"));
    serde_json::from_str(&raw).unwrap()
}

fn payload(v: &serde_json::Value) -> &serde_json::Value {
    v.get("payload").unwrap_or(v)
}

fn cli() -> &'static str {
    env!("CARGO_BIN_EXE_cosmogenesis")
}

/// s1: particle mass and resolution limits derive from the implementation's
/// own constants and match the audited reference table (Part III §3), and
/// membership floors are labeled as inclusion floors — never as "validated
/// halo resolution".
#[test]
fn s1_particle_mass_and_resolution_limits() {
    // planck_lcdm_box: Ωm=0.315, H0=67.4, L=100 Mpc, 16^3 / 32^3.
    let l = 100.0 * cosmogenesis_core::constants::MEGAPARSEC_M;
    let r16 = resolution::report(0.315, 67.4, l, 4096, 16, 0.3125 * l / 100.0, 0).unwrap();
    let r32 = resolution::report(0.315, 67.4, l, 32768, 32, 0.15625 * l / 100.0, 0).unwrap();
    // Directive's independent estimate: 9.7e12 Msun (16^3), 1.2e12 (32^3).
    assert!((r16.particle_mass_msun - 9.70e12).abs() / 9.70e12 < 0.01);
    assert!((r32.particle_mass_msun - 1.212e12).abs() / 1.212e12 < 0.01);
    // Cross-check against the run's own measured total mass.
    let rel = r16.cross_check_total_mass(7.896_898_635_652e46).unwrap();
    assert!(rel.abs() < 1.0e-12, "{rel:e}");
    // Membership floors (catalog-inclusion masses) at 20 particles.
    let floor =
        |r: &resolution::ResolutionReport, n: u64| r.membership_floor(n).unwrap().mass_floor_msun;
    assert!((floor(&r16, 20) - 1.94e14).abs() / 1.94e14 < 0.01);
    assert!((floor(&r32, 20) - 2.42e13).abs() / 2.42e13 < 0.01);
    // Audited spatial table: spacing = L/N_side, k_Nyq = pi/spacing.
    assert!(
        (r16.mean_spacing_m / cosmogenesis_core::constants::MEGAPARSEC_M - 6.25).abs() < 1.0e-12
    );
    assert!((r16.k_fundamental_mpc_inv - 0.062832).abs() < 1.0e-5);
    assert!((r16.particle_nyquist_mpc_inv - 0.502655).abs() < 1.0e-5);
    assert!((r32.particle_nyquist_mpc_inv - 1.005310).abs() < 1.0e-5);
    assert!((r16.nyquist_to_fundamental_ratio - 8.0).abs() < 1.0e-12);
    // Threshold semantics: a 1e12 Msun halo satisfies NO evaluated
    // membership threshold at either resolution (floors are 1e13+).
    assert_eq!(r16.thresholds_satisfied(1.0e12).unwrap(), Vec::<u64>::new());
    assert_eq!(r32.thresholds_satisfied(1.0e12).unwrap(), Vec::<u64>::new());
    // A 3e14 Msun halo satisfies the 10- and 20-particle thresholds at 16^3.
    assert_eq!(r16.thresholds_satisfied(3.0e14).unwrap(), vec![10, 20]);
}

/// s2: FoF catalogs are threshold-ordered with mass floors exactly at
/// `min_particles × m_p`, and carry their detection criteria (§15).
#[test]
fn s2_fof_threshold_stability_and_floors() {
    let mp16 = 9.693_5e12 * cosmogenesis_core::constants::NOMINAL_SOLAR_MASS_KG;
    let mut counts = Vec::new();
    for min in [10_u64, 20, 32, 50] {
        let v = artifact(&format!(
            "runs/structure_resolution/planck16/halos_b02_min{min}.json"
        ));
        let halos = payload(&v)["halos"].as_array().unwrap();
        counts.push(halos.len());
        for h in halos {
            let n = h["particle_count"].as_f64().unwrap() as u64;
            assert!(n >= min, "membership below threshold");
            let mass = h["mass_kg"].as_f64().unwrap();
            assert!(
                mass >= min as f64 * mp16 * (1.0 - 1.0e-6),
                "halo mass below the min-membership floor"
            );
        }
    }
    assert!(
        counts[0] >= counts[1] && counts[1] >= counts[2] && counts[2] >= counts[3],
        "counts must be non-increasing in the threshold: {counts:?}"
    );
    assert!(counts[0] > 0, "z=0 baseline forms group-scale halos");
}

/// s3: linear growth `P(k,a) ∝ D(a)^2` validated on the defensible linear
/// range with **raw band power only** and theory from the actual cosmological
/// background implementation (Part III §19 / Part IV §2).
///
/// Why raw power: the Poisson `V/N = 244.14 Mpc³` subtraction is invalid for
/// the displaced-lattice estimator (Part III: zero-control lattice floor is
/// 10⁻¹²–10⁻⁹ Mpc³, eleven orders below `V/N`). The matching zero-perturbation
/// control below (identical estimator: CIC `n_grid = 16`, 8 log bins, `sinc⁻⁴`
/// deconvolution, non-interlaced) bounds the discreteness floor at
/// `floor / signal < 1e-11` in the linear bins, so no floor correction is
/// numerically meaningful at the precision of this test and raw power is the
/// validated observable. The invalid Poisson-subtracted column is retained in
/// the artifacts only as evidence of the contradiction it creates (checked
/// below: it disagrees with `D(a)^2` at the ~8% level).
///
/// Uncertainty and realization limits (single 16³ realization): the compared
/// epochs share the same Fourier modes, so correlated cosmic variance largely
/// cancels in the per-bin ratios; the observed per-bin scatter about theory is
/// ±0.8% (k-dependent nonlinear correction) and the 3-bin mean deviates by
/// −0.03% (SEM ≈ 0.46% from the per-bin scatter). The linear range is capped
/// at `k ≤ 0.12 Mpc⁻¹`; beyond it the observed ratios deviate by 3–45%
/// (nonlinear growth) and are excluded. The control lattice is undisturbed, so
/// it does not exactly bound displaced-lattice aliasing; even a 10⁶× larger
/// floor would stay `<< 1%` of the linear-bin signal.
#[test]
fn s3_linear_growth_ratios_match_theory_on_resolved_scales() {
    use cosmogenesis_core::ScaleFactor;
    use cosmogenesis_cosmology::linear_growth;
    use cosmogenesis_storage::load_and_validate_config;

    let raw_bins = |z: &str| -> Vec<(f64, f64)> {
        let v = artifact(&format!(
            "runs/structure_resolution/planck16/pklog_{z}.json"
        ));
        payload(&v)["bins"]
            .as_array()
            .unwrap()
            .iter()
            .map(|b| {
                (
                    b["k_mean_mpc_inv"].as_f64().unwrap(),
                    b["power_raw_mpc3"].as_f64().unwrap(),
                )
            })
            .collect()
    };
    // Matching zero-perturbation control floor (same estimator and bins).
    let ctrl_doc = artifact("runs/structure_resolution/control_zero/pklog_z0_g16.json");
    let control = payload(&ctrl_doc);
    let floor: Vec<f64> = control["bins"]
        .as_array()
        .unwrap()
        .iter()
        .map(|b| b["power_raw_mpc3"].as_f64().unwrap())
        .collect();

    // Theory from the actual background implementation (not a hardcoded ratio).
    let cfg = load_and_validate_config(&repo("configs/planck_lcdm_box.toml")).unwrap();
    let growth = |z: f64| {
        linear_growth(&cfg.cosmology, ScaleFactor::new(1.0 / (1.0 + z)).unwrap())
            .unwrap()
            .d_norm
    };
    let theory = |z_early: f64, z_late: f64| (growth(z_late) / growth(z_early)).powi(2);
    let t21 = theory(2.0, 1.0);
    let t105 = theory(1.0, 0.5);
    let t205 = theory(2.0, 0.5);
    // Sanity-pin the background: D(a)^2 growth z=2->1 is ~2.115 for this
    // cosmology; a silent drift of the implementation must not pass here.
    assert!(
        (2.0..2.2).contains(&t21),
        "background growth impl sanity: theory ratio {t21} outside [2.0, 2.2]"
    );

    let (b2, b1, b05) = (raw_bins("z2"), raw_bins("z1"), raw_bins("z0.5"));
    let ctrl = &floor;
    // Bin-by-bin growth ratios are only meaningful if each epoch and the
    // control use identical k bins. Equal vector lengths alone can silently
    // hide a changed binning scheme or a reordered artifact.
    for (label, bins) in [("z=1", &b1), ("z=0.5", &b05)] {
        assert_eq!(bins.len(), b2.len(), "{label} power-bin count changed");
        for (i, ((k_ref, _), (k, _))) in b2.iter().zip(bins).enumerate() {
            assert!(
                (k - k_ref).abs() <= 1.0e-12 * k_ref.abs().max(1.0),
                "{label} bin {i} has k={k}, expected k={k_ref}"
            );
        }
    }
    let control_k: Vec<f64> = control["bins"]
        .as_array()
        .unwrap()
        .iter()
        .map(|b| b["k_mean_mpc_inv"].as_f64().unwrap())
        .collect();
    assert_eq!(ctrl.len(), b2.len(), "control power-bin count changed");
    assert_eq!(control_k.len(), b2.len(), "control k-bin count changed");
    for (i, ((k_ref, _), k)) in b2.iter().zip(control_k).enumerate() {
        assert!(
            (k - k_ref).abs() <= 1.0e-12 * k_ref.abs().max(1.0),
            "control bin {i} has k={k}, expected k={k_ref}"
        );
    }

    // 1. The matching control floor is negligible in every bin -> raw power is
    //    the validated observable; the Poisson V/N subtraction is documented
    //    as invalid (its 244.14 Mpc^3 exceeds the true floor by >1e10).
    for ((k, p), f) in b2.iter().zip(ctrl) {
        assert!(
            *f > 0.0 && f / p < 1.0e-8,
            "control floor at k={k} must be positive-but-negligible (floor={f}, signal={p})"
        );
    }
    let poisson_v_over_n = 244.140625_f64;
    assert!(
        poisson_v_over_n / ctrl[0] > 1.0e9,
        "Poisson V/N exceeds the measured lattice floor by >1e9 — subtraction is invalid"
    );

    // 2. Control-corrected power reproduces raw power to the 11th digit: the
    //    floor correction is immaterial here (and only here — this is why the
    //    test asserts the floor/signal bound above instead of subtracting).
    for (i, ((k, p2), (_, p1))) in b2.iter().zip(&b1).enumerate() {
        let raw = p1 / p2;
        let corrected = (p1 - ctrl[i]) / (p2 - ctrl[i]);
        assert!(
            (raw / corrected - 1.0).abs() < 1.0e-9,
            "k={k}: control correction must be immaterial (raw={raw}, corrected={corrected})"
        );
    }

    // 3. The invalid Poisson-subtracted field disagrees with D(a)^2 — evidence
    //    for the Part III conclusion, kept as a negative control.
    {
        let d2 = artifact("runs/structure_resolution/planck16/pklog_z2.json");
        let d1 = artifact("runs/structure_resolution/planck16/pklog_z1.json");
        let (v2, v1) = (payload(&d2), payload(&d1));
        let sub = |v: &serde_json::Value| -> Vec<(f64, f64)> {
            v["bins"]
                .as_array()
                .unwrap()
                .iter()
                .map(|b| {
                    (
                        b["k_mean_mpc_inv"].as_f64().unwrap(),
                        b["power_shot_subtracted_mpc3"].as_f64().unwrap(),
                    )
                })
                .collect()
        };
        let (s2, s1) = (sub(v2), sub(v1));
        let ratio: f64 = s1[0].1 / s2[0].1;
        assert!(
            (ratio / t21 - 1.0).abs() > 0.03,
            "Poisson-subtracted growth ratio {ratio} must NOT spuriously match D(a)^2 ({t21})"
        );
    }

    // 4. P(k,a) ∝ D(a)^2 over the defensible linear range k ≤ 0.12 Mpc⁻¹.
    //    Per-bin band: ±2% (observed nonlinear scatter ±0.8%); pair-average
    //    band: ±1% (observed ≤0.46%; SEM of the 3-bin mean ≈ 0.46%).
    let ratio_avg = |earlier: &[(f64, f64)], later: &[(f64, f64)]| -> f64 {
        let ratios: Vec<f64> = later
            .iter()
            .zip(earlier)
            .filter(|((k, _), _)| *k <= 0.12)
            .map(|((_, pl), (_, pe))| pl / pe)
            .collect();
        assert_eq!(
            ratios.len(),
            3,
            "three linear-range bins (k <= 0.12 Mpc^-1)"
        );
        ratios.iter().sum::<f64>() / ratios.len() as f64
    };
    let per_bin_ok = |earlier: &[(f64, f64)], later: &[(f64, f64)], t: f64| {
        for ((k, pe), (_, pl)) in earlier.iter().zip(later).filter(|((k, _), _)| *k <= 0.12) {
            let r = pl / pe;
            assert!(
                (r / t - 1.0).abs() < 0.02,
                "per-bin growth ratio {r} at k={k} vs theory {t} outside the 2% linear band"
            );
        }
    };
    let avg21 = ratio_avg(&b2, &b1);
    per_bin_ok(&b2, &b1, t21);
    assert!(
        (avg21 / t21 - 1.0).abs() < 0.01,
        "z=2->1 mean growth ratio {avg21} vs theory {t21} outside the 1% band"
    );
    let avg105 = ratio_avg(&b1, &b05);
    assert!(
        (avg105 / t105 - 1.0).abs() < 0.01,
        "z=1->0.5 mean growth ratio {avg105} vs theory {t105} outside the 1% band"
    );
    let avg205 = ratio_avg(&b2, &b05);
    assert!(
        (avg205 / t205 - 1.0).abs() < 0.01,
        "z=2->0.5 mean growth ratio {avg205} vs theory {t205} outside the 1% band"
    );
}

/// s4/s5: diagnostic controls behave as physics demands (§22).
#[test]
fn s4_diagnostic_controls() {
    // Zero-amplitude limit: uniform stays uniform, zero halos.
    let stats =
        std::fs::read_to_string(repo("tests/fixtures/science/control_zero_stats_z0.txt")).unwrap();
    let rms: f64 = stats
        .lines()
        .find_map(|l| l.strip_prefix("  rms_overdensity : "))
        .and_then(|v| v.split_whitespace().next())
        .and_then(|v| v.parse().ok())
        .expect("rms present");
    assert!(
        rms < 1.0e-10,
        "zero-amplitude control must stay uniform ({rms})"
    );
    let v = artifact("runs/structure_resolution/control_zero/halos.json");
    assert!(
        payload(&v)["halos"].as_array().unwrap().is_empty(),
        "no halos without perturbations"
    );
    // Reproducibility: bitwise identical payloads for identical inputs.
    let repro = std::fs::read_to_string(repo("tests/fixtures/science/control_repro.txt")).unwrap();
    assert!(repro.contains("BITWISE_IDENTICAL"), "{repro}");
}

/// s6: mass conservation across the evolved checkpoints (§18).
#[test]
fn s6_mass_conservation_across_checkpoints() {
    let mut masses = Vec::new();
    for name in ["z5.json", "z2.json", "z0.json"] {
        let out = std::process::Command::new(cli())
            .arg("stats")
            .arg(repo(&format!("runs/structure_resolution/planck16/{name}")))
            .output()
            .expect("stats");
        let text = String::from_utf8_lossy(&out.stdout);
        let m: f64 = text
            .lines()
            .find_map(|l| l.strip_prefix("  total_mass_kg   : "))
            .and_then(|v| v.parse().ok())
            .expect("mass present");
        masses.push(m);
    }
    assert_eq!(masses[0], masses[1], "mass conserved z=5 -> z=2");
    assert_eq!(masses[1], masses[2], "mass conserved z=2 -> z=0");
}

/// s7: physically motivated ICs are bitwise reproducible from the same
/// config (§27).
#[test]
fn s7_ic_generation_is_bitwise_reproducible() {
    let dir = std::env::temp_dir().join(format!("cg-repro-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut shas = Vec::new();
    for i in 0..2 {
        let out = dir.join(format!("ic{i}.json"));
        let st = std::process::Command::new(cli())
            .args(["init"])
            .arg(repo(
                "configs/experiments/structure_resolution/control_repro_a.toml",
            ))
            .args(["-o"])
            .arg(&out)
            .args(["--overwrite"])
            .output()
            .expect("init");
        assert!(st.status.success(), "{:?}", st);
        let ins = std::process::Command::new(cli())
            .arg("inspect")
            .arg(&out)
            .output()
            .unwrap();
        let text = String::from_utf8_lossy(&ins.stdout);
        let sha = text
            .lines()
            .find_map(|l| l.strip_prefix("  payload_sha256  : "))
            .unwrap()
            .to_owned();
        shas.push(sha);
    }
    assert_eq!(
        shas[0], shas[1],
        "identical configs must generate identical ICs"
    );
}

// ============================================================================
// Stage D Part III — §7 initial-condition field validation + §8 phase matching
// ============================================================================

/// §7: deterministic direct validation of the generated Fourier realization
/// against the intended input power spectrum — amplitudes, phases, Hermitian
/// symmetry, normalization, σ₈-from-modes, and Nyquist/finite-box limits —
/// measured BEFORE any nonlinear evolution (never from the z=0 field).
#[test]
fn s8_ic_field_diagnostics_direct_validation() {
    use cosmogenesis_core::MatterKind;
    use cosmogenesis_core::constants::MEGAPARSEC_M;
    use cosmogenesis_cosmology::CosmologyParams;
    use cosmogenesis_initial_conditions::{
        DeterministicRng, GaussianZeldovich3DParams, PhaseMatching, TransferModel,
        diagnose_gaussian_zeldovich_3d_field,
    };
    use cosmogenesis_storage::VelocityConventionV1;
    use std::f64::consts::PI;

    let cfg_path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs/planck_lcdm_box.toml");
    let cfg = cosmogenesis_storage::load_and_validate_config(&cfg_path).unwrap();
    let cosmo: &CosmologyParams = &cfg.cosmology;
    let a_init = cfg.a_init;
    let box_mpc = 100.0_f64;
    let params = GaussianZeldovich3DParams {
        n_side: 8,
        box_size_m: box_mpc * MEGAPARSEC_M,
        n_s: 0.9649,
        sigma_8: 0.811,
        transfer_model: TransferModel::EisensteinHu98Bao,
        matter_kind: MatterKind::CombinedMatter,
        velocity_convention: VelocityConventionV1::CanonicalComoving,
        phase_matching: PhaseMatching::Sequential,
    };

    let mut r1 = DeterministicRng::from_seed_u64(20261218, 7);
    let d1 = diagnose_gaussian_zeldovich_3d_field(cosmo, a_init, &params, &mut r1).unwrap();
    let s = &d1.summary;

    // Hermitian symmetry verified from the data itself; zero mode absent.
    assert_eq!(
        s.hermitian_max_residual, 0.0,
        "hermitian residual must be 0"
    );
    assert!(s.zero_mode_is_zero);

    // Canonical half-space bookkeeping for n_side = 8:
    // self-conjugate modes = {0,n/2}^3 minus the origin = 7; the remaining
    // 504 modes form 252 conjugate pairs => 259 stored representatives.
    assert_eq!(s.n_self_conjugate, 7);
    assert_eq!(s.n_modes_sampled, 259);

    // Realized variance is a chi^2 sum over 511 modes (1 sigma ~ 4.4%):
    // the realized field must be statistically consistent with the target.
    assert!(
        (s.variance_ratio - 1.0).abs() < 0.2,
        "variance_ratio = {}",
        s.variance_ratio
    );
    // sigma8-from-modes (input normalization, z=0 equivalent via 1/d_norm):
    assert!(
        (s.sigma8_realized_z0 / s.sigma8_target_z0_truncated - 1.0).abs() < 0.10,
        "sigma8 realized {} vs target-truncated {}",
        s.sigma8_realized_z0,
        s.sigma8_target_z0_truncated
    );
    // Finite-box + particle-Nyquist sampling limits of the realized field.
    let k_fund = 2.0 * PI / box_mpc;
    assert!((s.k_min_mpc_inv / k_fund - 1.0).abs() < 1.0e-12);
    let k_nyq_corner = (3.0_f64).sqrt() * PI * 8.0 / box_mpc;
    assert!((s.k_max_mpc_inv / k_nyq_corner - 1.0).abs() < 1.0e-12);

    // Per-mode: |Delta|^2 consistency with stored components; target variance
    // = P(k, a_init)/V with P(k,a_init) = d_norm^2 P(k, z=0).
    for m in &d1.modes {
        assert!(
            (m.amp2 - (m.delta_re * m.delta_re + m.delta_im * m.delta_im)).abs()
                <= 1.0e-30 + 1.0e-12 * m.amp2
        );
        let expected =
            m.target_pk_z0_mpc3 * s.d_norm_init * s.d_norm_init / (box_mpc * box_mpc * box_mpc);
        assert!((m.target_variance / expected - 1.0).abs() < 1.0e-12);
        if m.self_conjugate {
            assert_eq!(m.delta_im, 0.0);
        }
    }

    // Deterministic export: same (params, rng state) reproduces byte-equal summary.
    let mut r2 = DeterministicRng::from_seed_u64(20261218, 7);
    let d2 = diagnose_gaussian_zeldovich_3d_field(cosmo, a_init, &params, &mut r2).unwrap();
    assert_eq!(d1.summary, d2.summary);
    assert_eq!(d1.modes, d2.modes);
}

/// §8: mode-keyed deterministic RNG gives common-mode phase matching across
/// resolutions WITHOUT changing the statistical model. Every non-self-
/// conjugate mode of the 8^3 grid must appear bit-identically in the 16^3
/// realization of the same seed; sequential sampling must NOT match (so the
/// test cannot pass vacuously).
#[test]
fn s9_cross_resolution_phase_matching() {
    use cosmogenesis_core::MatterKind;
    use cosmogenesis_core::constants::MEGAPARSEC_M;
    use cosmogenesis_cosmology::CosmologyParams;
    use cosmogenesis_initial_conditions::{
        DeterministicRng, GaussianZeldovich3DParams, PhaseMatching, TransferModel,
        diagnose_gaussian_zeldovich_3d_field,
    };
    use cosmogenesis_storage::VelocityConventionV1;

    let cfg_path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs/planck_lcdm_box.toml");
    let cfg = cosmogenesis_storage::load_and_validate_config(&cfg_path).unwrap();
    let cosmo: &CosmologyParams = &cfg.cosmology;
    let a_init = cfg.a_init;
    let mk = |n_side: u32, phase_matching: PhaseMatching| GaussianZeldovich3DParams {
        n_side,
        box_size_m: 100.0 * MEGAPARSEC_M,
        n_s: 0.9649,
        sigma_8: 0.811,
        transfer_model: TransferModel::EisensteinHu98Bao,
        matter_kind: MatterKind::CombinedMatter,
        velocity_convention: VelocityConventionV1::CanonicalComoving,
        phase_matching,
    };

    // Mode-keyed: same seed/stream on 8^3 and 16^3.
    let mut ra = DeterministicRng::from_seed_u64(20261218, 11);
    let d8 = diagnose_gaussian_zeldovich_3d_field(
        cosmo,
        a_init,
        &mk(8, PhaseMatching::ModeKeyed),
        &mut ra,
    )
    .unwrap();
    let mut rb = DeterministicRng::from_seed_u64(20261218, 11);
    let d16 = diagnose_gaussian_zeldovich_3d_field(
        cosmo,
        a_init,
        &mk(16, PhaseMatching::ModeKeyed),
        &mut rb,
    )
    .unwrap();

    let mut matched = 0usize;
    for m8 in &d8.modes {
        if m8.self_conjugate {
            // Grid-structural Nyquist modes: must NOT be force-matched.
            continue;
        }
        let m16 = d16
            .modes
            .iter()
            .find(|m| m.h == m8.h)
            .expect("common mode must exist on the larger grid");
        assert_eq!(
            (m8.delta_re, m8.delta_im),
            (m16.delta_re, m16.delta_im),
            "mode {:?} must be bit-identical under mode_keyed sampling",
            m8.h
        );
        assert!(!m16.self_conjugate);
        matched += 1;
    }
    assert_eq!(matched, 252, "all non-self-conjugate 8^3 modes matched");

    // Sequential scheme: statistically valid but NOT phase matched.
    let mut rc = DeterministicRng::from_seed_u64(20261218, 11);
    let s8 = diagnose_gaussian_zeldovich_3d_field(
        cosmo,
        a_init,
        &mk(8, PhaseMatching::Sequential),
        &mut rc,
    )
    .unwrap();
    let mut rd = DeterministicRng::from_seed_u64(20261218, 11);
    let s16 = diagnose_gaussian_zeldovich_3d_field(
        cosmo,
        a_init,
        &mk(16, PhaseMatching::Sequential),
        &mut rd,
    )
    .unwrap();
    let identical =
        s8.modes
            .iter()
            .filter(|m8| {
                !m8.self_conjugate
                    && s16.modes.iter().any(|m| {
                        m.h == m8.h && (m.delta_re, m.delta_im) == (m8.delta_re, m8.delta_im)
                    })
            })
            .count();
    assert!(
        identical < 252,
        "sequential draws must NOT phase-match (got {identical})"
    );
}
