//! Monte Carlo EPS merger-tree pins (Run 23, representation strategy).
//!
//! Pins mt1–mt6: determinism, per-branching mass conservation, resolution
//! floor, branching statistics against the analytic expectation, termination
//! sanity, and the global mass ledger (RESEARCH §4 (pass 9)).

use cosmogenesis_structure::merger_tree::{
    MergerTreeConfig, ParkinsonCalibration, VarianceModel, generate_merger_tree, omega_of_z,
};
use cosmogenesis_structure::variance::{
    BbksParams, BbksVariance, MassVariance, PowerLawVariance, TabulatedVariance,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::SeedableRng;

fn config() -> MergerTreeConfig {
    MergerTreeConfig::default()
}

fn seeded(seed: u64) -> ChaCha20Rng {
    ChaCha20Rng::seed_from_u64(seed)
}

/// mt1: identical seeds give bitwise-identical trees; different seeds differ.
#[test]
fn mt1_determinism_and_non_degeneracy() {
    let cfg = config();
    let a = generate_merger_tree(&cfg, &mut seeded(7)).unwrap();
    let b = generate_merger_tree(&cfg, &mut seeded(7)).unwrap();
    assert_eq!(a.nodes.len(), b.nodes.len());
    for (na, nb) in a.nodes.iter().zip(b.nodes.iter()) {
        assert_eq!(na.mass_msun.to_bits(), nb.mass_msun.to_bits());
        assert_eq!(na.progenitors, nb.progenitors);
    }
    assert_eq!(a.split_steps, b.split_steps);

    let c = generate_merger_tree(&cfg, &mut seeded(8)).unwrap();
    let same = a.nodes.len() == c.nodes.len()
        && a.nodes
            .iter()
            .zip(c.nodes.iter())
            .all(|(x, y)| x.mass_msun.to_bits() == y.mass_msun.to_bits());
    assert!(!same, "different seeds must give different trees");
}

/// mt2: every branching conserves mass exactly —
/// descendant = Σ progenitors + smooth accretion.
#[test]
fn mt2_mass_conserved_per_branching() {
    let cfg = config();
    let tree = generate_merger_tree(&cfg, &mut seeded(11)).unwrap();
    assert!(tree.nodes.len() > 5, "tree must have structure");
    for node in &tree.nodes {
        if node.progenitors.is_empty() {
            // Leaves: no progenitors, and no accretion booked against them.
            assert_eq!(node.smooth_accreted_msun, 0.0);
            continue;
        }
        let sum: f64 = node
            .progenitors
            .iter()
            .map(|i| tree.nodes[*i].mass_msun)
            .sum();
        let ledger = sum + node.smooth_accreted_msun;
        let tol = 1.0e-9 * node.mass_msun.max(1.0);
        assert!(
            (ledger - node.mass_msun).abs() <= tol,
            "node {}: {} vs {}",
            node.id,
            ledger,
            node.mass_msun
        );
        assert!(node.smooth_accreted_msun >= 0.0);
    }
}

/// mt3: the resolution floor holds — no resolved progenitor below M_res.
#[test]
fn mt3_resolution_floor() {
    let cfg = config();
    for seed in 0..4 {
        let tree = generate_merger_tree(&cfg, &mut seeded(seed)).unwrap();
        for node in &tree.nodes {
            assert!(node.mass_msun >= cfg.mass_resolution_msun);
            for p in &node.progenitors {
                assert!(tree.nodes[*p].mass_msun >= cfg.mass_resolution_msun);
            }
        }
    }
}

/// mt4: the observed split count matches the analytic expectation
/// Σ P within binomial noise (5σ, deterministic for fixed seeds).
#[test]
fn mt4_branching_statistics_match_expectation() {
    let cfg = config();
    let mut total_steps = 0_u64;
    let mut total_splits = 0_u64;
    let mut total_expected = 0.0_f64;
    for seed in 0..32 {
        let tree = generate_merger_tree(&cfg, &mut seeded(100 + seed)).unwrap();
        total_steps += tree.total_steps;
        total_splits += tree.split_steps;
        total_expected += tree.expected_splits;
    }
    assert!(total_steps > 1000, "need a real sample: {total_steps}");
    assert!(
        total_expected > 20.0,
        "expected split count too small for a statistical pin: {total_expected}"
    );
    let sigma = total_expected.max(1.0).sqrt();
    let diff = (total_splits as f64 - total_expected).abs();
    assert!(
        diff <= 5.0 * sigma + 1.0e-9,
        "splits {total_splits} vs expected {total_expected} (5σ = {:.2})",
        5.0 * sigma
    );
}

/// mt5: trees terminate cleanly — monotone ω back in time, bounded depth,
/// no non-finite values, correct lineage links.
#[test]
fn mt5_termination_and_lineage() {
    let cfg = config();
    let tree = generate_merger_tree(&cfg, &mut seeded(21)).unwrap();
    let omega_end = omega_of_z(
        cfg.end_redshift,
        cfg.collapse_threshold,
        cfg.omega_m,
        cfg.omega_lambda,
    );
    for node in &tree.nodes {
        assert!(node.mass_msun.is_finite() && node.omega.is_finite());
        assert!(node.omega >= 0.0);
        assert!(node.redshift.is_finite() && node.redshift >= 0.0);
        for p in &node.progenitors {
            let prog = &tree.nodes[*p];
            assert!(prog.omega > node.omega, "progenitors sit earlier in time");
            assert_eq!(prog.descendant, Some(node.id));
        }
        if let Some(d) = node.descendant {
            assert!(tree.nodes[d].progenitors.contains(&node.id));
        }
    }
    assert_eq!(tree.nodes[tree.root].descendant, None);
    // Depth bound: every node sits within max_levels of the root.
    let max_levels =
        (((omega_end - tree.nodes[tree.root].omega) / cfg.delta_omega).ceil() as usize).max(1);
    for node in &tree.nodes {
        let mut depth = 0_usize;
        let mut cur = node.id;
        while let Some(d) = tree.nodes[cur].descendant {
            depth += 1;
            cur = d;
            assert!(depth <= max_levels + 1);
        }
    }
}

/// mt6: the global ledger closes — host mass = Σ leaf masses + Σ smooth
/// accretion across the whole tree.
#[test]
fn mt6_global_mass_ledger() {
    let cfg = config();
    for seed in 0..8 {
        let tree = generate_merger_tree(&cfg, &mut seeded(200 + seed)).unwrap();
        let ledger = tree.ledger_mass_msun();
        let host = tree.nodes[tree.root].mass_msun;
        assert!(
            (ledger - host).abs() <= 1.0e-9 * host,
            "seed {seed}: ledger {ledger} vs host {host}"
        );
    }
    // Power-law variance model inverts exactly.
    let v = PowerLawVariance {
        sigma_sq_at_m0: 0.25,
        m0_msun: 1.0e12,
        slope: 1.0,
    };
    let m = 3.7e11_f64;
    let round = v.m_of_s(v.s_of_m(m));
    assert!((round - m).abs() <= 1.0e-9 * m);
}

/// mt7: real cosmology variance — BBKS σ₈ exact by construction, `S(M)`
/// monotone decreasing, `m_of_s ∘ s_of_m` round-trips, and a tabulated
/// model reproduces the power law it samples.
#[test]
fn mt7_real_cosmology_variance() {
    let params = BbksParams::default();
    let bbks = BbksVariance::new(params).unwrap();
    // Layer 1: the normalized integral is σ₈ exactly (same quadrature).
    let s8_raw = bbks.sigma_sq_at_radius_mpc(8.0 / params.h).sqrt();
    assert!(
        (s8_raw - params.sigma8).abs() < 1.0e-12,
        "sigma8 integral = {} vs requested {}",
        s8_raw,
        params.sigma8
    );
    // Layer 2: through the 256-node S(M) table (interpolation accuracy).
    let s8 = bbks.s_of_m(mass_of_radius_mpc(8.0 / params.h, params));
    assert!(
        (s8.sqrt() - params.sigma8).abs() < 1.0e-4,
        "sigma8 table = {} vs requested {}",
        s8.sqrt(),
        params.sigma8
    );
    // Monotone decreasing S(M) + round-trip.
    let mut prev = f64::INFINITY;
    for e in 6..18 {
        let m = 10.0_f64.powi(e);
        let s = bbks.s_of_m(m);
        assert!(s.is_finite() && s > 0.0);
        assert!(s < prev, "S(M) must decrease");
        prev = s;
        let m_back = bbks.m_of_s(s);
        assert!(
            (m_back.ln() - m.ln()).abs() < 1.0e-6,
            "roundtrip {} -> {}",
            m,
            m_back
        );
    }
    // Sanity band: σ(1e12 M⊙) ~ O(1) for a CDM-like cosmology.
    let s12 = bbks.s_of_m(1.0e12).sqrt();
    assert!(s12 > 0.5 && s12 < 5.0, "sigma(1e12) = {s12}");

    // Tabulated model reproduces its samples (log–log interpolation exact
    // at the nodes) and the power law it wraps.
    let pl = PowerLawVariance {
        sigma_sq_at_m0: 0.25,
        m0_msun: 1.0e12,
        slope: 1.0,
    };
    let samples: Vec<(f64, f64)> = (0..33)
        .map(|i| {
            let m = 10.0_f64.powi(6 + i);
            (m, pl.s_of_m(m))
        })
        .collect();
    let tab = TabulatedVariance::from_samples(samples.clone()).unwrap();
    for (m, s) in &samples {
        let s2 = tab.s_of_m(*m);
        assert!(
            (s2.ln() - s.ln()).abs() < 1.0e-12,
            "tabulated node mismatch"
        );
    }
    // Interpolated interior agrees with the power law to 1e-3 in ln S.
    for e in 60..180 {
        let m = 10.0_f64.powi(e / 10);
        assert!((tab.s_of_m(m).ln() - pl.s_of_m(m).ln()).abs() < 1.0e-3);
    }

    // Trees generate with the real variance model and conserve the ledger.
    let mut cfg = config();
    cfg.variance = VarianceModel::Bbks(bbks.clone());
    let tree = generate_merger_tree(&cfg, &mut seeded(31)).unwrap();
    assert!((tree.ledger_mass_msun() - cfg.host_mass_msun) / cfg.host_mass_msun < 1.0e-9);
    cfg.variance = VarianceModel::Tabulated(tab);
    let tree2 = generate_merger_tree(&cfg, &mut seeded(31)).unwrap();
    assert!((tree2.ledger_mass_msun() - cfg.host_mass_msun) / cfg.host_mass_msun < 1.0e-9);
}

/// R(M) in Mpc for a mass in solar masses, given `ρ̄ = Ω_m ρ_crit`.
fn mass_of_radius_mpc(r_mpc: f64, params: BbksParams) -> f64 {
    let rho_bar = params.omega_m * 2.775e11 * params.h * params.h;
    4.0 / 3.0 * std::f64::consts::PI * r_mpc.powi(3) * rho_bar
}

/// mt8: P08 calibration — identity `G ≡ 1` is bitwise-equivalent to no
/// calibration; the Millennium fit changes the trees (but stays finite and
/// positive); `G` responds monotonically to its arguments.
#[test]
fn mt8_parkinson_calibration() {
    // G as a function.
    let p08 = ParkinsonCalibration::millennium_fit();
    let id = ParkinsonCalibration::identity();
    assert_eq!(id.factor(2.0, 3.0), 1.0);
    let g_a = p08.factor(1.0, 1.0);
    assert!((g_a - 0.57).abs() < 1.0e-12);
    // γ₁ = 0.38 > 0: smaller fragments (larger σ₁/σ₂) get a larger G.
    assert!(p08.factor(2.0, 1.0) > p08.factor(1.0, 1.0));
    // γ₂ = −0.01 < 0: later collapse (larger δ₂/σ₂) slightly reduces G.
    assert!(p08.factor(1.0, 2.0) < p08.factor(1.0, 1.0));

    // Identity calibration is bitwise-equivalent to None.
    let mut cfg = config();
    let base = generate_merger_tree(&cfg, &mut seeded(13)).unwrap();
    cfg.calibration = Some(ParkinsonCalibration::identity());
    let ident = generate_merger_tree(&cfg, &mut seeded(13)).unwrap();
    assert_eq!(base.nodes.len(), ident.nodes.len());
    for (na, nb) in base.nodes.iter().zip(ident.nodes.iter()) {
        assert_eq!(na.mass_msun.to_bits(), nb.mass_msun.to_bits());
    }
    assert_eq!(base.split_steps, ident.split_steps);

    // The Millennium fit changes the outcome (same seed).
    cfg.calibration = Some(ParkinsonCalibration::millennium_fit());
    let calibrated = generate_merger_tree(&cfg, &mut seeded(13)).unwrap();
    let differs = calibrated.nodes.len() != base.nodes.len()
        || calibrated
            .nodes
            .iter()
            .zip(base.nodes.iter())
            .any(|(a, b)| a.mass_msun.to_bits() != b.mass_msun.to_bits());
    assert!(differs, "P08 calibration must perturb the tree");
    // All masses finite and positive.
    for n in &calibrated.nodes {
        assert!(n.mass_msun.is_finite() && n.mass_msun > 0.0);
    }
}

/// mt9: calibrated branching statistics still track the calibrated
/// analytic expectation — the `G` factor is reflected in BOTH the rate and
/// the sampling (the mt4 accounting check, with P08 Millennium calibration
/// on).
#[test]
fn mt9_calibrated_split_statistics() {
    let mut cfg = config();
    cfg.calibration = Some(ParkinsonCalibration::millennium_fit());
    let trials = 32;
    let mut total_splits = 0u64;
    let mut total_p = 0.0_f64;
    for seed in 0..trials {
        let tree = generate_merger_tree(&cfg, &mut seeded(seed + 300)).unwrap();
        total_splits += tree.split_steps;
        for node in &tree.nodes {
            if !node.progenitors.is_empty() {
                total_p += expected_count_for(&cfg, node.mass_msun, node.omega);
            }
        }
    }
    let dev = (total_splits as f64 - total_p).abs() / total_p.sqrt();
    assert!(
        dev <= 5.0,
        "calibrated split count {total_splits} deviates too much from expectation {total_p:.2}"
    );
}

/// Expected progenitor count for a descendant at (mass, ω), including the
/// P08 factor — mirrors the generator's `expected_progenitor_count`.
fn expected_count_for(cfg: &MergerTreeConfig, m2: f64, omega: f64) -> f64 {
    let m_lo = cfg.mass_resolution_msun.max(m2 * 1.0e-6);
    let m_hi = m2 * 0.5;
    if m_lo >= m_hi {
        return 0.0;
    }
    let s2 = cfg.variance.s_of_m(m2);
    let d_omega = cfg.delta_omega;
    let mut total = 0.0;
    let mut prev = 0.0_f64;
    let ln_lo = m_lo.ln();
    let ln_hi = m_hi.ln();
    for k in 0..=128 {
        let t = k as f64 / 128.0;
        let m1 = (ln_lo + t * (ln_hi - ln_lo)).exp();
        let s1 = cfg.variance.s_of_m(m1);
        let d_s = s1 - s2;
        let w = if d_s > 0.0 {
            let f_sc = d_omega / (2.0 * std::f64::consts::PI).sqrt() / (d_s * d_s.sqrt())
                * (-d_omega * d_omega / (2.0 * d_s)).exp();
            let dln_s_dln_m = (s1.ln() - s2.ln()) / (m1.ln() - m2.ln());
            let g = cfg
                .calibration
                .as_ref()
                .map_or(1.0, |c| c.factor((s1 / s2).sqrt(), omega / s2.sqrt()));
            (m2 / m1 * f_sc * (dln_s_dln_m * s1).abs() * g).max(0.0)
        } else {
            0.0
        };
        if k > 0 {
            total += 0.5 * (prev + w) * (ln_hi - ln_lo) / 128.0;
        }
        prev = w;
    }
    total
}
