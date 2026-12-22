//! Monte Carlo extended-Press-Schechter halo merger trees.
//!
//! Statistical halo formation histories generated from the *rules' own
//! statistics* instead of tracking every halo — the efficient representation
//! of hierarchical structure formation (RESEARCH_IMPROVEMENTS pass 9).
//! Algorithm: the binary-with-accretion scheme of Cole et al. (2000) used by
//! GALFORM, on the sharp-`k` extended Press-Schechter conditional mass
//! function of Bond et al. (1991) / Bower (1991) / Lacey & Cole (1993):
//!
//! `f_SC(S₁,ω₁|S₂,ω₂) = (1/√(2π)) · Δω/ΔS^{3/2} · exp(−Δω²/(2ΔS))`,
//!
//! with `S ≡ σ²(M)` the linear density variance and `ω ≡ δ_c(z) = δ_c0 / D(z)`
//! the collapse threshold (Carroll, Press & Turner 1992 growth fit). Each step
//! back in time either keeps one progenitor (`M₂(1−F)`) or splits into two
//! (`M₁` drawn from the progenitor mass function over `[M_res, M₂/2]`, the
//! remainder balancing the books), with `F` the fixed smooth-accretion
//! fraction from unresolved halos. Mass is conserved exactly per branching:
//! descendant = Σ progenitors + smooth accretion (`mt2`, `mt6`).
//!
//! The Parkinson, Cole & Helly (2008) perturbing calibration
//! `G(S₁/S₂, ω²/S₂) = G₀ (S₁/S₂)^γ₁ (ω²/S₂)^γ₂` on the progenitor mass
//! function is the documented upgrade path (LIMITATIONS §12): the generator is
//! pure EPS until the Millennium-calibrated coefficients are wired in.

use cosmogenesis_core::CoreError;
use rand_chacha::rand_core::Rng;

use crate::variance::{BbksVariance, MassVariance, PowerLawVariance, TabulatedVariance};

/// Mass-variance model selection for [`MergerTreeConfig`].
#[derive(Debug, Clone, PartialEq)]
pub enum VarianceModel {
    /// Analytic power law (self-contained tests).
    PowerLaw(PowerLawVariance),
    /// User-tabulated `S(M)`.
    Tabulated(TabulatedVariance),
    /// Real BBKS CDM cosmology normalized to `σ₈`.
    Bbks(BbksVariance),
}

impl MassVariance for VarianceModel {
    fn s_of_m(&self, mass_msun: f64) -> f64 {
        match self {
            Self::PowerLaw(v) => v.s_of_m(mass_msun),
            Self::Tabulated(v) => v.s_of_m(mass_msun),
            Self::Bbks(v) => v.s_of_m(mass_msun),
        }
    }
    fn m_of_s(&self, s: f64) -> f64 {
        match self {
            Self::PowerLaw(v) => v.m_of_s(s),
            Self::Tabulated(v) => v.m_of_s(s),
            Self::Bbks(v) => v.m_of_s(s),
        }
    }
}

/// Parkinson, Cole & Helly (2008) Millennium calibration of the progenitor
/// mass function: `dN/dM₁ → (dN/dM₁)·G(σ₁/σ₂, δ₂/σ₂)` with
/// `G = G₀ (σ₁/σ₂)^γ₁ (δ₂/σ₂)^γ₂` (their eq. 7).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ParkinsonCalibration {
    /// Overall factor `G₀`.
    pub g0: f64,
    /// Fragment-shape exponent `γ₁`.
    pub gamma1: f64,
    /// Merger-rate exponent `γ₂`.
    pub gamma2: f64,
}

impl ParkinsonCalibration {
    /// The published three-parameter best fit to the Millennium Simulation
    /// (`G₀ = 0.57`, `γ₁ = 0.38`, `γ₂ = −0.01`; rms 0.055 — P08 §3.1).
    #[must_use]
    pub fn millennium_fit() -> Self {
        Self {
            g0: 0.57,
            gamma1: 0.38,
            gamma2: -0.01,
        }
    }

    /// The identity calibration (pure EPS).
    #[must_use]
    pub fn identity() -> Self {
        Self {
            g0: 1.0,
            gamma1: 0.0,
            gamma2: 0.0,
        }
    }

    /// `G(σ₁/σ₂, δ₂/σ₂)`.
    #[must_use]
    pub fn factor(&self, sigma1_over_sigma2: f64, delta2_over_sigma2: f64) -> f64 {
        self.g0 * sigma1_over_sigma2.powf(self.gamma1) * delta2_over_sigma2.powf(self.gamma2)
    }
}

/// Linear growth factor `D(z)` normalized to `D(0) = 1` (Peebles growth
/// integral `D(a) ∝ E(a) ∫₀^a da'/(a'E(a'))³` for a flat universe `Ω_k = 0`,
/// integrated deterministically on a fixed log-`a` grid; exact in the EdS
/// limit where `D = a`).
#[must_use]
pub fn growth_factor(z: f64, omega_m: f64, omega_lambda: f64) -> f64 {
    let e_of_a = |a: f64| (omega_m * a.powi(-3) + omega_lambda).sqrt();
    let d_unnorm_at_a = |a: f64| {
        // ∫₀^a da'/(a'E(a'))³ as ∫ eˣ/(eˣE(eˣ))³ dx on [ln a − 40, ln a].
        let x_hi = a.ln();
        let x_lo = x_hi - 40.0;
        let n = 512_usize;
        let mut total = 0.0;
        let mut prev = 0.0;
        for k in 0..=n {
            let x = x_lo + (x_hi - x_lo) * (k as f64 / n as f64);
            let aa = x.exp();
            let w = aa / (aa * e_of_a(aa)).powi(3);
            if k > 0 {
                total += 0.5 * (prev + w) * (x_hi - x_lo) / n as f64;
            }
            prev = w;
        }
        2.5 * omega_m * e_of_a(a) * total
    };
    d_unnorm_at_a(1.0 / (1.0 + z)) / d_unnorm_at_a(1.0)
}

/// Collapse threshold `ω(z) = δ_c0 / D(z)` (spherical collapse).
#[must_use]
pub fn omega_of_z(z: f64, collapse_threshold: f64, omega_m: f64, omega_lambda: f64) -> f64 {
    collapse_threshold / growth_factor(z, omega_m, omega_lambda)
}

/// Configuration for [`generate_merger_tree`].
#[derive(Debug, Clone, PartialEq)]
pub struct MergerTreeConfig {
    /// Host halo mass at `host_redshift`, solar masses.
    pub host_mass_msun: f64,
    /// Redshift of the host (the tree's root).
    pub host_redshift: f64,
    /// Redshift where generation stops (earlier than the host).
    pub end_redshift: f64,
    /// Progenitor mass resolution, solar masses.
    pub mass_resolution_msun: f64,
    /// Fixed smooth-accretion fraction `F` per step (unresolved halos).
    pub smooth_accretion_frac: f64,
    /// Step size `Δω` in collapse threshold per level (small: binary splits).
    pub delta_omega: f64,
    /// Spherical-collapse threshold at `z = 0` (`δ_c0 ≈ 1.686`).
    pub collapse_threshold: f64,
    /// Matter density parameter.
    pub omega_m: f64,
    /// Cosmological-constant density parameter (flat: `Ω_k = 0`).
    pub omega_lambda: f64,
    /// Mass-variance model.
    pub variance: VarianceModel,
    /// Optional Parkinson, Cole & Helly (2008) Millennium calibration of the
    /// progenitor mass function (`None` = pure EPS).
    pub calibration: Option<ParkinsonCalibration>,
}

impl Default for MergerTreeConfig {
    fn default() -> Self {
        Self {
            host_mass_msun: 1.0e12,
            host_redshift: 0.0,
            end_redshift: 20.0,
            mass_resolution_msun: 1.0e10,
            smooth_accretion_frac: 0.02,
            delta_omega: 0.05,
            collapse_threshold: 1.686,
            omega_m: 0.3,
            omega_lambda: 0.7,
            variance: VarianceModel::PowerLaw(PowerLawVariance {
                sigma_sq_at_m0: 0.25,
                m0_msun: 1.0e12,
                slope: 1.0,
            }),
            calibration: None,
        }
    }
}

/// One halo in the tree: a descendant with its progenitors one level earlier.
#[derive(Debug, Clone, PartialEq)]
pub struct TreeNode {
    /// Node index within [`MergerTree::nodes`].
    pub id: usize,
    /// Halo mass, solar masses.
    pub mass_msun: f64,
    /// Redshift of this node.
    pub redshift: f64,
    /// Collapse threshold `ω(z)` of this node.
    pub omega: f64,
    /// Indices of the one-or-more progenitors at the next (earlier) level.
    pub progenitors: Vec<usize>,
    /// Index of the descendant at the next (later) level, `None` for the root.
    pub descendant: Option<usize>,
    /// Mass accreted between this node and its progenitors outside resolved
    /// progenitors (smooth accretion + sub-resolution halos).
    pub smooth_accreted_msun: f64,
}

/// A generated Monte Carlo merger tree.
#[derive(Debug, Clone, PartialEq)]
pub struct MergerTree {
    /// All nodes; the host is [`Self::root`].
    pub nodes: Vec<TreeNode>,
    /// Index of the host halo node.
    pub root: usize,
    /// Number of processed branching steps.
    pub total_steps: u64,
    /// Number of steps that split into two progenitors.
    pub split_steps: u64,
    /// Σ expected split probability over all steps (for the `mt4` pin).
    pub expected_splits: f64,
}

impl MergerTree {
    /// All leaves (nodes with no resolved progenitors), in index order.
    #[must_use]
    pub fn leaves(&self) -> Vec<usize> {
        (0..self.nodes.len())
            .filter(|i| self.nodes[*i].progenitors.is_empty())
            .collect()
    }

    /// Mass ledger: `Σ leaf masses + Σ smooth accretion` should equal the
    /// host mass to f64 rounding.
    #[must_use]
    pub fn ledger_mass_msun(&self) -> f64 {
        let leaves: f64 = self.leaves().iter().map(|i| self.nodes[*i].mass_msun).sum();
        let accreted: f64 = self.nodes.iter().map(|n| n.smooth_accreted_msun).sum();
        leaves + accreted
    }
}

const INTEGRATION_GRID: usize = 128;

/// Uniform draw in `[0, 1)` from a `rand_core` 0.10 `Rng` (2³² lattice).
fn uniform01<R: Rng>(rng: &mut R) -> f64 {
    f64::from(rng.next_u32()) * (1.0 / 4_294_967_296.0)
}

fn validate_config(cfg: &MergerTreeConfig) -> Result<(), CoreError> {
    let finite_pos = |v: f64| v.is_finite() && v > 0.0;
    if !finite_pos(cfg.host_mass_msun) {
        return Err(CoreError::OutOfRange {
            quantity: "host_mass_msun",
            constraint: "finite and > 0",
            value: cfg.host_mass_msun,
        });
    }
    if !finite_pos(cfg.mass_resolution_msun) {
        return Err(CoreError::OutOfRange {
            quantity: "mass_resolution_msun",
            constraint: "finite and > 0",
            value: cfg.mass_resolution_msun,
        });
    }
    if cfg.mass_resolution_msun * 2.0 >= cfg.host_mass_msun {
        return Err(CoreError::OutOfRange {
            quantity: "mass_resolution_msun",
            constraint: "< host_mass_msun / 2",
            value: cfg.mass_resolution_msun,
        });
    }
    let frac_ok =
        cfg.smooth_accretion_frac.is_finite() && (0.0..0.5).contains(&cfg.smooth_accretion_frac);
    if !frac_ok {
        return Err(CoreError::OutOfRange {
            quantity: "smooth_accretion_frac",
            constraint: "finite and in [0, 0.5)",
            value: cfg.smooth_accretion_frac,
        });
    }
    if !finite_pos(cfg.delta_omega) {
        return Err(CoreError::OutOfRange {
            quantity: "delta_omega",
            constraint: "finite and > 0",
            value: cfg.delta_omega,
        });
    }
    if cfg.end_redshift <= cfg.host_redshift {
        return Err(CoreError::OutOfRange {
            quantity: "end_redshift",
            constraint: "> host_redshift",
            value: cfg.end_redshift,
        });
    }
    if !finite_pos(cfg.collapse_threshold)
        || !finite_pos(cfg.omega_m)
        || !finite_pos(cfg.omega_lambda)
    {
        return Err(CoreError::OutOfRange {
            quantity: "cosmology parameters",
            constraint: "finite and > 0",
            value: cfg.omega_m,
        });
    }
    Ok(())
}

/// Expected number of progenitors with `M ∈ [M_res, M₂/2]` one `Δω` step
/// back: `P = ∫ (M₂/M₁) f_SC(S₁,ω₁|S₂,ω₂) |dS₁/dM₁| dM₁`, integrated as
/// `∫ dN/dln M₁ dln M₁` on a fixed trapezoid grid (deterministic).
/// P08 perturbing factor `G(σ₁/σ₂, δ₂/σ₂)` (1 when uncalibrated).
fn calibration_factor(cfg: &MergerTreeConfig, s1: f64, s2: f64, omega: f64) -> f64 {
    match &cfg.calibration {
        None => 1.0,
        Some(c) => c.factor((s1 / s2).sqrt(), omega / s2.sqrt()),
    }
}

fn expected_progenitor_count(cfg: &MergerTreeConfig, m2: f64, omega: f64) -> f64 {
    let ln_lo = cfg.mass_resolution_msun.ln();
    let ln_hi = (m2 * 0.5).ln();
    if ln_hi <= ln_lo {
        return 0.0;
    }
    let s2 = cfg.variance.s_of_m(m2);
    let d_omega = cfg.delta_omega;
    let mut total = 0.0;
    let mut prev = 0.0_f64;
    for k in 0..=INTEGRATION_GRID {
        let t = k as f64 / INTEGRATION_GRID as f64;
        let ln_m1 = ln_lo + t * (ln_hi - ln_lo);
        let m1 = ln_m1.exp();
        let s1 = cfg.variance.s_of_m(m1);
        let d_s = s1 - s2;
        let w = if d_s > 0.0 {
            let f_sc = d_omega / (2.0 * std::f64::consts::PI).sqrt() / (d_s * d_s.sqrt())
                * (-d_omega * d_omega / (2.0 * d_s)).exp();
            // dN/dlnM₁ = (M₂/M₁)·f_SC·|dS₁/dlnM₁|; |dS/dlnM| = |dlnS/dlnM|·S
            // (generic for any variance model, not just power laws).
            let dln_s_dln_m = (s1.ln() - s2.ln()) / (m1.ln() - m2.ln());
            let g = calibration_factor(cfg, s1, s2, omega);
            (m2 / m1 * f_sc * (dln_s_dln_m * s1).abs() * g).max(0.0)
        } else {
            0.0
        };
        if k > 0 {
            total += 0.5 * (prev + w) * (ln_hi - ln_lo) / INTEGRATION_GRID as f64;
        }
        prev = w;
    }
    total
}

/// Samples `M₁ ∈ [M_res, M₂/2]` from the progenitor mass function by inverting
/// the cumulative grid integral used in [`expected_progenitor_count`].
fn sample_progenitor_mass<R: Rng>(cfg: &MergerTreeConfig, m2: f64, omega: f64, rng: &mut R) -> f64 {
    let ln_lo = cfg.mass_resolution_msun.ln();
    let ln_hi = (m2 * 0.5).ln();
    let s2 = cfg.variance.s_of_m(m2);
    let d_omega = cfg.delta_omega;
    let mut cdf = [0.0_f64; INTEGRATION_GRID + 1];
    let mut prev = 0.0_f64;
    for k in 0..=INTEGRATION_GRID {
        let t = k as f64 / INTEGRATION_GRID as f64;
        let ln_m1 = ln_lo + t * (ln_hi - ln_lo);
        let m1 = ln_m1.exp();
        let s1 = cfg.variance.s_of_m(m1);
        let d_s = s1 - s2;
        let w = if d_s > 0.0 {
            let f_sc = d_omega / (2.0 * std::f64::consts::PI).sqrt() / (d_s * d_s.sqrt())
                * (-d_omega * d_omega / (2.0 * d_s)).exp();
            let dln_s_dln_m = (s1.ln() - s2.ln()) / (m1.ln() - m2.ln());
            let g = calibration_factor(cfg, s1, s2, omega);
            (m2 / m1 * f_sc * (dln_s_dln_m * s1).abs() * g).max(0.0)
        } else {
            0.0
        };
        if k > 0 {
            cdf[k] = cdf[k - 1] + 0.5 * (prev + w) * (ln_hi - ln_lo) / INTEGRATION_GRID as f64;
        }
        prev = w;
    }
    let total = cdf[INTEGRATION_GRID];
    if total <= 0.0 {
        return cfg.mass_resolution_msun;
    }
    let u: f64 = uniform01(rng) * total;
    // Invert on the grid (first crossing), then linear interpolation.
    let mut k = 1;
    while k <= INTEGRATION_GRID && cdf[k] < u {
        k += 1;
    }
    if k > INTEGRATION_GRID {
        return ln_hi.exp();
    }
    let (c_lo, c_hi) = (cdf[k - 1], cdf[k]);
    let frac = if c_hi > c_lo {
        (u - c_lo) / (c_hi - c_lo)
    } else {
        0.5
    };
    let t = (k as f64 - 1.0 + frac) / INTEGRATION_GRID as f64;
    (ln_lo + t * (ln_hi - ln_lo)).exp()
}

/// Generates one Monte Carlo EPS merger tree for the configured host halo.
///
/// Deterministic for a given seeded `rng`; mass is conserved per branching
/// (descendant = Σ progenitors + smooth accretion).
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for invalid [`MergerTreeConfig`] values.
pub fn generate_merger_tree<R: Rng>(
    cfg: &MergerTreeConfig,
    rng: &mut R,
) -> Result<MergerTree, CoreError> {
    validate_config(cfg)?;
    let omega_root = omega_of_z(
        cfg.host_redshift,
        cfg.collapse_threshold,
        cfg.omega_m,
        cfg.omega_lambda,
    );
    let omega_end = omega_of_z(
        cfg.end_redshift,
        cfg.collapse_threshold,
        cfg.omega_m,
        cfg.omega_lambda,
    );
    let max_levels = (((omega_end - omega_root) / cfg.delta_omega).ceil() as usize).max(1);
    let z_table = build_z_table(cfg);

    let mut nodes: Vec<TreeNode> = Vec::new();
    nodes.push(TreeNode {
        id: 0,
        mass_msun: cfg.host_mass_msun,
        redshift: cfg.host_redshift,
        omega: omega_root,
        progenitors: Vec::new(),
        descendant: None,
        smooth_accreted_msun: 0.0,
    });
    let root = 0;
    let mut total_steps = 0_u64;
    let mut split_steps = 0_u64;
    let mut expected_splits = 0.0_f64;

    let mut level_masses: Vec<(usize, f64, f64)> = vec![(root, cfg.host_mass_msun, omega_root)];
    for level in 0..max_levels {
        if level_masses.is_empty() {
            break;
        }
        let omega_next = omega_root + (level as f64 + 1.0) * cfg.delta_omega;
        let z_next = z_from_table(&z_table, omega_next);
        let mut next_level: Vec<(usize, f64, f64)> = Vec::new();
        for (node_id, m2, omega) in level_masses {
            total_steps += 1;
            let acc = cfg.smooth_accretion_frac * m2;
            let split_eligible =
                m2 * (1.0 - 2.0 * cfg.smooth_accretion_frac) >= 2.0 * cfg.mass_resolution_msun;
            let p_split = if split_eligible {
                expected_progenitor_count(cfg, m2, omega)
            } else {
                0.0
            };
            expected_splits += p_split;
            let roll: f64 = uniform01(rng);
            let mut prog_masses: Vec<f64> = Vec::new();
            if p_split > 0.0 && roll <= p_split {
                split_steps += 1;
                let m1 = sample_progenitor_mass(cfg, m2, omega, rng)
                    .clamp(cfg.mass_resolution_msun, m2 * 0.5);
                let m_other = m2 - acc - m1;
                if m_other >= cfg.mass_resolution_msun {
                    prog_masses.push(m1);
                    prog_masses.push(m_other);
                } else {
                    // Numerical guard: fall back to a single progenitor.
                    prog_masses.push(m2 - acc);
                }
            } else {
                let mp = m2 - acc;
                if mp >= cfg.mass_resolution_msun {
                    prog_masses.push(mp);
                }
            }
            let sum: f64 = prog_masses.iter().sum();
            // Leaves keep zero accretion: their mass is the leaf mass, so the
            // global ledger `Σ leaves + Σ accretion = host` closes without
            // double counting.
            nodes[node_id].smooth_accreted_msun = if prog_masses.is_empty() {
                0.0
            } else {
                m2 - sum
            };
            for pm in prog_masses {
                let id = nodes.len();
                nodes.push(TreeNode {
                    id,
                    mass_msun: pm,
                    redshift: z_next,
                    omega: omega_next,
                    progenitors: Vec::new(),
                    descendant: Some(node_id),
                    smooth_accreted_msun: 0.0,
                });
                nodes[node_id].progenitors.push(id);
                next_level.push((id, pm, omega_next));
            }
        }
        level_masses = next_level;
    }
    // Remaining level_masses are leaves at the final level.

    Ok(MergerTree {
        nodes,
        root,
        total_steps,
        split_steps,
        expected_splits,
    })
}

/// Monotone `ω → z` lookup table over `[host_redshift, end_redshift]`
/// (257 grid samples of the growth integral per tree — the integral is far
/// too expensive to evaluate per node).
fn build_z_table(cfg: &MergerTreeConfig) -> Vec<(f64, f64)> {
    let steps = 256_usize;
    let z_lo = cfg.host_redshift;
    let z_hi = cfg.end_redshift;
    (0..=steps)
        .map(|k| {
            let t = k as f64 / steps as f64;
            let z = z_lo + t * (z_hi - z_lo);
            let w = omega_of_z(z, cfg.collapse_threshold, cfg.omega_m, cfg.omega_lambda);
            (w, z)
        })
        .collect()
}

/// Redshift for `ω` by monotone interpolation on the table (deterministic).
fn z_from_table(table: &[(f64, f64)], omega: f64) -> f64 {
    if table.is_empty() {
        return 0.0;
    }
    if omega <= table[0].0 {
        return table[0].1;
    }
    let last = table.len() - 1;
    if omega >= table[last].0 {
        return table[last].1;
    }
    // ω increases with z: find the bracketing pair.
    let mut k = 1;
    while k <= last && table[k].0 < omega {
        k += 1;
    }
    let (w_lo, z_lo) = table[k - 1];
    let (w_hi, z_hi) = table[k];
    if w_hi > w_lo {
        z_lo + (omega - w_lo) / (w_hi - w_lo) * (z_hi - z_lo)
    } else {
        z_lo
    }
}
