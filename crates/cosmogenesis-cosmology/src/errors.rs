//! Structured error types returned by `cosmogenesis-cosmology`.

use cosmogenesis_core::{CoreError, ScaleFactor};
use thiserror::Error;

/// Errors returned when validating cosmological parameters or evaluating FLRW
/// background relations.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum CosmologyError {
    /// Underlying core unit or domain error.
    #[error(transparent)]
    Core(#[from] CoreError),

    /// Present-day Hubble parameter `H_0` was not strictly positive.
    #[error("Hubble constant H_0 must be strictly positive, got {value} km s⁻¹ Mpc⁻¹")]
    NonPositiveHubbleConstant {
        /// Rejected `H_0` in `km s⁻¹ Mpc⁻¹`.
        value: f64,
    },

    /// The requested closure tolerance was outside `[0, MAX_CLOSURE_TOLERANCE]`.
    #[error("closure_tolerance must be finite and within [0, {max}], got {value}")]
    InvalidClosureTolerance {
        /// Rejected tolerance.
        value: f64,
        /// Maximum allowed tolerance.
        max: f64,
    },

    /// Present-day density parameters failed `|Ω_r + Ω_m + Ω_k + Ω_Λ - 1| ≤ tol`.
    #[error(
        "density parameters fail closure: sum = {sum:.12} (residual = {residual:+.3e}, tolerance = {tolerance:.3e})"
    )]
    ClosureViolation {
        /// Computed sum `Ω_r + Ω_m + Ω_k + Ω_Λ`.
        sum: f64,
        /// Signed difference `sum - 1`.
        residual: f64,
        /// Allowed absolute tolerance.
        tolerance: f64,
    },

    /// Both an explicit `omega_r` and CMB derivation inputs (`t_cmb_0_k` /
    /// `n_eff`) were supplied simultaneously.
    #[error(
        "ambiguous radiation specification: provide either explicit `omega_r` OR both `t_cmb_0_k` and `n_eff`, not both"
    )]
    AmbiguousRadiationSpecification,

    /// Neither an explicit `omega_r` nor a complete `(t_cmb_0_k, n_eff)` pair
    /// was provided.
    #[error(
        "missing radiation specification: provide either explicit `omega_r` or both `t_cmb_0_k` and `n_eff`"
    )]
    MissingRadiationSpecification,

    /// `n_eff` was negative or non-finite.
    #[error("n_eff must be finite and non-negative, got {value}")]
    InvalidNEff {
        /// Rejected value.
        value: f64,
    },

    /// Deserialized `omega_r` disagreed with the value derived from its
    /// attached `(t_cmb_0, n_eff)` metadata.
    #[error(
        "inconsistent radiation metadata: stored omega_r = {omega_r:.15e} differs from (t_cmb_0, n_eff)-derived {derived_omega_r:.15e}"
    )]
    InconsistentRadiationMetadata {
        /// Stored `omega_r` value.
        omega_r: f64,
        /// Value derived from `t_cmb_0` and `n_eff`.
        derived_omega_r: f64,
    },

    /// Baryon/CDM sub-components were inconsistent with total `omega_m`.
    #[error("inconsistent matter split: {detail}")]
    InconsistentMatterSplit {
        /// Explanation of the inconsistency.
        detail: String,
    },

    /// `E(a)² ≤ 0` at a specific scale factor (bounce, turnaround, or
    /// forbidden region).
    #[error("non-positive Friedmann expansion E(a)² = {e_squared:.6e} at a = {a}")]
    NonPositiveExpansionSquared {
        /// Scale factor where `E(a)² ≤ 0`.
        a: ScaleFactor,
        /// Computed value of `E(a)²`.
        e_squared: f64,
    },

    /// `E(a)²` drops to zero or below inside an interval required for
    /// monotonic integration (e.g., a closed bouncing or loitering cosmology).
    #[error(
        "unsupported expansion regime on ({a_min:.6e}, {a_max:.6e}]: E(a)² vanishes or becomes negative near a ≈ {witness:.6e} (turnaround/bounce)"
    )]
    InvalidExpansionRegime {
        /// Lower bound of the checked interval (may be `0.0`).
        a_min: f64,
        /// Upper bound of the checked interval.
        a_max: f64,
        /// Approximate scale factor where `a⁴ E(a)² ≤ 0`.
        witness: f64,
    },

    /// The cosmology has no finite-time Big Bang (e.g., pure de Sitter
    /// `Ω_Λ = 1` where `t(a) → ∞` as `a → 0`).
    #[error(
        "cosmology has no finite-time Big Bang (Ω_r = Ω_m = 0 and Ω_k ≤ 0); use elapsed_time or lookback_time instead"
    )]
    NoFiniteBigBang,

    /// Requested `a(t)` at `t = 0` (the classical FLRW initial singularity).
    #[error("scale factor is undefined at t = 0 (classical FLRW singularity; requires t > 0)")]
    SingularityAtZeroTime,

    /// Requested `a(t)` exceeded the expanding branch turnaround or float range.
    #[error("cannot invert a(t) for target time {target_s:.6e} s: {reason}")]
    TimeInversionOutOfRange {
        /// Target cosmic time in seconds.
        target_s: f64,
        /// Reason the target could not be bracketed.
        reason: &'static str,
    },

    /// Adaptive quadrature failed to reach the target tolerance within its
    /// subdivision budget or floating-point resolution.
    #[error(
        "quadrature for {integral} did not converge: estimated error = {estimated_error:.3e}, tolerance = {tolerance:.3e}, subdivisions = {subdivisions}"
    )]
    QuadratureDidNotConverge {
        /// Description of the integral.
        integral: &'static str,
        /// Last estimated absolute error.
        estimated_error: f64,
        /// Target absolute tolerance.
        tolerance: f64,
        /// Number of subintervals created.
        subdivisions: usize,
    },

    /// Root-finding failed to converge inside its iteration budget.
    #[error("root finder for {problem} failed to converge within {max_iterations} iterations")]
    RootFinderDidNotConverge {
        /// Description of the root-finding problem.
        problem: &'static str,
        /// Iteration limit reached.
        max_iterations: usize,
    },

    /// Scale factor was so large that `z = (1 - a) / a` rounded to `-1.0` in
    /// IEEE-754 `f64`, or so small that `z` overflowed.
    #[error("redshift conversion lost representability at a = {a} (computed z = {raw_z})")]
    RedshiftPrecisionLoss {
        /// Input scale factor.
        a: ScaleFactor,
        /// Raw `f64` result before domain rejection.
        raw_z: f64,
    },

    /// Intermediate calculation overflowed or underflowed IEEE-754 `f64`.
    #[error("numerical overflow/underflow while evaluating {context}")]
    NumericalOverflow {
        /// Calculation where overflow occurred.
        context: &'static str,
    },

    /// Linear matter growth domain precondition failed (e.g. `Ω_m == 0`).
    #[error("invalid linear growth domain: {0}")]
    InvalidGrowthDomain(String),

    /// Thermal-history state precondition failed (non-positive temperature,
    /// missing `omega_b` / `t_cmb_0_k`, invalid Hubble rate, out-of-range
    /// sample redshift, ...).
    #[error("invalid thermal state: {detail}")]
    InvalidThermalState {
        /// Explanation of the failed precondition.
        detail: String,
    },

    /// Peebles recombination integration options were out of range.
    #[error("invalid recombination options: {detail}")]
    InvalidRecombinationOptions {
        /// Explanation of the rejected options.
        detail: String,
    },
}
