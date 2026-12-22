//! Structured error types returned by `cosmogenesis-matter`.

use cosmogenesis_core::CoreError;
use thiserror::Error;

/// Errors returned when validating primordial compositions or matter component
/// budgets.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum MatterError {
    /// Underlying core unit or domain error.
    #[error(transparent)]
    Core(#[from] CoreError),

    /// A value (mass fraction, density, number density) was not finite.
    #[error("{what} must be finite, got {value}")]
    NonFiniteValue {
        /// Which value was rejected.
        what: &'static str,
        /// Rejected value.
        value: f64,
    },

    /// A value (mass fraction, density, number density) was negative.
    #[error("{what} must be non-negative, got {value}")]
    NegativeValue {
        /// Which value was rejected.
        what: &'static str,
        /// Rejected value.
        value: f64,
    },

    /// The hydrogen mass fraction `X` was not strictly positive.
    #[error("hydrogen mass fraction X must be strictly positive, got {value}")]
    NonPositiveHydrogenFraction {
        /// Rejected `X`.
        value: f64,
    },

    /// Explicit `(X, Y, Z)` did not satisfy the exact closure `X + Y + Z = 1`.
    #[error(
        "mass fractions fail closure X + Y + Z = 1: sum = {sum:.17} (residual = {residual:+.3e})"
    )]
    FractionClosureViolation {
        /// Computed sum `(X + Y) + Z`.
        sum: f64,
        /// Signed difference `sum - 1`.
        residual: f64,
    },

    /// `X + Y` exceeded `1`, leaving no room for a non-negative metals
    /// fraction `Z = 1 - X - Y`.
    #[error(
        "hydrogen + helium mass fractions X + Y = {xy:.17} exceed 1 (Z = 1 - X - Y would be negative)"
    )]
    MetalsFractionExceeded {
        /// Computed sum `X + Y`.
        xy: f64,
    },

    /// The supplied critical density was not strictly positive.
    #[error("critical density must be strictly positive, got {value} kg m⁻³")]
    NonPositiveCriticalDensity {
        /// Rejected value in `kg m⁻³`.
        value: f64,
    },

    /// A density parameter `Ω_i` was negative or non-finite.
    #[error("density parameter {what} must be finite and non-negative, got {value}")]
    InvalidDensityParameter {
        /// Which density parameter was rejected.
        what: &'static str,
        /// Rejected value.
        value: f64,
    },

    /// All four component densities were zero, leaving an empty budget.
    #[error("matter component budget requires at least one positive component density")]
    EmptyComponentBudget,
}
