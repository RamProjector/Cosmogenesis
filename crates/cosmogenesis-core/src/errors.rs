//! Structured error types returned by `cosmogenesis-core`.

use thiserror::Error;

/// Errors produced when constructing, converting, or operating on core
/// physical quantities, identifiers, or vectors.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum CoreError {
    /// A floating-point quantity was `NaN`, `+∞`, or `-∞`.
    #[error("{quantity} must be finite, got {value}")]
    NonFinite {
        /// Human-readable name of the validated physical quantity.
        quantity: &'static str,
        /// Rejected value.
        value: f64,
    },

    /// A quantity that must be strictly positive (`> 0`) was zero or negative.
    #[error("{quantity} must be strictly positive (> 0), got {value}")]
    MustBePositive {
        /// Human-readable name of the validated physical quantity.
        quantity: &'static str,
        /// Rejected value.
        value: f64,
    },

    /// A quantity that must be non-negative (`>= 0`) was negative.
    #[error("{quantity} must be non-negative (>= 0), got {value}")]
    MustBeNonNegative {
        /// Human-readable name of the validated physical quantity.
        quantity: &'static str,
        /// Rejected value.
        value: f64,
    },

    /// A quantity violated an explicit domain constraint.
    #[error("{quantity} out of valid range ({constraint}), got {value}")]
    OutOfRange {
        /// Human-readable name of the validated physical quantity.
        quantity: &'static str,
        /// Rejected value.
        value: f64,
        /// Description of the violated bound.
        constraint: &'static str,
    },

    /// A numeric operation overflowed the representable finite range.
    #[error("numeric overflow while computing {quantity}")]
    Overflow {
        /// Human-readable name of the quantity or identifier that overflowed.
        quantity: &'static str,
    },

    /// A component of a 3-vector was not finite.
    #[error("{name} component {index} must be finite, got {value}")]
    InvalidComponent {
        /// Name of the vector quantity.
        name: &'static str,
        /// Zero-based component index (`0 = x`, `1 = y`, `2 = z`).
        index: usize,
        /// Rejected component value.
        value: f64,
    },
}
