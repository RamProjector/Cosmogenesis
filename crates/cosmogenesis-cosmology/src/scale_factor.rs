//! Scale factor `a(t)` helpers and conversions from redshift (`1 + z = 1 / a`).
//!
//! Present-day normalization is `a_0 = 1.0`.

use cosmogenesis_core::{Redshift, ScaleFactor};

use crate::CosmologyError;

/// Converts a cosmological redshift `z > -1` to a scale factor
/// `a = 1 / (1 + z)` under `a_0 = 1`.
///
/// Returns [`CosmologyError::NumericalOverflow`] if `1 + z` is non-finite or
/// the reciprocal underflows to `0.0`.
#[inline]
pub fn from_redshift(z: Redshift) -> Result<ScaleFactor, CosmologyError> {
    let one_plus_z = 1.0 + z.get();
    if !one_plus_z.is_finite() || one_plus_z <= 0.0 {
        return Err(CosmologyError::NumericalOverflow {
            context: "1 + z in scale_factor::from_redshift",
        });
    }
    let a = 1.0 / one_plus_z;
    if !a.is_finite() || a <= 0.0 {
        return Err(CosmologyError::NumericalOverflow {
            context: "a = 1 / (1 + z) underflow/overflow",
        });
    }
    Ok(ScaleFactor::new(a)?)
}

/// Returns `true` if `|a - 1| ≤ tol` (for a finite `tol >= 0`).
#[inline]
#[must_use]
pub fn is_present(a: ScaleFactor, tol: f64) -> bool {
    tol.is_finite() && tol >= 0.0 && (a.get() - 1.0).abs() <= tol
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn converts_redshift_to_scale_factor() {
        assert_eq!(
            from_redshift(Redshift::PRESENT).unwrap(),
            ScaleFactor::PRESENT
        );
        let a = from_redshift(Redshift::new(3.0).unwrap()).unwrap();
        assert!((a.get() - 0.25).abs() < 1e-15);
        let future = from_redshift(Redshift::new(-0.5).unwrap()).unwrap();
        assert!((future.get() - 2.0).abs() < 1e-15);
        assert!(is_present(ScaleFactor::PRESENT, 1e-15));
    }
}
