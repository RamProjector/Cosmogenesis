//! Cosmological redshift `z` helpers and conversions from scale factor
//! (`1 + z = 1 / a`).
//!
//! Present-day normalization is `a_0 = 1.0` (`z = 0.0`).

use cosmogenesis_core::{Redshift, ScaleFactor};

use crate::CosmologyError;

/// Converts a scale factor `a > 0` to cosmological redshift
/// `z = (1 - a) / a` under `a_0 = 1`.
///
/// Using `(1 - a) / a` rather than `1 / a - 1` avoids one rounding step of
/// catastrophic cancellation near `a = 1`. Returns
/// [`CosmologyError::RedshiftPrecisionLoss`] if `a` is so large that `z`
/// rounds to `-1.0` in `f64`, or so small that `z` overflows.
#[inline]
pub fn from_scale_factor(a: ScaleFactor) -> Result<Redshift, CosmologyError> {
    let av = a.get();
    let raw_z = (1.0 - av) / av;
    if !raw_z.is_finite() || raw_z <= -1.0 {
        return Err(CosmologyError::RedshiftPrecisionLoss { a, raw_z });
    }
    Ok(Redshift::new(raw_z)?)
}

/// Returns the expansion factor `1 + z > 0`.
#[inline]
#[must_use]
pub fn one_plus_z(z: Redshift) -> f64 {
    1.0 + z.get()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn converts_scale_factor_and_catches_precision_loss() {
        assert_eq!(
            from_scale_factor(ScaleFactor::PRESENT).unwrap(),
            Redshift::PRESENT
        );
        let z = from_scale_factor(ScaleFactor::new(0.2).unwrap()).unwrap();
        assert!((z.get() - 4.0).abs() < 1e-15);
        assert!((one_plus_z(z) - 5.0).abs() < 1e-15);

        let huge_a = ScaleFactor::new(1.0e20).unwrap();
        assert!(matches!(
            from_scale_factor(huge_a),
            Err(CosmologyError::RedshiftPrecisionLoss { .. })
        ));
    }
}
