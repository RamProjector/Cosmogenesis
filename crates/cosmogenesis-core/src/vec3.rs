//! Finite 3D Cartesian vector backed by `[f64; 3]`.
//!
//! Every `Vec3` preserves the invariant that all three components are finite
//! and that `-0.0` is normalized to `+0.0`. For hot inner loops (e.g., direct
//! N-body pair accumulation), physics crates may operate on packed
//! Structure-of-Arrays `[f64; 3]` slices and validate finiteness at step
//! boundaries.

use core::{fmt, ops::Neg};

use serde::{Deserialize, Serialize};

use crate::{CoreError, units::normalize_zero};

/// A 3D Cartesian vector whose components are guaranteed finite (`f64`).
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
#[serde(try_from = "[f64; 3]", into = "[f64; 3]")]
#[repr(transparent)]
pub struct Vec3([f64; 3]);

impl Vec3 {
    /// The zero vector `[0.0, 0.0, 0.0]`.
    pub const ZERO: Self = Self([0.0, 0.0, 0.0]);

    /// Constructs a `Vec3`, rejecting any non-finite component and normalizing
    /// `-0.0` to `+0.0`.
    #[inline]
    pub fn try_new(x: f64, y: f64, z: f64) -> Result<Self, CoreError> {
        Self::from_array([x, y, z])
    }

    /// Constructs a `Vec3` from `[f64; 3]`, rejecting any non-finite component.
    #[inline]
    pub fn from_array(components: [f64; 3]) -> Result<Self, CoreError> {
        for (index, &value) in components.iter().enumerate() {
            if !value.is_finite() {
                return Err(CoreError::InvalidComponent {
                    name: "Vec3",
                    index,
                    value,
                });
            }
        }
        Ok(Self([
            normalize_zero(components[0]),
            normalize_zero(components[1]),
            normalize_zero(components[2]),
        ]))
    }

    /// Returns the `x` component.
    #[inline]
    #[must_use]
    pub const fn x(self) -> f64 {
        self.0[0]
    }

    /// Returns the `y` component.
    #[inline]
    #[must_use]
    pub const fn y(self) -> f64 {
        self.0[1]
    }

    /// Returns the `z` component.
    #[inline]
    #[must_use]
    pub const fn z(self) -> f64 {
        self.0[2]
    }

    /// Returns the raw `[x, y, z]` array.
    #[inline]
    #[must_use]
    pub const fn to_array(self) -> [f64; 3] {
        self.0
    }

    /// Component-wise addition, returning [`CoreError::Overflow`] if any
    /// component overflows to non-finite.
    #[inline]
    pub fn checked_add(self, rhs: Self) -> Result<Self, CoreError> {
        let out = [
            self.0[0] + rhs.0[0],
            self.0[1] + rhs.0[1],
            self.0[2] + rhs.0[2],
        ];
        if out.iter().any(|v| !v.is_finite()) {
            return Err(CoreError::Overflow { quantity: "Vec3" });
        }
        Ok(Self([
            normalize_zero(out[0]),
            normalize_zero(out[1]),
            normalize_zero(out[2]),
        ]))
    }

    /// Component-wise subtraction, returning [`CoreError::Overflow`] if any
    /// component overflows to non-finite.
    #[inline]
    pub fn checked_sub(self, rhs: Self) -> Result<Self, CoreError> {
        let out = [
            self.0[0] - rhs.0[0],
            self.0[1] - rhs.0[1],
            self.0[2] - rhs.0[2],
        ];
        if out.iter().any(|v| !v.is_finite()) {
            return Err(CoreError::Overflow { quantity: "Vec3" });
        }
        Ok(Self([
            normalize_zero(out[0]),
            normalize_zero(out[1]),
            normalize_zero(out[2]),
        ]))
    }

    /// Scalar multiplication, rejecting non-finite scalars or overflow.
    #[inline]
    pub fn checked_scale(self, factor: f64) -> Result<Self, CoreError> {
        if !factor.is_finite() {
            return Err(CoreError::NonFinite {
                quantity: "Vec3 scale factor",
                value: factor,
            });
        }
        let out = [self.0[0] * factor, self.0[1] * factor, self.0[2] * factor];
        if out.iter().any(|v| !v.is_finite()) {
            return Err(CoreError::Overflow { quantity: "Vec3" });
        }
        Ok(Self([
            normalize_zero(out[0]),
            normalize_zero(out[1]),
            normalize_zero(out[2]),
        ]))
    }

    /// Euclidean dot product `self · rhs`.
    ///
    /// Note: may overflow to `±∞` if components have magnitude `≳ 10¹⁵⁴`; keep
    /// solver variables in scaled code units.
    #[inline]
    #[must_use]
    pub fn dot(self, rhs: Self) -> f64 {
        self.0[0] * rhs.0[0] + self.0[1] * rhs.0[1] + self.0[2] * rhs.0[2]
    }

    /// Euclidean cross product `self × rhs`, returning [`CoreError::Overflow`]
    /// if any resulting component is not finite.
    #[inline]
    pub fn checked_cross(self, rhs: Self) -> Result<Self, CoreError> {
        let out = [
            self.0[1] * rhs.0[2] - self.0[2] * rhs.0[1],
            self.0[2] * rhs.0[0] - self.0[0] * rhs.0[2],
            self.0[0] * rhs.0[1] - self.0[1] * rhs.0[0],
        ];
        if out.iter().any(|v| !v.is_finite()) {
            return Err(CoreError::Overflow {
                quantity: "Vec3 cross product",
            });
        }
        Ok(Self([
            normalize_zero(out[0]),
            normalize_zero(out[1]),
            normalize_zero(out[2]),
        ]))
    }

    /// Squared Euclidean norm `|self|²`.
    #[inline]
    #[must_use]
    pub fn norm_sq(self) -> f64 {
        self.dot(self)
    }

    /// Euclidean norm `|self|`.
    #[inline]
    #[must_use]
    pub fn norm(self) -> f64 {
        self.norm_sq().sqrt()
    }

    /// Squared Euclidean distance `|self - rhs|²`.
    #[inline]
    #[must_use]
    pub fn distance_sq(self, rhs: Self) -> f64 {
        let dx = self.0[0] - rhs.0[0];
        let dy = self.0[1] - rhs.0[1];
        let dz = self.0[2] - rhs.0[2];
        dx * dx + dy * dy + dz * dz
    }

    /// Euclidean distance `|self - rhs|`.
    #[inline]
    #[must_use]
    pub fn distance(self, rhs: Self) -> f64 {
        self.distance_sq(rhs).sqrt()
    }
}

impl Neg for Vec3 {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self::Output {
        Self([
            normalize_zero(-self.0[0]),
            normalize_zero(-self.0[1]),
            normalize_zero(-self.0[2]),
        ])
    }
}

impl TryFrom<[f64; 3]> for Vec3 {
    type Error = CoreError;

    #[inline]
    fn try_from(components: [f64; 3]) -> Result<Self, Self::Error> {
        Self::from_array(components)
    }
}

impl From<Vec3> for [f64; 3] {
    #[inline]
    fn from(v: Vec3) -> Self {
        v.0
    }
}

impl fmt::Display for Vec3 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({}, {}, {})", self.0[0], self.0[1], self.0[2])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_non_finite_components() {
        assert_eq!(
            Vec3::try_new(1.0, f64::NAN, 0.0).unwrap_err().to_string(),
            "Vec3 component 1 must be finite, got NaN"
        );
        assert!(Vec3::try_new(0.0, 0.0, f64::NEG_INFINITY).is_err());
        assert!(
            Vec3::try_new(1.0, 2.0, 3.0)
                .unwrap()
                .checked_scale(f64::INFINITY)
                .is_err()
        );
    }

    #[test]
    fn arithmetic_and_cross_product() {
        let a = Vec3::try_new(1.0, 0.0, 0.0).unwrap();
        let b = Vec3::try_new(0.0, 1.0, 0.0).unwrap();
        let c = a.checked_cross(b).unwrap();
        assert_eq!(c, Vec3::try_new(0.0, 0.0, 1.0).unwrap());
        assert_eq!(a.dot(b), 0.0);
        assert_eq!(c.norm(), 1.0);
        assert_eq!(a.distance(b), 2.0_f64.sqrt());
        assert_eq!(a.checked_add(-a).unwrap(), Vec3::ZERO);
    }

    #[test]
    fn normalizes_negative_zero_and_round_trips_json() {
        let v = Vec3::try_new(-0.0, 2.5, -0.0).unwrap();
        assert_eq!(v.x().to_bits(), 0.0_f64.to_bits());
        assert_eq!((-v).x().to_bits(), 0.0_f64.to_bits());

        let json = serde_json::to_string(&v).unwrap();
        assert_eq!(json, "[0.0,2.5,0.0]");
        let back: Vec3 = serde_json::from_str(&json).unwrap();
        assert_eq!(back, v);
    }

    #[test]
    fn detects_overflow() {
        let huge = Vec3::try_new(1.0e308, 0.0, 0.0).unwrap();
        assert!(matches!(
            huge.checked_add(huge),
            Err(CoreError::Overflow { .. })
        ));
        assert!(matches!(
            huge.checked_scale(10.0),
            Err(CoreError::Overflow { .. })
        ));
        let other = Vec3::try_new(0.0, 1.0e200, 0.0).unwrap();
        assert!(matches!(
            huge.checked_cross(other),
            Err(CoreError::Overflow { .. })
        ));
    }
}
