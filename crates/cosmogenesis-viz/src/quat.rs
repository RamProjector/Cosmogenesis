//! f64 unit-quaternion orientation for camera rotations.

use cosmogenesis_core::CoreError;

/// A quaternion `w + xi + yj + zk` (f64). Unit quaternions represent rotations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quat64 {
    /// X component.
    pub x: f64,
    /// Y component.
    pub y: f64,
    /// Z component.
    pub z: f64,
    /// W (real) component.
    pub w: f64,
}

impl Quat64 {
    /// The identity rotation.
    #[must_use]
    pub fn identity() -> Self {
        Self {
            x: 0.0,
            y: 0.0,
            z: 0.0,
            w: 1.0,
        }
    }

    /// Rotation of `angle_rad` about `axis` (right-handed).
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for a zero-length axis or non-finite inputs.
    pub fn from_axis_angle(axis: [f64; 3], angle_rad: f64) -> Result<Self, CoreError> {
        let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
        let axis_ok = n.is_finite() && n > 0.0;
        if !axis_ok || !angle_rad.is_finite() {
            return Err(CoreError::OutOfRange {
                quantity: "rotation axis/angle",
                constraint: "finite angle and non-zero finite axis",
                value: n,
            });
        }
        let half = angle_rad * 0.5;
        let s = half.sin() / n;
        Ok(Self {
            x: axis[0] * s,
            y: axis[1] * s,
            z: axis[2] * s,
            w: half.cos(),
        })
    }

    /// Quaternion norm.
    #[must_use]
    pub fn norm(&self) -> f64 {
        (self.x * self.x + self.y * self.y + self.z * self.z + self.w * self.w).sqrt()
    }

    /// Unit normalization.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for a zero or non-finite norm.
    pub fn normalized(&self) -> Result<Self, CoreError> {
        let n = self.norm();
        let norm_ok = n.is_finite() && n > 0.0;
        if !norm_ok {
            return Err(CoreError::OutOfRange {
                quantity: "quaternion norm",
                constraint: "finite and > 0",
                value: n,
            });
        }
        Ok(Self {
            x: self.x / n,
            y: self.y / n,
            z: self.z / n,
            w: self.w / n,
        })
    }

    /// Hamilton product `self × other` (apply `other` first, then `self`).
    #[must_use]
    pub fn mul(&self, other: &Self) -> Self {
        Self {
            x: self.w * other.x + self.x * other.w + self.y * other.z - self.z * other.y,
            y: self.w * other.y - self.x * other.z + self.y * other.w + self.z * other.x,
            z: self.w * other.z + self.x * other.y - self.y * other.x + self.z * other.w,
            w: self.w * other.w - self.x * other.x - self.y * other.y - self.z * other.z,
        }
    }

    /// Conjugate (`w − xi − yj − zk`); the inverse for unit quaternions.
    #[must_use]
    pub fn conjugate(&self) -> Self {
        Self {
            x: -self.x,
            y: -self.y,
            z: -self.z,
            w: self.w,
        }
    }

    /// Rotates a vector by this (unit) quaternion: `q v q*`.
    #[must_use]
    pub fn rotate(&self, v: [f64; 3]) -> [f64; 3] {
        let qv = [self.x, self.y, self.z];
        // t = 2 × (qv × v); v' = v + w·t + qv × t
        let cross_qv_v = [
            qv[1] * v[2] - qv[2] * v[1],
            qv[2] * v[0] - qv[0] * v[2],
            qv[0] * v[1] - qv[1] * v[0],
        ];
        let t = [
            2.0 * cross_qv_v[0],
            2.0 * cross_qv_v[1],
            2.0 * cross_qv_v[2],
        ];
        let cross_qv_t = [
            qv[1] * t[2] - qv[2] * t[1],
            qv[2] * t[0] - qv[0] * t[2],
            qv[0] * t[1] - qv[1] * t[0],
        ];
        [
            v[0] + self.w * t[0] + cross_qv_t[0],
            v[1] + self.w * t[1] + cross_qv_t[1],
            v[2] + self.w * t[2] + cross_qv_t[2],
        ]
    }

    /// Inverse rotation `q* v q` (view-space transform for a camera quaternion).
    #[must_use]
    pub fn inverse_rotate(&self, v: [f64; 3]) -> [f64; 3] {
        self.conjugate().rotate(v)
    }

    /// Minimal-rotation quaternion taking unit vector `from` onto unit vector
    /// `to` (deterministic antiparallel fallback: the axis of smallest
    /// magnitude component of `from`).
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for zero-length or non-finite inputs.
    pub fn from_to(from: [f64; 3], to: [f64; 3]) -> Result<Self, CoreError> {
        let nf = (from[0] * from[0] + from[1] * from[1] + from[2] * from[2]).sqrt();
        let nt = (to[0] * to[0] + to[1] * to[1] + to[2] * to[2]).sqrt();
        let vectors_ok = nf.is_finite() && nf > 0.0 && nt.is_finite() && nt > 0.0;
        if !vectors_ok {
            return Err(CoreError::OutOfRange {
                quantity: "from_to vectors",
                constraint: "finite and non-zero",
                value: nf.min(nt),
            });
        }
        let f = [from[0] / nf, from[1] / nf, from[2] / nf];
        let t = [to[0] / nt, to[1] / nt, to[2] / nt];
        let dot = f[0] * t[0] + f[1] * t[1] + f[2] * t[2];
        if dot >= 1.0 - 1.0e-15 {
            return Ok(Self::identity());
        }
        if dot <= -1.0 + 1.0e-15 {
            // 180°: pick a deterministic perpendicular axis (smallest |component|).
            let (ia, ib) = if f[0].abs() <= f[1].abs() && f[0].abs() <= f[2].abs() {
                (1, 2)
            } else if f[1].abs() <= f[2].abs() {
                (0, 2)
            } else {
                (0, 1)
            };
            let mut perp = [0.0; 3];
            perp[ia] = -f[ib];
            perp[ib] = f[ia];
            let pn = (perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]).sqrt();
            let basis = if pn == 0.0 {
                [1.0, 0.0, 0.0]
            } else {
                [perp[0] / pn, perp[1] / pn, perp[2] / pn]
            };
            return Ok(Self {
                x: basis[0],
                y: basis[1],
                z: basis[2],
                w: 0.0,
            });
        }
        let axis = [
            f[1] * t[2] - f[2] * t[1],
            f[2] * t[0] - f[0] * t[2],
            f[0] * t[1] - f[1] * t[0],
        ];
        let s = ((1.0 + dot) * 2.0).sqrt();
        Self {
            x: axis[0] / s,
            y: axis[1] / s,
            z: axis[2] / s,
            w: s * 0.5,
        }
        .normalized()
    }

    /// Minimal-rotation orientation whose view forward axis (−Z) points from
    /// `from` towards `to`. No roll stabilization (documented).
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] when `from == to`.
    pub fn look_at(from: [f64; 3], to: [f64; 3]) -> Result<Self, CoreError> {
        let d = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
        let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if n <= 0.0 {
            return Err(CoreError::OutOfRange {
                quantity: "look_at distance",
                constraint: "> 0 (from ≠ to)",
                value: n,
            });
        }
        Self::from_to([0.0, 0.0, -1.0], [d[0] / n, d[1] / n, d[2] / n])
    }

    /// Spherical linear interpolation towards `other` at parameter
    /// `t ∈ [0, 1]` (shortest path; deterministic).
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for `t` outside `[0, 1]` or non-finite.
    pub fn slerp(&self, other: &Self, t: f64) -> Result<Self, CoreError> {
        let t_ok = t.is_finite() && (0.0..=1.0).contains(&t);
        if !t_ok {
            return Err(CoreError::OutOfRange {
                quantity: "slerp t",
                constraint: "finite and in [0, 1]",
                value: t,
            });
        }
        let a = self.normalized()?;
        let mut b = other.normalized()?;
        let mut dot = a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w;
        if dot < 0.0 {
            b = Self {
                x: -b.x,
                y: -b.y,
                z: -b.z,
                w: -b.w,
            };
            dot = -dot;
        }
        if dot > 0.9995 {
            // Nearly parallel: nlerp fallback keeps the result deterministic.
            return Self {
                x: a.x + t * (b.x - a.x),
                y: a.y + t * (b.y - a.y),
                z: a.z + t * (b.z - a.z),
                w: a.w + t * (b.w - a.w),
            }
            .normalized();
        }
        let theta = dot.clamp(-1.0, 1.0).acos();
        let sin_theta = theta.sin();
        let wa = ((1.0 - t) * theta).sin() / sin_theta;
        let wb = (t * theta).sin() / sin_theta;
        Self {
            x: wa * a.x + wb * b.x,
            y: wa * a.y + wb * b.y,
            z: wa * a.z + wb * b.z,
            w: wa * a.w + wb * b.w,
        }
        .normalized()
    }
}
