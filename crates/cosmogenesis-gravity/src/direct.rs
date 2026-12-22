//! Direct `O(N²)` isolated Newtonian gravity solver with Plummer softening.
//!
//! Computes pairwise accelerations and specific gravitational potentials in
//! canonical `(0 <= i < j < N)` order using Newton's third law:
//!
//! ```text
//! r_ij  = r_j - r_i
//! d     = sqrt(|r_ij|² + ε²)
//! a_i  +=  G_code * m_j * r_ij / d³
//! a_j  -=  G_code * m_i * r_ij / d³
//! Φ_i  -=  G_code * m_j / d
//! Φ_j  -=  G_code * m_i / d
//! ```
//!
//! **Scientific scope:** Valid strictly for **isolated, non-expanding,
//! weak-field Newtonian** systems (`CoordinateFrame::IsolatedCartesian`). Do
//! **not** apply this solver to a periodic or expanding cosmological box;
//! Ewald-periodic comoving gravity is implemented separately in Slice 3B.

use cosmogenesis_core::CoordinateFrame;

use crate::{CodeUnits, GravState, GravityError, units::norm_zero};

/// Plummer gravitational softening length `ε >= 0` in code units.
///
/// Replaces `1 / r` with `1 / sqrt(r² + ε²)` so the force matches exact
/// Newtonian gravity for `r >> ε` while removing the `r → 0` singularity for
/// `ε > 0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlummerSoftening {
    eps: f64,
    eps_sq: f64,
}

impl PlummerSoftening {
    /// Creates a Plummer softening length `eps >= 0` in code units.
    ///
    /// Rejects negative or non-finite values, or values whose square overflows.
    pub fn new(eps_code: f64) -> Result<Self, GravityError> {
        if !eps_code.is_finite() || eps_code < 0.0 {
            return Err(GravityError::InvalidSoftening(format!(
                "softening length must be finite and >= 0, got {eps_code}"
            )));
        }
        let eps = norm_zero(eps_code);
        let eps_sq = eps * eps;
        if !eps_sq.is_finite() {
            return Err(GravityError::InvalidSoftening(format!(
                "softening length squared overflowed for eps={eps}"
            )));
        }
        Ok(Self { eps, eps_sq })
    }

    /// Creates a strictly positive Plummer softening length `eps > 0` in code
    /// units (recommended for general collisional/N-body runs).
    pub fn positive(eps_code: f64) -> Result<Self, GravityError> {
        let s = Self::new(eps_code)?;
        if s.eps == 0.0 {
            return Err(GravityError::InvalidSoftening(
                "strictly positive softening required (eps > 0)".to_owned(),
            ));
        }
        Ok(s)
    }

    /// Creates a Plummer softening length converted from SI meters into `units`.
    pub fn from_meters(eps_m: f64, units: &CodeUnits) -> Result<Self, GravityError> {
        if !eps_m.is_finite() || eps_m < 0.0 {
            return Err(GravityError::InvalidSoftening(format!(
                "softening length (m) must be finite and >= 0, got {eps_m}"
            )));
        }
        Self::new(eps_m / units.length_m())
    }

    /// Exact unsoftened Newtonian potential (`ε = 0`).
    ///
    /// Intended strictly for analytic collision-free few-body benchmarks (such
    /// as Kepler orbits). Coincident particles (`r = 0`) return
    /// [`GravityError::ZeroSeparation`].
    #[inline]
    #[must_use]
    pub const fn unsoftened() -> Self {
        Self {
            eps: 0.0,
            eps_sq: 0.0,
        }
    }

    /// Softening length `ε` in code units.
    #[inline]
    #[must_use]
    pub const fn as_code(&self) -> f64 {
        self.eps
    }

    /// Squared softening length `ε²` in code units.
    #[inline]
    #[must_use]
    pub const fn as_code_sq(&self) -> f64 {
        self.eps_sq
    }
}

/// Summary statistics returned by a single force evaluation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ForceEvalReport {
    /// Number of unique unordered particle pairs evaluated (`N (N - 1) / 2`).
    pub pair_count: u64,
    /// Minimum pairwise Euclidean separation `min_{i < j} |r_j - r_i|` in code
    /// units (`None` when `N < 2`).
    pub min_pair_distance: Option<f64>,
    /// Maximum acceleration magnitude `max_i |a_i|` in code units (`None` when
    /// `N == 0`).
    pub max_acceleration: Option<f64>,
    /// `true` when `ε > 0` and at least one pair satisfies `|r_j - r_i| < ε`.
    pub min_separation_below_softening: bool,
}

/// Deterministic, single-threaded, pair-symmetric direct `O(N²)` Newtonian
/// gravity solver for isolated open-boundary systems.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IsolatedDirectSolver {
    softening: PlummerSoftening,
}

impl IsolatedDirectSolver {
    /// Creates an isolated direct solver with the given Plummer softening.
    #[inline]
    #[must_use]
    pub const fn new(softening: PlummerSoftening) -> Self {
        Self { softening }
    }

    /// Returns the configured Plummer softening.
    #[inline]
    #[must_use]
    pub const fn softening(&self) -> PlummerSoftening {
        self.softening
    }

    /// Evaluates accelerations and specific potentials for all particles in
    /// `state`, writing into `state`'s cached buffers and marking them valid.
    ///
    /// On error, `state.accelerations_valid()` is left `false`.
    pub fn evaluate(&self, state: &mut GravState) -> Result<ForceEvalReport, GravityError> {
        if state.coordinate_frame() != CoordinateFrame::IsolatedCartesian {
            return Err(GravityError::InvalidState(format!(
                "IsolatedDirectSolver requires IsolatedCartesian frame, got {:?}",
                state.coordinate_frame()
            )));
        }
        state.accelerations_valid = false;

        let n = state.len();
        state.ax.fill(0.0);
        state.ay.fill(0.0);
        state.az.fill(0.0);
        state.phi.fill(0.0);

        let g_code = state.units().g_code();
        let eps = self.softening.eps;
        let eps2 = self.softening.eps_sq;
        let mut min_r2 = f64::INFINITY;

        let ids = &state.ids;
        let mass = &state.mass;
        let x = &state.x;
        let y = &state.y;
        let z = &state.z;
        let ax = &mut state.ax;
        let ay = &mut state.ay;
        let az = &mut state.az;
        let phi = &mut state.phi;

        for i in 0..n {
            let xi = x[i];
            let yi = y[i];
            let zi = z[i];
            let mi = mass[i];
            let mut axi = ax[i];
            let mut ayi = ay[i];
            let mut azi = az[i];
            let mut phii = phi[i];

            for j in (i + 1)..n {
                let dx = x[j] - xi;
                let dy = y[j] - yi;
                let dz = z[j] - zi;
                let r2 = dx * dx + dy * dy + dz * dz;
                if r2 < min_r2 {
                    min_r2 = r2;
                }
                let r2_eps = r2 + eps2;
                if !r2_eps.is_finite() {
                    return Err(GravityError::Overflow {
                        context: "pair squared separation r^2 + eps^2",
                    });
                }
                if r2_eps == 0.0 {
                    return Err(GravityError::ZeroSeparation {
                        first: ids[i],
                        second: ids[j],
                    });
                }
                let inv_r = r2_eps.sqrt().recip();
                let g_inv_r = g_code * inv_r;
                let g_inv_r3 = g_inv_r / r2_eps;
                if !g_inv_r.is_finite() || !g_inv_r3.is_finite() {
                    return Err(GravityError::Overflow {
                        context: "inverse softened pair separation",
                    });
                }

                let mj = mass[j];
                let fi = mj * g_inv_r3;
                let fj = mi * g_inv_r3;
                axi += fi * dx;
                ayi += fi * dy;
                azi += fi * dz;
                ax[j] -= fj * dx;
                ay[j] -= fj * dy;
                az[j] -= fj * dz;

                phii -= mj * g_inv_r;
                phi[j] -= mi * g_inv_r;
            }

            ax[i] = axi;
            ay[i] = ayi;
            az[i] = azi;
            phi[i] = phii;
        }

        let mut max_a2 = 0.0_f64;
        for i in 0..n {
            let a_x = ax[i];
            let a_y = ay[i];
            let a_z = az[i];
            let p_i = phi[i];
            if !a_x.is_finite() || !a_y.is_finite() || !a_z.is_finite() || !p_i.is_finite() {
                return Err(GravityError::Overflow {
                    context: "accumulated acceleration or potential",
                });
            }
            let a2 = a_x * a_x + a_y * a_y + a_z * a_z;
            if a2 > max_a2 {
                max_a2 = a2;
            }
        }

        state.accelerations_valid = true;

        let n_u64 = n as u64;
        let pair_count = n_u64.saturating_mul(n_u64.saturating_sub(1)) / 2;
        let min_pair_distance = (n >= 2).then(|| min_r2.sqrt());
        let max_acceleration = if n == 0 {
            None
        } else if max_a2.is_finite() {
            Some(max_a2.sqrt())
        } else {
            // Component-wise fallback if |a|^2 overflowed while components stayed finite.
            let mut max_a = 0.0_f64;
            for i in 0..n {
                let mag = state.ax[i].hypot(state.ay[i]).hypot(state.az[i]);
                if mag > max_a {
                    max_a = mag;
                }
            }
            Some(max_a)
        };
        let min_separation_below_softening = eps > 0.0 && n >= 2 && min_r2 < eps2;

        Ok(ForceEvalReport {
            pair_count,
            min_pair_distance,
            max_acceleration,
            min_separation_below_softening,
        })
    }
}

#[cfg(test)]
mod tests {
    use cosmogenesis_core::{MatterKind, ParticleId, StepCount};

    use super::*;

    #[test]
    fn empty_and_single_particle_states_have_zero_acceleration() {
        let u = CodeUnits::si();
        let solver = IsolatedDirectSolver::new(PlummerSoftening::unsoftened());

        let mut empty =
            GravState::from_code_units(u, 0.0, StepCount::new(0), vec![], vec![], vec![], &[], &[])
                .unwrap();
        let rep0 = solver.evaluate(&mut empty).unwrap();
        assert_eq!(rep0.pair_count, 0);
        assert_eq!(rep0.min_pair_distance, None);
        assert_eq!(rep0.max_acceleration, None);
        assert!(empty.accelerations_valid());

        let mut one = GravState::from_code_units(
            u,
            0.0,
            StepCount::new(0),
            vec![ParticleId::new(0)],
            vec![MatterKind::Baryonic],
            vec![5.0],
            &[[1.0, 2.0, 3.0]],
            &[[0.0; 3]],
        )
        .unwrap();
        let rep1 = solver.evaluate(&mut one).unwrap();
        assert_eq!(rep1.pair_count, 0);
        assert_eq!(rep1.min_pair_distance, None);
        assert_eq!(rep1.max_acceleration, Some(0.0));
        assert_eq!(one.acceleration(0), Some([0.0, 0.0, 0.0]));
        assert_eq!(one.potential(0), Some(0.0));
    }

    #[test]
    fn softening_validation_rejects_invalid_and_flags_breach() {
        assert!(PlummerSoftening::new(-1.0).is_err());
        assert!(PlummerSoftening::new(f64::NAN).is_err());
        assert!(PlummerSoftening::positive(0.0).is_err());

        let u = CodeUnits::with_unit_g(1.0, 1.0).unwrap();
        let solver = IsolatedDirectSolver::new(PlummerSoftening::positive(0.5).unwrap());
        let mut s = GravState::from_code_units(
            u,
            0.0,
            StepCount::new(0),
            vec![ParticleId::new(0), ParticleId::new(1)],
            vec![MatterKind::Baryonic, MatterKind::Baryonic],
            vec![1.0, 1.0],
            &[[0.0, 0.0, 0.0], [0.2, 0.0, 0.0]],
            &[[0.0; 3]; 2],
        )
        .unwrap();
        let rep = solver.evaluate(&mut s).unwrap();
        assert!(rep.min_separation_below_softening);
        assert!((rep.min_pair_distance.unwrap() - 0.2).abs() < 1.0e-15);
    }
}
