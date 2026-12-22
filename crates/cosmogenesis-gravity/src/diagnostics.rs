//! Mechanical conservation diagnostics for isolated Newtonian N-body states.
//!
//! All quantities are computed in `state.units()` code units and converted to SI
//! on demand via [`IsolatedDiagnostics::to_si`]:
//!
//! - Total mass: `M = Σ_i m_i`
//! - Linear momentum: `P = Σ_i m_i v_i`
//! - Center of mass: `R_cm = (1 / M) Σ_i m_i r_i` (`None` if `M == 0`)
//! - Center-of-mass velocity: `V_cm = P / M` (`None` if `M == 0`)
//! - Angular momentum about the origin: `L = Σ_i m_i (r_i × v_i)`
//! - Kinetic energy: `K = ½ Σ_i m_i |v_i|²`
//! - Potential energy: `U = ½ Σ_i m_i Φ_i = -G_code Σ_{i < j} m_i m_j / sqrt(r_ij² + ε²)`
//! - Total energy: `E = K + U`
//! - Virial ratio: `Q = 2 K / |U|` (`None` when `U == 0`; `Q = 1` for virial
//!   equilibrium of an unsoftened bound Newtonian system)

use cosmogenesis_core::{Energy, Mass, Vec3};

use crate::{CodeUnits, GravState, GravityError, units::norm_zero};

/// Isolated Newtonian diagnostics in code units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IsolatedDiagnostics {
    /// Total mass `M = Σ m_i` in code mass units.
    pub total_mass: f64,
    /// Center-of-mass position in code length units (`None` when `M == 0`).
    pub center_of_mass: Option<[f64; 3]>,
    /// Center-of-mass velocity in code velocity units (`None` when `M == 0`).
    pub center_of_mass_velocity: Option<[f64; 3]>,
    /// Total linear momentum `P = Σ m_i v_i` in code units.
    pub linear_momentum: [f64; 3],
    /// Total angular momentum `L = Σ m_i (r_i × v_i)` about the origin in code units.
    pub angular_momentum: [f64; 3],
    /// Total kinetic energy `K = ½ Σ m_i |v_i|²` in code energy units.
    pub kinetic_energy: f64,
    /// Total gravitational potential energy `U = ½ Σ m_i Φ_i` in code energy units.
    pub potential_energy: f64,
    /// Total mechanical energy `E = K + U` in code energy units.
    pub total_energy: f64,
    /// Virial ratio `Q = 2 K / |U|` (`None` when `U == 0`).
    pub virial_ratio: Option<f64>,
}

/// Isolated Newtonian diagnostics converted into validated SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IsolatedDiagnosticsSi {
    /// Total mass in `kg`.
    pub total_mass: Mass,
    /// Center-of-mass position in `m` (`None` when `M == 0`).
    pub center_of_mass_m: Option<Vec3>,
    /// Center-of-mass velocity in `m s⁻¹` (`None` when `M == 0`).
    pub center_of_mass_velocity_m_s: Option<Vec3>,
    /// Linear momentum in `kg m s⁻¹`.
    pub linear_momentum_kg_m_s: Vec3,
    /// Angular momentum about the origin in `kg m² s⁻¹`.
    pub angular_momentum_kg_m2_s: Vec3,
    /// Kinetic energy in `J`.
    pub kinetic_energy: Energy,
    /// Potential energy in `J`.
    pub potential_energy: Energy,
    /// Total mechanical energy in `J`.
    pub total_energy: Energy,
    /// Dimensionless virial ratio `Q = 2 K / |U|` (`None` when `U == 0`).
    pub virial_ratio: Option<f64>,
}

/// Euclidean norm of a 3-vector using `hypot` to avoid spurious squaring overflow.
#[inline]
#[must_use]
pub fn vec3_norm(v: [f64; 3]) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}

impl IsolatedDiagnostics {
    /// Euclidean norm `|P|` of total linear momentum in code units.
    #[inline]
    #[must_use]
    pub fn linear_momentum_norm(&self) -> f64 {
        vec3_norm(self.linear_momentum)
    }

    /// Euclidean norm `|L|` of total angular momentum in code units.
    #[inline]
    #[must_use]
    pub fn angular_momentum_norm(&self) -> f64 {
        vec3_norm(self.angular_momentum)
    }

    /// Converts these code-unit diagnostics to SI using `units`.
    pub fn to_si(&self, units: &CodeUnits) -> Result<IsolatedDiagnosticsSi, GravityError> {
        let l = units.length_m();
        let v = units.velocity_m_s();
        let p = units.momentum_kg_m_s();
        let j = units.angular_momentum_kg_m2_s();
        let e = units.energy_j();

        let center_of_mass_m = match self.center_of_mass {
            Some(c) => Some(Vec3::try_new(
                norm_zero(c[0] * l),
                norm_zero(c[1] * l),
                norm_zero(c[2] * l),
            )?),
            None => None,
        };
        let center_of_mass_velocity_m_s = match self.center_of_mass_velocity {
            Some(c) => Some(Vec3::try_new(
                norm_zero(c[0] * v),
                norm_zero(c[1] * v),
                norm_zero(c[2] * v),
            )?),
            None => None,
        };

        Ok(IsolatedDiagnosticsSi {
            total_mass: Mass::from_kg(norm_zero(self.total_mass * units.mass_kg()))?,
            center_of_mass_m,
            center_of_mass_velocity_m_s,
            linear_momentum_kg_m_s: Vec3::try_new(
                norm_zero(self.linear_momentum[0] * p),
                norm_zero(self.linear_momentum[1] * p),
                norm_zero(self.linear_momentum[2] * p),
            )?,
            angular_momentum_kg_m2_s: Vec3::try_new(
                norm_zero(self.angular_momentum[0] * j),
                norm_zero(self.angular_momentum[1] * j),
                norm_zero(self.angular_momentum[2] * j),
            )?,
            kinetic_energy: Energy::from_joules(norm_zero(self.kinetic_energy * e))?,
            potential_energy: Energy::from_joules(norm_zero(self.potential_energy * e))?,
            total_energy: Energy::from_joules(norm_zero(self.total_energy * e))?,
            virial_ratio: self.virial_ratio,
        })
    }
}

/// Computes `O(N)` isolated mechanical diagnostics from `state`.
///
/// Requires `state.accelerations_valid() == true` so the cached specific
/// gravitational potentials `phi` match the current particle positions; returns
/// [`GravityError::AccelerationsNotEvaluated`] otherwise.
pub fn compute_isolated_diagnostics(
    state: &GravState,
) -> Result<IsolatedDiagnostics, GravityError> {
    if !state.accelerations_valid() {
        return Err(GravityError::AccelerationsNotEvaluated);
    }

    let n = state.len();
    let mut total_mass = 0.0_f64;
    let mut mr = [0.0_f64; 3];
    let mut p = [0.0_f64; 3];
    let mut ang = [0.0_f64; 3];
    let mut two_k = 0.0_f64;
    let mut two_u = 0.0_f64;

    for i in 0..n {
        let m = state.mass[i];
        if m == 0.0 {
            continue;
        }
        let x = state.x[i];
        let y = state.y[i];
        let z = state.z[i];
        let vx = state.vx[i];
        let vy = state.vy[i];
        let vz = state.vz[i];

        total_mass += m;
        mr[0] += m * x;
        mr[1] += m * y;
        mr[2] += m * z;

        let px = m * vx;
        let py = m * vy;
        let pz = m * vz;
        p[0] += px;
        p[1] += py;
        p[2] += pz;

        ang[0] += y * pz - z * py;
        ang[1] += z * px - x * pz;
        ang[2] += x * py - y * px;

        two_k += m * (vx * vx + vy * vy + vz * vz);
        two_u += m * state.phi[i];
    }

    let kinetic_energy = 0.5 * two_k;
    let potential_energy = 0.5 * two_u;
    let total_energy = kinetic_energy + potential_energy;

    if !total_mass.is_finite()
        || !mr.iter().all(|c| c.is_finite())
        || !p.iter().all(|c| c.is_finite())
        || !ang.iter().all(|c| c.is_finite())
        || !kinetic_energy.is_finite()
        || !potential_energy.is_finite()
        || !total_energy.is_finite()
    {
        return Err(GravityError::Overflow {
            context: "isolated diagnostics reduction",
        });
    }

    let (center_of_mass, center_of_mass_velocity) = if total_mass > 0.0 {
        let inv_m = total_mass.recip();
        let com = [
            norm_zero(mr[0] * inv_m),
            norm_zero(mr[1] * inv_m),
            norm_zero(mr[2] * inv_m),
        ];
        let vcm = [
            norm_zero(p[0] * inv_m),
            norm_zero(p[1] * inv_m),
            norm_zero(p[2] * inv_m),
        ];
        if !com.iter().all(|c| c.is_finite()) || !vcm.iter().all(|c| c.is_finite()) {
            return Err(GravityError::Overflow {
                context: "center of mass normalization",
            });
        }
        (Some(com), Some(vcm))
    } else {
        (None, None)
    };

    let virial_ratio = if potential_energy != 0.0 {
        let q = two_k / potential_energy.abs();
        q.is_finite().then_some(norm_zero(q))
    } else {
        None
    };

    Ok(IsolatedDiagnostics {
        total_mass: norm_zero(total_mass),
        center_of_mass,
        center_of_mass_velocity,
        linear_momentum: [norm_zero(p[0]), norm_zero(p[1]), norm_zero(p[2])],
        angular_momentum: [norm_zero(ang[0]), norm_zero(ang[1]), norm_zero(ang[2])],
        kinetic_energy: norm_zero(kinetic_energy),
        potential_energy: norm_zero(potential_energy),
        total_energy: norm_zero(total_energy),
        virial_ratio,
    })
}

#[cfg(test)]
mod tests {
    use cosmogenesis_core::{MatterKind, ParticleId, StepCount};

    use crate::{IsolatedDirectSolver, PlummerSoftening};

    use super::*;

    #[test]
    fn requires_evaluated_accelerations_and_handles_test_particles() {
        let u = CodeUnits::with_unit_g(1.0, 1.0).unwrap();
        let mut s = GravState::from_code_units(
            u,
            0.0,
            StepCount::new(0),
            vec![ParticleId::new(0), ParticleId::new(1)],
            vec![MatterKind::Baryonic, MatterKind::TestParticle],
            vec![2.0, 0.0],
            &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
            &[[0.0; 3], [0.0, 5.0, 0.0]],
        )
        .unwrap();
        assert!(matches!(
            compute_isolated_diagnostics(&s),
            Err(GravityError::AccelerationsNotEvaluated)
        ));

        let solver = IsolatedDirectSolver::new(PlummerSoftening::unsoftened());
        solver.evaluate(&mut s).unwrap();
        let d = compute_isolated_diagnostics(&s).unwrap();
        assert_eq!(d.total_mass, 2.0);
        assert_eq!(d.kinetic_energy, 0.0);
        assert_eq!(d.potential_energy, 0.0);
        assert_eq!(d.virial_ratio, None);
        assert_eq!(d.center_of_mass, Some([0.0, 0.0, 0.0]));
    }
}
