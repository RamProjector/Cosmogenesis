//! Structure-of-Arrays (`SoA`) gravitational particle state in internal code units.
//!
//! Storing `x`, `y`, `z`, `vx`, `vy`, `vz`, `ax`, `ay`, `az`, `mass`, and `phi`
//! in contiguous equal-length vectors keeps memory layout cache-friendly and
//! deterministic. All particle IDs are enforced strictly increasing so every
//! pairwise reduction runs in canonical order.
//!
//! Cached accelerations and specific potentials (`phi`) are explicitly gated by
//! `accelerations_valid` so integrators can reuse end-of-step forces (FSAL:
//! 1 force evaluation per step) while preventing stale reads after construction
//! or position updates.

use cosmogenesis_core::{
    CoordinateFrame, CosmicTime, Mass, MatterKind, ParticleId, StepCount, Vec3,
};

use crate::{CodeUnits, GravityError, units::norm_zero};

/// Owned SI particle arrays exported from [`GravState::to_si`].
///
/// Mirrors the SoA layout of `cosmogenesis-storage::ParticleSetV1` without
/// coupling `cosmogenesis-gravity` to serialization/storage dependencies.
#[derive(Debug, Clone, PartialEq)]
pub struct SiParticleArrays {
    /// Strictly increasing unique particle identifiers.
    pub ids: Vec<ParticleId>,
    /// Physical matter component tag for each particle.
    pub kinds: Vec<MatterKind>,
    /// Particle masses in kilograms (`kg`).
    pub masses_kg: Vec<Mass>,
    /// Particle positions in meters (`m`, proper Cartesian for isolated mode).
    pub positions_m: Vec<Vec3>,
    /// Particle velocities in `m s⁻¹` (proper for isolated mode).
    pub velocities_m_s: Vec<Vec3>,
    /// Coordinate time in seconds (`s`).
    pub time_s: CosmicTime,
    /// Discrete step counter.
    pub step: StepCount,
}

/// Structure-of-Arrays isolated Newtonian gravitational state in [`CodeUnits`].
#[derive(Debug, Clone, PartialEq)]
pub struct GravState {
    units: CodeUnits,
    frame: CoordinateFrame,
    time: f64,
    step: StepCount,
    pub(crate) ids: Vec<ParticleId>,
    kinds: Vec<MatterKind>,
    pub(crate) mass: Vec<f64>,
    pub(crate) x: Vec<f64>,
    pub(crate) y: Vec<f64>,
    pub(crate) z: Vec<f64>,
    pub(crate) vx: Vec<f64>,
    pub(crate) vy: Vec<f64>,
    pub(crate) vz: Vec<f64>,
    pub(crate) ax: Vec<f64>,
    pub(crate) ay: Vec<f64>,
    pub(crate) az: Vec<f64>,
    pub(crate) phi: Vec<f64>,
    pub(crate) accelerations_valid: bool,
}

impl GravState {
    /// Constructs a validated isolated Newtonian state directly in `units`.
    ///
    /// Enforces equal array lengths, strictly increasing `ids`, finite
    /// positions/velocities/masses, `mass >= 0`, and the `MatterKind` mass rule
    /// (`TestParticle` iff `mass == 0.0`).
    #[allow(clippy::too_many_arguments)]
    pub fn from_code_units(
        units: CodeUnits,
        time_code: f64,
        step: StepCount,
        ids: Vec<ParticleId>,
        kinds: Vec<MatterKind>,
        mass: Vec<f64>,
        positions: &[[f64; 3]],
        velocities: &[[f64; 3]],
    ) -> Result<Self, GravityError> {
        if !time_code.is_finite() {
            return Err(GravityError::InvalidState(format!(
                "time_code must be finite, got {time_code}"
            )));
        }
        let n = ids.len();
        if kinds.len() != n || mass.len() != n || positions.len() != n || velocities.len() != n {
            return Err(GravityError::InvalidState(format!(
                "mismatched particle array lengths: ids={n}, kinds={}, mass={}, pos={}, vel={}",
                kinds.len(),
                mass.len(),
                positions.len(),
                velocities.len()
            )));
        }

        let mut x = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        let mut z = Vec::with_capacity(n);
        let mut vx = Vec::with_capacity(n);
        let mut vy = Vec::with_capacity(n);
        let mut vz = Vec::with_capacity(n);
        let mut clean_mass = Vec::with_capacity(n);

        for i in 0..n {
            if i > 0 && ids[i] <= ids[i - 1] {
                return Err(GravityError::InvalidState(format!(
                    "particle ids must be strictly increasing: index {} ({}) <= index {} ({})",
                    i,
                    ids[i],
                    i - 1,
                    ids[i - 1]
                )));
            }
            let m = mass[i];
            if !m.is_finite() || m < 0.0 {
                return Err(GravityError::InvalidState(format!(
                    "particle {} mass must be finite and >= 0, got {m}",
                    ids[i]
                )));
            }
            let is_test = kinds[i] == MatterKind::TestParticle;
            if is_test && m != 0.0 {
                return Err(GravityError::InvalidState(format!(
                    "particle {} is test_particle and must have mass 0, got {m}",
                    ids[i]
                )));
            }
            if !is_test && m == 0.0 {
                return Err(GravityError::InvalidState(format!(
                    "particle {} has kind {:?} and must have mass > 0",
                    ids[i], kinds[i]
                )));
            }
            let p = positions[i];
            let v = velocities[i];
            if !p.iter().all(|c| c.is_finite()) {
                return Err(GravityError::InvalidState(format!(
                    "particle {} position must be finite, got {p:?}",
                    ids[i]
                )));
            }
            if !v.iter().all(|c| c.is_finite()) {
                return Err(GravityError::InvalidState(format!(
                    "particle {} velocity must be finite, got {v:?}",
                    ids[i]
                )));
            }
            clean_mass.push(norm_zero(m));
            x.push(norm_zero(p[0]));
            y.push(norm_zero(p[1]));
            z.push(norm_zero(p[2]));
            vx.push(norm_zero(v[0]));
            vy.push(norm_zero(v[1]));
            vz.push(norm_zero(v[2]));
        }

        Ok(Self {
            units,
            frame: CoordinateFrame::IsolatedCartesian,
            time: norm_zero(time_code),
            step,
            ids,
            kinds,
            mass: clean_mass,
            x,
            y,
            z,
            vx,
            vy,
            vz,
            ax: vec![0.0; n],
            ay: vec![0.0; n],
            az: vec![0.0; n],
            phi: vec![0.0; n],
            accelerations_valid: false,
        })
    }

    /// Constructs a validated isolated Newtonian state by scaling SI particle
    /// arrays into `units`.
    ///
    /// Rejects conversions that overflow `f64` or underflow a non-test-particle
    /// mass to `0.0`.
    #[allow(clippy::too_many_arguments)]
    pub fn from_si(
        units: CodeUnits,
        time: CosmicTime,
        step: StepCount,
        ids: &[ParticleId],
        kinds: &[MatterKind],
        masses_kg: &[Mass],
        positions_m: &[Vec3],
        velocities_m_s: &[Vec3],
    ) -> Result<Self, GravityError> {
        let time_code = time.as_seconds() / units.time_s();
        if !time_code.is_finite() {
            return Err(GravityError::Overflow {
                context: "converting time to code units",
            });
        }
        let n = ids.len();
        if kinds.len() != n
            || masses_kg.len() != n
            || positions_m.len() != n
            || velocities_m_s.len() != n
        {
            return Err(GravityError::InvalidState(format!(
                "mismatched SI particle array lengths: ids={n}, kinds={}, mass={}, pos={}, vel={}",
                kinds.len(),
                masses_kg.len(),
                positions_m.len(),
                velocities_m_s.len()
            )));
        }

        let l = units.length_m();
        let m_scale = units.mass_kg();
        let v_scale = units.velocity_m_s();

        let mut mass = Vec::with_capacity(n);
        let mut positions = Vec::with_capacity(n);
        let mut velocities = Vec::with_capacity(n);
        for i in 0..n {
            mass.push(masses_kg[i].as_kg() / m_scale);
            let p = positions_m[i].to_array();
            let v = velocities_m_s[i].to_array();
            positions.push([p[0] / l, p[1] / l, p[2] / l]);
            velocities.push([v[0] / v_scale, v[1] / v_scale, v[2] / v_scale]);
        }

        Self::from_code_units(
            units,
            time_code,
            step,
            ids.to_vec(),
            kinds.to_vec(),
            mass,
            &positions,
            &velocities,
        )
    }

    /// Exports particle state back to validated SI arrays (with `-0.0 → +0.0`
    /// normalization).
    pub fn to_si(&self) -> Result<SiParticleArrays, GravityError> {
        let time_s = CosmicTime::from_seconds(norm_zero(self.time * self.units.time_s()))?;
        let n = self.len();
        let l = self.units.length_m();
        let m_scale = self.units.mass_kg();
        let v_scale = self.units.velocity_m_s();

        let mut masses_kg = Vec::with_capacity(n);
        let mut positions_m = Vec::with_capacity(n);
        let mut velocities_m_s = Vec::with_capacity(n);
        for i in 0..n {
            let m_val = norm_zero(self.mass[i] * m_scale);
            if self.kinds[i] != MatterKind::TestParticle && m_val == 0.0 {
                return Err(GravityError::Overflow {
                    context: "mass underflowed to 0.0 during SI export",
                });
            }
            masses_kg.push(Mass::from_kg(m_val)?);
            positions_m.push(Vec3::try_new(
                norm_zero(self.x[i] * l),
                norm_zero(self.y[i] * l),
                norm_zero(self.z[i] * l),
            )?);
            velocities_m_s.push(Vec3::try_new(
                norm_zero(self.vx[i] * v_scale),
                norm_zero(self.vy[i] * v_scale),
                norm_zero(self.vz[i] * v_scale),
            )?);
        }

        Ok(SiParticleArrays {
            ids: self.ids.clone(),
            kinds: self.kinds.clone(),
            masses_kg,
            positions_m,
            velocities_m_s,
            time_s,
            step: self.step,
        })
    }

    /// Number of particles.
    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.ids.len()
    }

    /// Returns `true` if there are zero particles.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    /// Code-unit scaling of this state.
    #[inline]
    #[must_use]
    pub const fn units(&self) -> &CodeUnits {
        &self.units
    }

    /// Coordinate frame (`CoordinateFrame::IsolatedCartesian` in Slice 3A).
    #[inline]
    #[must_use]
    pub const fn coordinate_frame(&self) -> CoordinateFrame {
        self.frame
    }

    /// Current coordinate time in code units.
    #[inline]
    #[must_use]
    pub const fn time_code(&self) -> f64 {
        self.time
    }

    /// Current discrete step counter.
    #[inline]
    #[must_use]
    pub const fn step(&self) -> StepCount {
        self.step
    }

    /// Advances the stored coordinate time and step counter (called by integrators).
    #[inline]
    pub(crate) fn advance_clock(&mut self, new_time: f64, new_step: StepCount) {
        self.time = norm_zero(new_time);
        self.step = new_step;
    }

    /// Returns `true` if cached `ax`/`ay`/`az`/`phi` match the current positions.
    #[inline]
    #[must_use]
    pub const fn accelerations_valid(&self) -> bool {
        self.accelerations_valid
    }

    /// Particle identifiers (strictly increasing).
    #[inline]
    #[must_use]
    pub fn ids(&self) -> &[ParticleId] {
        &self.ids
    }

    /// Particle matter kinds.
    #[inline]
    #[must_use]
    pub fn kinds(&self) -> &[MatterKind] {
        &self.kinds
    }

    /// Particle masses in code units.
    #[inline]
    #[must_use]
    pub fn masses(&self) -> &[f64] {
        &self.mass
    }

    /// Position `[x, y, z]` of particle `index` in code units.
    #[inline]
    #[must_use]
    pub fn position(&self, index: usize) -> [f64; 3] {
        [self.x[index], self.y[index], self.z[index]]
    }

    /// Velocity `[vx, vy, vz]` of particle `index` in code units.
    #[inline]
    #[must_use]
    pub fn velocity(&self, index: usize) -> [f64; 3] {
        [self.vx[index], self.vy[index], self.vz[index]]
    }

    /// Acceleration `[ax, ay, az]` of particle `index` in code units, if evaluated.
    #[inline]
    #[must_use]
    pub fn acceleration(&self, index: usize) -> Option<[f64; 3]> {
        self.accelerations_valid
            .then_some([self.ax[index], self.ay[index], self.az[index]])
    }

    /// Specific gravitational potential `Φ_i` of particle `index` in code units,
    /// if evaluated.
    #[inline]
    #[must_use]
    pub fn potential(&self, index: usize) -> Option<f64> {
        self.accelerations_valid.then_some(self.phi[index])
    }

    /// Contiguous `x` coordinates in code units.
    #[inline]
    #[must_use]
    pub fn xs(&self) -> &[f64] {
        &self.x
    }

    /// Contiguous `y` coordinates in code units.
    #[inline]
    #[must_use]
    pub fn ys(&self) -> &[f64] {
        &self.y
    }

    /// Contiguous `z` coordinates in code units.
    #[inline]
    #[must_use]
    pub fn zs(&self) -> &[f64] {
        &self.z
    }

    /// Contiguous `vx` velocity components in code units.
    #[inline]
    #[must_use]
    pub fn vxs(&self) -> &[f64] {
        &self.vx
    }

    /// Contiguous `vy` velocity components in code units.
    #[inline]
    #[must_use]
    pub fn vys(&self) -> &[f64] {
        &self.vy
    }

    /// Contiguous `vz` velocity components in code units.
    #[inline]
    #[must_use]
    pub fn vzs(&self) -> &[f64] {
        &self.vz
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_invalid_state_invariants() {
        let u = CodeUnits::si();
        // Unsorted IDs.
        assert!(matches!(
            GravState::from_code_units(
                u,
                0.0,
                StepCount::new(0),
                vec![ParticleId::new(2), ParticleId::new(1)],
                vec![MatterKind::Baryonic, MatterKind::Baryonic],
                vec![1.0, 1.0],
                &[[0.0; 3], [1.0, 0.0, 0.0]],
                &[[0.0; 3], [0.0; 3]],
            ),
            Err(GravityError::InvalidState(_))
        ));
        // Massive test particle.
        assert!(matches!(
            GravState::from_code_units(
                u,
                0.0,
                StepCount::new(0),
                vec![ParticleId::new(0)],
                vec![MatterKind::TestParticle],
                vec![1.0],
                &[[0.0; 3]],
                &[[0.0; 3]],
            ),
            Err(GravityError::InvalidState(_))
        ));
        // Massless non-test particle.
        assert!(matches!(
            GravState::from_code_units(
                u,
                0.0,
                StepCount::new(0),
                vec![ParticleId::new(0)],
                vec![MatterKind::DarkMatter],
                vec![0.0],
                &[[0.0; 3]],
                &[[0.0; 3]],
            ),
            Err(GravityError::InvalidState(_))
        ));
    }
}
