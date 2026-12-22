//! Periodic comoving gravitational state, canonical comoving KDK leapfrog
//! integrator, comoving diagnostics, and Layzer–Irvine cosmic energy tracker.
//!
//! # Coordinate & Momentum Conventions
//!
//! References: Quinn et al. (1997), `arXiv:astro-ph/9710043`; Springel (2005),
//! *MNRAS* **364**, 1105–1134.
//!
//! - Comoving position `x ∈ [0, L)³` (`r = a x`).
//! - Peculiar velocity `v_pec = a ẋ`.
//! - **Canonical momentum per unit mass:** `p = a² ẋ = a v_pec` (stored in
//!   `px`, `py`, `pz` in code velocity units; note `a` is dimensionless).
//! - Static comoving gravitational potential `φ_com` solving
//!   `∇_x² φ_com = 4 π G [Σ_j m_j δ_per³(x - x_j) - M_tot / L³]`
//!   (related to physical peculiar potential by `φ_phys = φ_com / a`).
//! - Static comoving acceleration `g_com = -∇_x φ_com` (stored in `gx`, `gy`,
//!   `gz`), giving Hamilton's equations:
//!
//! ```text
//! dx / dt = p / a²       =>  Δx = p · ∫ dt / a² = p · D(a_1, a_2)
//! dp / dt = g_com / a    =>  Δp = g_com · ∫ dt / a = g_com · K(a_1, a_2)
//! ```
//!
//! This type is intentionally separate from [`crate::GravState`] so isolated
//! Newtonian proper velocities and comoving canonical momenta can never be
//! mixed silently.

use cosmogenesis_core::{
    CoordinateFrame, Mass, MatterKind, ParticleId, ScaleFactor, StepCount, TimeDelta, TimeStep,
    Vec3,
};
use cosmogenesis_cosmology::{
    CosmologyParams, comoving_drift_factor, comoving_kick_factor, scale_factor_after_elapsed,
};

use crate::{CodeUnits, ForceEvalReport, GravityError, units::norm_zero, vec3_norm};

/// Common interface implemented by deterministic periodic comoving gravity
/// solvers ([`crate::EwaldPeriodicSolver`], [`crate::PmPeriodicSolver`],
/// [`crate::PppmPeriodicSolver`], and [`crate::ComovingSolver`]).
pub trait PeriodicGravitySolver {
    /// Evaluates static comoving accelerations `g_com = -∇_x φ_com` and
    /// specific potentials `φ_com` in `state`'s code units, marking
    /// `state.accelerations_valid` on success.
    fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError>;
}

/// Wraps a finite coordinate `x` into `[0, box_size)` in code units, guarding
/// against IEEE-754 `(-tiny).rem_euclid(L) == L` and `-0.0`.
#[inline]
#[must_use]
pub fn wrap_periodic_code(x: f64, box_size: f64) -> f64 {
    let w = x.rem_euclid(box_size);
    if w >= box_size || w == 0.0 { 0.0 } else { w }
}

/// Owned SI arrays exported from [`ComovingState::to_si`].
#[derive(Debug, Clone, PartialEq)]
pub struct SiComovingArrays {
    /// Strictly increasing unique particle identifiers.
    pub ids: Vec<ParticleId>,
    /// Physical matter component tag for each particle.
    pub kinds: Vec<MatterKind>,
    /// Particle masses in kilograms (`kg`).
    pub masses_kg: Vec<Mass>,
    /// Comoving particle positions in meters (`m`), strictly in `[0, box_size_m)³`.
    pub positions_m: Vec<Vec3>,
    /// Specific canonical comoving momenta `p = a² ẋ = a v_pec` in `m s⁻¹`.
    pub canonical_momenta_m_s: Vec<Vec3>,
    /// Periodic cubic box side length `L` in comoving meters (`m`).
    pub box_size_m: f64,
    /// FLRW scale factor `a > 0`.
    pub scale_factor: ScaleFactor,
    /// Discrete step counter.
    pub step: StepCount,
}

/// Structure-of-Arrays periodic comoving gravitational state in [`CodeUnits`].
#[derive(Debug, Clone, PartialEq)]
pub struct ComovingState {
    units: CodeUnits,
    box_size: f64,
    scale_factor: ScaleFactor,
    step: StepCount,
    pub(crate) ids: Vec<ParticleId>,
    kinds: Vec<MatterKind>,
    pub(crate) mass: Vec<f64>,
    pub(crate) x: Vec<f64>,
    pub(crate) y: Vec<f64>,
    pub(crate) z: Vec<f64>,
    pub(crate) px: Vec<f64>,
    pub(crate) py: Vec<f64>,
    pub(crate) pz: Vec<f64>,
    pub(crate) gx: Vec<f64>,
    pub(crate) gy: Vec<f64>,
    pub(crate) gz: Vec<f64>,
    pub(crate) phi: Vec<f64>,
    pub(crate) accelerations_valid: bool,
}

impl ComovingState {
    /// Constructs a validated periodic comoving state in `units`.
    ///
    /// Expects `canonical_momenta` to hold `p = a² ẋ = a v_pec` and rejects
    /// out-of-box positions (`!(0.0..box_size).contains(&c)`) without silent
    /// wrapping.
    #[allow(clippy::too_many_arguments)]
    pub fn from_code_units(
        units: CodeUnits,
        box_size: f64,
        scale_factor: ScaleFactor,
        step: StepCount,
        ids: Vec<ParticleId>,
        kinds: Vec<MatterKind>,
        mass: Vec<f64>,
        positions: &[[f64; 3]],
        canonical_momenta: &[[f64; 3]],
    ) -> Result<Self, GravityError> {
        if !box_size.is_normal() || box_size <= 0.0 || !(box_size * units.length_m()).is_finite() {
            return Err(GravityError::InvalidBoxSize(format!(
                "box_size must be finite positive normal (and finite in SI), got {box_size}"
            )));
        }
        let n = ids.len();
        if kinds.len() != n
            || mass.len() != n
            || positions.len() != n
            || canonical_momenta.len() != n
        {
            return Err(GravityError::InvalidState(format!(
                "mismatched comoving particle array lengths: ids={n}, kinds={}, mass={}, pos={}, p={}",
                kinds.len(),
                mass.len(),
                positions.len(),
                canonical_momenta.len()
            )));
        }

        let mut x = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        let mut z = Vec::with_capacity(n);
        let mut px = Vec::with_capacity(n);
        let mut py = Vec::with_capacity(n);
        let mut pz = Vec::with_capacity(n);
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
            let pos = positions[i];
            for (axis, &c) in pos.iter().enumerate() {
                if !c.is_finite() || !(0.0..box_size).contains(&c) {
                    return Err(GravityError::InvalidState(format!(
                        "particle {} position[{axis}]={c} is outside [0, {box_size})",
                        ids[i]
                    )));
                }
            }
            let mom = canonical_momenta[i];
            if !mom.iter().all(|c| c.is_finite()) {
                return Err(GravityError::InvalidState(format!(
                    "particle {} canonical momentum must be finite, got {mom:?}",
                    ids[i]
                )));
            }
            clean_mass.push(norm_zero(m));
            x.push(norm_zero(pos[0]));
            y.push(norm_zero(pos[1]));
            z.push(norm_zero(pos[2]));
            px.push(norm_zero(mom[0]));
            py.push(norm_zero(mom[1]));
            pz.push(norm_zero(mom[2]));
        }

        Ok(Self {
            units,
            box_size,
            scale_factor,
            step,
            ids,
            kinds,
            mass: clean_mass,
            x,
            y,
            z,
            px,
            py,
            pz,
            gx: vec![0.0; n],
            gy: vec![0.0; n],
            gz: vec![0.0; n],
            phi: vec![0.0; n],
            accelerations_valid: false,
        })
    }

    /// Constructs a periodic comoving state from SI arrays whose velocities are
    /// already **specific canonical comoving momenta** `p = a² ẋ = a v_pec`.
    #[allow(clippy::too_many_arguments)]
    pub fn from_si(
        units: CodeUnits,
        box_size_m: f64,
        scale_factor: ScaleFactor,
        step: StepCount,
        ids: &[ParticleId],
        kinds: &[MatterKind],
        masses_kg: &[Mass],
        positions_m: &[Vec3],
        canonical_momenta_m_s: &[Vec3],
    ) -> Result<Self, GravityError> {
        if !box_size_m.is_normal() || box_size_m <= 0.0 {
            return Err(GravityError::InvalidBoxSize(format!(
                "box_size_m must be finite positive normal, got {box_size_m}"
            )));
        }
        let n = ids.len();
        if kinds.len() != n
            || masses_kg.len() != n
            || positions_m.len() != n
            || canonical_momenta_m_s.len() != n
        {
            return Err(GravityError::InvalidState(format!(
                "mismatched SI comoving array lengths: ids={n}, kinds={}, mass={}, pos={}, p={}",
                kinds.len(),
                masses_kg.len(),
                positions_m.len(),
                canonical_momenta_m_s.len()
            )));
        }
        let l_scale = units.length_m();
        let m_scale = units.mass_kg();
        let v_scale = units.velocity_m_s();
        let box_size = box_size_m / l_scale;

        let mut mass = Vec::with_capacity(n);
        let mut positions = Vec::with_capacity(n);
        let mut momenta = Vec::with_capacity(n);
        for i in 0..n {
            mass.push(masses_kg[i].as_kg() / m_scale);
            let pos = positions_m[i].to_array();
            for (axis, &c) in pos.iter().enumerate() {
                if !(0.0..box_size_m).contains(&c) {
                    return Err(GravityError::InvalidState(format!(
                        "particle {} SI position[{axis}]={c} is outside [0, {box_size_m})",
                        ids[i]
                    )));
                }
            }
            let wrap_scaled = |c: f64| {
                let s = c / l_scale;
                if s >= box_size { 0.0 } else { s }
            };
            positions.push([
                wrap_scaled(pos[0]),
                wrap_scaled(pos[1]),
                wrap_scaled(pos[2]),
            ]);
            let p = canonical_momenta_m_s[i].to_array();
            momenta.push([p[0] / v_scale, p[1] / v_scale, p[2] / v_scale]);
        }

        Self::from_code_units(
            units,
            box_size,
            scale_factor,
            step,
            ids.to_vec(),
            kinds.to_vec(),
            mass,
            &positions,
            &momenta,
        )
    }

    /// Constructs a periodic comoving state from SI arrays whose velocities are
    /// physical **peculiar velocities** `v_pec = a ẋ`, converting to `p = a v_pec`.
    #[allow(clippy::too_many_arguments)]
    pub fn from_si_peculiar(
        units: CodeUnits,
        box_size_m: f64,
        scale_factor: ScaleFactor,
        step: StepCount,
        ids: &[ParticleId],
        kinds: &[MatterKind],
        masses_kg: &[Mass],
        positions_m: &[Vec3],
        peculiar_velocities_m_s: &[Vec3],
    ) -> Result<Self, GravityError> {
        let a = scale_factor.get();
        let mut canonical = Vec::with_capacity(peculiar_velocities_m_s.len());
        for v in peculiar_velocities_m_s {
            canonical.push(v.checked_scale(a)?);
        }
        Self::from_si(
            units,
            box_size_m,
            scale_factor,
            step,
            ids,
            kinds,
            masses_kg,
            positions_m,
            &canonical,
        )
    }

    /// Exports particle state back to validated SI arrays (`p = a² ẋ = a v_pec`).
    ///
    /// For non-power-of-two `CodeUnits`, any scaled coordinate that rounds up
    /// to `box_size_m` is mapped to `0.0` (the identical point on the periodic
    /// torus) so `[0, box_size_m)` holds strictly.
    pub fn to_si(&self) -> Result<SiComovingArrays, GravityError> {
        let l_scale = self.units.length_m();
        let m_scale = self.units.mass_kg();
        let v_scale = self.units.velocity_m_s();
        let box_size_m = self.box_size * l_scale;
        if !box_size_m.is_finite() || box_size_m <= 0.0 {
            return Err(GravityError::Overflow {
                context: "exporting comoving box_size_m",
            });
        }
        let n = self.len();
        let mut masses_kg = Vec::with_capacity(n);
        let mut positions_m = Vec::with_capacity(n);
        let mut canonical_momenta_m_s = Vec::with_capacity(n);

        for i in 0..n {
            let m_val = norm_zero(self.mass[i] * m_scale);
            if self.kinds[i] != MatterKind::TestParticle && m_val == 0.0 {
                return Err(GravityError::Overflow {
                    context: "mass underflowed to 0.0 during SI comoving export",
                });
            }
            masses_kg.push(Mass::from_kg(m_val)?);
            let scale_x = |c: f64| {
                let s = norm_zero(c * l_scale);
                if s >= box_size_m { 0.0 } else { s }
            };
            positions_m.push(Vec3::try_new(
                scale_x(self.x[i]),
                scale_x(self.y[i]),
                scale_x(self.z[i]),
            )?);
            canonical_momenta_m_s.push(Vec3::try_new(
                norm_zero(self.px[i] * v_scale),
                norm_zero(self.py[i] * v_scale),
                norm_zero(self.pz[i] * v_scale),
            )?);
        }

        Ok(SiComovingArrays {
            ids: self.ids.clone(),
            kinds: self.kinds.clone(),
            masses_kg,
            positions_m,
            canonical_momenta_m_s,
            box_size_m,
            scale_factor: self.scale_factor,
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

    /// Always [`CoordinateFrame::ComovingPeriodic`].
    #[inline]
    #[must_use]
    pub const fn coordinate_frame(&self) -> CoordinateFrame {
        CoordinateFrame::ComovingPeriodic
    }

    /// Code-unit scaling of this state.
    #[inline]
    #[must_use]
    pub const fn units(&self) -> &CodeUnits {
        &self.units
    }

    /// Periodic cubic box side length `L` in comoving code length units.
    #[inline]
    #[must_use]
    pub const fn box_size(&self) -> f64 {
        self.box_size
    }

    /// Current FLRW scale factor `a > 0`.
    #[inline]
    #[must_use]
    pub const fn scale_factor(&self) -> ScaleFactor {
        self.scale_factor
    }

    /// Current discrete step counter.
    #[inline]
    #[must_use]
    pub const fn step(&self) -> StepCount {
        self.step
    }

    /// Returns `true` if cached `gx`/`gy`/`gz`/`phi` match current positions.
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

    /// Comoving position `[x, y, z]` of particle `index` in `[0, L)³`.
    #[inline]
    #[must_use]
    pub fn position(&self, index: usize) -> [f64; 3] {
        [self.x[index], self.y[index], self.z[index]]
    }

    /// Specific canonical comoving momentum `p = a² ẋ = a v_pec` of particle `index`.
    #[inline]
    #[must_use]
    pub fn canonical_momentum(&self, index: usize) -> [f64; 3] {
        [self.px[index], self.py[index], self.pz[index]]
    }

    /// Physical peculiar velocity `v_pec = p / a` of particle `index` in code units.
    #[inline]
    #[must_use]
    pub fn peculiar_velocity(&self, index: usize) -> [f64; 3] {
        let inv_a = self.scale_factor.get().recip();
        [
            self.px[index] * inv_a,
            self.py[index] * inv_a,
            self.pz[index] * inv_a,
        ]
    }

    /// Static comoving acceleration `g_com = -∇_x φ_com` (in code units) of
    /// particle `index`, if evaluated (`dp/dt = g_com / a`).
    #[inline]
    #[must_use]
    pub fn comoving_acceleration(&self, index: usize) -> Option<[f64; 3]> {
        self.accelerations_valid
            .then_some([self.gx[index], self.gy[index], self.gz[index]])
    }

    /// Static comoving specific potential `φ_com` (in code units) of particle
    /// `index`, if evaluated (`φ_phys = φ_com / a`).
    #[inline]
    #[must_use]
    pub fn comoving_potential(&self, index: usize) -> Option<f64> {
        self.accelerations_valid.then_some(self.phi[index])
    }
}

/// Report returned by a completed [`step_kdk_comoving`] call.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ComovingStepReport {
    /// Starting scale factor `a_n`.
    pub a_start: ScaleFactor,
    /// Geometric midpoint scale factor `a_mid = sqrt(a_n a_{n+1})`.
    pub a_mid: ScaleFactor,
    /// Ending scale factor `a_{n+1}`.
    pub a_end: ScaleFactor,
    /// Drift factor `∫_{a_n}^{a_{n+1}} dt / a²` in code time units.
    pub drift_factor_code: f64,
    /// Opening half-kick factor `∫_{a_n}^{a_mid} dt / a` in code time units.
    pub kick1_factor_code: f64,
    /// Closing half-kick factor `∫_{a_mid}^{a_{n+1}} dt / a` in code time units.
    pub kick2_factor_code: f64,
    /// Force evaluation summary at `a_{n+1}`.
    pub force: ForceEvalReport,
    /// Number of force evaluations (`2` on priming step, `1` via FSAL reuse).
    pub force_evaluations: u8,
    /// `true` if any pair had minimum-image distance `< ε` (`ε > 0`).
    pub softening_breached: bool,
}

/// Advances a periodic [`ComovingState`] from its current scale factor `a_n` to
/// `a_next > a_n` using the symplectic canonical comoving KDK leapfrog
/// (Quinn et al. 1997; Springel 2005):
///
/// 1. `a_mid = exp(½ (ln a_n + ln a_next))`
/// 2. `p_{n+1/2} = p_n + K(a_n, a_mid) · g_com(x_n)`
/// 3. `x_{n+1}   = wrap_L(x_n + D(a_n, a_next) · p_{n+1/2})`
/// 4. Evaluate `g_com(x_{n+1}), φ_com(x_{n+1})`
/// 5. `p_{n+1}   = p_{n+1/2} + K(a_mid, a_next) · g_com(x_{n+1})`
///
/// On mid-step error (e.g. `ZeroSeparation`), `scale_factor` and `step` are not
/// incremented and `accelerations_valid` is cleared; reload the last checkpoint.
pub fn step_kdk_comoving<S: PeriodicGravitySolver + ?Sized>(
    state: &mut ComovingState,
    a_next: ScaleFactor,
    cosmology: &CosmologyParams,
    solver: &S,
) -> Result<ComovingStepReport, GravityError> {
    let a_start = state.scale_factor;
    if a_next.get() <= a_start.get() {
        return Err(GravityError::InvalidTimeStep(format!(
            "comoving KDK requires strictly expanding step a_next > a_start ({} <= {})",
            a_next.get(),
            a_start.get()
        )));
    }
    let a_mid_val = (0.5 * (a_start.get().ln() + a_next.get().ln())).exp();
    if !(a_mid_val > a_start.get() && a_mid_val < a_next.get()) {
        return Err(GravityError::InvalidTimeStep(format!(
            "comoving step [{}, {}] is too small to resolve geometric midpoint",
            a_start.get(),
            a_next.get()
        )));
    }
    let a_mid = ScaleFactor::new(a_mid_val)?;
    let new_step = state.step.checked_next()?;

    let t_scale = state.units.time_s();
    let drift_code = comoving_drift_factor(cosmology, a_start, a_next)?.as_seconds() / t_scale;
    let kick1_code = comoving_kick_factor(cosmology, a_start, a_mid)?.as_seconds() / t_scale;
    let kick2_code = comoving_kick_factor(cosmology, a_mid, a_next)?.as_seconds() / t_scale;
    if !drift_code.is_finite()
        || drift_code <= 0.0
        || !kick1_code.is_finite()
        || kick1_code <= 0.0
        || !kick2_code.is_finite()
        || kick2_code <= 0.0
    {
        return Err(GravityError::InvalidTimeStep(format!(
            "non-positive or non-finite drift/kick factors: D={drift_code}, K1={kick1_code}, K2={kick2_code}"
        )));
    }

    let mut force_evaluations = 0u8;
    let mut softening_breached = false;
    if !state.accelerations_valid {
        let prime = solver.evaluate(state)?;
        if !state.accelerations_valid {
            return Err(GravityError::AccelerationsNotEvaluated);
        }
        force_evaluations += 1;
        softening_breached |= prime.min_separation_below_softening;
    }

    let n = state.len();
    let box_l = state.box_size;
    state.accelerations_valid = false;

    for i in 0..n {
        let pxh = state.px[i] + kick1_code * state.gx[i];
        let pyh = state.py[i] + kick1_code * state.gy[i];
        let pzh = state.pz[i] + kick1_code * state.gz[i];
        let xn_raw = state.x[i] + drift_code * pxh;
        let yn_raw = state.y[i] + drift_code * pyh;
        let zn_raw = state.z[i] + drift_code * pzh;
        if !pxh.is_finite()
            || !pyh.is_finite()
            || !pzh.is_finite()
            || !xn_raw.is_finite()
            || !yn_raw.is_finite()
            || !zn_raw.is_finite()
        {
            return Err(GravityError::Overflow {
                context: "comoving KDK opening kick or drift",
            });
        }
        state.px[i] = pxh;
        state.py[i] = pyh;
        state.pz[i] = pzh;
        state.x[i] = wrap_periodic_code(xn_raw, box_l);
        state.y[i] = wrap_periodic_code(yn_raw, box_l);
        state.z[i] = wrap_periodic_code(zn_raw, box_l);
    }

    let force = solver.evaluate(state)?;
    if !state.accelerations_valid {
        return Err(GravityError::AccelerationsNotEvaluated);
    }
    force_evaluations += 1;
    softening_breached |= force.min_separation_below_softening;

    for i in 0..n {
        let pxn = state.px[i] + kick2_code * state.gx[i];
        let pyn = state.py[i] + kick2_code * state.gy[i];
        let pzn = state.pz[i] + kick2_code * state.gz[i];
        if !pxn.is_finite() || !pyn.is_finite() || !pzn.is_finite() {
            state.accelerations_valid = false;
            return Err(GravityError::Overflow {
                context: "comoving KDK closing kick",
            });
        }
        state.px[i] = pxn;
        state.py[i] = pyn;
        state.pz[i] = pzn;
    }

    state.scale_factor = a_next;
    state.step = new_step;

    Ok(ComovingStepReport {
        a_start,
        a_mid,
        a_end: a_next,
        drift_factor_code: drift_code,
        kick1_factor_code: kick1_code,
        kick2_factor_code: kick2_code,
        force,
        force_evaluations,
        softening_breached,
    })
}

/// Advances a periodic [`ComovingState`] by a fixed positive logarithmic scale
/// factor increment `Δln a > 0` (`a_next = a · exp(Δln a)`).
pub fn step_kdk_comoving_dln_a<S: PeriodicGravitySolver + ?Sized>(
    state: &mut ComovingState,
    dln_a: f64,
    cosmology: &CosmologyParams,
    solver: &S,
) -> Result<ComovingStepReport, GravityError> {
    if !dln_a.is_finite() || dln_a <= 0.0 {
        return Err(GravityError::InvalidTimeStep(format!(
            "dln_a must be finite and > 0, got {dln_a}"
        )));
    }
    let a_next_val = state.scale_factor.get() * dln_a.exp();
    let a_next = ScaleFactor::new(a_next_val)?;
    step_kdk_comoving(state, a_next, cosmology, solver)
}

/// Advances a periodic [`ComovingState`] by a fixed positive cosmic time step
/// `dt` using `cosmogenesis_cosmology::scale_factor_after_elapsed`.
pub fn step_kdk_comoving_dt<S: PeriodicGravitySolver + ?Sized>(
    state: &mut ComovingState,
    dt: TimeStep,
    cosmology: &CosmologyParams,
    solver: &S,
) -> Result<ComovingStepReport, GravityError> {
    let delta = TimeDelta::from_seconds(dt.as_seconds())?;
    let a_next = scale_factor_after_elapsed(cosmology, state.scale_factor, delta)?;
    step_kdk_comoving(state, a_next, cosmology, solver)
}

/// Comoving mechanical diagnostics in code units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ComovingDiagnostics {
    /// Total particle mass `M = Σ m_i`.
    pub total_mass: f64,
    /// Total canonical comoving momentum `P_can = Σ m_i p_i` (conserved in
    /// periodic comoving gravity to floating-point roundoff).
    pub canonical_momentum: [f64; 3],
    /// Peculiar kinetic energy `K_pec = ½ a⁻² Σ m_i |p_i|² = ½ Σ m_i |v_pec,i|²`.
    pub peculiar_kinetic_energy: f64,
    /// Comoving potential energy `U_com = ½ Σ m_i φ_com,i` (includes constant
    /// Ewald neutralizing-background and self-energy term so `U_com` is
    /// independent of the Ewald splitting parameter `α`).
    pub comoving_potential_energy: f64,
    /// Physical peculiar potential energy `U_phys = U_com / a`.
    pub physical_potential_energy: f64,
    /// Combined Layzer–Irvine state term `a (K_pec + U_phys) = a K_pec + U_com`.
    pub comoving_energy_term: f64,
    /// Virial-like ratio `2 K_pec / |U_phys|` (`None` when `U_phys == 0`).
    ///
    /// Note: includes the constant Ewald lattice self-energy in `U_phys`; for
    /// near-uniform small-`N` lattices this is dominated by lattice geometry
    /// rather than virialized halo equilibrium.
    pub virial_ratio: Option<f64>,
}

impl ComovingDiagnostics {
    /// Euclidean norm `|P_can|` of total canonical comoving momentum.
    #[inline]
    #[must_use]
    pub fn canonical_momentum_norm(&self) -> f64 {
        vec3_norm(self.canonical_momentum)
    }
}

/// Computes `O(N)` comoving diagnostics from `state`.
///
/// Requires `state.accelerations_valid() == true`; returns
/// [`GravityError::AccelerationsNotEvaluated`] otherwise.
pub fn compute_comoving_diagnostics(
    state: &ComovingState,
) -> Result<ComovingDiagnostics, GravityError> {
    if !state.accelerations_valid {
        return Err(GravityError::AccelerationsNotEvaluated);
    }
    let a = state.scale_factor.get();
    let inv_a = a.recip();
    let mut total_mass = 0.0_f64;
    let mut p_can = [0.0_f64; 3];
    let mut sum_m_p2 = 0.0_f64;
    let mut two_u_com = 0.0_f64;

    for i in 0..state.len() {
        let m = state.mass[i];
        if m == 0.0 {
            continue;
        }
        let px = state.px[i];
        let py = state.py[i];
        let pz = state.pz[i];
        total_mass += m;
        p_can[0] += m * px;
        p_can[1] += m * py;
        p_can[2] += m * pz;
        sum_m_p2 += m * (px * px + py * py + pz * pz);
        two_u_com += m * state.phi[i];
    }

    let k_pec = 0.5 * sum_m_p2 * inv_a * inv_a;
    let u_com = 0.5 * two_u_com;
    let u_phys = u_com * inv_a;
    let energy_term = 0.5 * sum_m_p2 * inv_a + u_com;

    if !total_mass.is_finite()
        || !p_can.iter().all(|c| c.is_finite())
        || !k_pec.is_finite()
        || !u_com.is_finite()
        || !u_phys.is_finite()
        || !energy_term.is_finite()
    {
        return Err(GravityError::Overflow {
            context: "comoving diagnostics reduction",
        });
    }

    let virial_ratio = if u_phys != 0.0 {
        let q = (2.0 * k_pec) / u_phys.abs();
        q.is_finite().then_some(norm_zero(q))
    } else {
        None
    };

    Ok(ComovingDiagnostics {
        total_mass: norm_zero(total_mass),
        canonical_momentum: [
            norm_zero(p_can[0]),
            norm_zero(p_can[1]),
            norm_zero(p_can[2]),
        ],
        peculiar_kinetic_energy: norm_zero(k_pec),
        comoving_potential_energy: norm_zero(u_com),
        physical_potential_energy: norm_zero(u_phys),
        comoving_energy_term: norm_zero(energy_term),
        virial_ratio,
    })
}

/// Snapshot of the Layzer–Irvine cosmic energy integral residual:
/// `I(a) = Δ[a (K_pec + U_phys)] + ∫_{a_0}^{a} K_pec(a') da' = 0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayzerIrvineStatus {
    /// Current scale factor `a`.
    pub scale_factor: ScaleFactor,
    /// `Δ[a (K_pec + U_phys)] = (a K_pec + U_com) - (a_0 K_pec,0 + U_com,0)`.
    pub delta_energy_term: f64,
    /// Accumulated trapezoidal integral `∫_{a_0}^{a} K_pec da'`.
    pub integral_k_da: f64,
    /// Raw Layzer–Irvine residual `delta_energy_term + integral_k_da` (code energy).
    pub raw_residual: f64,
    /// `raw_residual / |U_com|` (`= raw_residual / |a U_phys|`; `None` if
    /// `U_com == 0`). Note: for runs initialized from a near-uniform periodic
    /// lattice, `U_com` begins strictly positive (Wigner lattice energy) and
    /// crosses zero during collapse, so this instantaneous ratio spikes near
    /// the zero-crossing even when the physical residual is tiny; prefer
    /// [`Self::relative_to_delta_u`] across that transition.
    pub relative_residual: Option<f64>,
    /// `raw_residual / |U_com - U_com,0|` — avoids dividing by the constant Ewald
    /// Madelung lattice self-energy offset when perturbations are small (`None`
    /// if `U_com == U_com,0`).
    pub relative_to_delta_u: Option<f64>,
    /// `raw_residual / (a K_pec + |∫ K_pec da|)` — kinetic-scale normalization
    /// (`None` if denominator is `0`).
    pub relative_to_kinetic: Option<f64>,
}

/// Accumulates the Layzer–Irvine cosmic energy integral `∫ K_pec da` using the
/// second-order trapezoidal rule across sequential comoving steps.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayzerIrvineTracker {
    initial_energy_term: f64,
    initial_u_com: f64,
    last_a: f64,
    last_k_pec: f64,
    integral_k_da: f64,
}

impl LayzerIrvineTracker {
    /// Initializes a tracker at scale factor `a_0` from the initial evaluated
    /// [`ComovingDiagnostics`].
    #[must_use]
    pub fn new(a_0: ScaleFactor, initial: &ComovingDiagnostics) -> Self {
        Self {
            initial_energy_term: initial.comoving_energy_term,
            initial_u_com: initial.comoving_potential_energy,
            last_a: a_0.get(),
            last_k_pec: initial.peculiar_kinetic_energy,
            integral_k_da: 0.0,
        }
    }

    /// Updates the trapezoidal integral `∫ K_pec da` to `a` and returns the
    /// current [`LayzerIrvineStatus`].
    pub fn update(
        &mut self,
        a: ScaleFactor,
        current: &ComovingDiagnostics,
    ) -> Result<LayzerIrvineStatus, GravityError> {
        let a_val = a.get();
        let da = a_val - self.last_a;
        let inc = 0.5 * (self.last_k_pec + current.peculiar_kinetic_energy) * da;
        let next_int = self.integral_k_da + inc;
        if !next_int.is_finite() {
            return Err(GravityError::Overflow {
                context: "Layzer-Irvine integral_k_da",
            });
        }
        self.integral_k_da = next_int;
        self.last_a = a_val;
        self.last_k_pec = current.peculiar_kinetic_energy;

        let delta_energy_term = current.comoving_energy_term - self.initial_energy_term;
        let raw_residual = delta_energy_term + self.integral_k_da;
        let u_abs = current.comoving_potential_energy.abs();
        let relative_residual = (u_abs > 0.0).then_some(raw_residual / u_abs);
        let du_abs = (current.comoving_potential_energy - self.initial_u_com).abs();
        let relative_to_delta_u = (du_abs > 0.0).then_some(raw_residual / du_abs);
        let k_scale = a_val * current.peculiar_kinetic_energy + self.integral_k_da.abs();
        let relative_to_kinetic = (k_scale > 0.0).then_some(raw_residual / k_scale);

        Ok(LayzerIrvineStatus {
            scale_factor: a,
            delta_energy_term,
            integral_k_da: self.integral_k_da,
            raw_residual,
            relative_residual,
            relative_to_delta_u,
            relative_to_kinetic,
        })
    }

    /// Current accumulated `∫_{a_0}^{a} K_pec da'`.
    #[inline]
    #[must_use]
    pub const fn integral_k_da(&self) -> f64 {
        self.integral_k_da
    }
}
