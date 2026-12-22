//! Symplectic Kick–Drift–Kick (KDK) velocity-Verlet leapfrog integrator for
//! isolated Newtonian N-body systems.
//!
//! For a constant positive timestep `Δt` (in code units):
//!
//! 1. **Kick (`Δt / 2`):** `v_i(t + Δt/2) = v_i(t) + (Δt / 2) a_i(t)`
//! 2. **Drift (`Δt`):**    `x_i(t + Δt)   = x_i(t) + Δt v_i(t + Δt/2)`
//! 3. **Force evaluation:** `a_i(t + Δt)  = a(x(t + Δt))`
//! 4. **Kick (`Δt / 2`):** `v_i(t + Δt)   = v_i(t + Δt/2) + (Δt / 2) a_i(t + Δt)`
//!
//! The integrator is time-reversible, second-order accurate (`O(Δt²)` global
//! error), symplectic for fixed `Δt` (preserving a shadow Hamiltonian so energy
//! error stays bounded without secular drift), and uses First-Same-As-Last
//! (FSAL) reuse of cached `a_i(t + Δt)` so consecutive steps require only one
//! force evaluation each. On the first step or after loading a checkpoint
//! (where `accelerations_valid == false`), `a_i(t)` is evaluated automatically
//! before the first half-kick.
//!
//! **Adaptive-timestep note:** Changing `Δt` dynamically as a function of the
//! current state breaks exact symplecticity and time-reversibility; adaptive
//! stepping (added in Phase 3C) will document that tradeoff explicitly.

use cosmogenesis_core::{CoordinateFrame, TimeStep};

use crate::{ForceEvalReport, GravState, GravityError, IsolatedDirectSolver};

/// Report returned by a completed [`step_kdk_isolated`] call.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepReport {
    /// Timestep actually executed, in code units.
    pub dt_code: f64,
    /// Force evaluation summary at the end of the step (`t + Δt`).
    pub force: ForceEvalReport,
    /// Number of force evaluations performed during this step (`2` if initial
    /// accelerations had to be computed first, `1` when reused via FSAL).
    pub force_evaluations: u8,
    /// `true` if any pair approached closer than `ε > 0` at `t + Δt` (or during
    /// an initial priming evaluation on step start).
    pub softening_breached: bool,
}

/// Advances an isolated Newtonian [`GravState`] by one KDK leapfrog step of
/// length `dt_code > 0` (in `state.units()` time units).
///
/// Validates `dt_code`, coordinate frame, and `StepCount` overflow before
/// mutating positions or velocities. If a mid-step failure occurs (such as
/// [`GravityError::ZeroSeparation`] at `t + Δt`), `state.time_code()` and
/// `state.step()` are not incremented, `state.accelerations_valid()` is `false`,
/// and the caller should reload the previous checkpoint rather than continuing
/// from the partially updated arrays.
pub fn step_kdk_isolated(
    state: &mut GravState,
    dt_code: f64,
    solver: &IsolatedDirectSolver,
) -> Result<StepReport, GravityError> {
    if state.coordinate_frame() != CoordinateFrame::IsolatedCartesian {
        return Err(GravityError::InvalidState(format!(
            "step_kdk_isolated requires IsolatedCartesian frame, got {:?}",
            state.coordinate_frame()
        )));
    }
    if !dt_code.is_finite() || dt_code <= 0.0 {
        return Err(GravityError::InvalidTimeStep(format!(
            "dt_code must be finite and > 0, got {dt_code}"
        )));
    }
    let half_dt = 0.5 * dt_code;
    if half_dt == 0.0 {
        return Err(GravityError::InvalidTimeStep(format!(
            "dt_code={dt_code} underflows 0.5 * dt_code to 0.0"
        )));
    }
    let new_time = state.time_code() + dt_code;
    if !new_time.is_finite() {
        return Err(GravityError::InvalidTimeStep(
            "accumulated coordinate time overflowed f64".to_owned(),
        ));
    }
    if !(dt_code * state.units().time_s()).is_finite() {
        return Err(GravityError::InvalidTimeStep(
            "dt_code overflows SI seconds".to_owned(),
        ));
    }
    let new_step = state.step().checked_next()?;

    let mut force_evaluations = 0u8;
    let mut softening_breached = false;
    if !state.accelerations_valid() {
        let prime = solver.evaluate(state)?;
        force_evaluations += 1;
        softening_breached |= prime.min_separation_below_softening;
    }

    let n = state.len();
    state.accelerations_valid = false;

    // 1. Half-kick K(dt/2) and 2. Full drift D(dt).
    for i in 0..n {
        let vxh = state.vx[i] + half_dt * state.ax[i];
        let vyh = state.vy[i] + half_dt * state.ay[i];
        let vzh = state.vz[i] + half_dt * state.az[i];
        let xn = state.x[i] + dt_code * vxh;
        let yn = state.y[i] + dt_code * vyh;
        let zn = state.z[i] + dt_code * vzh;
        if !vxh.is_finite()
            || !vyh.is_finite()
            || !vzh.is_finite()
            || !xn.is_finite()
            || !yn.is_finite()
            || !zn.is_finite()
        {
            return Err(GravityError::Overflow {
                context: "KDK half-kick or drift",
            });
        }
        state.vx[i] = vxh;
        state.vy[i] = vyh;
        state.vz[i] = vzh;
        state.x[i] = xn;
        state.y[i] = yn;
        state.z[i] = zn;
    }

    // 3. Recompute accelerations at t + dt.
    let force = solver.evaluate(state)?;
    force_evaluations += 1;
    softening_breached |= force.min_separation_below_softening;

    // 4. Closing half-kick K(dt/2).
    for i in 0..n {
        let vxn = state.vx[i] + half_dt * state.ax[i];
        let vyn = state.vy[i] + half_dt * state.ay[i];
        let vzn = state.vz[i] + half_dt * state.az[i];
        if !vxn.is_finite() || !vyn.is_finite() || !vzn.is_finite() {
            state.accelerations_valid = false;
            return Err(GravityError::Overflow {
                context: "KDK closing half-kick",
            });
        }
        state.vx[i] = vxn;
        state.vy[i] = vyn;
        state.vz[i] = vzn;
    }

    state.advance_clock(new_time, new_step);
    Ok(StepReport {
        dt_code,
        force,
        force_evaluations,
        softening_breached,
    })
}

/// Convenience wrapper converting an SI [`TimeStep`] into `state.units()` and
/// invoking [`step_kdk_isolated`].
pub fn step_kdk_isolated_si(
    state: &mut GravState,
    dt: TimeStep,
    solver: &IsolatedDirectSolver,
) -> Result<StepReport, GravityError> {
    let dt_code = dt.as_seconds() / state.units().time_s();
    step_kdk_isolated(state, dt_code, solver)
}
