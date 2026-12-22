//! Global fixed and adaptive CFL/acceleration timestep selection.
//!
//! Adaptive steps are *time-reversible*: given the criterion step `τ` and the
//! previous step `h`, the next step `h'` solves the symmetric (harmonic-mean)
//! equation `2 h h' / (h + h') = τ`, i.e. `h' = τ h / (2h − τ)` (Binney &
//! Tremaine, *Galactic Dynamics* 2nd ed., §3.4; Dehnen 2022, arXiv:2212.09745).
//! The equation is a symmetric function of `h` and `h'`, so time-reversed
//! dynamics regenerate the forward step sequence (up to the clamps, which are
//! inherently one-sided). Without a previous step (first step) or when the
//! equation has no positive solution (`2h ≤ τ`, a sudden relaxation), the
//! criterion step `τ` is used directly.

use cosmogenesis_core::{ScaleFactor, TimeDelta};
use cosmogenesis_cosmology::{CosmologyParams, scale_factor_after_elapsed};

use crate::{EngineError, TimestepController, config::DEFAULT_ADAPTIVE_MAX_DLN_A};

/// Record of a bound clamp applied while proposing a timestep.
#[derive(Debug, Clone, PartialEq)]
pub struct ClampInfo {
    /// Unclamped proposed value.
    pub requested: f64,
    /// Clamped value actually selected.
    pub clamped: f64,
    /// Bound label (`"min_dt"`, `"max_dt"`, `"min_dln_a"`, `"max_dln_a"`, `"target_stop"`).
    pub bound: &'static str,
    /// Unit (`"s"` or `"dln_a"`).
    pub unit: &'static str,
}

/// Proposed step size for an isolated Newtonian run.
#[derive(Debug, Clone, PartialEq)]
pub struct ProposedIsolatedStep {
    /// Physical timestep in SI seconds (`> 0`).
    pub dt_s: f64,
    /// `true` if this step lands directly on `target_time_s`.
    pub hits_target: bool,
    /// Any bound clamps applied (to emit as `EventKind::TimestepClamped`).
    pub clamps: Vec<ClampInfo>,
}

/// Proposed step endpoint for a periodic comoving run.
#[derive(Debug, Clone, PartialEq)]
pub struct ProposedComovingStep {
    /// Target scale factor `a_next > a_current`.
    pub a_next: ScaleFactor,
    /// `true` if this step lands directly on `target_a`.
    pub hits_target: bool,
    /// Any bound clamps applied.
    pub clamps: Vec<ClampInfo>,
}

/// Outcome of the time-reversible step-size equation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReversibleStep {
    /// Selected next step `h' > 0` in SI seconds.
    pub dt_s: f64,
    /// `true` when the symmetric equation was solved (`2h > τ` and a previous
    /// step existed); `false` when the criterion step `τ` was used directly.
    pub symmetrized: bool,
}

/// Solves the time-reversible step-size equation `2 h h' / (h + h') = τ` for
/// `h'` given the previous step `h` and the criterion step `τ` (both in SI
/// seconds). With `prev_dt_s = None` (first step) or when `2h ≤ τ` (no
/// positive solution), returns `τ` with `symmetrized = false`.
///
/// The relation is symmetric in `h` and `h'`: solving for `h` given `h'`
/// returns the original pair, which is what makes adaptive stepping
/// time-reversible.
pub fn solve_reversible_step(
    prev_dt_s: Option<f64>,
    tau_s: f64,
) -> Result<ReversibleStep, EngineError> {
    if !tau_s.is_finite() || tau_s <= 0.0 {
        return Err(EngineError::InvalidConfig(format!(
            "criterion timestep is not positive finite: {tau_s}"
        )));
    }
    let Some(h) = prev_dt_s else {
        return Ok(ReversibleStep {
            dt_s: tau_s,
            symmetrized: false,
        });
    };
    if !h.is_finite() || h <= 0.0 {
        return Err(EngineError::InvalidConfig(format!(
            "previous timestep is not positive finite: {h}"
        )));
    }
    let denom = 2.0 * h - tau_s;
    if denom <= 0.0 {
        // Sudden relaxation (τ > 2h): the symmetric equation has no positive
        // solution; fall back to the criterion step.
        return Ok(ReversibleStep {
            dt_s: tau_s,
            symmetrized: false,
        });
    }
    let h_prime = tau_s * h / denom;
    if !h_prime.is_finite() || h_prime <= 0.0 {
        return Err(EngineError::InvalidConfig(format!(
            "reversible timestep solve produced non-positive value: {h_prime}"
        )));
    }
    Ok(ReversibleStep {
        dt_s: h_prime,
        symmetrized: true,
    })
}

/// Proposes the next isolated Newtonian timestep `dt_s > 0`.
///
/// `prev_dt_s` is the timestep actually used by the previous step (if any);
/// passing it enables the time-reversible step-size equation.
#[allow(clippy::too_many_arguments)]
pub fn propose_isolated_step(
    controller: TimestepController,
    current_time_s: f64,
    target_time_s: Option<f64>,
    eps_m: f64,
    max_accel_m_s2: Option<f64>,
    min_pair_dist_m: Option<f64>,
    prev_dt_s: Option<f64>,
) -> Result<ProposedIsolatedStep, EngineError> {
    if let Some(t_end) = target_time_s {
        if current_time_s >= t_end {
            return Err(EngineError::AlreadyAtTarget(format!(
                "time {current_time_s:.6e} s >= target {t_end:.6e} s"
            )));
        }
    }

    let mut clamps = Vec::new();
    let mut dt_s = match controller {
        TimestepController::FixedDt { dt_s } => dt_s,
        TimestepController::FixedDlnA { .. } => {
            return Err(EngineError::IncompatibleFrame(
                "fixed_dln_a is not valid for isolated_cartesian runs".to_owned(),
            ));
        }
        TimestepController::AdaptiveCfl {
            eta,
            min_dt_s,
            max_dt_s,
            error_on_min_dt,
            ..
        } => {
            let length_scale = if eps_m > 0.0 {
                eps_m
            } else {
                min_pair_dist_m.unwrap_or(0.0)
            };
            let raw_dt = match max_accel_m_s2 {
                Some(a_max) if a_max > 0.0 && length_scale > 0.0 => {
                    (2.0 * eta * length_scale / a_max).sqrt()
                }
                _ => max_dt_s,
            };
            let raw_dt = solve_reversible_step(prev_dt_s, raw_dt)?.dt_s;
            if raw_dt < min_dt_s {
                if error_on_min_dt {
                    return Err(EngineError::TimestepBelowMin {
                        proposed_s: raw_dt,
                        min_dt_s,
                    });
                }
                clamps.push(ClampInfo {
                    requested: raw_dt,
                    clamped: min_dt_s,
                    bound: "min_dt",
                    unit: "s",
                });
                min_dt_s
            } else if raw_dt > max_dt_s {
                clamps.push(ClampInfo {
                    requested: raw_dt,
                    clamped: max_dt_s,
                    bound: "max_dt",
                    unit: "s",
                });
                max_dt_s
            } else {
                raw_dt
            }
        }
    };

    let mut hits_target = false;
    if let Some(t_end) = target_time_s {
        let remaining = t_end - current_time_s;
        // Scale-aware ULP tolerance: when `dt_s` matches `remaining` to within
        // rounding (e.g. the target is an exact multiple of a fixed dt), clip
        // and land on the target instead of falling one step short and then
        // tripping `AlreadyAtTarget`.
        let tol = 8.0 * f64::EPSILON * t_end.abs().max(current_time_s.abs()).max(1.0);
        if dt_s + tol >= remaining {
            if dt_s > remaining {
                clamps.push(ClampInfo {
                    requested: dt_s,
                    clamped: remaining,
                    bound: "target_stop",
                    unit: "s",
                });
            }
            dt_s = remaining;
            hits_target = true;
        }
    }

    if !dt_s.is_finite() || dt_s <= 0.0 {
        return Err(EngineError::InvalidConfig(format!(
            "proposed isolated timestep is not positive finite: {dt_s}"
        )));
    }

    Ok(ProposedIsolatedStep {
        dt_s,
        hits_target,
        clamps,
    })
}

/// Proposes the next periodic comoving scale factor `a_next > a_current`.
///
/// `prev_dt_s` is the physical timestep (SI seconds) actually used by the
/// previous step (if any); passing it enables the time-reversible step-size
/// equation.
#[allow(clippy::too_many_arguments)]
pub fn propose_comoving_step(
    controller: TimestepController,
    cosmology: &CosmologyParams,
    a_current: ScaleFactor,
    target_a: Option<ScaleFactor>,
    eps_com_m: f64,
    max_g_com_m_s2: Option<f64>,
    min_pair_dist_m: Option<f64>,
    prev_dt_s: Option<f64>,
) -> Result<ProposedComovingStep, EngineError> {
    let a = a_current.get();
    if let Some(a_end) = target_a {
        if a >= a_end.get() {
            return Err(EngineError::AlreadyAtTarget(format!(
                "scale factor {a:.12e} >= target {:.12e}",
                a_end.get()
            )));
        }
    }

    let mut clamps = Vec::new();
    let mut a_next = match controller {
        TimestepController::FixedDlnA { dln_a } => ScaleFactor::new(a * dln_a.exp())?,
        TimestepController::FixedDt { dt_s } => {
            let delta = TimeDelta::from_seconds(dt_s)?;
            scale_factor_after_elapsed(cosmology, a_current, delta)?
        }
        TimestepController::AdaptiveCfl {
            eta,
            min_dt_s,
            max_dt_s,
            min_dln_a,
            max_dln_a,
            error_on_min_dt,
        } => {
            // Physical acceleration a_phys = |g_com| / a^2, physical softening eps_phys = a * eps_com
            // => dt_acc = sqrt(2 * eta * eps_phys / a_phys) = sqrt(2 * eta * eps_com * a^3 / |g_com|).
            let length_scale = if eps_com_m > 0.0 {
                eps_com_m
            } else {
                min_pair_dist_m.unwrap_or(0.0)
            };
            let raw_dt = match max_g_com_m_s2 {
                Some(g_max) if g_max > 0.0 && length_scale > 0.0 => {
                    let a3 = a * a * a;
                    let val = 2.0 * eta * length_scale * a3 / g_max;
                    if val.is_finite() {
                        val.sqrt()
                    } else {
                        max_dt_s
                    }
                }
                _ => max_dt_s,
            };
            let raw_dt = solve_reversible_step(prev_dt_s, raw_dt)?.dt_s;
            let dt_s = if raw_dt < min_dt_s {
                if error_on_min_dt {
                    return Err(EngineError::TimestepBelowMin {
                        proposed_s: raw_dt,
                        min_dt_s,
                    });
                }
                clamps.push(ClampInfo {
                    requested: raw_dt,
                    clamped: min_dt_s,
                    bound: "min_dt",
                    unit: "s",
                });
                min_dt_s
            } else if raw_dt > max_dt_s {
                clamps.push(ClampInfo {
                    requested: raw_dt,
                    clamped: max_dt_s,
                    bound: "max_dt",
                    unit: "s",
                });
                max_dt_s
            } else {
                raw_dt
            };

            let mut candidate =
                scale_factor_after_elapsed(cosmology, a_current, TimeDelta::from_seconds(dt_s)?)?;
            let cand_dln_a = (candidate.get() / a).ln();
            let hi_dln_a = max_dln_a.unwrap_or(DEFAULT_ADAPTIVE_MAX_DLN_A);
            if cand_dln_a > hi_dln_a {
                clamps.push(ClampInfo {
                    requested: cand_dln_a,
                    clamped: hi_dln_a,
                    bound: "max_dln_a",
                    unit: "dln_a",
                });
                candidate = ScaleFactor::new(a * hi_dln_a.exp())?;
            } else if let Some(lo_dln_a) = min_dln_a {
                if cand_dln_a < lo_dln_a {
                    clamps.push(ClampInfo {
                        requested: cand_dln_a,
                        clamped: lo_dln_a,
                        bound: "min_dln_a",
                        unit: "dln_a",
                    });
                    candidate = ScaleFactor::new(a * lo_dln_a.exp())?;
                }
            }
            candidate
        }
    };

    let mut hits_target = false;
    if let Some(a_end) = target_a {
        // Scale-aware ULP tolerance (see `propose_isolated_step`).
        let tol = 8.0 * f64::EPSILON * a_end.get().abs().max(a.abs()).max(1.0);
        if a_next.get() + tol >= a_end.get() {
            if a_next.get() > a_end.get() {
                clamps.push(ClampInfo {
                    requested: (a_next.get() / a).ln(),
                    clamped: (a_end.get() / a).ln(),
                    bound: "target_stop",
                    unit: "dln_a",
                });
            }
            a_next = a_end;
            hits_target = true;
        }
    }

    if a_next.get() <= a {
        return Err(EngineError::InvalidConfig(format!(
            "proposed comoving scale factor ({:.12e}) did not advance past {:.12e}",
            a_next.get(),
            a
        )));
    }

    Ok(ProposedComovingStep {
        a_next,
        hits_target,
        clamps,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reversible_step_first_step_uses_criterion() {
        let r = solve_reversible_step(None, 3.5).unwrap();
        assert_eq!(r.dt_s, 3.5);
        assert!(!r.symmetrized);
    }

    #[test]
    fn reversible_step_fixed_point_at_tau() {
        let r = solve_reversible_step(Some(2.0), 2.0).unwrap();
        assert!((r.dt_s - 2.0).abs() <= 2.0 * f64::EPSILON);
        assert!(r.symmetrized);
    }

    #[test]
    fn reversible_step_involution_round_trip() {
        // Solving for h' given (h, τ) and then for h given (h', τ) must
        // return the original h — this is the time-reversal property.
        for &(h, tau) in &[
            (1.0_f64, 0.5_f64),
            (1.0, 1.5),
            (3.0, 2.0),
            (0.1, 0.19),
            (7.5, 1.0),
            (1.0e-6, 2.0e-6 * 0.999),
        ] {
            let fwd = solve_reversible_step(Some(h), tau).unwrap();
            assert!(fwd.symmetrized, "h={h} tau={tau}");
            let back = solve_reversible_step(Some(fwd.dt_s), tau).unwrap();
            assert!(back.symmetrized, "h={h} tau={tau}");
            assert!(
                (back.dt_s - h).abs() <= 1.0e-12 * h,
                "involution broken: h={h} tau={tau} round={}",
                back.dt_s
            );
        }
    }

    #[test]
    fn reversible_step_symmetric_equation_holds() {
        // 2 h h' / (h + h') = τ for every solved pair.
        for &(h, tau) in &[(1.0_f64, 0.7_f64), (5.0, 3.0), (0.25, 0.4)] {
            let r = solve_reversible_step(Some(h), tau).unwrap();
            let harmonic = 2.0 * h * r.dt_s / (h + r.dt_s);
            assert!((harmonic - tau).abs() <= 1.0e-12 * tau);
        }
    }

    #[test]
    fn reversible_step_fallback_when_no_positive_solution() {
        // τ ≥ 2h: no positive h' solves the symmetric equation.
        let r = solve_reversible_step(Some(1.0), 2.0).unwrap();
        assert_eq!(r.dt_s, 2.0);
        assert!(!r.symmetrized);
        let r = solve_reversible_step(Some(1.0), 3.0).unwrap();
        assert_eq!(r.dt_s, 3.0);
        assert!(!r.symmetrized);
    }

    #[test]
    fn reversible_step_rejects_nonpositive_inputs() {
        assert!(solve_reversible_step(None, 0.0).is_err());
        assert!(solve_reversible_step(None, -1.0).is_err());
        assert!(solve_reversible_step(Some(0.0), 1.0).is_err());
        assert!(solve_reversible_step(Some(-1.0), 1.0).is_err());
        assert!(solve_reversible_step(Some(f64::NAN), 1.0).is_err());
    }
}
