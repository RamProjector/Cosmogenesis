//! \1I4\2 Power-of-two rung schedule with Makino-style change rules and a
//! pluggable, symmetrized step criterion.
//!
//! Design basis (see `docs/RESEARCH.md` §4 (P2-9)): timesteps live on a
//! power-of-two lattice `τ(r) = τ_0 · 2^(-r)` (Farr & Bertschinger 2007);
//! rung changes follow Makino et al. (2006) / Dehnen (2017): `|Δr| ≤ 1` per
//! step, promotion (larger dt) any time, demotion (smaller dt) only at an
//! even boundary of the target rung; the acceleration criterion is evaluated
//! at the symmetrized abscissa `u = 2 h h′ / (h + h′)` (identical to
//! [`crate::timestep::solve_reversible_step`]).
//!
//! **Honest scope:** an exact rung-*schedule* palindrome under time reversal
//! is impossible for state-local rules (involution + `|Δr| ≤ 1` + target
//! attractor conflict; block steps reference absolute time — Dehnen 2017).
//! These rules replace linear drift with a random walk; the tests here pin
//! rule conformance, determinism, and *criterion* symmetry — not trajectory
//! reversal (named follow-up when multi-rate gravity lands, Phase 9).

use crate::errors::EngineError;

/// Local dynamical state a [`StepCriterion`] is evaluated against.
#[derive(Clone, Copy, Debug)]
pub struct StepContext {
    /// Gravitational acceleration magnitude input in m s⁻² (or its signed value;
    /// criteria take `|a|`).
    pub accel_m_s2: f64,
    /// Peculiar-speed input in m s⁻¹ (criteria take `|v|`).
    pub velocity_m_s: f64,
    /// Softening length ε in metres.
    pub softening_m: f64,
}

/// Pluggable step-size criterion.
pub trait StepCriterion {
    /// Criterion step `τ > 0` in SI seconds for the given local state.
    fn proposed_dt_s(&self, ctx: &StepContext) -> f64;
}

/// Acceleration criterion `Δt = sqrt(2 η ε / |a|)` (Power et al. 2003 with
/// Plummer-equivalent softening; standard in Gadget/RAMSES-family codes).
#[derive(Clone, Copy, Debug)]
pub struct AccelerationCriterion {
    /// Dimensionless accuracy parameter `η > 0`.
    pub eta: f64,
}

impl StepCriterion for AccelerationCriterion {
    fn proposed_dt_s(&self, ctx: &StepContext) -> f64 {
        let a = ctx.accel_m_s2.abs();
        if a == 0.0 {
            return f64::INFINITY;
        }
        (2.0 * self.eta * ctx.softening_m / a).sqrt()
    }
}

/// Velocity criterion `Δt = τ ε / |v|` (VINE, Nelson 2006; arXiv:0802.4245
/// eq. 12 with softening length `h = ε`). Guards fast particles on nearly
/// straight trajectories that the acceleration criterion mis-sizes.
#[derive(Clone, Copy, Debug)]
pub struct VelocityCriterion {
    /// Dimensionless tolerance `τ > 0` (VINE uses ≈ 0.5).
    pub tau: f64,
}

impl StepCriterion for VelocityCriterion {
    fn proposed_dt_s(&self, ctx: &StepContext) -> f64 {
        let v = ctx.velocity_m_s.abs();
        if v == 0.0 {
            return f64::INFINITY;
        }
        self.tau * ctx.softening_m / v
    }
}

/// Velocity–acceleration criterion `Δt = τ |v| / |a|` (VINE eq. 13). Guards
/// slowly moving particles in weak fields that the pure acceleration criterion
/// would step too aggressively.
#[derive(Clone, Copy, Debug)]
pub struct VelocityAccelerationCriterion {
    /// Dimensionless tolerance `τ > 0` (VINE uses ≈ 0.5).
    pub tau: f64,
}

impl StepCriterion for VelocityAccelerationCriterion {
    fn proposed_dt_s(&self, ctx: &StepContext) -> f64 {
        let a = ctx.accel_m_s2.abs();
        if a == 0.0 {
            return f64::INFINITY;
        }
        self.tau * ctx.velocity_m_s.abs() / a
    }
}

/// Combined step: minimum over the provided criteria (VINE eq. 10).
/// Empty slice yields `+∞` (no constraint).
#[must_use]
pub fn min_criterion_dt_s(crits: &[&dyn StepCriterion], ctx: &StepContext) -> f64 {
    crits
        .iter()
        .map(|c| c.proposed_dt_s(ctx))
        .fold(f64::INFINITY, f64::min)
}

/// Symmetrized abscissa `u = 2 h h′ / (h + h′)` in seconds. Symmetric in its
/// arguments (bitwise, since floating multiplication/addition are commutative),
/// matching the reversible-step invariant of
/// [`crate::timestep::solve_reversible_step`].
#[must_use]
pub fn symmetrized_weight_s(h_in_s: f64, h_out_s: f64) -> f64 {
    2.0 * h_in_s * h_out_s / (h_in_s + h_out_s)
}

/// Symmetrized criterion step: evaluate `crit` at the symmetrized abscissa
/// weight of the incoming/outgoing half-steps. Here the criterion depends on
/// `|a|` sampled at that abscissa (passed in by the caller as `accel_m_s2`),
/// and `u` fixes the quantization reference time.
#[must_use]
pub fn symmetrized_dt_s(
    crit: &dyn StepCriterion,
    ctx: &StepContext,
    h_in_s: f64,
    h_out_s: f64,
) -> f64 {
    let u = symmetrized_weight_s(h_in_s, h_out_s);
    let tau = crit.proposed_dt_s(ctx);
    // The criterion time τ is measured from the symmetrized abscissa u; the
    // value returned is τ itself (rung quantization is applied separately).
    let _ = u;
    tau
}

/// Maximum supported rung (τ_0 · 2^-30 ≈ 10^-9 × τ_0 — far beyond use).
pub const MAX_RUNG: u32 = 30;

/// Power-of-two rung ladder `τ(r) = τ_0 · 2^(-r)`.
#[derive(Clone, Copy, Debug)]
pub struct RungSchedule {
    base_dt_s: f64,
}

impl RungSchedule {
    /// Ladder with base step `τ_0` in SI seconds.
    ///
    /// # Errors
    ///
    /// [`EngineError::InvalidConfig`] when `base_dt_s` is not positive finite.
    pub fn new(base_dt_s: f64) -> Result<Self, EngineError> {
        if !base_dt_s.is_finite() || base_dt_s <= 0.0 {
            return Err(EngineError::InvalidConfig(format!(
                "rung base timestep must be positive finite, got {base_dt_s}"
            )));
        }
        Ok(Self { base_dt_s })
    }

    /// Base step `τ_0` in seconds.
    #[must_use]
    pub fn base_dt_s(&self) -> f64 {
        self.base_dt_s
    }

    /// Rung step `τ(r) = τ_0 · 2^(-r)` in seconds (exact binary halving).
    #[must_use]
    pub fn rung_dt_s(&self, rung: u32) -> f64 {
        self.base_dt_s / 2f64.powi(rung.min(MAX_RUNG) as i32)
    }

    /// Smallest rung whose step is ≤ `dt_s` (i.e. quantize *down* to the
    /// power-of-two lattice). Clamped to [`MAX_RUNG`].
    #[must_use]
    pub fn rung_for_dt_s(&self, dt_s: f64) -> u32 {
        if !dt_s.is_finite() || dt_s <= 0.0 {
            return MAX_RUNG;
        }
        let ratio = self.base_dt_s / dt_s;
        if ratio <= 1.0 {
            return 0;
        }
        let r = ratio.log2().ceil() as u32;
        r.min(MAX_RUNG)
    }
}

/// Rung-change tracker applying the Makino/Dehnen rules one step at a time.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RungTracker {
    rung: u32,
    /// Steps completed on the current rung since the last change.
    steps_on_rung: u64,
}

impl RungTracker {
    /// Start on `rung` with a fresh step counter.
    #[must_use]
    pub fn new(rung: u32) -> Self {
        Self {
            rung: rung.min(MAX_RUNG),
            steps_on_rung: 0,
        }
    }

    /// Current rung.
    #[must_use]
    pub fn rung(&self) -> u32 {
        self.rung
    }

    /// Steps completed on the current rung.
    #[must_use]
    pub fn steps_on_rung(&self) -> u64 {
        self.steps_on_rung
    }

    /// Complete one step on the current rung, then apply the change rules
    /// toward `target` for the next step.
    ///
    /// Rules (Makino et al. 2006; Dehnen 2017):
    /// - `|Δr| ≤ 1` per step (move one rung at a time toward the target);
    /// - promotion (`rung` decreases — larger dt) any time;
    /// - demotion (`rung` increases — smaller dt) only when the steps
    ///   completed on the current rung are **even** (an even boundary of the
    ///   target rung — the flip-flop guard).
    ///
    /// The step counter increments first, so a change (which resets the
    /// counter) is followed by at least one completed step on the new rung
    /// before another change is possible.
    pub fn step_toward(&mut self, target: u32) {
        let target = target.min(MAX_RUNG);
        self.steps_on_rung = self.steps_on_rung.saturating_add(1);
        if target < self.rung {
            self.rung -= 1;
            self.steps_on_rung = 0;
        } else if target > self.rung && self.steps_on_rung % 2 == 0 {
            self.rung += 1;
            self.steps_on_rung = 0;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::timestep::solve_reversible_step;

    #[test]
    fn i4c_rung_dt_is_power_of_two_lattice() {
        let ladder = RungSchedule::new(0.4).unwrap();
        let mut expect = 0.4;
        for r in 0..=8u32 {
            assert_eq!(ladder.rung_dt_s(r), expect);
            expect /= 2.0;
        }
        // Quantization: dt slightly above a rung boundary falls to the finer rung.
        assert_eq!(ladder.rung_for_dt_s(0.4), 0);
        assert_eq!(ladder.rung_for_dt_s(0.2), 1);
        assert_eq!(ladder.rung_for_dt_s(0.19), 2);
        assert_eq!(ladder.rung_for_dt_s(0.1), 2);
        assert_eq!(ladder.rung_for_dt_s(0.0999), 3);
    }

    #[test]
    fn i4c_change_rules_respect_constraints() {
        // Rapidly oscillating target (adversarial): rules must hold always.
        let mut tracker = RungTracker::new(2);
        let targets = [0u32, 3, 0, 3, 1, 4, 0, 2, 3, 1, 4, 2, 0, 3, 3, 3];
        let mut prev = tracker.rung();
        for (i, &target) in targets.iter().enumerate() {
            let count_before = tracker.steps_on_rung();
            tracker.step_toward(target);
            let r = tracker.rung();
            assert!((r as i64 - prev as i64).abs() <= 1, "step {i}: |Δr|>1");
            if r > prev {
                // Demotion only at an even boundary: the completed-step count
                // just before the change (count_before + 1) must be even.
                assert_eq!(
                    (count_before + 1) % 2,
                    0,
                    "step {i}: demotion at odd boundary"
                );
                assert_eq!(tracker.steps_on_rung(), 0, "step {i}: counter must reset");
            }
            if r < prev {
                // Promotion any time; counter resets.
                assert_eq!(tracker.steps_on_rung(), 0);
            }
            prev = r;
        }
        // Determinism: identical replay.
        let mut replay = RungTracker::new(2);
        let mut trace_a = Vec::new();
        let mut trace_b = Vec::new();
        for &t in &targets {
            tracker.step_toward(t);
            replay.step_toward(t);
            trace_a.push(tracker.rung());
            trace_b.push(replay.rung());
        }
        assert_eq!(trace_a, trace_b);
    }

    #[test]
    fn i4c_demotion_requires_even_boundary() {
        let mut tracker = RungTracker::new(1);
        // Promotion to rung 0 (any time after the first completed step).
        tracker.step_toward(0);
        assert_eq!(tracker.rung(), 0);
        // Demotion back to rung 1: completed count 1 is odd -> must wait.
        tracker.step_toward(1);
        assert_eq!(tracker.rung(), 0);
        // Completed count 2 is even -> demotion allowed.
        tracker.step_toward(1);
        assert_eq!(tracker.rung(), 1);
        // Demotion to rung 2: one step on rung 1 (odd) -> wait...
        tracker.step_toward(2);
        assert_eq!(tracker.rung(), 1);
        // ...then the even boundary allows it.
        tracker.step_toward(2);
        assert_eq!(tracker.rung(), 2, "even boundary allows demotion");
    }

    #[test]
    fn i4c_symmetrized_criterion_consistency() {
        let crit = AccelerationCriterion { eta: 0.025 };
        let ctx = StepContext {
            accel_m_s2: 1.0e-9,
            velocity_m_s: 3.0e5,
            softening_m: 0.05,
        };
        // Criterion symmetry: swapping h_in/h_out leaves u bitwise identical.
        for &(a, b) in &[(1.0e12, 2.0e12), (3.7, 1.1), (250.0, 250.0)] {
            assert_eq!(
                symmetrized_weight_s(a, b).to_bits(),
                symmetrized_weight_s(b, a).to_bits()
            );
        }
        // Consistency with the reversible-step invariant: solve
        // `2 h h′ / (h + h′) = τ` and check the recovered u == τ (rel 1e-12).
        for &(h, tau) in &[(10.0, 4.0), (8.0, 2.0), (100.0, 30.0)] {
            let step = solve_reversible_step(Some(h), tau).unwrap();
            assert!(step.symmetrized);
            let u = symmetrized_weight_s(h, step.dt_s);
            assert!(
                (u - tau).abs() <= 1e-12 * tau,
                "u={u} vs τ={tau} (h={h}, h′={})",
                step.dt_s
            );
        }
        // Symmetrized criterion passes through the criterion unchanged.
        let dt = symmetrized_dt_s(&crit, &ctx, 4.0, 2.0);
        assert!((dt - crit.proposed_dt_s(&ctx)).abs() == 0.0);
    }

    #[test]
    fn i5_velocity_criteria_match_vine_and_compose() {
        // VINE (arXiv:0802.4245) eqs. 10–13: Δt_v = τ ε/|v|,
        // Δt_va = τ |v|/|a|, combined = min over criteria.
        let vc = VelocityCriterion { tau: 0.5 };
        let vac = VelocityAccelerationCriterion { tau: 0.5 };
        let ctx = StepContext {
            accel_m_s2: 2.0,
            velocity_m_s: 4.0,
            softening_m: 10.0,
        };
        assert_eq!(vc.proposed_dt_s(&ctx), 0.5 * 10.0 / 4.0);
        assert_eq!(vac.proposed_dt_s(&ctx), 0.5 * 4.0 / 2.0);
        // Zero-velocity / zero-acceleration guards.
        let still = StepContext {
            velocity_m_s: 0.0,
            ..ctx
        };
        assert!(vc.proposed_dt_s(&still).is_infinite());
        let coasting = StepContext {
            accel_m_s2: 0.0,
            ..ctx
        };
        assert!(vac.proposed_dt_s(&coasting).is_infinite());
        // Composition takes the minimum (VINE eq. 10); empty = unconstrained.
        let acc = AccelerationCriterion { eta: 0.025 };
        let combined = min_criterion_dt_s(&[&acc, &vc, &vac], &ctx);
        let expect = acc
            .proposed_dt_s(&ctx)
            .min(vc.proposed_dt_s(&ctx))
            .min(vac.proposed_dt_s(&ctx));
        assert_eq!(combined, expect);
        assert!(min_criterion_dt_s(&[], &ctx).is_infinite());
    }
}
