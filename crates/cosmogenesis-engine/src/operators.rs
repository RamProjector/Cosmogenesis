//! \1I4\2 Multi-rate operator-split subgrid hooks (Phase 9: unified
//! multi-rate scheduler — AMUSE-style per-model cadence under a global
//! monotone clock).
//!
//! Operators run at a **defined cadence** (each declares a `sync_interval` in
//! whole steps) in a **canonical, deterministic order** fixed by
//! [`OperatorKind`] declaration order — not by registration order or HashMap
//! iteration. Per-step behaviour is therefore a pure function of (registered
//! operators, step, dt), so runs are bitwise reproducible.
//!
//! Cadence semantics: an operator due at step `n` advances with the *elapsed*
//! time accumulated since its previous invocation (`sync_interval × dt_step`),
//! the standard operator-split subcycling rule. Custom operator state is not
//! part of snapshots/checkpoints yet (stated gap; see `docs/LIMITATIONS.md`).

use crate::errors::EngineError;

/// Canonical execution order of subgrid operators. Declaration order **is**
/// the canonical order: Structure → Gravity → Hydro → Cooling → Chemistry →
/// StarFormation → Feedback → BlackHole → Planets. Operators with the same
/// kind keep their relative registration order (stable sort). The placement
/// of [`Self::Structure`] first and [`Self::Planets`] last encodes the
/// astrophysical causal chain (halos before galaxies before planets).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum OperatorKind {
    /// Large-scale structure / halo-history operator (merger trees).
    Structure,
    /// Gravitational kick/drift operator.
    Gravity,
    /// Hydrodynamics operator.
    Hydro,
    /// Radiative cooling / heating operator.
    Cooling,
    /// Non-equilibrium chemistry operator.
    Chemistry,
    /// Star-formation operator.
    StarFormation,
    /// Stellar feedback operator.
    Feedback,
    /// Black-hole growth / AGN feedback operator.
    BlackHole,
    /// Planetary-system formation operator.
    Planets,
    /// Universe-coupling bookkeeping operator (carries the shared coupling
    /// state so normal checkpoints preserve it; physics advance is a no-op).
    UniverseCoupling,
}

impl OperatorKind {
    /// Stable machine-readable name.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Structure => "structure",
            Self::Gravity => "gravity",
            Self::Hydro => "hydro",
            Self::Cooling => "cooling",
            Self::Chemistry => "chemistry",
            Self::StarFormation => "star_formation",
            Self::Feedback => "feedback",
            Self::BlackHole => "black_hole",
            Self::Planets => "planets",
            Self::UniverseCoupling => "universe_coupling",
        }
    }
}

/// Simulation frame at a synchronization point (global monotone clock).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FrameInfo {
    /// Discrete step at the synchronization point.
    pub step: u64,
    /// FLRW scale factor `a` at the synchronization point.
    pub scale_factor: f64,
    /// Cosmic time in seconds (`None` when undefined).
    pub cosmic_time_s: Option<f64>,
}

/// A pluggable subgrid physics operator executed at a fixed cadence.
pub trait SubgridOperator: Send {
    /// Canonical kind (fixes execution order).
    fn kind(&self) -> OperatorKind;

    /// Sync cadence in whole steps; must be ≥ 1. The operator advances every
    /// `sync_interval()` steps with the time elapsed since its last call.
    fn sync_interval(&self) -> u64;

    /// Advance the operator over `elapsed_s` (seconds accumulated since the
    /// previous call), completed at simulation step `step`, with the global
    /// clock frame at the synchronization point.
    fn advance(&mut self, step: u64, elapsed_s: f64, frame: &FrameInfo) -> Result<(), EngineError>;

    /// Opaque checkpoint state (`None` = stateless). Restored through
    /// [`Self::import_state`] so operators restart bit-exactly
    /// (CORE_REQUIREMENTS §5).
    fn export_state(&self) -> Option<Vec<u8>> {
        None
    }

    /// Restores state previously produced by [`Self::export_state`].
    /// Stateless operators refuse non-empty state (never silently drop).
    ///
    /// # Errors
    ///
    /// [`EngineError::InvalidConfig`] when state is supplied to an operator
    /// that does not support it.
    fn import_state(&mut self, state: &[u8]) -> Result<(), EngineError> {
        if state.is_empty() {
            Ok(())
        } else {
            Err(EngineError::InvalidConfig(
                "operator does not support state import (stateless)".to_owned(),
            ))
        }
    }
}

/// Deterministic scheduler owning registered [`SubgridOperator`]s.
pub struct OperatorScheduler {
    ops: Vec<Box<dyn SubgridOperator>>,
    /// Elapsed seconds accumulated per operator since its last `advance`.
    pending_s: Vec<f64>,
}

impl Default for OperatorScheduler {
    fn default() -> Self {
        Self::new()
    }
}

impl OperatorScheduler {
    /// Empty scheduler (no operators — run-loop no-op).
    #[must_use]
    pub fn new() -> Self {
        Self {
            ops: Vec::new(),
            pending_s: Vec::new(),
        }
    }

    /// Number of registered operators.
    #[must_use]
    pub fn len(&self) -> usize {
        self.ops.len()
    }

    /// `true` when no operators are registered.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.ops.is_empty()
    }

    /// Register an operator. The operator list stays sorted by canonical
    /// [`OperatorKind`] order (stable within equal kinds).
    ///
    /// # Errors
    ///
    /// [`EngineError::InvalidConfig`] when `sync_interval()` is 0.
    pub fn register(&mut self, op: Box<dyn SubgridOperator>) -> Result<(), EngineError> {
        if op.sync_interval() == 0 {
            return Err(EngineError::InvalidConfig(
                "subgrid operator sync_interval must be >= 1 step".to_owned(),
            ));
        }
        let kind = op.kind();
        let mut idx = self.ops.len();
        for (i, existing) in self.ops.iter().enumerate() {
            if existing.kind() > kind {
                idx = i;
                break;
            }
        }
        self.ops.insert(idx, op);
        self.pending_s.insert(idx, 0.0);
        Ok(())
    }

    /// Execute one simulation step of `dt_step_s`: accumulate time for every
    /// operator, then advance each operator whose cadence falls due
    /// (`step % sync_interval == 0`) in canonical order, giving it its
    /// accumulated elapsed time and the clock [`FrameInfo`]. Returns the
    /// kinds executed, in order.
    ///
    /// # Errors
    ///
    /// Propagates operator `advance` errors.
    pub fn run_step(
        &mut self,
        step: u64,
        dt_step_s: f64,
        frame: &FrameInfo,
    ) -> Result<Vec<OperatorKind>, EngineError> {
        for p in &mut self.pending_s {
            *p += dt_step_s;
        }
        let mut executed = Vec::new();
        for i in 0..self.ops.len() {
            let interval = self.ops[i].sync_interval();
            if step % interval != 0 {
                continue;
            }
            let elapsed = self.pending_s[i];
            self.pending_s[i] = 0.0;
            self.ops[i].advance(step, elapsed, frame)?;
            executed.push(self.ops[i].kind());
        }
        Ok(executed)
    }

    /// Exports per-operator states in canonical execution order
    /// (stateless operators contribute nothing).
    #[must_use]
    pub fn export_states(&self) -> Vec<cosmogenesis_storage::SubgridStateV1> {
        let mut out = Vec::new();
        for op in &self.ops {
            if let Some(state) = op.export_state() {
                out.push(cosmogenesis_storage::SubgridStateV1 {
                    kind: op.kind().as_str().to_owned(),
                    index: out.len() as u64,
                    state,
                });
            }
        }
        out
    }

    /// Exports the per-operator cadence accumulators as raw `f64` bit
    /// patterns (deterministic, `Eq`-friendly).
    #[must_use]
    pub fn export_pending_s_bits(&self) -> Vec<u64> {
        self.pending_s.iter().map(|p| p.to_bits()).collect()
    }

    /// Restores accumulators produced by [`Self::export_pending_s_bits`].
    /// An empty slice leaves the accumulators untouched (legacy checkpoints
    /// predate cadence persistence).
    ///
    /// # Errors
    ///
    /// [`EngineError::InvalidConfig`] on operator-count mismatch.
    pub fn import_pending_s_bits(&mut self, bits: &[u64]) -> Result<(), EngineError> {
        if bits.is_empty() {
            return Ok(());
        }
        if bits.len() != self.pending_s.len() {
            return Err(EngineError::InvalidConfig(format!(
                "subgrid pending-s count mismatch: {} values for {} operators",
                bits.len(),
                self.pending_s.len()
            )));
        }
        for (p, b) in self.pending_s.iter_mut().zip(bits) {
            *p = f64::from_bits(*b);
        }
        Ok(())
    }

    /// Restores states produced by [`Self::export_states`] (matched in
    /// canonical order).
    ///
    /// # Errors
    ///
    /// [`EngineError::InvalidConfig`] on count/kind mismatch; propagates
    /// `import_state` errors.
    pub fn import_states(
        &mut self,
        states: &[cosmogenesis_storage::SubgridStateV1],
    ) -> Result<(), EngineError> {
        let restorable: Vec<usize> = (0..self.ops.len())
            .filter(|&i| self.ops[i].export_state().is_some())
            .collect();
        if restorable.len() != states.len() {
            return Err(EngineError::InvalidConfig(format!(
                "subgrid state count mismatch: {} states for {} restorable operators",
                states.len(),
                restorable.len()
            )));
        }
        for (slot, st) in restorable.iter().zip(states.iter()) {
            if self.ops[*slot].kind().as_str() != st.kind {
                return Err(EngineError::InvalidConfig(format!(
                    "subgrid state kind mismatch: expected {}, found {}",
                    self.ops[*slot].kind().as_str(),
                    st.kind
                )));
            }
            self.ops[*slot].import_state(&st.state)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type OpLog = std::sync::Arc<std::sync::Mutex<Vec<(&'static str, u64, f64)>>>;

    #[derive(Debug)]
    struct Recorder {
        name: &'static str,
        kind: OperatorKind,
        interval: u64,
        log: OpLog,
    }

    impl SubgridOperator for Recorder {
        fn kind(&self) -> OperatorKind {
            self.kind
        }
        fn sync_interval(&self) -> u64 {
            self.interval
        }
        fn advance(
            &mut self,
            step: u64,
            elapsed_s: f64,
            _frame: &FrameInfo,
        ) -> Result<(), EngineError> {
            self.log.lock().unwrap().push((self.name, step, elapsed_s));
            Ok(())
        }
    }

    fn record_ops(log: &OpLog) -> Vec<Box<dyn SubgridOperator>> {
        // Registered in scrambled order on purpose.
        vec![
            Box::new(Recorder {
                name: "feedback",
                kind: OperatorKind::Feedback,
                interval: 2,
                log: log.clone(),
            }),
            Box::new(Recorder {
                name: "cooling",
                kind: OperatorKind::Cooling,
                interval: 1,
                log: log.clone(),
            }),
            Box::new(Recorder {
                name: "gravity",
                kind: OperatorKind::Gravity,
                interval: 3,
                log: log.clone(),
            }),
        ]
    }

    #[test]
    fn i4b_operator_cadence_and_canonical_order() {
        let log = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
        let mut sched = OperatorScheduler::new();
        for op in record_ops(&log) {
            sched.register(op).unwrap();
        }
        for step in 1..=6u64 {
            let executed = sched
                .run_step(
                    step,
                    0.1,
                    &FrameInfo {
                        step: 0,
                        scale_factor: 1.0,
                        cosmic_time_s: None,
                    },
                )
                .unwrap();
            // Canonical order within every step: Gravity < Cooling < Feedback.
            let kinds: Vec<OperatorKind> = executed.clone();
            let mut sorted = kinds.clone();
            sorted.sort();
            assert_eq!(kinds, sorted, "step {step} executed out of canonical order");
        }
        let log = log.lock().unwrap().clone();
        // Cadence: cooling every step (elapsed = 1×0.1), feedback every 2
        // (elapsed = 2×0.1), gravity every 3 (elapsed = 3×0.1).
        let expected: Vec<(&'static str, u64, f64)> = vec![
            ("cooling", 1, 0.1),
            ("feedback", 2, 0.2),
            ("cooling", 2, 0.1),
            ("gravity", 3, 0.3),
            ("cooling", 3, 0.1),
            ("feedback", 4, 0.2),
            ("cooling", 4, 0.1),
            ("cooling", 5, 0.1),
            ("gravity", 6, 0.3),
            ("cooling", 6, 0.1),
            ("feedback", 6, 0.2),
        ];
        let mut got: Vec<(&str, u64, f64)> = log
            .iter()
            .map(|(n, s, e)| (*n, *s, (*e * 1e12).round() / 1e12))
            .collect();
        got.sort_by_key(|(n, s, _)| (*s, *n));
        let mut exp = expected.clone();
        exp.sort_by_key(|(n, s, _)| (*s, *n));
        for ((gn, gs, ge), (en, es, ee)) in got.iter().zip(&exp) {
            assert_eq!(gn, en);
            assert_eq!(gs, es);
            assert!((ge - ee).abs() < 1e-12, "{gn}@{gs}: {ge} vs {ee}");
        }
        assert_eq!(got.len(), exp.len());
    }

    #[test]
    fn i4b_scheduler_is_deterministic() {
        let run = || -> Vec<(&'static str, u64, f64)> {
            let log = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
            let mut sched = OperatorScheduler::new();
            for op in record_ops(&log) {
                sched.register(op).unwrap();
            }
            for step in 1..=9u64 {
                sched
                    .run_step(
                        step,
                        0.125,
                        &FrameInfo {
                            step: 0,
                            scale_factor: 1.0,
                            cosmic_time_s: None,
                        },
                    )
                    .unwrap();
            }
            log.lock().unwrap().clone()
        };
        assert_eq!(run(), run());
    }

    #[test]
    fn i4b_register_rejects_zero_interval() {
        #[derive(Debug)]
        struct Bad;
        impl SubgridOperator for Bad {
            fn kind(&self) -> OperatorKind {
                OperatorKind::Hydro
            }
            fn sync_interval(&self) -> u64 {
                0
            }
            fn advance(
                &mut self,
                _step: u64,
                _elapsed_s: f64,
                _frame: &FrameInfo,
            ) -> Result<(), EngineError> {
                Ok(())
            }
        }
        let mut sched = OperatorScheduler::new();
        assert!(sched.register(Box::new(Bad)).is_err());
        assert!(sched.is_empty());
    }
}
