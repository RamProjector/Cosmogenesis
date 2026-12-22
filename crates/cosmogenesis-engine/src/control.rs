//! Universe control plane: physical-model registry, FMI-style time-jump
//! preflight, large-interval time control, and aggregate universe diagnostics
//! (CORE_REQUIREMENTS §2, §5, §8).
//!
//! Design decisions (see `docs/CORE_REQUIREMENTS.md` Part II):
//!
//! - **D2.1 domain-of-validity refusals** (FMI 3.0 co-simulation step-reject
//!   semantics): every registered model declares its accuracy cadence
//!   (`max_step_s`) and, optionally, its validated horizon (`valid_until_s`).
//!   A requested time jump is *preflighted* against every model before any
//!   stepping: a jump a model cannot cover is **refused with a structured
//!   explanation** — never silently shortened, skipped, or executed with an
//!   inflated timestep.
//! - **D2.4 hierarchical time**: large jumps decompose into the engine's
//!   standard adaptive/fixed step schedule (`RunTarget` end-time clipping);
//!   `advance_by_duration` is bitwise-deterministic given identical states.

use std::collections::BTreeMap;

use crate::{
    EngineError, Simulation,
    events::{ModelLabel, kind_name},
};
use cosmogenesis_core::ModelKind;

/// Declared accuracy cadence and validity domain of one physical model that
/// participates in a run (CORE_REQUIREMENTS §2/§5).
#[derive(Debug, Clone, PartialEq)]
pub struct ModelSpec {
    /// Model identity (class + machine-readable name).
    pub label: ModelLabel,
    /// Largest timestep in seconds this model can take accurately. The global
    /// step is kept `<= min(max_step_s)` across registered models.
    pub max_step_s: f64,
    /// Optional end of the validated domain in cosmic seconds (`None` = no
    /// declared horizon). Jumps past this bound are refused.
    pub valid_until_s: Option<f64>,
    /// Short human-readable note on the domain of validity (§8 documentation).
    pub domain_note: String,
}

/// Registry of active physical models with per-model cadence/horizon
/// declarations and the time-jump step budget (FMI-style master contract:
/// the controller owns the clock; models accept or reject proposed spans).
#[derive(Debug, Clone, PartialEq)]
pub struct ModelRegistry {
    specs: Vec<ModelSpec>,
    max_steps_per_jump: u64,
}

/// Default cap on the number of accuracy-cadence sub-steps a single time jump
/// may require before it is refused.
pub const DEFAULT_MAX_STEPS_PER_JUMP: u64 = 1_000_000;

impl ModelRegistry {
    /// Empty registry with the default step budget.
    #[must_use]
    pub fn new() -> Self {
        Self {
            specs: Vec::new(),
            max_steps_per_jump: DEFAULT_MAX_STEPS_PER_JUMP,
        }
    }

    /// Baseline registry for a dynamics kind: the models whose code actually
    /// advances state in this run (honest `active_models` reporting).
    #[must_use]
    pub fn baseline(comoving: bool) -> Self {
        let mut r = Self::new();
        if comoving {
            r.specs.push(ModelSpec {
                label: ModelLabel {
                    kind: ModelKind::Dynamical,
                    name: "flrw_background".to_owned(),
                },
                max_step_s: f64::MAX,
                valid_until_s: None,
                domain_note: "FLRW background + linear growth + thermal history \
                             (see docs/NUMERICAL_METHODS.md §4–§6)"
                    .to_owned(),
            });
            r.specs.push(ModelSpec {
                label: ModelLabel {
                    kind: ModelKind::Dynamical,
                    name: "comoving_nbody_pm".to_owned(),
                },
                max_step_s: f64::MAX,
                valid_until_s: None,
                domain_note: "periodic comoving N-body (P³M/PM), KDK rung schedule".to_owned(),
            });
        } else {
            r.specs.push(ModelSpec {
                label: ModelLabel {
                    kind: ModelKind::Dynamical,
                    name: "newtonian_nbody".to_owned(),
                },
                max_step_s: f64::MAX,
                valid_until_s: None,
                domain_note: "isolated Newtonian N-body with Plummer softening (KDK)".to_owned(),
            });
        }
        r
    }

    /// Registers (or replaces) a model specification.
    pub fn register(&mut self, spec: ModelSpec) {
        self.specs.retain(|s| s.label != spec.label);
        self.specs.push(spec);
        self.specs.sort_by(|a, b| a.label.name.cmp(&b.label.name));
    }

    /// Registered model specifications (sorted by name).
    #[must_use]
    pub fn specs(&self) -> &[ModelSpec] {
        &self.specs
    }

    /// Configured step budget for a single time jump.
    #[must_use]
    pub fn max_steps_per_jump(&self) -> u64 {
        self.max_steps_per_jump
    }

    /// Sets the step budget for a single time jump (values `>= 1`).
    pub fn set_max_steps_per_jump(&mut self, budget: u64) {
        self.max_steps_per_jump = budget.max(1);
    }
}

impl Default for ModelRegistry {
    fn default() -> Self {
        Self::new()
    }
}

/// Result of a completed large time jump.
#[derive(Debug, Clone, PartialEq)]
pub struct JumpOutcome {
    /// Integration steps executed by the jump.
    pub steps_executed: u64,
    /// `true` when the jump landed on its requested end time.
    pub reached_target: bool,
    /// Final discrete step counter.
    pub final_step: u64,
    /// Final cosmic time in seconds (`None` if undefined for this run).
    pub final_time_s: Option<f64>,
}

/// Diagnostics view of one registered model (§8 "active physical models").
#[derive(Debug, Clone, PartialEq)]
pub struct ModelStatusView {
    /// Model identity.
    pub label: ModelLabel,
    /// Declared accuracy cadence in seconds (`f64::MAX` = no declared limit).
    pub max_step_s: f64,
    /// Declared validity horizon in cosmic seconds, if any.
    pub valid_until_s: Option<f64>,
    /// Domain-of-validity note.
    pub domain_note: String,
}

/// Aggregate simulation diagnostics (CORE_REQUIREMENTS §8).
#[derive(Debug, Clone, PartialEq)]
pub struct UniverseDiagnostics {
    /// Current cosmic time in seconds (`None` if undefined).
    pub cosmic_time_s: Option<f64>,
    /// FLRW scale factor (`1.0` for isolated runs).
    pub scale_factor: f64,
    /// Redshift `1/a − 1` (`0.0` for isolated runs).
    pub redshift: f64,
    /// Registered active models with their cadences and validity domains.
    pub active_models: Vec<ModelStatusView>,
    /// Discrete simulation step counter.
    pub current_step: u64,
    /// Last executed timestep in seconds (`None` before the first step).
    pub current_dt_s: Option<f64>,
    /// Number of simulated entities currently integrated (particles).
    pub particle_count: usize,
    /// Total recorded events.
    pub event_total: usize,
    /// Recorded events per kind.
    pub event_counts: BTreeMap<String, usize>,
    /// Steps in this session where `min_pair_distance < ε`.
    pub softening_breach_steps: u64,
    /// Machine-readable numerical warnings currently raised.
    pub warnings: Vec<String>,
}

impl Simulation {
    /// Registered physical models (active set with cadence/validity metadata).
    #[must_use]
    pub fn model_registry(&self) -> &ModelRegistry {
        &self.model_registry
    }

    /// Mutable access to the model registry (register domain declarations).
    pub fn model_registry_mut(&mut self) -> &mut ModelRegistry {
        &mut self.model_registry
    }

    /// Replaces the model registry wholesale.
    pub fn set_model_registry(&mut self, registry: ModelRegistry) {
        self.model_registry = registry;
    }

    /// Advances the simulation by `n` discrete integration steps
    /// (§5: "advance by a specified number of simulation steps").
    pub fn advance_by_steps(&mut self, n: u64) -> Result<JumpOutcome, EngineError> {
        let summary = self.run(crate::RunTarget::Steps(n), None, |_| {})?;
        Ok(JumpOutcome {
            steps_executed: summary.steps_executed,
            reached_target: summary.status == crate::SimulationStatus::Completed,
            final_step: summary.final_step,
            final_time_s: self.current_time_s()?,
        })
    }

    /// Advances the simulation by `span_s` seconds of cosmic time
    /// (§5: "advance by a specified duration").
    ///
    /// The evolution between the endpoints is computed with the engine's
    /// standard integration schedule (end-time clipped, never a multiplied
    /// timestep). Before stepping, every registered model is *preflighted*
    /// (FMI-style accept/reject): a span that exceeds a model's declared
    /// validity horizon, or that would need more accuracy-cadence sub-steps
    /// than [`ModelRegistry::max_steps_per_jump`], is refused with
    /// [`EngineError::TimeJumpRefused`] naming the blocking model and the
    /// reason (CORE_REQUIREMENTS §5: "explain why — never silently skip").
    pub fn advance_by_duration(&mut self, span_s: f64) -> Result<JumpOutcome, EngineError> {
        if !(span_s.is_finite() && span_s > 0.0) {
            return Err(cosmogenesis_core::CoreError::OutOfRange {
                quantity: "time jump span_s",
                constraint: "finite and > 0",
                value: span_s,
            }
            .into());
        }
        let t_now = self.current_time_s()?.ok_or_else(|| {
            EngineError::InvalidConfig(
                "cosmic time is undefined for this run; time jumps require a \
                 defined time origin (isolated dynamics or a finite Big Bang time)"
                    .to_owned(),
            )
        })?;
        self.preflight_jump(t_now, span_s)?;
        let target = cosmogenesis_core::CosmicTime::from_seconds(t_now + span_s)?;
        let summary = self.run(crate::RunTarget::CosmicTime(target), None, |_| {})?;
        Ok(JumpOutcome {
            steps_executed: summary.steps_executed,
            reached_target: summary.status == crate::SimulationStatus::Completed,
            final_step: summary.final_step,
            final_time_s: self.current_time_s()?,
        })
    }

    /// Advances the simulation to cosmic time `t_s` (§5: "change observation
    /// date"), with the same preflight semantics as
    /// [`Simulation::advance_by_duration`].
    pub fn advance_to_time(&mut self, t_s: f64) -> Result<JumpOutcome, EngineError> {
        let t_now = self.current_time_s()?.ok_or_else(|| {
            EngineError::InvalidConfig(
                "cosmic time is undefined for this run; time jumps require a \
                 defined time origin (isolated dynamics or a finite Big Bang time)"
                    .to_owned(),
            )
        })?;
        self.advance_by_duration(t_s - t_now)
    }

    /// FMI-style preflight: every registered model must cover the span.
    fn preflight_jump(&self, t_now: f64, span_s: f64) -> Result<(), EngineError> {
        let budget = self.model_registry.max_steps_per_jump();
        for spec in self.model_registry.specs() {
            if let Some(horizon) = spec.valid_until_s {
                if t_now + span_s > horizon {
                    return Err(EngineError::TimeJumpRefused {
                        requested_span_s: span_s,
                        blocked_by: spec.label.name.clone(),
                        reason: format!(
                            "target time exceeds the validated domain of this model \
                             (valid until t = {horizon:.6e} s): {}",
                            spec.domain_note
                        ),
                        required_steps: 0,
                        step_budget: budget,
                    });
                }
            }
        }
        if let Some(spec) = self
            .model_registry
            .specs()
            .iter()
            .filter(|s| s.max_step_s.is_finite() && s.max_step_s > 0.0)
            .min_by(|a, b| a.max_step_s.total_cmp(&b.max_step_s))
        {
            let required = (span_s / spec.max_step_s).ceil() as u64;
            if required > budget {
                return Err(EngineError::TimeJumpRefused {
                    requested_span_s: span_s,
                    blocked_by: spec.label.name.clone(),
                    reason: format!(
                        "covering this span at the model's declared accuracy cadence \
                         requires {required} sub-steps of at most {:.6e} s, exceeding \
                         the jump budget of {budget} steps; request a shorter jump or \
                         raise the budget (timesteps are never inflated to fit a jump)",
                        spec.max_step_s
                    ),
                    required_steps: required,
                    step_budget: budget,
                });
            }
        }
        Ok(())
    }

    /// Aggregate universe diagnostics (§8): cosmic time, scale factor,
    /// redshift, active models, current timestep, entity counts, workload,
    /// numerical warnings, and recorded-event counts.
    #[must_use]
    pub fn universe_diagnostics(&self) -> UniverseDiagnostics {
        let a = self.scale_factor().get();
        let event_counts = self.events().event_counts_by_kind();
        let mut warnings = Vec::new();
        if self.softening_breach_steps() > 0 {
            warnings.push(format!(
                "softening breached in {} steps (min pair distance < ε)",
                self.softening_breach_steps()
            ));
        }
        if let Some(n) = event_counts.get("timestep_clamped") {
            warnings.push(format!(
                "timestep controller clamped {n} proposed steps to explicit bounds"
            ));
        }
        UniverseDiagnostics {
            cosmic_time_s: self.current_time_s().ok().flatten(),
            scale_factor: a,
            redshift: if a > 0.0 { 1.0 / a - 1.0 } else { 0.0 },
            active_models: self
                .model_registry
                .specs()
                .iter()
                .map(|s| ModelStatusView {
                    label: s.label.clone(),
                    max_step_s: s.max_step_s,
                    valid_until_s: s.valid_until_s,
                    domain_note: s.domain_note.clone(),
                })
                .collect(),
            current_step: self.step_count().get(),
            current_dt_s: self.last_dt_s(),
            particle_count: self.particle_count(),
            event_total: self.events().len(),
            event_counts,
            softening_breach_steps: self.softening_breach_steps(),
            warnings,
        }
    }
}

/// Convenience re-export of [`kind_name`] for diagnostics consumers.
#[must_use]
pub fn event_kind_name(event: &crate::events::EventKind) -> &'static str {
    kind_name(event)
}
