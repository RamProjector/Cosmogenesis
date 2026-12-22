//! Core [`Simulation`] lifecycle driver connecting initial conditions, isolated
//! Newtonian and comoving periodic gravity solvers (Ewald, PM, P³M), timestep
//! control, diagnostics, periodic halo detection, chronological events, and atomic checkpoints.

use std::{
    fs,
    path::{Path, PathBuf},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::Instant,
};

use cosmogenesis_core::{
    CoordinateFrame, CosmicTime, ModelKind, Redshift, ScaleFactor, StepCount, TimeStep,
};
use cosmogenesis_cosmology::{
    CosmologyError, CosmologyParams, DominantComponent, cosmic_age, density_parameters_at,
    hubble_rate, matter_lambda_equality, matter_radiation_equality, redshift, scale_factor,
};
use cosmogenesis_gravity::{
    CodeUnits, ComovingSolver, ComovingState, ForceEvalReport, GravState, IsolatedDirectSolver,
    LayzerIrvineStatus, LayzerIrvineTracker, PhaseTimers, PlummerSoftening,
    compute_comoving_diagnostics, compute_isolated_diagnostics, step_kdk_comoving,
    step_kdk_isolated,
};
use cosmogenesis_initial_conditions::{DeterministicRng, generate_initial_conditions};
use cosmogenesis_storage::{
    ParticleSetV1, SnapshotEnvelopeV1, SnapshotMetadataV1, SnapshotPayloadV1, SnapshotStateV1,
    ValidatedUniverseConfig, VelocityConventionV1, WriteOutcome, WritePolicy, save_snapshot,
};
use cosmogenesis_structure::{FofParams, HaloCatalogV1, find_halos_in_snapshot};

use crate::{
    DiagnosticRecord, DiagnosticsLog, EngineConfig, EngineError, EventKind, EventLog,
    diagnostics::compute_ngp_rms_overdensity,
    timestep::{ClampInfo, propose_comoving_step, propose_isolated_step},
};

/// Lifecycle state of a [`Simulation`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SimulationStatus {
    /// Initialized and ready to step.
    Ready,
    /// Actively executing a run loop.
    Running,
    /// Paused cleanly (e.g., via [`Simulation::pause`] or hitting a step cap).
    Paused,
    /// Reached the requested target epoch/time/step count.
    Completed,
}

/// Per-step hook invoked with mutable simulation access inside
/// [`Simulation::run_with_after_step`].
pub type AfterStepHook<'a> = &'a mut dyn FnMut(&mut Simulation) -> Result<(), EngineError>;

/// Stopping target supplied to [`Simulation::run`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RunTarget {
    /// Execute at most `n` additional integration steps.
    Steps(u64),
    /// Advance until `scale_factor >= a` (comoving only), landing directly on `a`.
    ScaleFactor(ScaleFactor),
    /// Advance until `redshift <= z` (comoving only), landing directly on `a(z)`.
    Redshift(Redshift),
    /// Advance until simulation/cosmic time reaches `t` (isolated: exact `t`;
    /// comoving: requires finite Big Bang time).
    CosmicTime(CosmicTime),
    /// Advance to the final epoch of the originating config (`a_final`).
    EndOfTimeline(ScaleFactor),
}

/// Result returned by a single [`Simulation::step`] call.
#[derive(Debug, Clone, PartialEq)]
pub struct StepOutcome {
    /// New discrete step counter.
    pub step: u64,
    /// `true` if this step landed directly on the supplied `target`.
    pub reached_target: bool,
    /// Latest diagnostic record (populated even when not appended to the
    /// sampled `DiagnosticsLog`).
    pub diagnostic: DiagnosticRecord,
}

/// Summary returned by [`Simulation::run`].
#[derive(Debug, Clone, PartialEq)]
pub struct RunSummary {
    /// Final lifecycle status.
    pub status: SimulationStatus,
    /// Number of integration steps executed during this `run` call.
    pub steps_executed: u64,
    /// Final discrete step counter.
    pub final_step: u64,
    /// Total number of steps in this session with `min_pair_distance < ε`.
    pub softening_breach_steps: u64,
    /// Total wall-clock duration of the `run` call in seconds.
    pub wall_time_s: f64,
    /// Number of periodic checkpoints saved during `run`.
    pub periodic_checkpoints_saved: u64,
    /// Number of periodic halo catalogs saved to disk during `run`.
    pub halo_catalogs_saved: u64,
    /// Cumulative number of halos detected during periodic checks in `run`.
    pub total_halos_detected: u64,
}

/// Optional periodic checkpoint configuration passed to [`Simulation::run`].
#[derive(Debug, Clone)]
pub struct PeriodicCheckpoint<'a> {
    /// Directory into which `checkpoint_step_<NNNNNN>.json` files are written.
    pub dir: &'a Path,
    /// Save a checkpoint whenever `step % every_steps == 0`.
    pub every_steps: u64,
    /// Atomic write policy.
    pub policy: WritePolicy,
    /// Whether to write pretty-printed JSON.
    pub pretty: bool,
    /// Optional two-level rotation ([`crate::checkpoints::CheckpointRotation`]):
    /// when `Some`, checkpoints go to `dir/recent/` (rolling window) with
    /// milestone copies in `dir/milestones/`; when `None`, legacy flat
    /// `dir/checkpoint_step_<NNNNNN>.json` layout.
    pub rotation: Option<crate::checkpoints::CheckpointRotation>,
}

/// Optional periodic Friends-of-Friends halo detection during [`Simulation::run`].
#[derive(Debug, Clone)]
pub struct PeriodicHaloDetection {
    /// Run halo detection whenever `step % every_steps == 0` (must be `>= 1`).
    pub every_steps: u64,
    /// Friends-of-Friends detection parameters.
    pub params: FofParams,
    /// Optional directory into which `halos_step_<NNNNNN>.json` files are written.
    /// When `None`, halos are still detected and recorded as [`EventKind::HaloDetected`] events.
    pub dir: Option<PathBuf>,
    /// Atomic write policy for saved catalogs.
    pub policy: WritePolicy,
    /// Whether to write pretty-printed catalog JSON.
    pub pretty: bool,
}

// The Isolated variant carries the full SoA state; Dynamics is a single
// long-lived instance inside `Simulation`, so variant size affects
// construction only — boxing the state would churn every match arm for no
// measured gain (P14: no change without a measured bottleneck).
#[allow(clippy::large_enum_variant)]
enum Dynamics {
    Isolated {
        state: GravState,
        solver: IsolatedDirectSolver,
        initial_energy_code: f64,
        scale_factor: ScaleFactor,
        last_force: ForceEvalReport,
    },
    Comoving {
        state: Box<ComovingState>,
        solver: ComovingSolver,
        tracker: LayzerIrvineTracker,
        last_force: ForceEvalReport,
        last_li: Option<LayzerIrvineStatus>,
        a_eq: Option<ScaleFactor>,
        a_ml: Option<ScaleFactor>,
        dominant: DominantComponent,
    },
}

/// Deterministic simulation driver for isolated Newtonian and periodic comoving
/// gravitational N-body evolution.
pub struct Simulation {
    metadata: SnapshotMetadataV1,
    cosmology: CosmologyParams,
    rng: DeterministicRng,
    config: EngineConfig,
    eps_m: f64,
    dynamics: Dynamics,
    status: SimulationStatus,
    pause_flag: Arc<AtomicBool>,
    diagnostics: DiagnosticsLog,
    events: EventLog,
    /// Multi-rate subgrid operators (Phase 9 unified scheduler).
    operators: crate::operators::OperatorScheduler,
    /// Subgrid states restored from a snapshot, awaiting
    /// [`Self::import_subgrid_states`] after operator registration.
    restored_subgrid_states: Vec<cosmogenesis_storage::SubgridStateV1>,
    /// Cadence accumulators restored from a snapshot, applied through
    /// [`Self::import_subgrid_states`] after operator registration.
    restored_subgrid_pending_s_bits: Vec<u64>,
    /// Active physical-model registry (control-plane preflight + diagnostics).
    pub(crate) model_registry: crate::control::ModelRegistry,
    currently_breaching_softening: bool,
    softening_breach_steps: u64,
    periodic_halos: Option<PeriodicHaloDetection>,
    /// Physical timestep (SI seconds) used by the previous step, for the
    /// time-reversible adaptive step-size equation (`None` on the first step).
    last_dt_s: Option<f64>,
    /// Per-phase wall-time accumulator (Performance Addendum P2/P14).
    /// Instrumentation only; never affects any physics value.
    phase_timings: PhaseTimers,
}

impl Simulation {
    /// Initializes a new [`Simulation`] (`step = 0`) from a validated universe
    /// configuration, generating initial conditions deterministically via
    /// `cosmogenesis-initial-conditions`.
    pub fn from_config(
        validated: &ValidatedUniverseConfig,
        engine_override: Option<EngineConfig>,
    ) -> Result<Self, EngineError> {
        let domain = validated.domain.ok_or(EngineError::MissingDomain)?;
        if validated.initial_conditions.is_none() {
            return Err(EngineError::MissingInitialConditions);
        }
        let mut engine_cfg = match engine_override {
            Some(c) => c,
            None => EngineConfig::from_validated_config(validated)?,
        };
        if engine_cfg.expected_config_sha256.is_none() {
            engine_cfg.expected_config_sha256 = Some(validated.config_sha256.clone());
        }
        let generated = generate_initial_conditions(validated)?;
        debug_assert_eq!(
            generated.snapshot.payload.state.coordinate_frame,
            domain.coordinate_frame
        );
        Self::from_snapshot(&generated.snapshot, engine_cfg, false)
    }

    /// Constructs a [`Simulation`] from a verified [`SnapshotEnvelopeV1`].
    ///
    /// - Reuses `state.code_units_si` if present (ensuring 0-ULP resume for
    ///   both isolated and comoving runs); otherwise derives exact power-of-two
    ///   [`CodeUnits`] from the periodic box or initial isolated particles.
    /// - Evaluates initial accelerations so FSAL reuse starts cleanly and
    ///   records the initial diagnostic row (`dt_s = None`) and `Initialized`
    ///   event.
    pub fn from_snapshot(
        snapshot: &SnapshotEnvelopeV1,
        config: EngineConfig,
        resumed: bool,
    ) -> Result<Self, EngineError> {
        snapshot.validate()?;
        let p = &snapshot.payload;
        let s = &p.state;
        let c = p.cosmology;

        config.timestep.validate_for_frame(s.coordinate_frame)?;
        if config.diagnostics_every_steps == 0 {
            return Err(EngineError::InvalidConfig(
                "diagnostics_every_steps must be >= 1".to_owned(),
            ));
        }
        let eps_m = config.softening.resolve_meters(
            s.coordinate_frame,
            s.box_size_m,
            p.particles.len(),
            p.metadata.initial_condition_class,
        )?;
        let rng = DeterministicRng::from_state(&p.rng)?;

        let mut metadata = p.metadata.clone();
        metadata
            .model_kinds
            .insert("gravity".to_owned(), ModelKind::Dynamical);

        let config_digest_matched = config
            .expected_config_sha256
            .as_deref()
            .map(|exp| exp == metadata.config_sha256);

        let t0 = Instant::now();
        let (dynamics, init_time_s) = match s.coordinate_frame {
            CoordinateFrame::IsolatedCartesian => {
                let units = match s.code_units_si {
                    Some([l, m, t]) => CodeUnits::new(l, m, t)?,
                    None => CodeUnits::from_si_particles_exact_roundtrip(
                        &p.particles.masses_kg,
                        &p.particles.positions_m,
                    )?,
                };
                let t = s.cosmic_time.unwrap_or(CosmicTime::ZERO);
                let mut state = GravState::from_si(
                    units,
                    t,
                    s.step,
                    &p.particles.ids,
                    &p.particles.kinds,
                    &p.particles.masses_kg,
                    &p.particles.positions_m,
                    &p.particles.velocities_m_s,
                )?;
                let solver =
                    IsolatedDirectSolver::new(PlummerSoftening::from_meters(eps_m, &units)?);
                let force = solver.evaluate(&mut state)?;
                let diag = compute_isolated_diagnostics(&state)?;
                (
                    Dynamics::Isolated {
                        state,
                        solver,
                        initial_energy_code: diag.total_energy,
                        scale_factor: s.scale_factor,
                        last_force: force,
                    },
                    Some(t.as_seconds()),
                )
            }
            CoordinateFrame::ComovingPeriodic => {
                let box_m = s.box_size_m.expect("validated comoving box_size_m");
                let units = match s.code_units_si {
                    Some([l, m, t]) => CodeUnits::new(l, m, t)?,
                    None => CodeUnits::from_comoving_box_exact_roundtrip(
                        box_m,
                        p.particles.total_mass_kg(),
                    )?,
                };
                let mut state = match s.velocity_convention {
                    VelocityConventionV1::CanonicalComoving => ComovingState::from_si(
                        units,
                        box_m,
                        s.scale_factor,
                        s.step,
                        &p.particles.ids,
                        &p.particles.kinds,
                        &p.particles.masses_kg,
                        &p.particles.positions_m,
                        &p.particles.velocities_m_s,
                    )?,
                    VelocityConventionV1::Peculiar => ComovingState::from_si_peculiar(
                        units,
                        box_m,
                        s.scale_factor,
                        s.step,
                        &p.particles.ids,
                        &p.particles.kinds,
                        &p.particles.masses_kg,
                        &p.particles.positions_m,
                        &p.particles.velocities_m_s,
                    )?,
                    VelocityConventionV1::Proper => unreachable!("validated above"),
                };
                let solver = config
                    .comoving_solver
                    .build(PlummerSoftening::from_meters(eps_m, &units)?)?;
                let force = solver.evaluate(&mut state)?;
                let diag = compute_comoving_diagnostics(&state)?;
                let tracker = LayzerIrvineTracker::new(s.scale_factor, &diag);
                let a_eq = matter_radiation_equality(&c)?;
                let a_ml = matter_lambda_equality(&c)?;
                let dominant = density_parameters_at(&c, s.scale_factor)?.dominant();
                let t_s = s
                    .cosmic_time
                    .map(|t| t.as_seconds())
                    .or_else(|| cosmic_age(&c, s.scale_factor).ok().map(|t| t.as_seconds()));
                (
                    Dynamics::Comoving {
                        state: Box::new(state),
                        solver,
                        tracker,
                        last_force: force,
                        last_li: None,
                        a_eq,
                        a_ml,
                        dominant,
                    },
                    t_s,
                )
            }
        };
        let init_wall_ms = t0.elapsed().as_secs_f64() * 1_000.0;

        let model_registry = crate::control::ModelRegistry::baseline(
            s.coordinate_frame == CoordinateFrame::ComovingPeriodic,
        );
        let events = if p.events_state.is_empty() {
            let mut log = EventLog::new();
            log.record(
                s.step.get(),
                s.scale_factor.get(),
                init_time_s,
                EventKind::Initialized {
                    resumed,
                    particle_count: p.particles.len(),
                    coordinate_frame: s.coordinate_frame,
                    softening_m: eps_m,
                    timestep_mode: config.timestep.describe(),
                    symplectic: config.timestep.is_symplectic(),
                    config_sha256: metadata.config_sha256.clone(),
                    config_digest_matched,
                },
            );
            log
        } else {
            // Restore the full causal history: a resumed session continues
            // the identifier stream bit-exactly and never appends synthetic
            // events to the checkpointed timeline (the log already records
            // its own initialization provenance).
            EventLog::from_json_bytes(&p.events_state)?
        };

        let restored_subgrid_states = std::mem::take(&mut metadata.subgrid_states);
        let restored_subgrid_pending_s_bits = std::mem::take(&mut metadata.subgrid_pending_s_bits);
        let mut sim = Self {
            metadata,
            restored_subgrid_states,
            restored_subgrid_pending_s_bits,
            operators: crate::operators::OperatorScheduler::new(),
            cosmology: c,
            rng,
            config,
            eps_m,
            dynamics,
            status: SimulationStatus::Ready,
            pause_flag: Arc::new(AtomicBool::new(false)),
            diagnostics: DiagnosticsLog::new(),
            events,
            model_registry,
            currently_breaching_softening: s.softening_breach_active,
            last_dt_s: None,
            phase_timings: PhaseTimers::default(),
            softening_breach_steps: s.softening_breach_steps,
            periodic_halos: None,
        };

        let init_diag = sim.build_diagnostic(None, None, 1, init_wall_ms)?;
        sim.diagnostics.push(init_diag);
        Ok(sim)
    }

    /// Validates that a `ValidatedUniverseConfig`'s cosmology and domain match
    /// a loaded snapshot before reusing its `[integrator]` section.
    pub fn verify_config_compatible_with_snapshot(
        cfg: &ValidatedUniverseConfig,
        snapshot: &SnapshotEnvelopeV1,
    ) -> Result<(), EngineError> {
        let p = &snapshot.payload;
        if cfg.cosmology != p.cosmology {
            return Err(EngineError::SnapshotMismatch(
                "config cosmology parameters do not match snapshot cosmology".to_owned(),
            ));
        }
        if let Some(dom) = cfg.domain {
            if dom.coordinate_frame != p.state.coordinate_frame {
                return Err(EngineError::SnapshotMismatch(format!(
                    "config coordinate_frame ({:?}) differs from snapshot ({:?})",
                    dom.coordinate_frame, p.state.coordinate_frame
                )));
            }
            if dom.box_size_m.map(f64::to_bits) != p.state.box_size_m.map(f64::to_bits) {
                return Err(EngineError::SnapshotMismatch(format!(
                    "config box_size_m ({:?}) differs from snapshot ({:?})",
                    dom.box_size_m, p.state.box_size_m
                )));
            }
        }
        Ok(())
    }

    /// Requests a clean pause before the next step executes.
    ///
    /// To trigger a pause *during* an active [`Self::run`] call (for example
    /// from its `on_step` callback or another thread), obtain a handle via
    /// [`Self::pause_handle`] and store `true`.
    pub fn pause(&mut self) {
        self.pause_flag.store(true, Ordering::Release);
    }

    /// Returns a cloneable thread-safe flag that pauses [`Self::run`] cleanly
    /// at the next step boundary when set to `true`.
    #[must_use]
    pub fn pause_handle(&self) -> Arc<AtomicBool> {
        Arc::clone(&self.pause_flag)
    }

    /// Current lifecycle status.
    #[inline]
    #[must_use]
    pub const fn status(&self) -> SimulationStatus {
        self.status
    }

    /// Active engine configuration.
    #[inline]
    #[must_use]
    pub const fn config(&self) -> &EngineConfig {
        &self.config
    }

    /// Resolved Plummer softening length in meters (comoving `m` if periodic).
    #[inline]
    #[must_use]
    pub const fn softening_m(&self) -> f64 {
        self.eps_m
    }

    /// Active coordinate frame.
    #[inline]
    #[must_use]
    pub const fn coordinate_frame(&self) -> CoordinateFrame {
        match &self.dynamics {
            Dynamics::Isolated { .. } => CoordinateFrame::IsolatedCartesian,
            Dynamics::Comoving { .. } => CoordinateFrame::ComovingPeriodic,
        }
    }

    /// Current discrete step counter.
    #[inline]
    #[must_use]
    pub fn step_count(&self) -> StepCount {
        match &self.dynamics {
            Dynamics::Isolated { state, .. } => state.step(),
            Dynamics::Comoving { state, .. } => state.step(),
        }
    }

    /// Current FLRW scale factor `a`.
    #[inline]
    #[must_use]
    pub fn scale_factor(&self) -> ScaleFactor {
        match &self.dynamics {
            Dynamics::Isolated { scale_factor, .. } => *scale_factor,
            Dynamics::Comoving { state, .. } => state.scale_factor(),
        }
    }

    /// Current particle count.
    #[inline]
    #[must_use]
    pub fn particle_count(&self) -> usize {
        match &self.dynamics {
            Dynamics::Isolated { state, .. } => state.len(),
            Dynamics::Comoving { state, .. } => state.len(),
        }
    }

    /// Sampled diagnostics log.
    #[inline]
    #[must_use]
    pub const fn diagnostics(&self) -> &DiagnosticsLog {
        &self.diagnostics
    }

    /// Chronological event log.
    #[inline]
    #[must_use]
    pub const fn events(&self) -> &EventLog {
        &self.events
    }

    /// Mutable event-log access (records subgrid operator results with full
    /// causal context).
    pub const fn events_mut(&mut self) -> &mut EventLog {
        &mut self.events
    }

    /// Registers a multi-rate subgrid operator (canonical execution order is
    /// enforced by the scheduler).
    ///
    /// # Errors
    ///
    /// Propagates scheduler registration errors (zero cadence).
    pub fn register_operator(
        &mut self,
        op: Box<dyn crate::operators::SubgridOperator>,
    ) -> Result<(), EngineError> {
        self.operators.register(op)
    }

    /// Immutable scheduler access (diagnostics).
    pub const fn operators(&self) -> &crate::operators::OperatorScheduler {
        &self.operators
    }

    /// Mutable scheduler access (advanced use).
    pub fn operators_mut(&mut self) -> &mut crate::operators::OperatorScheduler {
        &mut self.operators
    }

    /// Restores subgrid operator states captured from a snapshot into the
    /// registered operators (call after registering every operator).
    ///
    /// # Errors
    ///
    /// Propagates scheduler import errors (count/kind mismatch).
    pub fn import_subgrid_states(&mut self) -> Result<(), EngineError> {
        let pending = std::mem::take(&mut self.restored_subgrid_pending_s_bits);
        self.operators.import_pending_s_bits(&pending)?;
        if !self.restored_subgrid_states.is_empty() {
            let states = std::mem::take(&mut self.restored_subgrid_states);
            self.operators.import_states(&states)?;
        }
        Ok(())
    }

    /// Last executed timestep in seconds (`None` before the first step).
    #[must_use]
    pub const fn last_dt_s(&self) -> Option<f64> {
        self.last_dt_s
    }

    /// Accumulated per-phase wall timings since the last
    /// [`Self::reset_phase_timings`] (Performance Addendum P2/P14).
    #[must_use]
    pub fn phase_timings(&self) -> PhaseTimers {
        self.phase_timings
    }

    /// Clears the per-phase wall-time accumulator (also drains any solver
    /// timers accumulated before the reset, e.g. priming force evaluations
    /// during construction).
    pub fn reset_phase_timings(&mut self) {
        self.phase_timings = PhaseTimers::default();
        if let Dynamics::Comoving { solver, .. } = &self.dynamics {
            let _ = solver.take_timings();
        }
    }

    /// Total steps in this session where `min_pair_distance < ε`.
    #[must_use]
    pub const fn softening_breach_steps(&self) -> u64 {
        self.softening_breach_steps
    }

    /// Underlying cosmology parameters.
    #[inline]
    #[must_use]
    pub const fn cosmology(&self) -> &CosmologyParams {
        &self.cosmology
    }

    /// Current simulation/cosmic time in seconds (`None` if undefined, e.g. de Sitter).
    pub fn current_time_s(&self) -> Result<Option<f64>, EngineError> {
        match &self.dynamics {
            Dynamics::Isolated { state, .. } => {
                Ok(Some(state.time_code() * state.units().time_s()))
            }
            Dynamics::Comoving { state, .. } => {
                match cosmic_age(&self.cosmology, state.scale_factor()) {
                    Ok(t) => Ok(Some(t.as_seconds())),
                    Err(CosmologyError::NoFiniteBigBang) => Ok(None),
                    Err(e) => Err(EngineError::Cosmology(e)),
                }
            }
        }
    }

    /// Resolves a continuous [`RunTarget`] into a frame-native optional bound.
    fn resolve_target_bounds(
        &self,
        target: Option<RunTarget>,
    ) -> Result<(Option<f64>, Option<ScaleFactor>), EngineError> {
        let Some(t) = target else {
            return Ok((None, None));
        };
        match (&self.dynamics, t) {
            (_, RunTarget::Steps(_)) => Ok((None, None)),
            (Dynamics::Isolated { .. }, RunTarget::CosmicTime(ct)) => {
                Ok((Some(ct.as_seconds()), None))
            }
            (
                Dynamics::Isolated { .. },
                RunTarget::ScaleFactor(_) | RunTarget::Redshift(_) | RunTarget::EndOfTimeline(_),
            ) => Err(EngineError::IncompatibleFrame(
                "scale_factor / redshift / end_of_timeline targets require comoving_periodic mode"
                    .to_owned(),
            )),
            (Dynamics::Comoving { .. }, RunTarget::ScaleFactor(a))
            | (Dynamics::Comoving { .. }, RunTarget::EndOfTimeline(a)) => Ok((None, Some(a))),
            (Dynamics::Comoving { .. }, RunTarget::Redshift(z)) => {
                Ok((None, Some(scale_factor::from_redshift(z)?)))
            }
            (Dynamics::Comoving { .. }, RunTarget::CosmicTime(ct)) => {
                let a = cosmogenesis_cosmology::scale_factor_at_time(&self.cosmology, ct)?;
                Ok((None, Some(a)))
            }
        }
    }

    fn record_clamps(&mut self, step: u64, a: f64, time_s: Option<f64>, clamps: &[ClampInfo]) {
        for c in clamps {
            self.events.record(
                step,
                a,
                time_s,
                EventKind::TimestepClamped {
                    requested: c.requested,
                    clamped: c.clamped,
                    bound: c.bound.to_owned(),
                    unit: c.unit.to_owned(),
                },
            );
        }
    }

    /// Advances the simulation by exactly one integration step, optionally
    /// clamped not to overshoot `target`.
    pub fn step(&mut self, target: Option<RunTarget>) -> Result<StepOutcome, EngineError> {
        let (target_t_s, target_a) = self.resolve_target_bounds(target)?;
        let wall_start = Instant::now();

        let pre_step = self.step_count().get();
        let pre_a = self.scale_factor().get();
        let pre_t_s = self.current_time_s()?;

        let (
            dt_s,
            dln_a,
            force_evals,
            hits_target,
            breached,
            min_dist_m,
            clamps,
            epoch_events,
            step_gravity,
        ) = match &mut self.dynamics {
            Dynamics::Isolated {
                state,
                solver,
                last_force,
                ..
            } => {
                let units = *state.units();
                let cur_t = state.time_code() * units.time_s();
                let max_a_si = last_force.max_acceleration.map(|v| v * units.accel_m_s2());
                let min_d_si = last_force.min_pair_distance.map(|v| v * units.length_m());
                let prop = propose_isolated_step(
                    self.config.timestep,
                    cur_t,
                    target_t_s,
                    self.eps_m,
                    max_a_si,
                    min_d_si,
                    self.last_dt_s,
                )?;
                let dt_code = prop.dt_s / units.time_s();
                let rep = step_kdk_isolated(state, dt_code, solver)?;
                *last_force = rep.force;
                let md = rep.force.min_pair_distance.map(|v| v * units.length_m());
                (
                    Some(prop.dt_s),
                    None,
                    rep.force_evaluations,
                    prop.hits_target,
                    rep.softening_breached,
                    md,
                    prop.clamps,
                    Vec::new(),
                    PhaseTimers::default(),
                )
            }
            Dynamics::Comoving {
                state,
                solver,
                tracker,
                last_force,
                last_li,
                a_eq,
                a_ml,
                dominant,
            } => {
                let units = *state.units();
                let a_start = state.scale_factor();
                let max_g_si = last_force.max_acceleration.map(|v| v * units.accel_m_s2());
                let min_d_si = last_force.min_pair_distance.map(|v| v * units.length_m());
                let prop = propose_comoving_step(
                    self.config.timestep,
                    &self.cosmology,
                    a_start,
                    target_a,
                    self.eps_m,
                    max_g_si,
                    min_d_si,
                    self.last_dt_s,
                )?;
                let rep = step_kdk_comoving(state, prop.a_next, &self.cosmology, solver)?;
                *last_force = rep.force;
                let diag = compute_comoving_diagnostics(state)?;
                let li = tracker.update(prop.a_next, &diag)?;
                *last_li = Some(li);

                let dt_s =
                    cosmogenesis_cosmology::elapsed_time(&self.cosmology, a_start, prop.a_next)?
                        .as_seconds();
                let dln_a = (prop.a_next.get() / a_start.get()).ln();

                let mut transitions = Vec::new();
                let a0 = a_start.get();
                let a1 = prop.a_next.get();
                let new_dom = density_parameters_at(&self.cosmology, prop.a_next)?.dominant();
                if let Some(aeq) = *a_eq {
                    if a0 < aeq.get() && aeq.get() <= a1 {
                        transitions.push(EventKind::EpochTransition {
                            from: DominantComponent::Radiation.to_string(),
                            to: DominantComponent::Matter.to_string(),
                            crossing_scale_factor: Some(aeq.get()),
                            label: "matter_radiation_equality".to_owned(),
                        });
                    }
                }
                if let Some(aml) = *a_ml {
                    if a0 < aml.get() && aml.get() <= a1 {
                        transitions.push(EventKind::EpochTransition {
                            from: DominantComponent::Matter.to_string(),
                            to: DominantComponent::DarkEnergy.to_string(),
                            crossing_scale_factor: Some(aml.get()),
                            label: "matter_lambda_equality".to_owned(),
                        });
                    }
                }
                if transitions.is_empty() && new_dom != *dominant {
                    transitions.push(EventKind::EpochTransition {
                        from: dominant.to_string(),
                        to: new_dom.to_string(),
                        crossing_scale_factor: None,
                        label: "dominant_component_change".to_owned(),
                    });
                }
                *dominant = new_dom;

                let md = rep.force.min_pair_distance.map(|v| v * units.length_m());
                let step_gravity = solver.take_timings();
                (
                    Some(dt_s),
                    Some(dln_a),
                    rep.force_evaluations,
                    prop.hits_target,
                    rep.softening_breached,
                    md,
                    prop.clamps,
                    transitions,
                    step_gravity,
                )
            }
        };

        let post_step = self.step_count().get();
        let post_a = self.scale_factor().get();
        let post_t_s = self.current_time_s()?;

        self.last_dt_s = dt_s;

        // Multi-rate subgrid operators synchronize on the global monotone
        // clock at their own per-model cadence (Phase 9 unified scheduler,
        // AMUSE-style). Runs after the dynamics update of the same step.
        if let Some(dt) = dt_s {
            self.operators.run_step(
                post_step,
                dt,
                &crate::operators::FrameInfo {
                    step: post_step,
                    scale_factor: post_a,
                    cosmic_time_s: post_t_s,
                },
            )?;
        }
        self.record_clamps(pre_step, pre_a, pre_t_s, &clamps);
        for ev in epoch_events {
            self.events.record(post_step, post_a, post_t_s, ev);
        }

        if breached {
            self.softening_breach_steps = self.softening_breach_steps.saturating_add(1);
            if !self.currently_breaching_softening {
                if let Some(md) = min_dist_m {
                    self.events.record(
                        post_step,
                        post_a,
                        post_t_s,
                        EventKind::SofteningBreached {
                            min_pair_distance_m: md,
                            softening_m: self.eps_m,
                        },
                    );
                }
            }
        }
        self.currently_breaching_softening = breached;

        let step_wall = wall_start.elapsed();
        self.phase_timings.record_step(step_gravity, step_wall);
        let wall_ms = step_wall.as_secs_f64() * 1_000.0;
        let diagnostic = self.build_diagnostic(dt_s, dln_a, force_evals, wall_ms)?;
        if post_step % self.config.diagnostics_every_steps == 0 || hits_target {
            self.diagnostics.push(diagnostic.clone());
        }

        Ok(StepOutcome {
            step: post_step,
            reached_target: hits_target,
            diagnostic,
        })
    }

    /// Runs the simulation until `target` (or `config.max_steps`, or `pause()`),
    /// optionally writing periodic checkpoints and invoking `on_step` for
    /// streaming console output.
    pub fn run<F>(
        &mut self,
        target: RunTarget,
        periodic_checkpoint: Option<&PeriodicCheckpoint<'_>>,
        on_step: F,
    ) -> Result<RunSummary, EngineError>
    where
        F: FnMut(&StepOutcome),
    {
        self.run_inner(target, periodic_checkpoint, on_step, None)
    }

    /// Runs like [`Self::run`], invoking `after_step` with mutable
    /// simulation access immediately after every completed step (before
    /// `on_step` and before periodic checkpoint saves), with error
    /// propagation. The universe coupler uses this to record operator
    /// emissions into the event log so every user-facing checkpoint
    /// contains the full causal history.
    ///
    /// # Errors
    ///
    /// As [`Self::run`], plus hook errors (aborts the run).
    pub fn run_with_after_step<F>(
        &mut self,
        target: RunTarget,
        periodic_checkpoint: Option<&PeriodicCheckpoint<'_>>,
        on_step: F,
        after_step: AfterStepHook<'_>,
    ) -> Result<RunSummary, EngineError>
    where
        F: FnMut(&StepOutcome),
    {
        self.run_inner(target, periodic_checkpoint, on_step, Some(after_step))
    }

    fn run_inner<F>(
        &mut self,
        target: RunTarget,
        periodic_checkpoint: Option<&PeriodicCheckpoint<'_>>,
        mut on_step: F,
        mut after_step: Option<AfterStepHook<'_>>,
    ) -> Result<RunSummary, EngineError>
    where
        F: FnMut(&StepOutcome),
    {
        if let Some(pc) = periodic_checkpoint {
            if pc.every_steps == 0 {
                return Err(EngineError::InvalidConfig(
                    "periodic checkpoint every_steps must be >= 1".to_owned(),
                ));
            }
        }
        self.status = SimulationStatus::Running;
        let run_start = Instant::now();
        let mut steps_executed = 0u64;
        let mut periodic_saved = 0u64;
        let mut halo_catalogs_saved = 0u64;
        let mut total_halos_detected = 0u64;

        let step_budget = match target {
            RunTarget::Steps(n) => Some(match self.config.max_steps {
                Some(m) => n.min(m),
                None => n,
            }),
            _ => self.config.max_steps,
        };

        // Check if a continuous target is already reached before stepping.
        let (target_t_s, target_a) = self.resolve_target_bounds(Some(target))?;
        let already_done = match (&self.dynamics, target) {
            (_, RunTarget::Steps(0)) => true,
            (Dynamics::Isolated { state, .. }, _) => {
                target_t_s.is_some_and(|t_end| state.time_code() * state.units().time_s() >= t_end)
            }
            (Dynamics::Comoving { state, .. }, _) => {
                target_a.is_some_and(|a_end| state.scale_factor().get() >= a_end.get())
            }
        };

        let mut finish_reason = "target_reached";
        if already_done {
            finish_reason = "already_at_target";
            self.status = SimulationStatus::Completed;
        } else {
            loop {
                if self.pause_flag.swap(false, Ordering::AcqRel) {
                    self.status = SimulationStatus::Paused;
                    let st = self.step_count().get();
                    let a = self.scale_factor().get();
                    let ts = self.current_time_s()?;
                    self.events.record_session(
                        st,
                        a,
                        ts,
                        EventKind::SimulationPaused {
                            reason: "user_requested".to_owned(),
                        },
                    );
                    break;
                }
                if let Some(budget) = step_budget {
                    if steps_executed >= budget {
                        if matches!(target, RunTarget::Steps(n) if budget == n) {
                            finish_reason = "step_limit";
                            self.status = SimulationStatus::Completed;
                        } else {
                            self.status = SimulationStatus::Paused;
                            let st = self.step_count().get();
                            let a = self.scale_factor().get();
                            let ts = self.current_time_s()?;
                            self.events.record_session(
                                st,
                                a,
                                ts,
                                EventKind::SimulationPaused {
                                    reason: "max_steps".to_owned(),
                                },
                            );
                        }
                        break;
                    }
                }

                let outcome = self.step(Some(target))?;
                steps_executed = steps_executed.saturating_add(1);
                if let Some(hook) = after_step.as_deref_mut() {
                    hook(self)?;
                }
                on_step(&outcome);

                if let Some(pc) = periodic_checkpoint {
                    if outcome.step % pc.every_steps == 0 {
                        let name = crate::checkpoints::checkpoint_filename(outcome.step);
                        match pc.rotation {
                            Some(rot) => {
                                rot.validate()?;
                                let recent_dir = pc.dir.join(crate::checkpoints::RECENT_SUBDIR);
                                fs::create_dir_all(&recent_dir).map_err(|e| {
                                    EngineError::from(cosmogenesis_storage::StorageError::Io {
                                        operation: "create recent checkpoint directory",
                                        path: recent_dir.display().to_string(),
                                        source: e,
                                    })
                                })?;
                                let ckpt_path = recent_dir.join(&name);
                                let written =
                                    self.save_checkpoint(&ckpt_path, pc.policy, pc.pretty, None)?;
                                if rot.is_milestone(outcome.step) {
                                    let milestone_dir =
                                        pc.dir.join(crate::checkpoints::MILESTONE_SUBDIR);
                                    fs::create_dir_all(&milestone_dir).map_err(|e| {
                                        EngineError::from(cosmogenesis_storage::StorageError::Io {
                                            operation: "create milestone checkpoint directory",
                                            path: milestone_dir.display().to_string(),
                                            source: e,
                                        })
                                    })?;
                                    let ms_path = milestone_dir.join(&name);
                                    fs::copy(&ckpt_path, &ms_path).map_err(|e| {
                                        EngineError::from(cosmogenesis_storage::StorageError::Io {
                                            operation: "copy milestone checkpoint",
                                            path: ms_path.display().to_string(),
                                            source: e,
                                        })
                                    })?;
                                    let st = self.step_count().get();
                                    let a = self.scale_factor().get();
                                    let ts = self.current_time_s()?;
                                    self.events.record_session(
                                        st,
                                        a,
                                        ts,
                                        EventKind::CheckpointSaved {
                                            path: ms_path.display().to_string(),
                                            payload_sha256: written.payload_sha256.clone(),
                                            bytes_written: written.bytes_written,
                                            backup_path: None,
                                        },
                                    );
                                }
                                crate::checkpoints::apply_rotation(pc.dir, &rot)?;
                            }
                            None => {
                                let ckpt_path = pc.dir.join(&name);
                                self.save_checkpoint(&ckpt_path, pc.policy, pc.pretty, None)?;
                            }
                        }
                        periodic_saved += 1;
                    }
                }

                if let Some(ph) = self
                    .periodic_halos
                    .as_ref()
                    .filter(|p| outcome.step % p.every_steps == 0)
                {
                    let params = ph.params.clone();
                    let save_info = ph.dir.as_ref().map(|d| (d.clone(), ph.policy, ph.pretty));
                    let cat = self.detect_halos(&params)?;
                    total_halos_detected += cat.payload.halos.len() as u64;
                    if let Some((dir, policy, pretty)) = save_info {
                        let name = format!("halos_step_{:06}.json", outcome.step);
                        cat.save_atomic(&dir.join(name), policy, pretty)?;
                        halo_catalogs_saved += 1;
                    }
                }

                if outcome.reached_target {
                    finish_reason = "target_reached";
                    self.status = SimulationStatus::Completed;
                    break;
                }
            }
        }

        let final_step = self.step_count().get();
        if self.status == SimulationStatus::Completed {
            let a = self.scale_factor().get();
            let ts = self.current_time_s()?;
            self.events.record_session(
                final_step,
                a,
                ts,
                EventKind::SimulationCompleted {
                    reason: finish_reason.to_owned(),
                    steps_executed,
                    final_step,
                    softening_breach_steps: self.softening_breach_steps,
                },
            );
        }

        Ok(RunSummary {
            status: self.status,
            steps_executed,
            final_step,
            softening_breach_steps: self.softening_breach_steps,
            wall_time_s: run_start.elapsed().as_secs_f64(),
            periodic_checkpoints_saved: periodic_saved,
            halo_catalogs_saved,
            total_halos_detected,
        })
    }

    /// Configures (or clears with `None`) periodic FoF halo detection during [`Self::run`].
    pub fn set_periodic_halos(
        &mut self,
        cfg: Option<PeriodicHaloDetection>,
    ) -> Result<(), EngineError> {
        if let Some(ref c) = cfg {
            if c.every_steps == 0 {
                return Err(EngineError::InvalidConfig(
                    "periodic halo detection every_steps must be >= 1".to_owned(),
                ));
            }
            c.params.validate()?;
        }
        self.periodic_halos = cfg;
        Ok(())
    }

    /// Returns the currently configured periodic halo detection settings, if any.
    #[must_use]
    pub fn periodic_halos(&self) -> Option<&PeriodicHaloDetection> {
        self.periodic_halos.as_ref()
    }

    /// Captures the current simulation state as a sealed, checksum-protected
    /// [`SnapshotEnvelopeV1`].
    ///
    /// Comoving velocities are always exported in `CanonicalComoving` form
    /// (`p = a² ẋ`) and `state.code_units_si` records `[L, M, T]` so resuming
    /// with power-of-two `CodeUnits` is 0-ULP bit-identical for both isolated
    /// and comoving runs.
    pub fn to_snapshot(&self, notes: Option<String>) -> Result<SnapshotEnvelopeV1, EngineError> {
        let mut metadata = self.metadata.clone();
        let mut subgrid_states = self.operators.export_states();
        if subgrid_states.is_empty() {
            subgrid_states = self.restored_subgrid_states.clone();
        }
        metadata.subgrid_states = subgrid_states;
        let mut subgrid_pending_s_bits = self.operators.export_pending_s_bits();
        if subgrid_pending_s_bits.is_empty() {
            subgrid_pending_s_bits = self.restored_subgrid_pending_s_bits.clone();
        }
        metadata.subgrid_pending_s_bits = subgrid_pending_s_bits;
        if let Some(n) = notes {
            metadata.notes = Some(n);
        }
        let (state_v1, particles) = match &self.dynamics {
            Dynamics::Isolated {
                state,
                scale_factor,
                ..
            } => {
                let si = state.to_si()?;
                let u = state.units();
                let pset = ParticleSetV1::new(
                    si.ids,
                    si.masses_kg,
                    si.positions_m,
                    si.velocities_m_s,
                    si.kinds,
                    None,
                )?;
                let st = SnapshotStateV1 {
                    step: si.step,
                    cosmic_time: Some(si.time_s),
                    scale_factor: *scale_factor,
                    coordinate_frame: CoordinateFrame::IsolatedCartesian,
                    box_size_m: None,
                    velocity_convention: VelocityConventionV1::Proper,
                    code_units_si: Some([u.length_m(), u.mass_kg(), u.time_s()]),
                    softening_breach_active: self.currently_breaching_softening,
                    softening_breach_steps: self.softening_breach_steps,
                };
                (st, pset)
            }
            Dynamics::Comoving { state, .. } => {
                let si = state.to_si()?;
                let u = state.units();
                let ct = match cosmic_age(&self.cosmology, si.scale_factor) {
                    Ok(t) => Some(t),
                    Err(CosmologyError::NoFiniteBigBang) => None,
                    Err(e) => return Err(EngineError::Cosmology(e)),
                };
                let pset = ParticleSetV1::new(
                    si.ids,
                    si.masses_kg,
                    si.positions_m,
                    si.canonical_momenta_m_s,
                    si.kinds,
                    Some(si.box_size_m),
                )?;
                let st = SnapshotStateV1 {
                    step: si.step,
                    cosmic_time: ct,
                    scale_factor: si.scale_factor,
                    coordinate_frame: CoordinateFrame::ComovingPeriodic,
                    box_size_m: Some(si.box_size_m),
                    velocity_convention: VelocityConventionV1::CanonicalComoving,
                    code_units_si: Some([u.length_m(), u.mass_kg(), u.time_s()]),
                    softening_breach_active: self.currently_breaching_softening,
                    softening_breach_steps: self.softening_breach_steps,
                };
                (st, pset)
            }
        };

        let payload = SnapshotPayloadV1 {
            metadata,
            cosmology: self.cosmology,
            state: state_v1,
            rng: self.rng.to_state(),
            particles,
            events_state: self.events.to_json_bytes(false)?,
        };
        Ok(SnapshotEnvelopeV1::seal(payload)?)
    }

    /// Atomically saves a checkpoint snapshot to `path` and appends a
    /// [`EventKind::CheckpointSaved`] event to [`Self::events`].
    pub fn save_checkpoint(
        &mut self,
        path: &Path,
        policy: WritePolicy,
        pretty: bool,
        notes: Option<String>,
    ) -> Result<WriteOutcome, EngineError> {
        let env = self.to_snapshot(notes)?;
        let outcome = save_snapshot(path, &env, policy, pretty)?;
        let st = self.step_count().get();
        let a = self.scale_factor().get();
        let ts = env.payload.state.cosmic_time.map(|t| t.as_seconds());
        self.events.record_session(
            st,
            a,
            ts,
            EventKind::CheckpointSaved {
                path: outcome.path.display().to_string(),
                payload_sha256: outcome.payload_sha256.clone(),
                bytes_written: outcome.bytes_written,
                backup_path: outcome
                    .backup_path
                    .as_ref()
                    .map(|p| p.display().to_string()),
            },
        );
        Ok(outcome)
    }

    /// Runs deterministic Friends-of-Friends halo detection on the current
    /// simulation state, appends one [`EventKind::HaloDetected`] event per
    /// retained halo to [`Self::events`] in canonical sorted order, and returns
    /// the SHA-256-sealed [`HaloCatalogV1`].
    ///
    /// Evaluates via [`Self::to_snapshot`] so results are guaranteed bit-identical
    /// to running [`find_halos_in_snapshot`] offline on a checkpoint saved at
    /// the exact same step.
    pub fn detect_halos(&mut self, params: &FofParams) -> Result<HaloCatalogV1, EngineError> {
        let env = self.to_snapshot(None)?;
        let catalog = find_halos_in_snapshot(&env, params)?;
        crate::events::record_halo_catalog_events(&mut self.events, &catalog);
        Ok(catalog)
    }

    fn build_diagnostic(
        &self,
        dt_s: Option<f64>,
        dln_a: Option<f64>,
        force_evaluations: u8,
        wall_time_ms: f64,
    ) -> Result<DiagnosticRecord, EngineError> {
        match &self.dynamics {
            Dynamics::Isolated {
                state,
                initial_energy_code,
                scale_factor,
                last_force,
                ..
            } => {
                let u = state.units();
                let d = compute_isolated_diagnostics(state)?;
                let t_s = state.time_code() * u.time_s();
                let t_gyr = t_s / cosmogenesis_core::constants::GYR_S;
                let z = redshift::from_scale_factor(*scale_factor)?;
                let h_a = hubble_rate(&self.cosmology, *scale_factor)?;
                let dom = density_parameters_at(&self.cosmology, *scale_factor)?.dominant();
                let e_rel = if *initial_energy_code != 0.0 {
                    Some((d.total_energy - *initial_energy_code) / initial_energy_code.abs())
                } else {
                    None
                };
                let e_scale = u.energy_j();
                Ok(DiagnosticRecord {
                    step: state.step().get(),
                    scale_factor: scale_factor.get(),
                    redshift: z.get(),
                    cosmic_time_s: Some(t_s),
                    cosmic_time_gyr: Some(t_gyr),
                    hubble_km_s_mpc: h_a.as_km_s_mpc(),
                    dominant_component: dom.to_string(),
                    dt_s,
                    dln_a,
                    total_mass_kg: d.total_mass * u.mass_kg(),
                    momentum_norm_kg_m_s: d.linear_momentum_norm() * u.momentum_kg_m_s(),
                    angular_momentum_norm_kg_m2_s: Some(
                        d.angular_momentum_norm() * u.angular_momentum_kg_m2_s(),
                    ),
                    kinetic_energy_j: d.kinetic_energy * e_scale,
                    potential_energy_j: d.potential_energy * e_scale,
                    total_energy_j: d.total_energy * e_scale,
                    energy_rel_drift: e_rel,
                    layzer_irvine_raw_j: None,
                    layzer_irvine_rel_u: None,
                    layzer_irvine_rel_du: None,
                    virial_ratio: d.virial_ratio,
                    rms_overdensity: None,
                    overdensity_grid_n: None,
                    min_pair_distance_m: last_force.min_pair_distance.map(|v| v * u.length_m()),
                    max_acceleration_m_s2: last_force.max_acceleration.map(|v| v * u.accel_m_s2()),
                    softening_breached: last_force.min_separation_below_softening,
                    force_evaluations,
                    wall_time_ms,
                })
            }
            Dynamics::Comoving {
                state,
                last_force,
                last_li,
                dominant,
                ..
            } => {
                let u = state.units();
                let d = compute_comoving_diagnostics(state)?;
                let a = state.scale_factor();
                let z = redshift::from_scale_factor(a)?;
                let h_a = hubble_rate(&self.cosmology, a)?;
                let (ct_s, ct_gyr) = match cosmic_age(&self.cosmology, a) {
                    Ok(t) => (Some(t.as_seconds()), Some(t.as_gyr())),
                    Err(CosmologyError::NoFiniteBigBang) => (None, None),
                    Err(e) => return Err(EngineError::Cosmology(e)),
                };
                let (rms_delta, grid_n) = match compute_ngp_rms_overdensity(
                    state.box_size(),
                    state.len(),
                    (0..state.len()).map(|i| (state.masses()[i], state.position(i))),
                ) {
                    Some((s, ng)) => (Some(s), Some(ng)),
                    None => (None, None),
                };
                let e_scale = u.energy_j();
                Ok(DiagnosticRecord {
                    step: state.step().get(),
                    scale_factor: a.get(),
                    redshift: z.get(),
                    cosmic_time_s: ct_s,
                    cosmic_time_gyr: ct_gyr,
                    hubble_km_s_mpc: h_a.as_km_s_mpc(),
                    dominant_component: dominant.to_string(),
                    dt_s,
                    dln_a,
                    total_mass_kg: d.total_mass * u.mass_kg(),
                    momentum_norm_kg_m_s: d.canonical_momentum_norm() * u.momentum_kg_m_s(),
                    angular_momentum_norm_kg_m2_s: None,
                    kinetic_energy_j: d.peculiar_kinetic_energy * e_scale,
                    potential_energy_j: d.physical_potential_energy * e_scale,
                    total_energy_j: (d.peculiar_kinetic_energy + d.physical_potential_energy)
                        * e_scale,
                    energy_rel_drift: None,
                    layzer_irvine_raw_j: last_li.map(|li| li.raw_residual * e_scale),
                    layzer_irvine_rel_u: last_li.and_then(|li| li.relative_residual),
                    layzer_irvine_rel_du: last_li.and_then(|li| li.relative_to_delta_u),
                    virial_ratio: d.virial_ratio,
                    rms_overdensity: rms_delta,
                    overdensity_grid_n: grid_n,
                    min_pair_distance_m: last_force.min_pair_distance.map(|v| v * u.length_m()),
                    max_acceleration_m_s2: last_force.max_acceleration.map(|v| v * u.accel_m_s2()),
                    softening_breached: last_force.min_separation_below_softening,
                    force_evaluations,
                    wall_time_ms,
                })
            }
        }
    }
}

/// Validates and converts a positive seconds duration into a [`TimeStep`].
#[inline]
pub fn positive_timestep(seconds: f64) -> Result<TimeStep, EngineError> {
    Ok(TimeStep::from_seconds(seconds)?)
}
