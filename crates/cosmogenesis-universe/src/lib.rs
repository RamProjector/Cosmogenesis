//! Multi-rate universe coupling (Phase 9): coordinates background cosmology,
//! structure, galaxies, and sampled planetary systems under the engine's
//! unified [`cosmogenesis_engine::operators::OperatorScheduler`] with a
//! single global monotone clock
//! (AMUSE-style per-model cadence — RESEARCH_IMPROVEMENTS pass 12).
//!
//! The causal chain runs through real data only: merger-tree halo growth →
//! semi-analytic galaxy evolution → star formation → cold-gas enrichment →
//! sampled planetary-system formation, with VOEvent-style citations linking
//! every planet to its star-formation cause (CORE_REQUIREMENTS §6, R1).
//!
//! Diagnostics only — this crate **never claims confirmed habitability**.

pub mod observation;
pub mod operators;
pub mod path_a;

pub use operators::{
    CouplingStateOperator, GalaxyOperator, GalaxyOperatorState, HaloDelta, HaloStructureOperator,
    PlanetOutcome, PlanetaryOperator, PlanetaryOperatorState, SampledSystem, Shared,
    StarFormationRecord, StructureOperatorState, UniverseShared, YEAR_S, main_progenitor_mass_at_z,
};

use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use cosmogenesis_core::EventId;
use cosmogenesis_engine::EngineError;
use cosmogenesis_engine::events::EventContext;
use cosmogenesis_engine::simulation::{
    PeriodicCheckpoint, RunSummary, RunTarget, Simulation, StepOutcome,
};
use cosmogenesis_storage::SnapshotEnvelopeV1;
use serde::{Deserialize, Serialize};

use operators::{PendingEmission, lock_shared};

pub use observation::{attach_particle_galaxies, observation_export};
pub use path_a::{
    PARTICLE_DERIVED_PATHWAY, PATH_A_GALAXY_ID_BASE, ParticleGalaxyHistoryV1, ParticleGalaxyState,
    evolve_particle_galaxies, proper_position_from_comoving,
};

/// Drains queued operator emissions into `sim`'s event log with full causal
/// context (citations resolved in ordinal order through
/// `shared.recorded_ids`). Refuses unresolvable citations — never fabricates
/// causal links (CORE_REQUIREMENTS §6).
fn drain_pending_into_events(sim: &mut Simulation, shared: &Shared) -> Result<(), EngineError> {
    let pending: Vec<PendingEmission> = {
        let mut s = lock_shared(shared)?;
        std::mem::take(&mut s.pending)
    };
    if pending.is_empty() {
        return Ok(());
    }
    let step = sim.step_count().get();
    let a = sim.scale_factor().get();
    let t = sim.current_time_s()?;
    let mut ordered = pending;
    ordered.sort_by_key(|p| p.ordinal);
    for em in ordered {
        let mut cites = Vec::with_capacity(em.cites.len());
        for c in &em.cites {
            let id = {
                let s = lock_shared(shared)?;
                s.recorded_ids.get(c).copied()
            }
            .ok_or_else(|| {
                invalid(format!(
                    "citation to unrecorded emission ordinal {c} (would fabricate causality)"
                ))
            })?;
            cites.push(id);
        }
        let context = EventContext::full(em.object, em.trigger, em.model, cites);
        let id = sim.events_mut().record_with(step, a, t, em.event, context);
        lock_shared(shared)?.recorded_ids.insert(em.ordinal, id);
    }
    Ok(())
}

fn invalid(msg: impl Into<String>) -> EngineError {
    EngineError::InvalidConfig(msg.into())
}

/// Coupler configuration (pure data; cosmology comes from the simulation so
/// Ω_m / H₀ changes propagate through the real chain).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CouplerConfig {
    /// Number of host halos (one merger tree + one galaxy each).
    pub n_hosts: u64,
    /// Base seed; host `i` seeds with `base_seed + i`.
    pub base_seed: u64,
    /// Structure synchronization cadence in steps.
    pub structure_interval: u64,
    /// Galaxy synchronization cadence in steps.
    pub galaxy_interval: u64,
    /// Planetary synchronization cadence in steps.
    pub planets_interval: u64,
    /// Halo mass threshold for the collapse-epoch observable, solar masses.
    pub halo_mass_threshold_msun: f64,
    /// Tree host mass (root), solar masses.
    pub host_mass_msun: f64,
    /// Tree end redshift.
    pub end_redshift: f64,
    /// Progenitor mass resolution, solar masses.
    pub mass_resolution_msun: f64,
    /// Smooth-accretion fraction per step.
    pub smooth_accretion_frac: f64,
    /// Collapse-threshold step `Δω`.
    pub delta_omega: f64,
    /// σ₈ of the tree variance model.
    pub sigma8: f64,
    /// Scalar spectral index `n_s` of the tree variance model (model
    /// identity; matches the validated `gaussian_zeldovich_3d` initial
    /// conditions).
    pub n_s: f64,
    /// Use the smooth EH98 no-wiggle transfer model for the tree variance
    /// (matches the IC `no_wiggle` toggle).
    pub no_wiggle: bool,
    /// Matter density parameter Ω_m of the model identity (must match the
    /// simulation's validated cosmology — one PhysicalModelConfig source).
    pub omega_m: f64,
    /// Ω_Λ of the model identity (flat: `1 - Ω_m` for a flat model).
    pub omega_lambda: f64,
}

impl Default for CouplerConfig {
    fn default() -> Self {
        Self {
            n_hosts: 3,
            base_seed: 2024,
            structure_interval: 2,
            galaxy_interval: 2,
            planets_interval: 4,
            halo_mass_threshold_msun: 1.0e11,
            host_mass_msun: 1.0e12,
            end_redshift: 20.0,
            mass_resolution_msun: 1.0e10,
            smooth_accretion_frac: 0.02,
            delta_omega: 0.05,
            sigma8: 0.81,
            n_s: 0.965,
            no_wiggle: false,
            omega_m: 0.3,
            omega_lambda: 0.7,
        }
    }
}

/// Documented reference baryon density `Ω_b` used **only** when the validated
/// cosmology carries no baryon/CDM matter split (demonstration-class chains
/// on lattice initial conditions, which declare no primordial spectrum at
/// all). `gaussian_zeldovich_3d` configurations require explicit `omega_b`
/// in `[cosmology]`, so the realized-IC path never silently falls back.
pub const REFERENCE_OMEGA_B: f64 = 0.049;

/// Documented reference CMB monopole temperature (K) on the same
/// demonstration-chain fallback path as [`REFERENCE_OMEGA_B`].
pub const REFERENCE_T_CMB_K: f64 = 2.7255;

/// Resolved identity of the tree mass-variance model (provenance record).
///
/// The wired model is the **theoretical, IC-spectrum-consistent variance**
/// (the variance of the σ8-normalized IC power-spectrum model — not the
/// measured sample variance of one finite random realization; Phase 1
/// milestone M-A2):
/// `S(M) = σ²(M)` from the same Eisenstein & Hu (1998) transfer model the
/// initial conditions use, normalized to the declared `σ₈` through the
/// spherical top-hat window. (A BBKS shortcut was measured at up to 23 %
/// shape deviation from EH98 near `M ≈ 3×10¹⁰ M☉` and rejected — see
/// `tests/science/variance_model.rs`.)
#[derive(Debug, Clone, PartialEq)]
pub struct TreeVarianceIdentity {
    /// Matter density parameter used (validated cosmology).
    pub omega_m: f64,
    /// Baryon density parameter used (validated cosmology, or
    /// [`REFERENCE_OMEGA_B`] on the recorded demonstration fallback).
    pub omega_b: f64,
    /// Dimensionless Hubble parameter `h` used.
    pub h: f64,
    /// Primordial scalar spectral index `n_s` used.
    pub n_s: f64,
    /// `σ₈` normalization used.
    pub sigma8: f64,
    /// Transfer model of the realized ICs: `"eh98_bao"` or
    /// `"eh98_no_wiggle"`.
    pub transfer_model: &'static str,
    /// True when `omega_b` and/or `t_cmb_0` fell back to the documented
    /// reference values (demonstration chains only).
    pub used_reference_inputs: bool,
}

/// Fixed quadrature grid sizes for the tree variance table (determinism).
const TREE_VARIANCE_K_SAMPLES: usize = 4096;
const TREE_VARIANCE_M_SAMPLES: usize = 256;

/// Unnormalized `σ²(R) = (1/2π²) ∫ k² k^{n_s} T²(k) W²(kR) dk` on a fixed
/// log-`k` grid (trapezoid; deterministic).
fn sigma_sq_unnorm_eh98(
    eh: &cosmogenesis_initial_conditions::transfer::EisensteinHu98,
    model: cosmogenesis_initial_conditions::transfer::TransferModel,
    r_mpc: f64,
    n_s: f64,
) -> f64 {
    use cosmogenesis_initial_conditions::transfer::tophat_window;
    let ln_k_lo = (1.0e-5_f64).ln();
    let ln_k_hi = (1.0e3_f64).ln();
    let n = TREE_VARIANCE_K_SAMPLES;
    let dln = (ln_k_hi - ln_k_lo) / n as f64;
    let mut total = 0.0;
    let mut prev = 0.0;
    for i in 0..=n {
        let ln_k = ln_k_lo + dln * i as f64;
        let k = ln_k.exp();
        let tr = eh.evaluate_scalar(k, model);
        let w = k * k * (k.powf(n_s) * tr * tr) * tophat_window(k * r_mpc).powi(2) * k;
        if i > 0 {
            total += 0.5 * (prev + w) * dln;
        }
        prev = w;
    }
    total / (2.0 * std::f64::consts::PI * std::f64::consts::PI)
}

impl CouplerConfig {
    /// Resolves the tree mass-variance identity from the simulation's
    /// validated cosmology — a single source: `omega_m`, `omega_lambda`,
    /// `h`, `omega_b` and `t_cmb_0` are read from `cosmology`, never from
    /// caller-copied floats; only the primordial amplitude/index
    /// (`sigma8`, `n_s`, `no_wiggle`) are declared here. Returns the
    /// identity plus the realized-IC `S(M)` model to wire into the
    /// Monte-Carlo EPS generator.
    ///
    /// # Errors
    ///
    /// [`EngineError::InvalidConfig`] when the declared model identity
    /// (`omega_m`, `omega_lambda`) disagrees with the validated cosmology
    /// beyond `1e-6` (one PhysicalModelConfig source), when the transfer
    /// parameters are non-physical (`ω_b/ω_m ∉ [0,1)` etc.), or when the
    /// variance table cannot be built.
    pub fn resolve_tree_variance(
        &self,
        cosmology: &cosmogenesis_cosmology::CosmologyParams,
    ) -> Result<
        (
            TreeVarianceIdentity,
            cosmogenesis_structure::merger_tree::VarianceModel,
        ),
        EngineError,
    > {
        use cosmogenesis_initial_conditions::transfer::{EisensteinHu98, TransferModel};
        const IDENTITY_TOL: f64 = 1.0e-6;
        let omega_m = cosmology.omega_m().get();
        let omega_lambda = cosmology.omega_lambda().get();
        for (name, declared, actual) in [
            ("omega_m", self.omega_m, omega_m),
            ("omega_lambda", self.omega_lambda, omega_lambda),
        ] {
            if (declared - actual).abs() > IDENTITY_TOL {
                return Err(invalid(format!(
                    "coupler model identity {name} = {declared} disagrees with \
                     the validated cosmology ({actual}): one PhysicalModelConfig \
                     source"
                )));
            }
        }
        if !omega_m.is_finite() || omega_m <= 0.0 {
            return Err(invalid(format!(
                "tree variance requires omega_m > 0, got {omega_m}"
            )));
        }
        let omega_b_declared = cosmology.omega_b().map(|d| d.get());
        let t_cmb_declared = cosmology.t_cmb_0().map(|t| t.as_kelvin());
        let used_reference_inputs = omega_b_declared.is_none() || t_cmb_declared.is_none();
        let omega_b = omega_b_declared.unwrap_or(REFERENCE_OMEGA_B);
        let t_cmb = t_cmb_declared.unwrap_or(REFERENCE_T_CMB_K);
        let h = cosmology.h0().as_km_s_mpc() / 100.0;
        let model = if self.no_wiggle {
            TransferModel::EisensteinHu98NoWiggle
        } else {
            TransferModel::EisensteinHu98Bao
        };

        // Realized-IC transfer: same Eisenstein & Hu (1998) model the
        // gaussian_zeldovich_3d pipeline uses.
        let eh = EisensteinHu98::new(omega_m * h * h, omega_b / omega_m, t_cmb)
            .map_err(|e| invalid(format!("tree variance transfer function: {e}")))?;

        let r8 = 8.0 / h;
        let s8_unnorm = sigma_sq_unnorm_eh98(&eh, model, r8, self.n_s);
        if !s8_unnorm.is_finite() || s8_unnorm <= 0.0 {
            return Err(invalid(format!(
                "tree variance sigma8 integral must be > 0, got {s8_unnorm}"
            )));
        }
        let amp = (self.sigma8 * self.sigma8) / s8_unnorm;
        let rho_bar = omega_m * 2.775e11 * h * h;
        let mut samples = Vec::with_capacity(TREE_VARIANCE_M_SAMPLES);
        for i in 0..TREE_VARIANCE_M_SAMPLES {
            let t = i as f64 / (TREE_VARIANCE_M_SAMPLES - 1) as f64;
            let ln_m = (1.0e6_f64).ln() + t * ((1.0e18_f64).ln() - (1.0e6_f64).ln());
            let m = ln_m.exp();
            let r_mpc = (3.0 * m / (4.0 * std::f64::consts::PI * rho_bar)).cbrt();
            samples.push((m, amp * sigma_sq_unnorm_eh98(&eh, model, r_mpc, self.n_s)));
        }
        let table = cosmogenesis_structure::variance::TabulatedVariance::from_samples(samples)
            .map_err(|e| invalid(format!("tree variance table: {e}")))?;
        let variance_model = cosmogenesis_structure::merger_tree::VarianceModel::Tabulated(table);
        let identity = TreeVarianceIdentity {
            omega_m,
            omega_b,
            h,
            n_s: self.n_s,
            sigma8: self.sigma8,
            transfer_model: if self.no_wiggle {
                "eh98_no_wiggle"
            } else {
                "eh98_bao"
            },
            used_reference_inputs,
        };
        Ok((identity, variance_model))
    }
}

/// Versioned, migration-safe universe checkpoint (engine snapshot envelope +
/// shared coupling state). Operator states travel inside the envelope's
/// `subgrid_states`, so a checkpoint restores bit-exactly.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct UniverseCheckpoint {
    /// Format version (migrations bump this; `restore` refuses newer).
    pub format_version: u32,
    /// Engine snapshot (includes subgrid operator states).
    pub envelope: SnapshotEnvelopeV1,
    /// Shared coupling state.
    pub shared: SharedStateSerde,
}

/// Serializable [`UniverseShared`] mirror.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct SharedStateSerde {
    /// Halo deltas not yet consumed.
    pub halo_deltas: Vec<HaloDelta>,
    /// Star-formation records not yet consumed.
    pub recent_sf: Vec<StarFormationRecord>,
    /// Next emission ordinal.
    pub next_ordinal: u64,
    /// Cumulative formed stellar mass.
    pub total_formed_msun: f64,
    /// Cumulative enriched mass.
    pub total_enriched_msun: f64,
    /// Recorded emission ordinals → event identifiers (citation continuity).
    pub recorded_ids: Vec<(u64, EventId)>,
}

impl SharedStateSerde {
    fn from_shared(shared: &Shared) -> Result<Self, EngineError> {
        let s = lock_shared(shared)?;
        Ok(Self {
            halo_deltas: s.halo_deltas.clone(),
            recent_sf: s.recent_sf.iter().copied().collect(),
            next_ordinal: s.next_ordinal,
            total_formed_msun: s.total_formed_msun,
            total_enriched_msun: s.total_enriched_msun,
            recorded_ids: s.recorded_ids.iter().map(|(k, v)| (*k, *v)).collect(),
        })
    }

    fn apply_to(&self, shared: &Shared) -> Result<(), EngineError> {
        let mut s = lock_shared(shared)?;
        s.halo_deltas = self.halo_deltas.clone();
        s.recent_sf = self.recent_sf.iter().copied().collect();
        s.next_ordinal = self.next_ordinal;
        s.total_formed_msun = self.total_formed_msun;
        s.total_enriched_msun = self.total_enriched_msun;
        s.recorded_ids = self.recorded_ids.iter().copied().collect();
        s.pending.clear();
        Ok(())
    }
}

/// The universe coupler: one engine [`Simulation`] plus the three chain
/// operators registered on its unified scheduler.
pub struct UniverseCoupler {
    sim: Simulation,
    shared: Shared,
    engine_config: cosmogenesis_engine::config::EngineConfig,
    coupler_config: CouplerConfig,
    /// Tree mass-variance model in use (provenance).
    tree_variance_model: cosmogenesis_structure::merger_tree::VarianceModel,
    /// Resolved identity behind [`Self::tree_variance_model`].
    tree_variance_identity: TreeVarianceIdentity,
    /// Total steps driven.
    pub steps_driven: u64,
}

impl UniverseCoupler {
    /// Builds the coupler: registers the structure → galaxy → planets
    /// operators on the simulation's scheduler.
    ///
    /// # Errors
    ///
    /// Propagates operator-construction and registration errors.
    pub fn new(
        sim: Simulation,
        engine_config: cosmogenesis_engine::config::EngineConfig,
        coupler_config: CouplerConfig,
    ) -> Result<Self, EngineError> {
        let shared: Shared = Arc::new(Mutex::new(UniverseShared::default()));
        // Tree mass-variance identity from the validated cosmology (single
        // source): realized-IC Eisenstein & Hu (1998) σ₈-normalized S(M),
        // replacing the former power-law placeholder (Phase 1 milestone
        // M-A2).
        let (variance_identity, variance_model) =
            coupler_config.resolve_tree_variance(sim.cosmology())?;
        let omega_lambda_cosmo = sim.cosmology().omega_lambda().get();
        let template = cosmogenesis_structure::merger_tree::MergerTreeConfig {
            host_mass_msun: coupler_config.host_mass_msun,
            host_redshift: 0.0,
            end_redshift: coupler_config.end_redshift,
            mass_resolution_msun: coupler_config.mass_resolution_msun,
            smooth_accretion_frac: coupler_config.smooth_accretion_frac,
            delta_omega: coupler_config.delta_omega,
            omega_m: variance_identity.omega_m,
            omega_lambda: omega_lambda_cosmo,
            variance: variance_model.clone(),
            ..cosmogenesis_structure::merger_tree::MergerTreeConfig::default()
        };

        let seeds: Vec<u64> = (0..coupler_config.n_hosts)
            .map(|i| coupler_config.base_seed.saturating_add(i))
            .collect();
        let mut sim = sim;
        sim.register_operator(Box::new(HaloStructureOperator::new(
            template,
            &seeds,
            coupler_config.halo_mass_threshold_msun,
            coupler_config.structure_interval,
            Arc::clone(&shared),
        )?))?;
        sim.register_operator(Box::new(GalaxyOperator::new(
            coupler_config.n_hosts,
            coupler_config.galaxy_interval,
            Arc::clone(&shared),
        )))?;
        sim.register_operator(Box::new(PlanetaryOperator::new(
            coupler_config.planets_interval,
            Arc::clone(&shared),
        )))?;
        sim.register_operator(Box::new(CouplingStateOperator::new(Arc::clone(&shared))))?;
        // Restores operator states (including the shared coupling state)
        // from a snapshot produced by `from_snapshot`; a no-op for fresh
        // initial conditions. Normal checkpoints therefore never discard
        // subgrid state (CORE_REQUIREMENTS §5).
        sim.import_subgrid_states()?;
        Ok(Self {
            sim,
            shared,
            engine_config,
            coupler_config,
            tree_variance_model: variance_model,
            tree_variance_identity: variance_identity,
            steps_driven: 0,
        })
    }

    /// The tree mass-variance model actually in use (provenance).
    #[must_use]
    pub const fn tree_variance_model(&self) -> &cosmogenesis_structure::merger_tree::VarianceModel {
        &self.tree_variance_model
    }

    /// The resolved identity behind [`Self::tree_variance_model`].
    #[must_use]
    pub const fn tree_variance_identity(&self) -> &TreeVarianceIdentity {
        &self.tree_variance_identity
    }

    /// Immutable simulation access.
    #[must_use]
    pub const fn sim(&self) -> &Simulation {
        &self.sim
    }

    /// Mutable simulation access (time jumps, snapshots).
    pub fn sim_mut(&mut self) -> &mut Simulation {
        &mut self.sim
    }

    /// Shared-state observables (structured history for diagnostics).
    ///
    /// # Errors
    ///
    /// Propagates lock errors.
    pub fn observables(&self) -> Result<SharedStateSerde, EngineError> {
        SharedStateSerde::from_shared(&self.shared)
    }

    /// Drives one engine step and records queued operator emissions into the
    /// event log with full causal context (citations resolved in ordinal
    /// order).
    ///
    /// # Errors
    ///
    /// Propagates step and recording errors; refuses on unresolvable
    /// citations (never fabricates causal links).
    pub fn step(&mut self) -> Result<(), EngineError> {
        self.step_n(1)
    }

    /// Drives `n` engine steps, recording emissions after each one.
    ///
    /// # Errors
    ///
    /// As [`Self::step`].
    pub fn step_n(&mut self, n: u64) -> Result<(), EngineError> {
        for _ in 0..n {
            self.sim.step(None)?;
            self.steps_driven = self.steps_driven.saturating_add(1);
            self.drain_emissions()?;
        }
        Ok(())
    }

    fn drain_emissions(&mut self) -> Result<(), EngineError> {
        drain_pending_into_events(&mut self.sim, &self.shared)
    }

    /// Drives the simulation to `target` through the engine's run loop,
    /// recording queued operator emissions into the event log immediately
    /// after every step (before `on_step` and before any periodic checkpoint
    /// save), so every user-facing checkpoint contains the full causal
    /// history with resolved citations.
    ///
    /// # Errors
    ///
    /// Propagates step, event-recording, and checkpoint errors; refuses on
    /// unresolvable citations (never fabricates causal links).
    pub fn run<F>(
        &mut self,
        target: RunTarget,
        periodic_checkpoint: Option<&PeriodicCheckpoint<'_>>,
        on_step: F,
    ) -> Result<RunSummary, EngineError>
    where
        F: FnMut(&StepOutcome),
    {
        let shared = Arc::clone(&self.shared);
        let mut after_step = move |sim: &mut Simulation| drain_pending_into_events(sim, &shared);
        self.sim
            .run_with_after_step(target, periodic_checkpoint, on_step, &mut after_step)
    }

    /// Builds a migration-safe checkpoint (snapshot + shared state).
    ///
    /// # Errors
    ///
    /// Propagates snapshot errors.
    pub fn checkpoint(&self, notes: Option<String>) -> Result<UniverseCheckpoint, EngineError> {
        let shared = SharedStateSerde::from_shared(&self.shared)?;
        Ok(UniverseCheckpoint {
            format_version: 1,
            envelope: self.sim.to_snapshot(notes)?,
            shared,
        })
    }

    /// Restores a checkpoint into a fresh coupler (operators re-registered
    /// then state imported — bit-exact continuation). `engine_config` is the
    /// validated engine configuration the run used
    /// ([`cosmogenesis_engine::config::EngineConfig`] is not
    /// serialized into checkpoints).
    ///
    /// # Errors
    ///
    /// Refuses newer checkpoint versions; propagates snapshot and import
    /// errors.
    pub fn restore(
        ckpt: &UniverseCheckpoint,
        engine_config: cosmogenesis_engine::config::EngineConfig,
        coupler_config: CouplerConfig,
    ) -> Result<Self, EngineError> {
        if ckpt.format_version > 1 {
            return Err(invalid(format!(
                "checkpoint format_version {} is newer than supported 1",
                ckpt.format_version
            )));
        }
        let mut envelope = ckpt.envelope.clone();
        let has_coupling = envelope
            .payload
            .metadata
            .subgrid_states
            .iter()
            .any(|s| s.kind == "universe_coupling");
        if !has_coupling {
            // Checkpoint compatibility: checkpoints written before the
            // `universe_coupling` bookkeeping state carry the shared state
            // only in the wrapper. Synthesize the missing subgrid state from
            // it and reseal so the payload checksum stays honest.
            let state = serde_json::to_vec(&ckpt.shared)
                .map_err(|e| invalid(format!("serialize shared coupling state: {e}")))?;
            let index = envelope.payload.metadata.subgrid_states.len() as u64;
            envelope
                .payload
                .metadata
                .subgrid_states
                .push(cosmogenesis_storage::SubgridStateV1 {
                    kind: "universe_coupling".to_owned(),
                    index,
                    state,
                });
            envelope = SnapshotEnvelopeV1::seal(envelope.payload)
                .map_err(|e| invalid(format!("reseal migrated checkpoint: {e}")))?;
        }
        let sim = Simulation::from_snapshot(&envelope, engine_config.clone(), true)?;
        let coupler = Self::new(sim, engine_config, coupler_config)?;
        // The wrapper `shared` field is authoritative (identical content in
        // fresh checkpoints; the only source in migrated ones).
        ckpt.shared.apply_to(&coupler.shared)?;
        Ok(coupler)
    }

    /// Writes a checkpoint file atomically and prunes older checkpoints
    /// (safe retention).
    ///
    /// # Errors
    ///
    /// Propagates I/O and serialization errors.
    pub fn save_checkpoint_file(
        &self,
        dir: &Path,
        name: &str,
        max_kept: usize,
        pretty: bool,
    ) -> Result<PathBuf, EngineError> {
        let ckpt = self.checkpoint(Some(format!("universe checkpoint {name}")))?;
        std::fs::create_dir_all(dir).map_err(|e| invalid(format!("create checkpoint dir: {e}")))?;
        let path = dir.join(format!("{name}.universe.json"));
        let tmp = dir.join(format!("{name}.universe.json.tmp"));
        let text = if pretty {
            serde_json::to_string_pretty(&ckpt)
        } else {
            serde_json::to_string(&ckpt)
        }
        .map_err(|e| invalid(format!("serialize checkpoint: {e}")))?;
        std::fs::write(&tmp, text).map_err(|e| invalid(format!("write checkpoint tmp: {e}")))?;
        std::fs::rename(&tmp, &path)
            .map_err(|e| invalid(format!("atomic checkpoint rename: {e}")))?;
        prune_checkpoints(dir, max_kept)?;
        Ok(path)
    }

    /// Loads a checkpoint file.
    ///
    /// # Errors
    ///
    /// Propagates I/O and parsing errors.
    pub fn load_checkpoint_file(path: &Path) -> Result<UniverseCheckpoint, EngineError> {
        let text =
            std::fs::read_to_string(path).map_err(|e| invalid(format!("read checkpoint: {e}")))?;
        serde_json::from_str(&text).map_err(|e| invalid(format!("parse checkpoint: {e}")))
    }

    /// The coupler configuration used at construction.
    #[must_use]
    pub const fn coupler_config(&self) -> &CouplerConfig {
        &self.coupler_config
    }

    /// The engine configuration the run uses (for checkpoint restores).
    #[must_use]
    pub const fn engine_config(&self) -> &cosmogenesis_engine::config::EngineConfig {
        &self.engine_config
    }
}

/// Keeps at most `max_kept` `*.universe.json` files in `dir` (newest by
/// modification time).
///
/// # Errors
///
/// Propagates I/O errors.
pub fn prune_checkpoints(dir: &Path, max_kept: usize) -> Result<usize, EngineError> {
    let mut files: Vec<(std::time::SystemTime, PathBuf)> = Vec::new();
    let entries =
        std::fs::read_dir(dir).map_err(|e| invalid(format!("read checkpoint dir: {e}")))?;
    for entry in entries.flatten() {
        let p = entry.path();
        if p.extension().and_then(|e| e.to_str()) == Some("json") {
            let modified = entry
                .metadata()
                .and_then(|m| m.modified())
                .unwrap_or(std::time::SystemTime::UNIX_EPOCH);
            files.push((modified, p));
        }
    }
    files.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)));
    let mut removed = 0;
    for (_, p) in files.into_iter().skip(max_kept.max(1)) {
        if std::fs::remove_file(&p).is_ok() {
            removed += 1;
        }
    }
    Ok(removed)
}
