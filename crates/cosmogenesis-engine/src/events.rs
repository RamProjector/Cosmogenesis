//! Chronological, strictly condition-triggered simulation event log.
//!
//! Events are emitted **only** when a real numerical, cosmological, or
//! lifecycle condition occurs (initialization, epoch transition across
//! `DominantComponent` / `a_eq` / `a_mL`, adaptive timestep clamping, first or
//! re-entered softening breach, checkpoint persistence, pause, or completion).
//! No speculative or fabricated events are ever generated.

use std::{collections::BTreeMap, path::Path};

use cosmogenesis_core::{CoordinateFrame, EventId, HaloId, Vec3};
use cosmogenesis_storage::{WritePolicy, write_bytes_atomic};
use serde::{Deserialize, Serialize};

use crate::EngineError;

/// Version tag of the serialized event-log JSON document (v2 adds the
/// [`EventContext`] envelope fields; v1 documents remain parseable).
pub const EVENT_LOG_FORMAT_VERSION: u32 = 2;

/// Specific condition recorded by a [`SimulationEvent`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum EventKind {
    /// Simulation engine constructed from initial conditions or a snapshot.
    Initialized {
        /// `true` when loaded via `resume` or an existing checkpoint (`resumed = true`).
        resumed: bool,
        /// Number of active particles.
        particle_count: usize,
        /// Spatial coordinate convention.
        coordinate_frame: CoordinateFrame,
        /// Resolved Plummer softening length in meters (comoving `m` if periodic).
        softening_m: f64,
        /// Human-readable description of the timestep controller.
        timestep_mode: String,
        /// `true` for fixed-step symplectic KDK; `false` for adaptive stepping.
        symplectic: bool,
        /// Originating configuration SHA-256 digest from snapshot metadata.
        config_sha256: String,
        /// Whether an explicitly supplied `--config` matched `config_sha256`
        /// (`None` when running purely from a snapshot without `--config`).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        config_digest_matched: Option<bool>,
    },
    /// Background FLRW expansion crossed a real equality/dominance transition
    /// (`a_start < a_cross <= a_end`).
    EpochTransition {
        /// Dominant component before the crossing.
        from: String,
        /// Dominant component after the crossing.
        to: String,
        /// Scale factor of the equality crossing (when analytically bracketed).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        crossing_scale_factor: Option<f64>,
        /// Short label (e.g. `"matter_radiation_equality"`, `"matter_lambda_equality"`).
        label: String,
    },
    /// Timestep controller clipped a proposed step against an explicit bound.
    TimestepClamped {
        /// Unclamped proposed value (seconds for `dt`, dimensionless for `dln_a`).
        requested: f64,
        /// Clamped value actually executed.
        clamped: f64,
        /// Bound identifier (`"min_dt"`, `"max_dt"`, `"min_dln_a"`, `"max_dln_a"`,
        /// `"target_stop"`).
        bound: String,
        /// Physical unit of `requested` and `clamped` (`"s"` or `"dln_a"`).
        unit: String,
    },
    /// Minimum pair separation dropped strictly below positive Plummer softening
    /// `ε` (emitted on entry into a breach episode, not repeated every step
    /// while remaining continuously breached; per-step flags live in diagnostics).
    SofteningBreached {
        /// Minimum pairwise (or minimum-image) separation in meters.
        min_pair_distance_m: f64,
        /// Configured softening length `ε` in meters.
        softening_m: f64,
    },
    /// Versioned checkpoint snapshot was atomically saved to disk.
    CheckpointSaved {
        /// Destination path written.
        path: String,
        /// Verified SHA-256 of the saved snapshot payload.
        payload_sha256: String,
        /// Number of bytes written.
        bytes_written: usize,
        /// Optional `.bak` path created prior to overwrite.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        backup_path: Option<String>,
    },
    /// Simulation paused cleanly before the final target (e.g. step cap hit).
    SimulationPaused {
        /// Short machine-readable reason (`"step_limit"`, `"max_steps"`, `"user_requested"`).
        reason: String,
    },
    /// Friends-of-Friends halo detected directly from particle positions and
    /// velocities (strictly condition-triggered: emitted only when a real
    /// numerical group satisfies the declared `(b, N_min, M_min)` criteria).
    HaloDetected {
        /// Deterministic `0`-based catalog identifier within this detection pass.
        halo_id: HaloId,
        /// Number of linked massive particles in the halo.
        particle_count: usize,
        /// Total FoF halo mass `M = Σ m_i` in `kg`.
        mass_kg: f64,
        /// Center of mass in meters (comoving wrapped into `[0, L)³` if periodic).
        center_of_mass_m: Vec3,
        /// Bulk peculiar velocity in physical `m s⁻¹`.
        bulk_peculiar_velocity_m_s: Vec3,
        /// Mass-weighted 3D peculiar velocity dispersion `σ_v,3D` in `m s⁻¹`.
        velocity_dispersion_3d_m_s: f64,
        /// Spherical-overdensity virial-radius proxy `R_{Δc}` in proper meters (`None` if isolated).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        virial_radius_proxy_proper_m: Option<f64>,
        /// `Some(true)` iff `K + U < 0` (including Hubble flow), `Some(false)` if unbound,
        /// `None` if `particle_count > binding_exact_limit`.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        is_bound: Option<bool>,
        /// Dimensionless FoF linking-length parameter `b`.
        linking_length_b: f64,
        /// Actual FoF linking length `l_link` used in meters.
        linking_length_m: f64,
    },
    /// Stars formed from a gas reservoir that satisfied the physical
    /// star-formation criteria (condition-triggered from actual formation
    /// results only — CORE_REQUIREMENTS R1).
    StarFormed {
        /// Number of stars formed in this event.
        count: usize,
        /// Total formed stellar mass in kg (`Σ m_i`, equal to reservoir mass consumed).
        total_mass_kg: f64,
        /// Mass-weighted mean birth metallicity `Z` of the formed population.
        mean_metallicity_z: f64,
    },
    /// Stellar deaths returned enriched ejecta to their environment, changing
    /// the composition for subsequent generations (condition-triggered from
    /// actual yield-table results).
    EnrichmentApplied {
        /// Total returned mass in kg.
        returned_mass_kg: f64,
        /// Metallicity `Z` of the enriched reservoir after mixing.
        new_metallicity_z: f64,
    },
    /// Type Ia supernova scheduled by the delay-time distribution for a
    /// formed population (condition-triggered from the DTD inverse-CDF).
    SupernovaIa {
        /// Delay between progenitor formation and detonation in seconds.
        delay_s: f64,
        /// Ejected mass in kg (full Chandrasekhar-mass disruption).
        ejecta_mass_kg: f64,
    },
    /// Star formation inside a semi-analytic galaxy (condition-triggered from
    /// an actual evolution-step outcome — galaxy-level formation has no
    /// star-by-star counts, so none are fabricated).
    GalaxyStarFormation {
        /// Galaxy in which the stars formed.
        galaxy_id: u64,
        /// Stellar mass formed this step in solar masses (before recycling).
        formed_mass_msun: f64,
        /// Star-formation rate this step in solar masses per year.
        sfr_msun_yr: f64,
        /// Metallicity `Z` of the star-forming cold gas.
        mean_metallicity_z: f64,
    },
    /// Two galaxies merged (condition-triggered from an actual semi-analytic
    /// merger outcome — CORE_REQUIREMENTS R1).
    GalaxyMerger {
        /// Identifier of the primary (more massive) progenitor.
        primary_id: u64,
        /// Identifier of the secondary progenitor.
        secondary_id: u64,
        /// Baryonic mass ratio `M_secondary / M_primary` at merger.
        mass_ratio: f64,
        /// `true` for major mergers (`mass_ratio >= 1/3`).
        is_major: bool,
        /// Total stellar mass of the merged galaxy in solar masses.
        merged_stellar_mass_msun: f64,
        /// Bulge mass of the merged galaxy in solar masses.
        merged_bulge_mass_msun: f64,
    },
    /// A planet finished forming — condition-triggered from an actual
    /// formation outcome (isolation mass reached / critical core exceeded,
    /// CORE_REQUIREMENTS §6, R1).
    PlanetFormed {
        /// Planet identifier.
        planet_id: u64,
        /// Final planet mass in Earth masses.
        mass_mearth: f64,
        /// Semimajor axis in AU.
        semi_major_axis_au: f64,
        /// Formation pathway (machine-readable): `"isolation_terrestrial"`,
        /// `"isolation_icy"`, or `"critical_core_gas_accretion"`.
        pathway: String,
    },
    /// Simulation reached its requested stopping condition cleanly.
    SimulationCompleted {
        /// Short machine-readable reason (`"target_reached"`, `"step_limit"`, `"already_at_target"`).
        reason: String,
        /// Number of integration steps executed during this `run` invocation.
        steps_executed: u64,
        /// Final discrete simulation step counter.
        final_step: u64,
        /// Total steps in this session where `min_pair_distance < ε` occurred.
        softening_breach_steps: u64,
    },
}

/// Identity of the physical model that produced an event (VOEvent `<How>`
/// analog: the responsible instrument/processing — here, the model).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ModelLabel {
    /// Model class (how the model computes).
    pub kind: cosmogenesis_core::ModelKind,
    /// Machine-readable model name (what the model is).
    pub name: String,
}

/// The object or region an event refers to (VOEvent `<WhereWhen>` analog).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "object", rename_all = "snake_case")]
pub enum ObjectRef {
    /// The universe as a whole (background/thermal events).
    Universe,
    /// A named spatial region (e.g. a gas reservoir).
    Region {
        /// Region label chosen by the emitting model.
        label: String,
    },
    /// A friends-of-friends halo.
    Halo {
        /// Catalog halo identifier.
        halo_id: cosmogenesis_core::HaloId,
    },
    /// An individual star.
    Star {
        /// Star identifier.
        star_id: u64,
    },
    /// An individual galaxy.
    Galaxy {
        /// Galaxy identifier.
        galaxy_id: u64,
    },
    /// An individual planet.
    Planet {
        /// Planet identifier.
        planet_id: u64,
    },
}

/// Causal envelope of a [`SimulationEvent`] (CORE_REQUIREMENTS §6), following
/// the VOEvent 2.0 who/what/where/when/why/how semantics: `object_ref` is the
/// *where* (object or region), `trigger` the *why* (physical trigger), `model`
/// the *how* (producing model), and `cites` the VOEvent *citations* — the
/// causal predecessor events this event builds on.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct EventContext {
    /// Relevant object or region (§6: "relevant object or region").
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub object_ref: Option<ObjectRef>,
    /// Physical trigger: the condition that fired, as a machine-readable label
    /// (§6: "physical trigger").
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub trigger: Option<String>,
    /// Model responsible for producing the event (§6: "model responsible").
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub model: Option<ModelLabel>,
    /// Causal predecessors: identifiers of events this event builds on
    /// (VOEvent citations).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cites: Vec<cosmogenesis_core::EventId>,
}

impl EventContext {
    /// Builds a fully specified context (all four causal fields).
    #[must_use]
    pub fn full(
        object_ref: ObjectRef,
        trigger: impl Into<String>,
        model: ModelLabel,
        cites: Vec<cosmogenesis_core::EventId>,
    ) -> Self {
        Self {
            object_ref: Some(object_ref),
            trigger: Some(trigger.into()),
            model: Some(model),
            cites,
        }
    }

    /// Returns `true` when every optional field is unset (kept out of the
    /// serialized form for compactness and v1 compatibility).
    #[must_use]
    pub fn is_default(&self) -> bool {
        self.object_ref.is_none()
            && self.trigger.is_none()
            && self.model.is_none()
            && self.cites.is_empty()
    }
}

/// Single timestamped record in an [`EventLog`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimulationEvent {
    /// Strictly monotonic event identifier within this log.
    pub id: EventId,
    /// Discrete simulation step count at emission.
    pub step: u64,
    /// FLRW scale factor `a` at emission (`1.0` for isolated Newtonian runs).
    pub scale_factor: f64,
    /// Cosmic (or simulation) time in seconds at emission (`None` if undefined).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cosmic_time_s: Option<f64>,
    /// Condition-specific event payload (VOEvent `<What>` analog).
    pub event: EventKind,
    /// Causal envelope: object/region, physical trigger, producing model, and
    /// cited predecessor events (VOEvent `<WhereWhen>`/`<Why>`/`<How>`/
    /// `<Citations>` analogs). Absent on pre-v2 records.
    #[serde(default, skip_serializing_if = "EventContext::is_default")]
    pub context: EventContext,
}

#[derive(Debug, Serialize)]
struct EventLogDocument<'a> {
    format_version: u32,
    events: &'a [&'a SimulationEvent],
}

#[derive(Debug, Deserialize)]
struct EventLogDocumentOwned {
    format_version: u32,
    events: Vec<SimulationEvent>,
}

/// Stable machine-readable name of an [`EventKind`] variant (the serde
/// `kind` tag).
#[must_use]
pub const fn kind_name(event: &EventKind) -> &'static str {
    match event {
        EventKind::Initialized { .. } => "initialized",
        EventKind::EpochTransition { .. } => "epoch_transition",
        EventKind::TimestepClamped { .. } => "timestep_clamped",
        EventKind::SofteningBreached { .. } => "softening_breached",
        EventKind::CheckpointSaved { .. } => "checkpoint_saved",
        EventKind::SimulationPaused { .. } => "simulation_paused",
        EventKind::HaloDetected { .. } => "halo_detected",
        EventKind::StarFormed { .. } => "star_formed",
        EventKind::EnrichmentApplied { .. } => "enrichment_applied",
        EventKind::SupernovaIa { .. } => "supernova_ia",
        EventKind::GalaxyStarFormation { .. } => "galaxy_star_formation",
        EventKind::GalaxyMerger { .. } => "galaxy_merger",
        EventKind::PlanetFormed { .. } => "planet_formed",
        EventKind::SimulationCompleted { .. } => "simulation_completed",
    }
}

/// Base of session-scoped event identifiers. Operational events (pause,
/// completion, and checkpoint bookkeeping) carry ids at or above this value:
/// they appear in run event-log exports but are never part of a checkpointed
/// history and are never citable. History identifiers stay dense in `0..n`,
/// so resumed sessions continue the history id stream bit-exactly.
pub const SESSION_EVENT_ID_BASE: u64 = 1 << 63;

#[derive(Debug, Clone, PartialEq)]
struct LogEntry {
    event: SimulationEvent,
    session: bool,
}

/// Chronological log of [`SimulationEvent`] entries: history events
/// (deterministic physical and numerical history — persisted in checkpoints
/// with dense identifiers) plus session-operational events (exported in run
/// event logs, never checkpointed).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct EventLog {
    next_id: u64,
    next_session_id: u64,
    entries: Vec<LogEntry>,
}

impl EventLog {
    /// Creates an empty event log starting at `EventId(0)`.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            next_id: 0,
            next_session_id: 0,
            entries: Vec::new(),
        }
    }

    /// Appends a new event and returns its assigned [`EventId`].
    pub fn record(
        &mut self,
        step: u64,
        scale_factor: f64,
        cosmic_time_s: Option<f64>,
        event: EventKind,
    ) -> EventId {
        self.record_with(
            step,
            scale_factor,
            cosmic_time_s,
            event,
            EventContext::default(),
        )
    }

    /// Appends a new event with a causal [`EventContext`] and returns its
    /// assigned [`EventId`].
    pub fn record_with(
        &mut self,
        step: u64,
        scale_factor: f64,
        cosmic_time_s: Option<f64>,
        event: EventKind,
        context: EventContext,
    ) -> EventId {
        let id = EventId::new(self.next_id);
        self.next_id = self.next_id.saturating_add(1);
        self.entries.push(LogEntry {
            event: SimulationEvent {
                id,
                step,
                scale_factor,
                cosmic_time_s,
                event,
                context,
            },
            session: false,
        });
        id
    }

    /// Appends a session-operational event (pause, completion, or checkpoint
    /// bookkeeping) and returns its session-scoped [`EventId`] (never
    /// citable). Session events appear in run event-log exports but are
    /// never part of a checkpointed history, and they never consume history
    /// identifiers — resumed sessions continue the history id stream
    /// bit-exactly.
    pub fn record_session(
        &mut self,
        step: u64,
        scale_factor: f64,
        cosmic_time_s: Option<f64>,
        event: EventKind,
    ) -> EventId {
        let id = EventId::new(SESSION_EVENT_ID_BASE.saturating_add(self.next_session_id));
        self.next_session_id = self.next_session_id.saturating_add(1);
        self.entries.push(LogEntry {
            event: SimulationEvent {
                id,
                step,
                scale_factor,
                cosmic_time_s,
                event,
                context: EventContext::default(),
            },
            session: true,
        });
        id
    }

    /// Events with `cosmic_time_s` in the inclusive range `[t0_s, t1_s]`, in
    /// chronological emission order. Events without a cosmic time are omitted.
    #[must_use]
    pub fn events_in_time_range(&self, t0_s: f64, t1_s: f64) -> Vec<&SimulationEvent> {
        self.entries
            .iter()
            .map(|e| &e.event)
            .filter(|e| e.cosmic_time_s.is_some_and(|t| (t0_s..=t1_s).contains(&t)))
            .collect()
    }

    /// Number of recorded events per event kind (VOEvent `<What>` tag), keyed
    /// by the stable snake_case kind name.
    #[must_use]
    pub fn event_counts_by_kind(&self) -> BTreeMap<String, usize> {
        let mut counts = BTreeMap::new();
        for e in &self.entries {
            *counts
                .entry(kind_name(&e.event.event).to_owned())
                .or_insert(0) += 1;
        }
        counts
    }

    /// Reconstructs an [`EventLog`] from serialized JSON (format versions 1
    /// and 2). Event identifiers must be strictly monotonic from 0.
    pub fn from_json_bytes(bytes: &[u8]) -> Result<Self, EngineError> {
        let doc: EventLogDocumentOwned =
            serde_json::from_slice(bytes).map_err(|source| EngineError::Serialize {
                context: "event log parse",
                source,
            })?;
        if doc.format_version == 0 || doc.format_version > EVENT_LOG_FORMAT_VERSION {
            return Err(EngineError::InvalidConfig(format!(
                "unsupported event log format_version {} (supported: 1..={EVENT_LOG_FORMAT_VERSION})",
                doc.format_version
            )));
        }
        for (i, e) in doc.events.iter().enumerate() {
            if e.id.get() != i as u64 {
                return Err(EngineError::InvalidConfig(format!(
                    "event log identifiers not strictly monotonic from 0 at index {i}"
                )));
            }
        }
        let next_id = doc.events.len() as u64;
        Ok(Self {
            next_id,
            next_session_id: 0,
            entries: doc
                .events
                .into_iter()
                .map(|event| LogEntry {
                    event,
                    session: false,
                })
                .collect(),
        })
    }

    /// All recorded events (history and session) in chronological emission
    /// order.
    #[inline]
    #[must_use]
    pub fn events(&self) -> Vec<&SimulationEvent> {
        self.entries.iter().map(|e| &e.event).collect()
    }

    /// The checkpointed history (dense identifiers `0..n`).
    #[inline]
    #[must_use]
    pub fn history(&self) -> Vec<&SimulationEvent> {
        self.entries
            .iter()
            .filter(|e| !e.session)
            .map(|e| &e.event)
            .collect()
    }

    /// Number of recorded events (history and session).
    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` if no events have been recorded.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Serializes the checkpointed history to JSON bytes
    /// (`format_version = 1`). Session-operational events are excluded:
    /// checkpoints contain the computed history only.
    pub fn to_json_bytes(&self, pretty: bool) -> Result<Vec<u8>, EngineError> {
        let history = self.history();
        let doc = EventLogDocument {
            format_version: EVENT_LOG_FORMAT_VERSION,
            events: &history,
        };
        let mut bytes = if pretty {
            serde_json::to_vec_pretty(&doc)
        } else {
            serde_json::to_vec(&doc)
        }
        .map_err(|source| EngineError::Serialize {
            context: "event log",
            source,
        })?;
        if pretty {
            bytes.push(b'\n');
        }
        Ok(bytes)
    }

    /// Atomically saves the full event log JSON (history and session) to
    /// `path`.
    pub fn save_json(
        &self,
        path: &Path,
        policy: WritePolicy,
        pretty: bool,
    ) -> Result<usize, EngineError> {
        let all = self.events();
        let doc = EventLogDocument {
            format_version: EVENT_LOG_FORMAT_VERSION,
            events: &all,
        };
        let mut bytes = if pretty {
            serde_json::to_vec_pretty(&doc)
        } else {
            serde_json::to_vec(&doc)
        }
        .map_err(|source| EngineError::Serialize {
            context: "event log",
            source,
        })?;
        if pretty {
            bytes.push(b'\n');
        }
        write_bytes_atomic(path, &bytes, policy)?;
        Ok(bytes.len())
    }
}

/// Appends one [`EventKind::HaloDetected`] event per halo in `catalog` to `log`
/// in canonical catalog order. Emits nothing if `catalog.payload.halos` is empty.
pub fn record_halo_catalog_events(
    log: &mut EventLog,
    catalog: &cosmogenesis_structure::HaloCatalogV1,
) {
    let p = &catalog.payload;
    for h in &p.halos {
        let context = EventContext::full(
            ObjectRef::Halo { halo_id: h.id },
            "fof_linking_criteria_met",
            ModelLabel {
                kind: cosmogenesis_core::ModelKind::Dynamical,
                name: "friends_of_friends".to_owned(),
            },
            Vec::new(),
        );
        log.record_with(
            p.step,
            p.scale_factor,
            p.cosmic_time_s,
            EventKind::HaloDetected {
                halo_id: h.id,
                particle_count: h.particle_count,
                mass_kg: h.mass_kg,
                center_of_mass_m: h.center_of_mass_m,
                bulk_peculiar_velocity_m_s: h.bulk_peculiar_velocity_m_s,
                velocity_dispersion_3d_m_s: h.velocity_dispersion_3d_m_s,
                virial_radius_proxy_proper_m: h.virial_radius_proxy_proper_m,
                is_bound: h.is_bound,
                linking_length_b: p.params.linking_length_b,
                linking_length_m: p.linking_length_m,
            },
            context,
        );
    }
}
