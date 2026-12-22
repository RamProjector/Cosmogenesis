//! Deterministic simulation lifecycle engine for COSMOGENESIS (Phase 3 — Slice 3C).
//!
//! Connects validated configurations (`cosmogenesis-storage`), deterministic
//! initial conditions & `ChaCha20Rng` (`cosmogenesis-initial-conditions`),
//! FLRW background cosmology (`cosmogenesis-cosmology`), and isolated Newtonian
//! / Ewald-periodic comoving gravity (`cosmogenesis-gravity`) into a single
//! reproducible driver:
//!
//! - [`Simulation`]: `from_config`, `from_snapshot`, `step`, `run`, `pause`,
//!   `to_snapshot`, and `save_checkpoint` with 0-ULP bit-exact resume (both
//!   isolated and comoving) via persisted exact power-of-two `code_units_si`.
//! - [`TimestepController`]: fixed `Δln a` (comoving), fixed `Δt` (isolated or
//!   comoving), and adaptive acceleration/CFL limiting (`Δt_acc = √(2ηε/a_max)`)
//!   with explicit `[min_dt, max_dt]` and `[min_dln_a, max_dln_a]` bounds.
//! - [`EventLog`] / [`EventKind`]: chronological, strictly condition-triggered
//!   events (`Initialized`, `EpochTransition`, `TimestepClamped`,
//!   `SofteningBreached`, `CheckpointSaved`, `SimulationPaused`,
//!   `SimulationCompleted`) serialized atomically as JSON.
//! - [`DiagnosticsLog`] / [`DiagnosticRecord`]: uniform SI per-step diagnostics
//!   (including Layzer–Irvine residuals and NGP RMS overdensity) exported
//!   atomically as CSV.
//! - [`compute_snapshot_stats`] & [`export_snapshot`]: `O(N)` snapshot summary
//!   statistics (with optional `O(N²)` gravity potential evaluation) and atomic
//!   CSV/JSON export.

#![forbid(unsafe_code)]

pub mod checkpoints;
pub mod config;
pub mod control;
pub mod diagnostics;
pub mod errors;
pub mod events;
pub mod export;
pub mod operators;
pub mod rungs;
pub mod simulation;
pub mod timestep;

pub use config::{
    ComovingSolverConfig, DEFAULT_ADAPTIVE_ETA, DEFAULT_ADAPTIVE_MAX_DLN_A, DEFAULT_COMOVING_DLN_A,
    DEFAULT_COMOVING_SOFTENING_GRID_FRACTION, EngineConfig, SofteningSpec, TimestepController,
};
pub use control::{
    DEFAULT_MAX_STEPS_PER_JUMP, JumpOutcome, ModelRegistry, ModelSpec, ModelStatusView,
    UniverseDiagnostics, event_kind_name,
};
pub use diagnostics::{
    DIAGNOSTICS_CSV_HEADER, DiagnosticRecord, DiagnosticsLog, compute_ngp_rms_overdensity,
};
pub use errors::EngineError;
pub use events::{
    EVENT_LOG_FORMAT_VERSION, EventContext, EventKind, EventLog, ModelLabel, ObjectRef,
    SimulationEvent, kind_name, record_halo_catalog_events,
};
pub use export::{
    ExportFormat, SnapshotStats, StatsGravityOptions, compute_snapshot_stats, export_snapshot,
};
pub use simulation::{
    PeriodicCheckpoint, PeriodicHaloDetection, RunSummary, RunTarget, Simulation, SimulationStatus,
    StepOutcome,
};
