//! Structured error types for `cosmogenesis-engine`.

use cosmogenesis_core::CoreError;
use cosmogenesis_cosmology::CosmologyError;
use cosmogenesis_gravity::GravityError;
use cosmogenesis_initial_conditions::InitialConditionError;
use cosmogenesis_storage::StorageError;
use cosmogenesis_structure::StructureError;
use thiserror::Error;

/// Errors emitted during simulation construction, stepping, checkpointing, or
/// export.
#[derive(Debug, Error)]
pub enum EngineError {
    /// Core domain-type validation error.
    #[error("core error: {0}")]
    Core(#[from] CoreError),

    /// FLRW background cosmology error.
    #[error("cosmology error: {0}")]
    Cosmology(#[from] CosmologyError),

    /// Configuration or snapshot storage error.
    #[error("storage error: {0}")]
    Storage(#[from] StorageError),

    /// Initial-condition generation or RNG restoration error.
    #[error("initial-condition error: {0}")]
    InitialConditions(#[from] InitialConditionError),

    /// Gravitational solver or integrator error.
    #[error("gravity error: {0}")]
    Gravity(#[from] GravityError),

    /// Structure-finding / halo-catalog error.
    #[error("structure error: {0}")]
    Structure(#[from] StructureError),

    /// Invalid or incompatible engine configuration.
    #[error("invalid engine configuration: {0}")]
    InvalidConfig(String),

    /// Configuration lacked the required `[domain]` table for simulation.
    #[error("configuration is missing a `[domain]` table")]
    MissingDomain,

    /// Configuration lacked the required `[initial_conditions]` table.
    #[error("configuration is missing an `[initial_conditions]` table")]
    MissingInitialConditions,

    /// Configuration and snapshot disagreed on cosmology or domain geometry.
    #[error("snapshot/config mismatch: {0}")]
    SnapshotMismatch(String),

    /// Adaptive timestep fell strictly below configured `min_dt` with
    /// `error_on_min_dt = true`.
    #[error("adaptive timestep {proposed_s:.6e} s fell below min_dt {min_dt_s:.6e} s")]
    TimestepBelowMin {
        /// Unclamped adaptive timestep proposed in seconds.
        proposed_s: f64,
        /// Configured minimum timestep in seconds.
        min_dt_s: f64,
    },

    /// Simulation has already reached or passed the requested target epoch/time.
    #[error("simulation is already at or past the target stop condition: {0}")]
    AlreadyAtTarget(String),
    /// A requested large time jump cannot be executed accurately and was
    /// refused with a structured explanation (CORE_REQUIREMENTS §5:
    /// "explain why — never silently skip physical processes").
    #[error(
        "time jump of {requested_span_s:.6e} s refused (blocked by model          `{blocked_by}`): {reason} [required_steps={required_steps},          step_budget={step_budget}]"
    )]
    TimeJumpRefused {
        /// Requested jump span in seconds.
        requested_span_s: f64,
        /// Machine-readable name of the model that rejects the jump.
        blocked_by: String,
        /// Human-readable explanation of why the jump cannot be computed
        /// accurately and what the caller can do about it.
        reason: String,
        /// Accuracy-cadence sub-steps the jump would require (`0` when the
        /// refusal is a horizon violation).
        required_steps: u64,
        /// Configured step budget for one jump.
        step_budget: u64,
    },

    /// Attempted a step or stop condition incompatible with the coordinate frame.
    #[error("incompatible stop condition or frame: {0}")]
    IncompatibleFrame(String),

    /// Serialization error for diagnostic or event-log export.
    #[error("failed to serialize {context}: {source}")]
    Serialize {
        /// Label of the payload being serialized.
        context: &'static str,
        /// Underlying JSON error.
        #[source]
        source: serde_json::Error,
    },
}
