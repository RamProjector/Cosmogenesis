//! Structured errors emitted during deterministic RNG restoration and
//! initial-condition generation.

use cosmogenesis_core::CoreError;
use cosmogenesis_cosmology::CosmologyError;
use cosmogenesis_storage::StorageError;
use thiserror::Error;

/// Errors emitted by `cosmogenesis-initial-conditions`.
#[derive(Debug, Error)]
pub enum InitialConditionError {
    /// Required `[domain]` table was absent from the universe configuration.
    #[error("cannot generate initial conditions: configuration is missing `[domain]`")]
    MissingDomain,

    /// Required `[initial_conditions]` table was absent from the configuration.
    #[error("cannot generate initial conditions: configuration is missing `[initial_conditions]`")]
    MissingInitialConditions,

    /// Serialized RNG state was malformed or had `word_pos` outside ChaCha20's
    /// 68-bit word-offset period (`0..2^68`).
    #[error("invalid RNG state: {0}")]
    InvalidRngState(String),

    /// An initial-condition parameter violated a physical or numerical
    /// precondition (e.g., `Ω_m = 0` for massive lattice particles, non-EdS
    /// cosmology for the 1D Zel'dovich pancake, or `a_cross <= a_init`).
    #[error("invalid initial condition parameters: {0}")]
    InvalidParameters(String),

    /// Unit conversion or total-mass arithmetic overflowed `f64`.
    #[error("numerical overflow while computing {context}")]
    NumericalOverflow {
        /// Quantity that overflowed.
        context: &'static str,
    },

    /// Core domain-type validation failed.
    #[error(transparent)]
    Core(#[from] CoreError),

    /// Cosmology evaluation failed.
    #[error(transparent)]
    Cosmology(#[from] CosmologyError),

    /// Snapshot assembly or storage-schema validation failed.
    #[error(transparent)]
    Storage(#[from] StorageError),
}
