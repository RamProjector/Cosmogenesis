//! Structured error types for `cosmogenesis-structure`.

use cosmogenesis_core::CoreError;
use cosmogenesis_cosmology::CosmologyError;
use cosmogenesis_storage::StorageError;
use thiserror::Error;

/// Errors emitted by structure-analysis operations: parameter validation,
/// halo finding, power-spectrum estimation, and catalog I/O.
#[derive(Debug, Error)]
pub enum StructureError {
    /// Invalid or incompatible structure-analysis parameter specification.
    #[error("invalid structure parameters: {0}")]
    InvalidParameters(String),

    /// Input snapshot or catalog failed semantic or integrity validation.
    #[error("invalid structure data: {0}")]
    InvalidData(String),

    /// Core domain-type validation error.
    #[error("core error: {0}")]
    Core(#[from] CoreError),

    /// FLRW cosmology evaluation error (e.g. `H(a)` or `ρ_crit(a)`).
    #[error("cosmology error: {0}")]
    Cosmology(#[from] CosmologyError),

    /// Storage I/O, JSON serialization, or atomic write error.
    #[error("storage error: {0}")]
    Storage(#[from] StorageError),

    /// Unsupported halo catalog format version.
    #[error("unsupported halo catalog format_version {found} (expected {expected})")]
    UnsupportedCatalogVersion {
        /// Version tag read from disk.
        found: u32,
        /// Version tag supported by this crate.
        expected: u32,
    },

    /// Halo catalog payload SHA-256 mismatch.
    #[error("halo catalog checksum mismatch: expected {expected}, computed {computed}")]
    ChecksumMismatch {
        /// Digest recorded in the catalog envelope.
        expected: String,
        /// Digest recomputed from canonical compact JSON of `payload`.
        computed: String,
    },
}
