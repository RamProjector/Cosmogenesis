//! Structured error types for configuration parsing, snapshot verification,
//! and atomic storage operations.

use cosmogenesis_core::CoreError;
use cosmogenesis_cosmology::CosmologyError;
use thiserror::Error;

/// Errors emitted by `cosmogenesis-storage`.
#[derive(Debug, Error)]
pub enum StorageError {
    /// Filesystem read, write, sync, or rename operation failed.
    #[error("I/O error during {operation} on `{path}`: {source}")]
    Io {
        /// Short description of the attempted filesystem operation.
        operation: &'static str,
        /// Target path associated with the failure.
        path: String,
        /// Underlying OS I/O error.
        #[source]
        source: std::io::Error,
    },

    /// Failed to parse a TOML configuration file or encountered an unknown key.
    #[error("failed to parse TOML config `{path}`: {source}")]
    ConfigParse {
        /// Source file path (or synthetic label such as `"<inline>"`).
        path: String,
        /// Underlying TOML parser error.
        #[source]
        source: toml::de::Error,
    },

    /// Configuration `schema_version` did not match the supported version.
    #[error("unsupported config schema_version {found} (expected {expected})")]
    UnsupportedConfigSchemaVersion {
        /// Version found in the input file.
        found: u32,
        /// Version supported by this build.
        expected: u32,
    },

    /// `universe.name` was empty or whitespace-only.
    #[error("universe.name must not be empty")]
    EmptyUniverseName,

    /// Timeline endpoint was missing, duplicated, or out of order.
    #[error("invalid timeline configuration: {0}")]
    InvalidTimeline(String),
    /// Invalid `[universe_evolution]` configuration (model identity or parameters).
    #[error("invalid universe evolution configuration: {0}")]
    InvalidUniverseEvolution(String),
    /// Invalid observation export (contract violation).
    #[error("invalid observation export: {0}")]
    InvalidObservation(String),

    /// Domain configuration (`[domain]`) was missing, ambiguous, or invalid.
    #[error("invalid domain configuration: {0}")]
    InvalidDomain(String),

    /// Initial-conditions configuration (`[initial_conditions]`) was invalid.
    #[error("invalid initial_conditions configuration: {0}")]
    InvalidInitialConditions(String),

    /// Integrator configuration (`[integrator]`) was invalid or incompatible.
    #[error("invalid integrator configuration: {0}")]
    InvalidIntegrator(String),

    /// Output configuration (`[output]`) was invalid.
    #[error("invalid output configuration: {0}")]
    InvalidOutput(String),
    /// `[physical_model].universe_kind` names a universe kind this build cannot
    /// run (only `"reference"` is supported).
    #[error("unsupported universe kind `{kind}`: this build runs the reference universe only")]
    UnsupportedUniverseKind {
        /// Requested universe kind tag.
        kind: String,
    },
    /// `[physical_model].hypothetical` names hypothetical physics that is not
    /// implemented in this build (explicit refusal — never silently ignored).
    #[error(
        "hypothetical physics `{name}` is not implemented in this build;          requested switches must be explicitly supported (CORE_REQUIREMENTS §2)"
    )]
    HypotheticalPhysicsUnsupported {
        /// Requested hypothetical-physics switch name.
        name: String,
    },
    /// `[physical_model].constants` deviates from the compiled reference
    /// constant set. The governing equations are calibrated to the reference
    /// set; alternative constants are a different physical model and require
    /// parameterized-constant equations (not implemented in this build).
    #[error(
        "alternative constant `{constant}` = {requested} is refused: this build          is compiled and calibrated against the reference value {reference}          (different physical model; parameterized constants not implemented)"
    )]
    AlternativeConstantsUnsupported {
        /// Constant key as written in the configuration.
        constant: String,
        /// Requested value (SI).
        requested: f64,
        /// Compiled reference value (SI).
        reference: f64,
    },
    /// `[physical_model].constants` names a constant unknown to the reference
    /// set.
    #[error("unknown physical constant `{constant}` (not in the reference constant table)")]
    UnknownPhysicalConstant {
        /// Unknown constant key.
        constant: String,
    },

    /// Cosmological parameter or expansion-regime validation failed.
    #[error("invalid cosmology configuration: {0}")]
    Cosmology(#[from] CosmologyError),

    /// Core domain-type validation failed.
    #[error("invalid core value: {0}")]
    Core(#[from] CoreError),

    /// Failed to serialize a payload or configuration to JSON.
    #[error("failed to serialize {context}: {source}")]
    JsonSerialize {
        /// Label describing the structure being serialized.
        context: &'static str,
        /// Underlying JSON serialization error.
        #[source]
        source: serde_json::Error,
    },

    /// Failed to parse snapshot JSON or decode into the strict v1 schema.
    #[error("failed to parse snapshot JSON: {0}")]
    SnapshotParse(#[source] serde_json::Error),

    /// Snapshot `format_version` did not match [`crate::SNAPSHOT_FORMAT_VERSION`].
    #[error("unsupported snapshot format_version {found} (expected {expected})")]
    UnsupportedSnapshotVersion {
        /// Version recorded in the snapshot header.
        found: u32,
        /// Version supported by this build.
        expected: u32,
    },

    /// Snapshot `checksum_algorithm` was not [`crate::CHECKSUM_ALGORITHM`].
    #[error("unsupported checksum algorithm `{found}` (expected `{expected}`)")]
    UnsupportedChecksumAlgorithm {
        /// Algorithm label read from the snapshot.
        found: String,
        /// Expected algorithm label.
        expected: &'static str,
    },

    /// A SHA-256 digest string was not 64 lowercase hexadecimal ASCII characters.
    #[error("invalid SHA-256 hex digest for {field}: expected 64 lowercase hex characters")]
    InvalidChecksumFormat {
        /// Field containing the malformed digest.
        field: &'static str,
    },

    /// Recomputed payload SHA-256 digest did not match the recorded header value.
    #[error("snapshot checksum mismatch: header has {expected}, computed {computed}")]
    ChecksumMismatch {
        /// Digest recorded inside the snapshot envelope.
        expected: String,
        /// Digest recomputed from the canonical payload JSON.
        computed: String,
    },

    /// Serialized RNG state failed structural validation.
    #[error("invalid RNG state: {0}")]
    InvalidRngState(String),

    /// Snapshot envelope or payload violated a semantic invariant (e.g., array
    /// length mismatch, unsorted/duplicate particle IDs, out-of-box coordinate).
    #[error("invalid snapshot payload: {0}")]
    InvalidSnapshotPayload(String),

    /// Refused to overwrite an existing snapshot under [`crate::WritePolicy::CreateNew`].
    #[error("snapshot file `{path}` already exists and write policy forbids overwriting")]
    SnapshotAlreadyExists {
        /// Existing destination path.
        path: String,
    },

    /// Destination path had no valid filename component (e.g., `"/"` or `"."`).
    #[error("invalid snapshot destination path `{path}`: missing filename")]
    InvalidPath {
        /// Rejected path.
        path: String,
    },
}

impl StorageError {
    pub(crate) fn io(
        operation: &'static str,
        path: &std::path::Path,
        source: std::io::Error,
    ) -> Self {
        Self::Io {
            operation,
            path: path.display().to_string(),
            source,
        }
    }
}
