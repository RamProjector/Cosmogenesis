//! Versioned configuration loading, SHA-256 integrity hashing, snapshot
//! envelopes, and atomic crash-safe file I/O for COSMOGENESIS.
//!
//! # Design Principles
//!
//! - **Acyclic ownership:** `cosmogenesis-storage` owns the versioned
//!   serialization schemas (`UniverseConfigFile` and `SnapshotEnvelopeV1`) and
//!   depends only on `cosmogenesis-core` and `cosmogenesis-cosmology`. Higher
//!   crates (`cosmogenesis-initial-conditions`, `cosmogenesis-engine`,
//!   `cosmogenesis-cli`) depend on this crate — never the reverse.
//! - **No silent incompatibility:** Every snapshot records an explicit
//!   `format_version`, `checksum_algorithm` (`"sha256"`), and `payload_sha256`.
//!   Loading checks `format_version` before applying strict
//!   `#[serde(deny_unknown_fields)]` decoding so newer incompatible snapshots
//!   yield [`StorageError::UnsupportedSnapshotVersion`].
//! - **Crash-safe checkpoint writes:** [`save_snapshot`] validates and
//!   serializes completely in memory, writes to a unique sibling temporary
//!   file, calls `sync_all`, optionally saves an atomic backup copy
//!   (`<path>.bak`) before replacing the target, and renames the temporary file
//!   into place so an existing valid checkpoint is never silently clobbered or
//!   left half-written.
//! - **Deterministic canonical hashing:** Config and payload digests are
//!   computed over compact `serde_json` encodings with deterministic field
//!   ordering (`BTreeMap`, never `HashMap`) and `-0.0 -> +0.0` normalization.

pub mod config;
pub mod errors;
pub mod hash;
pub mod io;
pub mod memory_estimate;
pub mod observation;
pub mod snapshot;

pub use config::{
    Axis, CONFIG_SCHEMA_VERSION, DomainConfig, EwaldPresetConfig, ExplicitParticleSpec,
    GravitySolverConfig, InitialConditionsConfig, IntegratorConfig, LengthUnit,
    MAX_CONFIG_PARTICLES, MassUnit, OutputConfig, OutputWritePolicy, PmGradientConfig,
    SofteningUnit, TimeUnit, TimelineConfig, TimestepModeConfig, UniverseConfigFile,
    UniverseEvolutionConfig, UniverseMetadata, ValidatedDomainConfig, ValidatedUniverseConfig,
    VelocityUnit, load_and_validate_config, parse_and_validate_config,
};
pub use errors::StorageError;
pub use hash::{
    CHECKSUM_ALGORITHM, canonical_json_bytes, hash_canonical_json, is_valid_sha256_hex, sha256_hex,
};
pub use io::{
    WriteOutcome, WritePolicy, backup_path_for, load_snapshot, save_snapshot, write_bytes_atomic,
};
pub use memory_estimate::{
    BYTES_PER_GRID_CELL, BYTES_PER_PARTICLE_IO_RESERVE, BYTES_PER_PARTICLE_SI,
    BYTES_PER_PARTICLE_SOA, MemoryEstimate, estimate_phases, estimate_run_memory,
    estimate_run_memory_with_budget, memory_budget_bytes,
};
pub use observation::{
    CosmologyIdentity, EventRef, ModelIdentity, OBSERVATION_EXPORT_SCHEMA_VERSION, ObjectCategory,
    ObjectId, ObjectRecord, ObservationError, ObservationExportV1, PositionSource, ProvenanceClass,
    ResolutionClass, SpatialInfo,
};
pub use snapshot::{
    ParticleSetV1, RngStateV1, SNAPSHOT_FORMAT_VERSION, SOFTWARE_VERSION, SnapshotEnvelopeV1,
    SnapshotMetadataV1, SnapshotPayloadV1, SnapshotStateV1, SubgridStateV1, VelocityConventionV1,
    parse_and_verify_snapshot,
};
