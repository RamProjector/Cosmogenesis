//! Versioned, checksum-protected JSON snapshot schema (`format_version = 1`).
//!
//! All continuous particle state is serialized in canonical SI base units
//! (`m`, `kg`, `m s⁻¹`) using explicit coordinate-frame and velocity-convention
//! tags so snapshots remain unambiguous across internal solver code-unit
//! changes.

use std::collections::BTreeMap;

use cosmogenesis_core::{
    CoordinateFrame, CosmicTime, InitialConditionClass, Mass, MatterKind, ModelKind, ParticleId,
    ScaleFactor, StepCount, Vec3,
};
use cosmogenesis_cosmology::{CosmologyParams, dimensionless_hubble};
use serde::{Deserialize, Serialize};

use crate::{
    CHECKSUM_ALGORITHM, StorageError,
    hash::{decode_hex_lower_exact, encode_hex_lower, hash_canonical_json, is_valid_sha256_hex},
};

/// Snapshot binary/JSON envelope format version supported by this build.
pub const SNAPSHOT_FORMAT_VERSION: u32 = 1;

/// Package version recorded in newly created snapshot envelopes.
pub const SOFTWARE_VERSION: &str = env!("CARGO_PKG_VERSION");

/// Physical convention used to interpret [`ParticleSetV1::velocities_m_s`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum VelocityConventionV1 {
    /// Proper Newtonian velocity `v = dr / dt` in `m s⁻¹`
    /// (valid with [`CoordinateFrame::IsolatedCartesian`]).
    Proper,
    /// Peculiar velocity `v_pec = a dx / dt` in `m s⁻¹`
    /// (valid with [`CoordinateFrame::ComovingPeriodic`]).
    Peculiar,
    /// Canonical conjugate comoving momentum per unit mass
    /// `p = a² dx / dt = a v_pec` in `m s⁻¹`
    /// (valid with [`CoordinateFrame::ComovingPeriodic`]; used by canonical
    /// comoving leapfrog).
    CanonicalComoving,
}

/// Top-level versioned snapshot envelope (format version 1).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnapshotEnvelopeV1 {
    /// Snapshot schema version (must equal [`SNAPSHOT_FORMAT_VERSION`]).
    pub format_version: u32,
    /// Version string of the COSMOGENESIS crate that wrote the snapshot.
    pub software_version: String,
    /// Digest algorithm used for `payload_sha256` (must be `"sha256"`).
    pub checksum_algorithm: String,
    /// Lowercase 64-character hex SHA-256 of compact canonical JSON of `payload`.
    pub payload_sha256: String,
    /// Version-1 simulation state payload.
    pub payload: SnapshotPayloadV1,
}

impl SnapshotEnvelopeV1 {
    /// Validates `payload`, computes its canonical SHA-256 digest, and wraps
    /// it in a version-1 [`SnapshotEnvelopeV1`].
    pub fn seal(payload: SnapshotPayloadV1) -> Result<Self, StorageError> {
        payload.validate()?;
        let payload_sha256 = hash_canonical_json(&payload, "snapshot payload")?;
        Ok(Self {
            format_version: SNAPSHOT_FORMAT_VERSION,
            software_version: SOFTWARE_VERSION.to_owned(),
            checksum_algorithm: CHECKSUM_ALGORITHM.to_owned(),
            payload_sha256,
            payload,
        })
    }

    /// Verifies header fields, payload SHA-256 integrity, and all semantic
    /// invariants of the enclosed payload.
    ///
    /// Integrity (`payload_sha256`) is checked *before* semantic payload
    /// validation so file corruption or tampering reports
    /// [`StorageError::ChecksumMismatch`] rather than a misleading downstream
    /// invariant error.
    pub fn validate(&self) -> Result<(), StorageError> {
        if self.format_version != SNAPSHOT_FORMAT_VERSION {
            return Err(StorageError::UnsupportedSnapshotVersion {
                found: self.format_version,
                expected: SNAPSHOT_FORMAT_VERSION,
            });
        }
        if self.software_version.trim().is_empty() {
            return Err(StorageError::InvalidSnapshotPayload(
                "software_version must not be empty".to_owned(),
            ));
        }
        if self.checksum_algorithm != CHECKSUM_ALGORITHM {
            return Err(StorageError::UnsupportedChecksumAlgorithm {
                found: self.checksum_algorithm.clone(),
                expected: CHECKSUM_ALGORITHM,
            });
        }
        if !is_valid_sha256_hex(&self.payload_sha256) {
            return Err(StorageError::InvalidChecksumFormat {
                field: "payload_sha256",
            });
        }

        let computed = hash_canonical_json(&self.payload, "snapshot payload")?;
        if computed != self.payload_sha256 {
            return Err(StorageError::ChecksumMismatch {
                expected: self.payload_sha256.clone(),
                computed,
            });
        }

        self.payload.validate()
    }
}

/// Complete scientific and reproducibility payload protected by `payload_sha256`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnapshotPayloadV1 {
    /// Provenance, configuration digest, and active model-fidelity tags.
    pub metadata: SnapshotMetadataV1,
    /// Validated FLRW background cosmology (SI `H_0` for bit-exact round-trip).
    pub cosmology: CosmologyParams,
    /// Discrete step, epoch, coordinate frame, and box-size metadata.
    pub state: SnapshotStateV1,
    /// Exact portable PRNG state at the moment the snapshot was captured.
    pub rng: RngStateV1,
    /// Structure-of-Arrays particle state in canonical SI units.
    pub particles: ParticleSetV1,
    /// Opaque engine event-log state (full chronological causal history and
    /// identifier continuation). Empty when no events are recorded; skipped
    /// when empty so legacy snapshots keep their exact bytes (pinned hashes
    /// unchanged).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub events_state: Vec<u8>,
}

impl SnapshotPayloadV1 {
    /// Checks all cross-field semantic and physical invariants.
    pub fn validate(&self) -> Result<(), StorageError> {
        self.metadata.validate()?;
        self.state.validate(&self.cosmology)?;
        self.rng.validate()?;
        self.particles.validate(self.state.box_size_m)?;
        Ok(())
    }
}

/// Opaque subgrid-operator state blob (round-trips through snapshots so
/// multi-rate operators are restartable; CORE_REQUIREMENTS §5).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SubgridStateV1 {
    /// Canonical operator kind name (`"structure"`, `"galaxy"`, ...).
    pub kind: String,
    /// Registration index within the kind (deterministic export order).
    pub index: u64,
    /// Opaque state bytes produced by the operator's `export_state`.
    pub state: Vec<u8>,
}

/// Provenance and model-fidelity metadata inside a snapshot payload.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnapshotMetadataV1 {
    /// Non-empty universe/run name.
    pub universe_name: String,
    /// Lowercase 64-character hex SHA-256 of the originating configuration.
    pub config_sha256: String,
    /// Provenance classification of the initial conditions.
    pub initial_condition_class: InitialConditionClass,
    /// Map of active subsystem names (e.g., `"cosmology"`, `"gravity"`) to
    /// their [`ModelKind`] fidelity tags. Stored as `BTreeMap` for
    /// deterministic key ordering.
    pub model_kinds: BTreeMap<String, ModelKind>,
    /// Optional free-text annotation or checkpoint label.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
    /// Opaque subgrid-operator states. Skipped when empty so legacy
    /// snapshots keep their exact bytes (pinned hashes unchanged).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub subgrid_states: Vec<SubgridStateV1>,
    /// Per-operator sync-cadence accumulators (`elapsed_s` owed to each
    /// registered operator since its last `advance`), stored as raw `f64`
    /// bit patterns (`u64`) so snapshots stay byte-exact and `Eq`.
    /// Empty when no operators are registered; skipped when empty so legacy
    /// snapshots keep their exact bytes (pinned hashes unchanged).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub subgrid_pending_s_bits: Vec<u64>,
}

impl SnapshotMetadataV1 {
    /// Validates metadata provenance fields.
    pub fn validate(&self) -> Result<(), StorageError> {
        if self.universe_name.trim().is_empty() {
            return Err(StorageError::EmptyUniverseName);
        }
        if !is_valid_sha256_hex(&self.config_sha256) {
            return Err(StorageError::InvalidChecksumFormat {
                field: "metadata.config_sha256",
            });
        }
        for key in self.model_kinds.keys() {
            if key.trim().is_empty() {
                return Err(StorageError::InvalidSnapshotPayload(
                    "metadata.model_kinds contains an empty subsystem key".to_owned(),
                ));
            }
        }
        Ok(())
    }
}

/// Global timeline and coordinate-system metadata for a snapshot epoch.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnapshotStateV1 {
    /// Discrete integration step count (`0` for newly generated initial state).
    pub step: StepCount,
    /// Cosmic time `t` in seconds since the Big Bang (or chosen reference
    /// epoch). `None` is used when no finite Big Bang time is defined (e.g.,
    /// pure de Sitter) rather than fabricating `t = 0`.
    pub cosmic_time: Option<CosmicTime>,
    /// FLRW scale factor `a > 0` (`1.0` for non-expanding isolated runs at
    /// `a_0 = 1`).
    pub scale_factor: ScaleFactor,
    /// Spatial coordinate convention for particle positions.
    pub coordinate_frame: CoordinateFrame,
    /// Periodic cubic box side length `L > 0` in comoving meters. Required
    /// (`Some`) for [`CoordinateFrame::ComovingPeriodic`] and forbidden
    /// (`None`) for [`CoordinateFrame::IsolatedCartesian`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub box_size_m: Option<f64>,
    /// Physical convention for [`ParticleSetV1::velocities_m_s`].
    pub velocity_convention: VelocityConventionV1,
    /// Optional internal gravity code-unit scales `[length_m, mass_kg, time_s]`
    /// (in SI base units) used when the snapshot was produced by the engine.
    ///
    /// Persisting these scales (omitted when `None` so initial-condition
    /// snapshots keep identical digests) enables 0-ULP bit-identical resume
    /// even for isolated runs whose particle extent `max_i |r_i|` evolves.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub code_units_si: Option<[f64; 3]>,
    /// Whether the latest completed step detected a softening-length breach
    /// (edge-detection state for `SofteningBreached` history events).
    /// Omitted when `false` so legacy snapshots keep their exact bytes
    /// (pinned hashes unchanged).
    #[serde(default, skip_serializing_if = "is_false")]
    pub softening_breach_active: bool,
    /// Cumulative count of steps with a detected softening-length breach.
    /// Omitted when `0` so legacy snapshots keep their exact bytes.
    #[serde(default, skip_serializing_if = "is_zero_u64")]
    pub softening_breach_steps: u64,
}

fn is_zero_u64(v: &u64) -> bool {
    *v == 0
}

fn is_false(b: &bool) -> bool {
    !*b
}

impl SnapshotStateV1 {
    /// Validates coordinate frame, box size, velocity convention, optional
    /// code-unit scales, and that `E(a)² > 0` at `scale_factor`.
    pub fn validate(&self, cosmology: &CosmologyParams) -> Result<(), StorageError> {
        dimensionless_hubble(cosmology, self.scale_factor)?;

        if let Some([l_m, m_kg, t_s]) = self.code_units_si {
            if !l_m.is_normal()
                || l_m <= 0.0
                || !m_kg.is_normal()
                || m_kg <= 0.0
                || !t_s.is_normal()
                || t_s <= 0.0
            {
                return Err(StorageError::InvalidSnapshotPayload(format!(
                    "code_units_si entries must be finite positive normal f64, got [{l_m}, {m_kg}, {t_s}]"
                )));
            }
        }

        match self.coordinate_frame {
            CoordinateFrame::ComovingPeriodic => {
                match self.box_size_m {
                    Some(l) if l.is_finite() && l > 0.0 => {}
                    Some(l) => {
                        return Err(StorageError::InvalidSnapshotPayload(format!(
                            "comoving_periodic box_size_m must be finite and > 0, got {l}"
                        )));
                    }
                    None => {
                        return Err(StorageError::InvalidSnapshotPayload(
                            "comoving_periodic snapshot requires box_size_m".to_owned(),
                        ));
                    }
                }
                if self.velocity_convention == VelocityConventionV1::Proper {
                    return Err(StorageError::InvalidSnapshotPayload(
                        "comoving_periodic snapshot must use `peculiar` or `canonical_comoving` velocity convention, not `proper`".to_owned(),
                    ));
                }
            }
            CoordinateFrame::IsolatedCartesian => {
                if self.box_size_m.is_some() {
                    return Err(StorageError::InvalidSnapshotPayload(
                        "isolated_cartesian snapshot must not set box_size_m".to_owned(),
                    ));
                }
                if self.velocity_convention != VelocityConventionV1::Proper {
                    return Err(StorageError::InvalidSnapshotPayload(
                        "isolated_cartesian snapshot must use `proper` velocity convention"
                            .to_owned(),
                    ));
                }
            }
        }
        Ok(())
    }
}

/// Portable, crate-version-independent PRNG state stored in a snapshot.
///
/// The 128-bit ChaCha20 word offset is encoded as a canonical base-10 ASCII
/// string (rather than a JSON number) to avoid IEEE-754 precision loss in
/// external JSON tools and `serde_json` limitations on internally tagged
/// `u128` fields.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "algorithm", rename_all = "snake_case", deny_unknown_fields)]
pub enum RngStateV1 {
    /// Deterministic ChaCha20 counter-mode CSPRNG state matching
    /// `rand_chacha::ChaCha20Rng`'s `(seed, stream, word_pos)` triple.
    ChaCha20 {
        /// 32-byte ChaCha20 key encoded as 64 lowercase hex characters.
        seed_hex: String,
        /// 64-bit ChaCha20 stream / nonce identifier.
        stream: u64,
        /// Canonical base-10 `u128` 32-bit word offset within the stream.
        word_pos: String,
        /// Optional original user-supplied `u64` seed (informational provenance;
        /// restoration always uses `seed_hex` directly so bit-exact streams do
        /// not depend on `seed_from_u64` expansion).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        seed_u64: Option<u64>,
    },
}

impl RngStateV1 {
    /// Constructs a canonical [`RngStateV1::ChaCha20`] from raw state values.
    #[must_use]
    pub fn chacha20(seed: [u8; 32], stream: u64, word_pos: u128, seed_u64: Option<u64>) -> Self {
        Self::ChaCha20 {
            seed_hex: encode_hex_lower(&seed),
            stream,
            word_pos: word_pos.to_string(),
            seed_u64,
        }
    }

    /// Validates the serialized RNG fields.
    pub fn validate(&self) -> Result<(), StorageError> {
        match self {
            Self::ChaCha20 {
                seed_hex, word_pos, ..
            } => {
                if decode_hex_lower_exact::<32>(seed_hex).is_none() {
                    return Err(StorageError::InvalidRngState(
                        "chacha20 seed_hex must be exactly 64 lowercase hex characters".to_owned(),
                    ));
                }
                let parsed = word_pos.parse::<u128>().map_err(|e| {
                    StorageError::InvalidRngState(format!(
                        "chacha20 word_pos `{word_pos}` is not a valid u128: {e}"
                    ))
                })?;
                if parsed.to_string() != *word_pos {
                    return Err(StorageError::InvalidRngState(format!(
                        "chacha20 word_pos `{word_pos}` must be in canonical base-10 form (expected `{parsed}`)"
                    )));
                }
                Ok(())
            }
        }
    }

    /// Extracts the decoded `(seed, stream, word_pos)` triple for ChaCha20.
    pub fn to_chacha20_parts(&self) -> Result<([u8; 32], u64, u128), StorageError> {
        self.validate()?;
        match self {
            Self::ChaCha20 {
                seed_hex,
                stream,
                word_pos,
                ..
            } => {
                let seed = decode_hex_lower_exact::<32>(seed_hex).ok_or_else(|| {
                    StorageError::InvalidRngState("invalid chacha20 seed_hex".to_owned())
                })?;
                let pos = word_pos.parse::<u128>().map_err(|e| {
                    StorageError::InvalidRngState(format!("invalid chacha20 word_pos: {e}"))
                })?;
                Ok((seed, *stream, pos))
            }
        }
    }
}

/// Structure-of-Arrays particle state stored in canonical SI base units.
///
/// Invariants enforced by [`ParticleSetV1::new`] and [`ParticleSetV1::validate`]:
/// - All five arrays have identical length `N`.
/// - `ids` are strictly increasing (unique and canonically ordered).
/// - All masses are finite and `>= 0` (enforced by [`Mass`]); additionally,
///   [`MatterKind::TestParticle`] requires `m == 0`, while massive kinds
///   require `m > 0`.
/// - All position and velocity components are finite with `-0.0` normalized to
///   `+0.0` (enforced by [`Vec3`]).
/// - When `box_size_m = Some(L)`, every position component satisfies
///   `0.0 <= coord < L`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ParticleSetV1 {
    /// Strictly increasing unique particle identifiers.
    pub ids: Vec<ParticleId>,
    /// Particle masses in kilograms (`kg`).
    pub masses_kg: Vec<Mass>,
    /// Particle positions in meters (`m`; proper or comoving per
    /// [`SnapshotStateV1::coordinate_frame`]).
    pub positions_m: Vec<Vec3>,
    /// Particle velocities / specific canonical momenta in `m s⁻¹`
    /// (per [`SnapshotStateV1::velocity_convention`]).
    pub velocities_m_s: Vec<Vec3>,
    /// Physical matter component tag for each particle.
    pub kinds: Vec<MatterKind>,
}

impl ParticleSetV1 {
    /// Returns an empty particle set (`N = 0`).
    #[must_use]
    pub const fn empty() -> Self {
        Self {
            ids: Vec::new(),
            masses_kg: Vec::new(),
            positions_m: Vec::new(),
            velocities_m_s: Vec::new(),
            kinds: Vec::new(),
        }
    }

    /// Constructs a validated [`ParticleSetV1`].
    pub fn new(
        ids: Vec<ParticleId>,
        masses_kg: Vec<Mass>,
        positions_m: Vec<Vec3>,
        velocities_m_s: Vec<Vec3>,
        kinds: Vec<MatterKind>,
        box_size_m: Option<f64>,
    ) -> Result<Self, StorageError> {
        let set = Self {
            ids,
            masses_kg,
            positions_m,
            velocities_m_s,
            kinds,
        };
        set.validate(box_size_m)?;
        Ok(set)
    }

    /// Number of stored particles.
    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.ids.len()
    }

    /// Returns `true` if there are no particles.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    /// Sum of particle masses in kilograms (returns `0.0` when empty).
    #[must_use]
    pub fn total_mass_kg(&self) -> f64 {
        self.masses_kg.iter().map(|m| m.as_kg()).sum()
    }

    /// Validates all structural, ordering, mass-kind, and periodic-box
    /// invariants.
    pub fn validate(&self, box_size_m: Option<f64>) -> Result<(), StorageError> {
        let n = self.ids.len();
        if self.masses_kg.len() != n
            || self.positions_m.len() != n
            || self.velocities_m_s.len() != n
            || self.kinds.len() != n
        {
            return Err(StorageError::InvalidSnapshotPayload(format!(
                "particle array length mismatch: ids={}, masses_kg={}, positions_m={}, velocities_m_s={}, kinds={}",
                self.ids.len(),
                self.masses_kg.len(),
                self.positions_m.len(),
                self.velocities_m_s.len(),
                self.kinds.len(),
            )));
        }

        for i in 1..n {
            if self.ids[i] <= self.ids[i - 1] {
                return Err(StorageError::InvalidSnapshotPayload(format!(
                    "particle IDs must be strictly increasing (index {i}: {} <= {})",
                    self.ids[i],
                    self.ids[i - 1]
                )));
            }
        }

        for (i, (&mass, &kind)) in self.masses_kg.iter().zip(self.kinds.iter()).enumerate() {
            let m = mass.as_kg();
            match kind {
                MatterKind::TestParticle if m != 0.0 => {
                    return Err(StorageError::InvalidSnapshotPayload(format!(
                        "particle index {i} (id {}) is test_particle and must have mass 0, got {m}",
                        self.ids[i]
                    )));
                }
                MatterKind::DarkMatter | MatterKind::Baryonic | MatterKind::CombinedMatter
                    if m <= 0.0 =>
                {
                    return Err(StorageError::InvalidSnapshotPayload(format!(
                        "particle index {i} (id {}) has kind {kind:?} and must have mass > 0, got {m}",
                        self.ids[i]
                    )));
                }
                _ => {}
            }
        }

        if let Some(box_l) = box_size_m {
            for (i, pos) in self.positions_m.iter().enumerate() {
                for (axis, &coord) in pos.to_array().iter().enumerate() {
                    if coord < 0.0 || coord >= box_l {
                        return Err(StorageError::InvalidSnapshotPayload(format!(
                            "particle index {i} (id {}) axis {axis} position {coord:.17e} lies outside [0, {box_l:.17e})",
                            self.ids[i]
                        )));
                    }
                }
            }
        }

        Ok(())
    }
}

#[derive(Deserialize)]
struct VersionProbe {
    #[serde(default)]
    format_version: Option<serde_json::Value>,
}

/// Parses a JSON snapshot string, checking `format_version` before applying
/// strict v1 decoding, and verifies both SHA-256 integrity and semantic
/// invariants.
pub fn parse_and_verify_snapshot(raw_json: &str) -> Result<SnapshotEnvelopeV1, StorageError> {
    if let Ok(probe) = serde_json::from_str::<VersionProbe>(raw_json) {
        if let Some(serde_json::Value::Number(num)) = probe.format_version {
            if let Some(v_u64) = num.as_u64() {
                if let Ok(v) = u32::try_from(v_u64) {
                    if v != SNAPSHOT_FORMAT_VERSION {
                        return Err(StorageError::UnsupportedSnapshotVersion {
                            found: v,
                            expected: SNAPSHOT_FORMAT_VERSION,
                        });
                    }
                }
            }
        }
    }

    let envelope: SnapshotEnvelopeV1 =
        serde_json::from_str(raw_json).map_err(StorageError::SnapshotParse)?;
    envelope.validate()?;
    Ok(envelope)
}
