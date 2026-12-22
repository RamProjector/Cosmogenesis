//! Versioned, SHA-256-sealed halo catalog records and atomic persistence.

use std::path::Path;

use cosmogenesis_core::{CoordinateFrame, HaloId, ModelKind, ParticleId, Vec3};
use cosmogenesis_storage::{
    WriteOutcome, WritePolicy, hash_canonical_json, is_valid_sha256_hex, write_bytes_atomic,
};
use serde::{Deserialize, Serialize};

use crate::StructureError;

/// Schema version tag of [`HaloCatalogV1`].
pub const HALO_CATALOG_FORMAT_VERSION: u32 = 1;

/// Default Davis et al. (1985) FoF linking-length fraction `b`.
pub const DEFAULT_FOF_LINKING_LENGTH_B: f64 = 0.2;

/// Default minimum member particle count `N_min` for retaining a FoF group.
pub const DEFAULT_FOF_MIN_PARTICLES: usize = 10;

/// Default critical-density overdensity `Δ_c` for the spherical virial-radius proxy (`R_{200c}`).
pub const DEFAULT_VIRIAL_OVERDENSITY: f64 = 200.0;

/// Default maximum group size for exact `O(k²)` pairwise self-potential evaluation.
///
/// Groups strictly larger than this limit (e.g. a percolating full-box group when
/// `b ≳ 1`) record `potential_energy_j = None`, `total_energy_j = None`,
/// `virial_ratio = None`, and `is_bound = None` instead of executing an unbounded
/// quadratic loop.
pub const DEFAULT_BINDING_EXACT_LIMIT: usize = 4096;

/// Explicit configuration for Friends-of-Friends (FoF) halo identification.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FofParams {
    /// Dimensionless linking-length parameter `b` (`l_link = b · L / N_act^{1/3}`
    /// in `ComovingPeriodic` mode unless `explicit_linking_length_m` is set).
    pub linking_length_b: f64,
    /// Optional explicit linking length in meters (comoving `m` in periodic mode,
    /// proper `m` in isolated mode). **Required** for `IsolatedCartesian`
    /// snapshots, which have no box-mean inter-particle separation.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub explicit_linking_length_m: Option<f64>,
    /// Minimum number of linked particles `N_min ≥ 2` required to retain a group.
    pub min_particles: usize,
    /// Minimum total group mass `M_min ≥ 0` in `kg` required to retain a group.
    #[serde(default)]
    pub min_mass_kg: f64,
    /// Spherical overdensity `Δ_c > 0` relative to `ρ_crit(a)` used solely for
    /// the virial-radius proxy `R_{Δc} = (3 M / (4 π Δ_c ρ_crit(a)))^{1/3}`.
    pub virial_overdensity: f64,
    /// Non-negative Plummer softening length `ε` in meters (comoving `m` in
    /// periodic mode, proper `m` in isolated mode) applied inside the pairwise
    /// gravitational binding potential `U`.
    #[serde(default)]
    pub softening_m: f64,
    /// If `true`, drop groups where `is_bound != Some(true)` (`K + U >= 0` or
    /// binding evaluation skipped). Default `false` keeps all groups meeting
    /// `(b, N_min, M_min)` with an explicit `is_bound` field.
    #[serde(default)]
    pub bound_only: bool,
    /// If `true`, store sorted `member_ids` inside every [`HaloRecord`].
    #[serde(default = "default_true")]
    pub include_member_ids: bool,
    /// Maximum group size for exact `O(k²)` self-potential evaluation.
    #[serde(default = "default_binding_limit")]
    pub binding_exact_limit: usize,
}

const fn default_true() -> bool {
    true
}

const fn default_binding_limit() -> usize {
    DEFAULT_BINDING_EXACT_LIMIT
}

impl Default for FofParams {
    fn default() -> Self {
        Self {
            linking_length_b: DEFAULT_FOF_LINKING_LENGTH_B,
            explicit_linking_length_m: None,
            min_particles: DEFAULT_FOF_MIN_PARTICLES,
            min_mass_kg: 0.0,
            virial_overdensity: DEFAULT_VIRIAL_OVERDENSITY,
            softening_m: 0.0,
            bound_only: false,
            include_member_ids: true,
            binding_exact_limit: DEFAULT_BINDING_EXACT_LIMIT,
        }
    }
}

impl FofParams {
    /// Validates all parameter bounds and domain constraints.
    pub fn validate(&self) -> Result<(), StructureError> {
        if !self.linking_length_b.is_finite()
            || self.linking_length_b <= 0.0
            || self.linking_length_b >= 10.0
        {
            return Err(StructureError::InvalidParameters(format!(
                "linking_length_b must be finite and in (0, 10), got {}",
                self.linking_length_b
            )));
        }
        if let Some(l) = self.explicit_linking_length_m {
            if !l.is_finite() || l <= 0.0 {
                return Err(StructureError::InvalidParameters(format!(
                    "explicit_linking_length_m must be finite and > 0, got {l}"
                )));
            }
        }
        if self.min_particles < 2 {
            return Err(StructureError::InvalidParameters(format!(
                "min_particles must be >= 2, got {}",
                self.min_particles
            )));
        }
        if !self.min_mass_kg.is_finite() || self.min_mass_kg < 0.0 {
            return Err(StructureError::InvalidParameters(format!(
                "min_mass_kg must be finite and >= 0, got {}",
                self.min_mass_kg
            )));
        }
        if !self.virial_overdensity.is_finite() || self.virial_overdensity <= 0.0 {
            return Err(StructureError::InvalidParameters(format!(
                "virial_overdensity must be finite and > 0, got {}",
                self.virial_overdensity
            )));
        }
        if !self.softening_m.is_finite() || self.softening_m < 0.0 {
            return Err(StructureError::InvalidParameters(format!(
                "softening_m must be finite and >= 0, got {}",
                self.softening_m
            )));
        }
        Ok(())
    }
}

/// Summary metrics for one detected Friends-of-Friends group/halo.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HaloRecord {
    /// Deterministic `0`-based catalog identifier assigned after sorting by
    /// `(mass_kg desc, particle_count desc, min_particle_id asc)`.
    pub id: HaloId,
    /// Number of linked massive particles in this FoF group.
    pub particle_count: usize,
    /// Smallest [`ParticleId`] among group members (unique tie-breaker).
    pub min_particle_id: ParticleId,
    /// Total FoF group mass `M = Σ m_i` in `kg`.
    pub mass_kg: f64,
    /// Mass-weighted center of mass in meters (comoving `m` wrapped into `[0, L)³`
    /// in periodic mode; proper Cartesian `m` in isolated mode).
    pub center_of_mass_m: Vec3,
    /// Mass-weighted bulk peculiar velocity `v_cm` in physical `m s⁻¹`
    /// (converted from `p = a v_pec` when the snapshot uses `canonical_comoving`).
    pub bulk_peculiar_velocity_m_s: Vec3,
    /// Mass-weighted 3D peculiar velocity dispersion `σ_v,3D` in `m s⁻¹`.
    pub velocity_dispersion_3d_m_s: f64,
    /// Isotropic 1D peculiar velocity dispersion `σ_v,3D / √3` in `m s⁻¹`.
    pub velocity_dispersion_1d_m_s: f64,
    /// Mass-weighted half-mass radius relative to `center_of_mass_m` in meters
    /// (comoving `m` in periodic mode, proper `m` in isolated mode).
    pub half_mass_radius_m: f64,
    /// Maximum unwrapped member distance from `center_of_mass_m` in meters
    /// (comoving `m` in periodic mode, proper `m` in isolated mode).
    pub max_radius_m: f64,
    /// Spherical-overdensity **proxy** radius `R_{Δc,proper} = (3 M / (4 π Δ_c ρ_crit(a)))^{1/3}`
    /// in proper meters (`None` in isolated mode where no cosmological `ρ_crit(a)` applies,
    /// or when `H(a) == 0`). Computed from total FoF mass `M`, not a re-centered SO fit.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub virial_radius_proxy_proper_m: Option<f64>,
    /// Comoving virial-radius proxy `R_{Δc,proper} / a` in meters (`None` if proper proxy is `None`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub virial_radius_proxy_comoving_m: Option<f64>,
    /// Internal kinetic energy `K = ½ Σ m_i |(v_pec,i - v_cm) + H(a) r_phys,i|²` in joules
    /// (with `H(a) = 0` in isolated mode).
    pub kinetic_energy_j: f64,
    /// Isolated Plummer-softened pairwise self-potential energy
    /// `U = -G Σ_{i<j} m_i m_j / √(r_phys,ij² + ε_phys²)` in joules (`None` when
    /// `particle_count > binding_exact_limit`). Excludes external tidal fields.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub potential_energy_j: Option<f64>,
    /// Total isolated internal energy `E = K + U` in joules (`None` if `U` is `None`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub total_energy_j: Option<f64>,
    /// Virial ratio `2 K / |U|` (`None` if `U` is `None` or `|U| == 0`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub virial_ratio: Option<f64>,
    /// `Some(true)` iff `K + U < 0` (gravitationally bound under the isolated
    /// self-potential + Hubble-flow criterion), `Some(false)` if `K + U >= 0`,
    /// `None` if `particle_count > binding_exact_limit`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub is_bound: Option<bool>,
    /// `true` if a periodic group spanned `≥ 0.5 L` along any unwrapped axis
    /// (indicating a percolating filament or torus-wrapping structure).
    pub wraps_box: bool,
    /// Sorted member [`ParticleId`]s (present iff `FofParams::include_member_ids == true`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub member_ids: Option<Vec<ParticleId>>,
}

/// Unsealed, hashable halo catalog body.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HaloCatalogPayloadV1 {
    /// Universe name copied from the source snapshot metadata.
    pub universe_name: String,
    /// Originating configuration SHA-256 digest from the source snapshot.
    pub config_sha256: String,
    /// Source snapshot payload SHA-256 digest (`""` only if constructed without a sealed snapshot).
    pub snapshot_payload_sha256: String,
    /// Source snapshot discrete step counter.
    pub step: u64,
    /// Source snapshot scale factor `a`.
    pub scale_factor: f64,
    /// Source snapshot redshift `z = 1/a - 1` (present in periodic comoving mode).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub redshift: Option<f64>,
    /// Source snapshot cosmic time in seconds (if defined).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cosmic_time_s: Option<f64>,
    /// Coordinate frame of the source snapshot.
    pub coordinate_frame: CoordinateFrame,
    /// Comoving box size `L` in meters (`Some` for periodic mode).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub box_size_m: Option<f64>,
    /// Model-fidelity classification ([`ModelKind::EmpiricalFit`] for the
    /// Davis et al. 1985 FoF linking criterion and spherical-overdensity
    /// virial-radius proxy applied to dynamical N-body particle snapshots).
    pub model_kind: ModelKind,
    /// Exact FoF configuration used to produce this catalog.
    pub params: FofParams,
    /// Total particles in the source snapshot.
    pub total_particles: usize,
    /// Active massive (non-test) particles fed to the FoF linker.
    pub active_particles: usize,
    /// Mean inter-particle separation `L / N_act^{1/3}` in meters (`None` in isolated mode).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_interparticle_sep_m: Option<f64>,
    /// Actual linking length `l_link` used in meters.
    pub linking_length_m: f64,
    /// Number of candidate FoF groups matching `(b, N_min, M_min)` before `bound_only` filtering.
    pub total_fof_groups_before_bound_filter: usize,
    /// Number of retained halos with `is_bound == Some(true)`.
    pub bound_halo_count: usize,
    /// Number of retained halos with `is_bound == None` (exceeded `binding_exact_limit`).
    pub unassessed_binding_count: usize,
    /// Fraction of total active mass residing inside retained halos (`0.0` if no halos).
    pub mass_fraction_in_halos: f64,
    /// Deterministically ordered halo records.
    pub halos: Vec<HaloRecord>,
}

/// SHA-256-sealed halo catalog envelope (`format_version = 1`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HaloCatalogV1 {
    /// Format version tag (currently [`HALO_CATALOG_FORMAT_VERSION`] = `1`).
    pub format_version: u32,
    /// Software crate version that generated the catalog.
    pub software_version: String,
    /// Checksum algorithm identifier (`"sha256"`).
    pub checksum_algorithm: String,
    /// Lowercase hex SHA-256 over canonical compact JSON of `payload`.
    pub catalog_sha256: String,
    /// Sealed catalog body.
    pub payload: HaloCatalogPayloadV1,
}

/// Non-fatal percolation advisory: `Some(warning)` when any FoF group has
/// `wraps_box = true` (its unwrapped extent spans ≥ 0.5 L along some axis —
/// a percolating filament or torus-wrapping structure). Such groups bias the
/// halo mass function at the percent level (Warren et al. 2006; More et al.
/// 2011) and should be inspected before science use.
#[must_use]
pub fn percolation_advisory(catalog: &HaloCatalogV1) -> Option<String> {
    let n = catalog.payload.halos.iter().filter(|h| h.wraps_box).count();
    if n == 0 {
        None
    } else {
        Some(format!(
            "advisory: {n} FoF group(s) span >= 0.5 L of the periodic box (wraps_box = true) — \
             likely percolation; such groups bias halo statistics (mass function, clustering) \
             at the percent level"
        ))
    }
}

impl HaloCatalogV1 {
    /// Seals `payload` with its canonical compact-JSON SHA-256 digest.
    pub fn seal(payload: HaloCatalogPayloadV1) -> Result<Self, StructureError> {
        payload.params.validate()?;
        let catalog_sha256 = hash_canonical_json(&payload, "halo_catalog_v1")?;
        Ok(Self {
            format_version: HALO_CATALOG_FORMAT_VERSION,
            software_version: env!("CARGO_PKG_VERSION").to_owned(),
            checksum_algorithm: "sha256".to_owned(),
            catalog_sha256,
            payload,
        })
    }

    /// Verifies format version, checksum algorithm, SHA-256 digest, and parameters.
    pub fn validate(&self) -> Result<(), StructureError> {
        if self.format_version != HALO_CATALOG_FORMAT_VERSION {
            return Err(StructureError::UnsupportedCatalogVersion {
                found: self.format_version,
                expected: HALO_CATALOG_FORMAT_VERSION,
            });
        }
        if self.checksum_algorithm != "sha256" || !is_valid_sha256_hex(&self.catalog_sha256) {
            return Err(StructureError::InvalidData(format!(
                "invalid checksum header: alg={}, digest={}",
                self.checksum_algorithm, self.catalog_sha256
            )));
        }
        let computed = hash_canonical_json(&self.payload, "halo_catalog_v1")?;
        if computed != self.catalog_sha256 {
            return Err(StructureError::ChecksumMismatch {
                expected: self.catalog_sha256.clone(),
                computed,
            });
        }
        self.payload.params.validate()?;
        Ok(())
    }

    /// Atomically writes this catalog to `path` using `cosmogenesis-storage`'s
    /// shared atomic write helper and policy.
    pub fn save_atomic(
        &self,
        path: &Path,
        policy: WritePolicy,
        pretty: bool,
    ) -> Result<WriteOutcome, StructureError> {
        self.validate()?;
        let bytes = if pretty {
            serde_json::to_vec_pretty(self)
        } else {
            serde_json::to_vec(self)
        }
        .map_err(|e| {
            StructureError::InvalidData(format!("failed to serialize halo catalog: {e}"))
        })?;
        let backup_path = write_bytes_atomic(path, &bytes, policy)?;
        Ok(WriteOutcome {
            path: path.to_path_buf(),
            backup_path,
            bytes_written: bytes.len(),
            payload_sha256: self.catalog_sha256.clone(),
        })
    }
}

/// Reads and verifies a SHA-256-sealed [`HaloCatalogV1`] from disk.
pub fn load_halo_catalog(path: &Path) -> Result<HaloCatalogV1, StructureError> {
    let bytes = std::fs::read(path).map_err(|e| {
        StructureError::InvalidData(format!("failed to read `{}`: {e}", path.display()))
    })?;
    let cat: HaloCatalogV1 = serde_json::from_slice(&bytes).map_err(|e| {
        StructureError::InvalidData(format!("failed to parse `{}`: {e}", path.display()))
    })?;
    cat.validate()?;
    Ok(cat)
}
