//! Versioned TOML universe configuration loading, validation, and canonical
//! SHA-256 hashing.
//!
//! `schema_version = 1` supports `[universe]`, `[cosmology]`, and `[timeline]`
//! plus optional `[domain]` and `[initial_conditions]` tables (added in Phase 2
//! Slice 2B). Because the optional tables are omitted during canonical JSON
//! serialization when `None`, Phase 1 background-only configs such as
//! `configs/default_universe.toml` retain the exact same `config_sha256`.
use std::{collections::BTreeMap, fs, path::Path};

use cosmogenesis_core::{
    CoordinateFrame, InitialConditionClass, MatterKind, Redshift, ScaleFactor,
    constants::MEGAPARSEC_M,
};
use cosmogenesis_cosmology::{
    CosmologyConfig, CosmologyParams, redshift, scale_factor, validate_expansion_interval,
};
use serde::{Deserialize, Serialize};

use crate::{StorageError, VelocityConventionV1, WritePolicy, hash::hash_canonical_json};

/// Current universe configuration schema version supported by this build.
pub const CONFIG_SCHEMA_VERSION: u32 = 1;

/// Upper bound on particle count allowed by a single Stage A lattice or
/// explicit-list configuration (`64³ = 262,144`) to guard against accidental
/// out-of-memory allocations on small hosts.
pub const MAX_CONFIG_PARTICLES: usize = 64 * 64 * 64;

/// Optional `[physical_model]` configuration section (CORE_REQUIREMENTS §2).
///
/// SED-ML-inspired layering (Model / Simulation / Task): this section declares
/// *which physical law set* governs the universe, separately from the
/// simulation procedure (`[integrator]`) and the task binding (metadata). The
/// reference universe uses the compiled constant set; declaring anything else
/// is an explicit, structured refusal rather than a silent behavioral change
/// (design decision D2.2).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct PhysicalModelConfigFile {
    /// Universe kind tag. Only `"reference"` is supported by this build;
    /// any other value is refused with
    /// [`StorageError::UnsupportedUniverseKind`].
    #[serde(default = "default_universe_kind")]
    pub universe_kind: String,
    /// Named hypothetical-physics switches. Must be empty in this build; any
    /// entry is refused with
    /// [`StorageError::HypotheticalPhysicsUnsupported`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub hypothetical: Vec<String>,
    /// Explicit fundamental-constant declarations (SI). Keys must be known
    /// reference constants and values must equal the compiled reference set
    /// bit-for-bit; deviations are refused with
    /// [`StorageError::AlternativeConstantsUnsupported`].
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub constants: BTreeMap<String, f64>,
}

/// Default universe kind: the documented reference universe.
fn default_universe_kind() -> String {
    "reference".to_owned()
}

/// Canonical reference-constant table used to validate
/// [`PhysicalModelConfigFile::constants`] (CORE_REQUIREMENTS §2: constants are
/// frozen to the reference set in this build).
fn reference_constant_value(key: &str) -> Option<f64> {
    use cosmogenesis_core::constants as C;
    Some(match key {
        "G" => C::GRAVITATIONAL_CONSTANT_SI,
        "c" => C::SPEED_OF_LIGHT_M_S,
        "h" => C::PLANCK_CONSTANT_J_S,
        "k_B" => C::BOLTZMANN_CONSTANT_J_K,
        "sigma_SB" => C::STEFAN_BOLTZMANN_SI,
        "a_rad" => C::RADIATION_DENSITY_CONSTANT_SI,
        "M_sun" => C::NOMINAL_SOLAR_MASS_KG,
        "au" => C::ASTRONOMICAL_UNIT_M,
        "pc" => C::PARSEC_M,
        "yr" => C::JULIAN_YEAR_S,
        _ => return None,
    })
}

/// Validates the `[physical_model]` section, refusing any deviation from the
/// compiled reference physical model (never silently accepting it).
fn validate_physical_model(pm: &PhysicalModelConfigFile) -> Result<(), StorageError> {
    if pm.universe_kind != "reference" {
        return Err(StorageError::UnsupportedUniverseKind {
            kind: pm.universe_kind.clone(),
        });
    }
    if let Some(name) = pm.hypothetical.first() {
        return Err(StorageError::HypotheticalPhysicsUnsupported { name: name.clone() });
    }
    for (key, value) in &pm.constants {
        let reference =
            reference_constant_value(key).ok_or_else(|| StorageError::UnknownPhysicalConstant {
                constant: key.clone(),
            })?;
        if value.to_bits() != reference.to_bits() {
            return Err(StorageError::AlternativeConstantsUnsupported {
                constant: key.clone(),
                requested: *value,
                reference,
            });
        }
    }
    Ok(())
}

/// Top-level universe configuration file (schema version 1).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UniverseConfigFile {
    /// Schema version integer (must be [`CONFIG_SCHEMA_VERSION`]).
    pub schema_version: u32,
    /// Descriptive universe metadata and provenance tag.
    pub universe: UniverseMetadata,
    /// Homogeneous FLRW background cosmology specification.
    pub cosmology: CosmologyConfig,
    /// Initial and final epoch bounds for the configured evolution range.
    pub timeline: TimelineConfig,
    /// Optional spatial domain and coordinate-frame specification.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub domain: Option<DomainConfig>,
    /// Optional initial-condition generator specification (requires `domain`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_conditions: Option<InitialConditionsConfig>,
    /// Optional gravity-solver and timestep-controller configuration (`[integrator]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub integrator: Option<IntegratorConfig>,
    /// Optional checkpoint, diagnostics CSV, and event-log output defaults (`[output]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub output: Option<OutputConfig>,
    /// Optional physical-law-set declaration (`[physical_model]`, CORE_REQUIREMENTS §2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub physical_model: Option<PhysicalModelConfigFile>,
    /// Optional explicit multi-rate universe-evolution model declaration
    /// (`[universe_evolution]`, CORE_REQUIREMENTS §2 / §3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub universe_evolution: Option<UniverseEvolutionConfig>,
}

/// Explicit multi-rate universe-evolution model declaration (`[universe_evolution]`).
///
/// Every field is required: scientifically important parameters are never
/// buried in defaults, and the model identity strings are explicit
/// (CORE_REQUIREMENTS §2 "consistent, shared model identity").
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UniverseEvolutionConfig {
    /// Structure-formation model identity (only
    /// [`UniverseEvolutionConfig::STRUCTURE_MODEL_MONTE_CARLO_EPS`] is
    /// implemented; anything else is refused).
    pub structure_model: String,
    /// Galaxy-evolution model identity (only
    /// [`UniverseEvolutionConfig::GALAXY_MODEL_SEMI_ANALYTIC`]).
    pub galaxy_model: String,
    /// Planetary-formation model identity (only
    /// [`UniverseEvolutionConfig::PLANETARY_MODEL_CORE_ACCRETION`]).
    pub planetary_model: String,
    /// Number of Monte Carlo host halos (merger tree + galaxy each), `>= 1`.
    pub n_hosts: u64,
    /// Base deterministic seed; host `i` seeds with `base_seed + i`.
    pub base_seed: u64,
    /// Structure-operator synchronization cadence in steps (`>= 1`).
    pub structure_interval: u64,
    /// Galaxy-operator synchronization cadence in steps (`>= 1`).
    pub galaxy_interval: u64,
    /// Planetary-operator synchronization cadence in steps (`>= 1`).
    pub planets_interval: u64,
    /// Halo mass threshold for the collapse-epoch observable (solar masses, `> 0`).
    pub halo_mass_threshold_msun: f64,
    /// Merger-tree root host mass (solar masses, `> 0`).
    pub host_mass_msun: f64,
    /// Merger-tree end redshift (`>= 0`).
    pub end_redshift: f64,
    /// Progenitor mass resolution (solar masses, `> 0`, `<= host_mass_msun`).
    pub mass_resolution_msun: f64,
    /// Smooth-accretion fraction per step, in `[0, 1)`.
    pub smooth_accretion_frac: f64,
    /// Collapse-threshold step `Delta omega` (`> 0`).
    pub delta_omega: f64,
}

impl UniverseEvolutionConfig {
    /// The only implemented structure-formation model (Monte Carlo
    /// EPS-style merger trees — provenance class "model-derived", never
    /// linked to live particle halos).
    pub const STRUCTURE_MODEL_MONTE_CARLO_EPS: &'static str = "monte_carlo_eps_merger_tree";
    /// The only implemented galaxy-evolution model (semi-analytic
    /// single-zone enrichment — provenance class "model-derived").
    pub const GALAXY_MODEL_SEMI_ANALYTIC: &'static str = "semi_analytic_single_zone";
    /// The only implemented planetary-formation model (core-accretion
    /// Monte Carlo scaled Minimum-Mass Solar Nebula — provenance class
    /// "estimated").
    pub const PLANETARY_MODEL_CORE_ACCRETION: &'static str = "core_accretion_mmsn";

    /// Validates model identity strings and parameter ranges.
    ///
    /// # Errors
    ///
    /// [`StorageError::InvalidUniverseEvolution`] on unknown models or
    /// out-of-range parameters.
    pub fn validate(&self) -> Result<(), StorageError> {
        let bad = |m: String| Err(StorageError::InvalidUniverseEvolution(m));
        if self.structure_model != Self::STRUCTURE_MODEL_MONTE_CARLO_EPS {
            return bad(format!(
                "unknown structure_model `{}` (supported: {})",
                self.structure_model,
                Self::STRUCTURE_MODEL_MONTE_CARLO_EPS
            ));
        }
        if self.galaxy_model != Self::GALAXY_MODEL_SEMI_ANALYTIC {
            return bad(format!(
                "unknown galaxy_model `{}` (supported: {})",
                self.galaxy_model,
                Self::GALAXY_MODEL_SEMI_ANALYTIC
            ));
        }
        if self.planetary_model != Self::PLANETARY_MODEL_CORE_ACCRETION {
            return bad(format!(
                "unknown planetary_model `{}` (supported: {})",
                self.planetary_model,
                Self::PLANETARY_MODEL_CORE_ACCRETION
            ));
        }
        if self.n_hosts == 0 || self.n_hosts > 4096 {
            return bad(format!(
                "n_hosts must be in [1, 4096], got {}",
                self.n_hosts
            ));
        }
        for (name, v) in [
            ("structure_interval", self.structure_interval),
            ("galaxy_interval", self.galaxy_interval),
            ("planets_interval", self.planets_interval),
        ] {
            if v == 0 {
                return bad(format!("{name} must be >= 1 step"));
            }
        }
        for (name, v) in [
            ("halo_mass_threshold_msun", self.halo_mass_threshold_msun),
            ("host_mass_msun", self.host_mass_msun),
            ("mass_resolution_msun", self.mass_resolution_msun),
            ("delta_omega", self.delta_omega),
        ] {
            if !v.is_finite() || v <= 0.0 {
                return bad(format!("{name} must be finite and > 0, got {v}"));
            }
        }
        if self.mass_resolution_msun > self.host_mass_msun {
            return bad(format!(
                "mass_resolution_msun ({}) must be <= host_mass_msun ({})",
                self.mass_resolution_msun, self.host_mass_msun
            ));
        }
        if !self.end_redshift.is_finite() || self.end_redshift < 0.0 {
            return bad(format!(
                "end_redshift must be finite and >= 0, got {}",
                self.end_redshift
            ));
        }
        if !self.smooth_accretion_frac.is_finite()
            || self.smooth_accretion_frac < 0.0
            || self.smooth_accretion_frac >= 1.0
        {
            return bad(format!(
                "smooth_accretion_frac must be in [0, 1), got {}",
                self.smooth_accretion_frac
            ));
        }
        Ok(())
    }
}

/// Metadata describing a universe configuration.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UniverseMetadata {
    /// Short identifier for the configuration (must not be empty/whitespace).
    pub name: String,
    /// Provenance classification (e.g., `demonstration`, `analytic_benchmark`).
    pub initial_condition_class: InitialConditionClass,
    /// Optional human-readable description or literature citation.
    pub description: Option<String>,
}

/// Initial and final epochs of the configured cosmological timeline.
///
/// Each endpoint must specify **either** a redshift **or** a scale factor,
/// never both and never neither.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TimelineConfig {
    /// Starting redshift `z_init > -1`.
    pub initial_redshift: Option<f64>,
    /// Starting scale factor `a_init > 0`.
    pub initial_scale_factor: Option<f64>,
    /// Ending redshift `z_final > -1`.
    pub final_redshift: Option<f64>,
    /// Ending scale factor `a_final > 0`.
    pub final_scale_factor: Option<f64>,
}

/// Spatial domain and velocity-convention configuration (`[domain]`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DomainConfig {
    /// Spatial coordinate convention (`comoving_periodic` or `isolated_cartesian`).
    pub coordinate_frame: CoordinateFrame,
    /// Periodic cubic box side length in comoving megaparsecs (`Mpc`, `> 0`).
    /// Required for `comoving_periodic`; forbidden for `isolated_cartesian`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub box_size_mpc: Option<f64>,
    /// Optional velocity convention override stored in snapshots.
    /// Defaults to `canonical_comoving` for `comoving_periodic` and `proper`
    /// for `isolated_cartesian`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub velocity_convention: Option<VelocityConventionV1>,
}

/// Validated spatial domain specification with box size converted to SI meters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ValidatedDomainConfig {
    /// Spatial coordinate convention.
    pub coordinate_frame: CoordinateFrame,
    /// Periodic cubic box side length in comoving meters (`Some` iff periodic).
    pub box_size_m: Option<f64>,
    /// Resolved velocity convention compatible with `coordinate_frame`.
    pub velocity_convention: VelocityConventionV1,
}

/// Cartesian coordinate axis selector for 1D analytic perturbations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Axis {
    /// First Cartesian axis (`x`, index `0`).
    #[default]
    X,
    /// Second Cartesian axis (`y`, index `1`).
    Y,
    /// Third Cartesian axis (`z`, index `2`).
    Z,
}

impl Axis {
    /// Returns the zero-based array index (`0`, `1`, or `2`).
    #[inline]
    #[must_use]
    pub const fn index(self) -> usize {
        match self {
            Self::X => 0,
            Self::Y => 1,
            Self::Z => 2,
        }
    }
}

/// Mass unit for [`InitialConditionsConfig::ExplicitParticles`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MassUnit {
    /// SI kilograms (`kg`).
    #[default]
    Kg,
    /// IAU 2015 nominal solar mass `M_☉ = (GM)_☉^N / G`.
    SolarMass,
}

/// Length unit for [`InitialConditionsConfig::ExplicitParticles`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LengthUnit {
    /// SI meters (`m`).
    #[default]
    M,
    /// IAU 2012 exact astronomical unit (`149,597,870,700 m`).
    Au,
    /// Kiloparsec (`10³ pc`).
    Kpc,
    /// Megaparsec (`10⁶ pc`).
    Mpc,
}

/// Velocity unit for [`InitialConditionsConfig::ExplicitParticles`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum VelocityUnit {
    /// SI meters per second (`m s⁻¹`).
    #[default]
    MS,
    /// Kilometers per second (`10³ m s⁻¹`).
    KmS,
}

/// Single particle entry for [`InitialConditionsConfig::ExplicitParticles`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ExplicitParticleSpec {
    /// Optional explicit identifier (defaults to sequential `0..N` when omitted
    /// across all entries; when specified, IDs must be strictly increasing).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub id: Option<u64>,
    /// Particle mass in the enclosing [`MassUnit`].
    pub mass: f64,
    /// 3D position in the enclosing [`LengthUnit`].
    pub position: [f64; 3],
    /// 3D velocity (or specific canonical momentum) in the enclosing [`VelocityUnit`].
    pub velocity: [f64; 3],
    /// Physical component classification (default `combined_matter`).
    #[serde(default = "default_matter_kind")]
    pub kind: MatterKind,
}

fn default_mode_number() -> u32 {
    1
}

const fn default_matter_kind() -> MatterKind {
    MatterKind::CombinedMatter
}

fn is_zero_f64(v: &f64) -> bool {
    *v == 0.0
}

fn is_zero_u64(v: &u64) -> bool {
    *v == 0
}

fn is_one_u32(v: &u32) -> bool {
    *v == 1
}

/// Initial-condition generator specification (`[initial_conditions]`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum InitialConditionsConfig {
    /// **Stage A (`Demonstration`):** Uniform `n_side³` cell-centered cubic
    /// lattice in `[0, L)³` with seeded Gaussian displacements (and optional
    /// deterministic 1D sinusoidal mode), zero-mean centered and wrapped into
    /// `[0, L)³`. Total mass equals `Ω_m ρ_crit,0 L³`.
    ///
    /// **Not** a calibrated ΛCDM power-spectrum realization.
    UniformLatticePerturbed {
        /// Particles per cubic box edge (`>= 1`, `n_side³ <= MAX_CONFIG_PARTICLES`).
        n_side: u32,
        /// Explicit 64-bit RNG seed (required; no OS entropy is ever used).
        seed: u64,
        /// Optional ChaCha20 64-bit stream ID (default `0`).
        #[serde(default, skip_serializing_if = "is_zero_u64")]
        stream: u64,
        /// 1D Gaussian RMS displacement per axis in units of mean grid spacing
        /// `Δq = L / n_side` (`>= 0`).
        displacement_sigma_grid: f64,
        /// Optional 1D Gaussian peculiar velocity dispersion per axis in
        /// `km s⁻¹` (`>= 0`, default `0.0`), zero-mean centered.
        #[serde(default, skip_serializing_if = "is_zero_f64")]
        velocity_sigma_km_s: f64,
        /// Optional 1D sinusoidal displacement amplitude along the `x`-axis in
        /// units of mean grid spacing `Δq = L / n_side` (`>= 0`, default `0.0`).
        #[serde(default, skip_serializing_if = "is_zero_f64")]
        sinusoid_amplitude_grid: f64,
        /// Integer wavenumber `m >= 1` for the sinusoidal mode `k = 2π m / L`
        /// (default `1`).
        #[serde(default = "default_mode_number", skip_serializing_if = "is_one_u32")]
        sinusoid_mode: u32,
        /// Matter kind tag assigned to all particles (must not be `test_particle`).
        #[serde(default = "default_matter_kind")]
        matter_kind: MatterKind,
    },

    /// **`AnalyticBenchmark`:** 1D Zel'dovich pancake plane wave
    /// (Zel'dovich 1970, *A&A* 5, 84) on an `n_side³` cell-centered cubic
    /// lattice: `x(q, a) = q + (1/k)(a / a_cross) sin(k q)` with
    /// `k = 2π mode / L`. Requires an Einstein–de Sitter cosmology (`Ω_m = 1`,
    /// where `D(a) = a` is exact) and `a_init < a_cross`.
    #[serde(rename = "zeldovich_pancake_1d")]
    ZeldovichPancake1D {
        /// Particles per cubic box edge (`>= 2 * mode + 1` to avoid aliasing).
        n_side: u32,
        /// Optional explicit seed recorded in the snapshot RNG state (default `0`;
        /// the pancake field itself is purely analytic and draws zero numbers).
        #[serde(default, skip_serializing_if = "is_zero_u64")]
        seed: u64,
        /// Shell-crossing redshift `z_cross` (mutually exclusive with `crossing_scale_factor`).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        crossing_redshift: Option<f64>,
        /// Shell-crossing scale factor `a_cross > a_init` (mutually exclusive with `crossing_redshift`).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        crossing_scale_factor: Option<f64>,
        /// Integer wavenumber `m >= 1` (`k = 2π m / L`, default `1`).
        #[serde(default = "default_mode_number", skip_serializing_if = "is_one_u32")]
        mode: u32,
        /// Wave-vector axis (`x`, `y`, or `z`, default `x`).
        #[serde(default)]
        axis: Axis,
        /// Matter kind tag assigned to all particles (must not be `test_particle`).
        #[serde(default = "default_matter_kind")]
        matter_kind: MatterKind,
    },

    /// **`AnalyticBenchmark` / `Demonstration`:** Explicit particle list for
    /// small-`N` verification setups (e.g., two-body Kepler orbits).
    ExplicitParticles {
        /// Optional explicit seed recorded in the snapshot RNG state (default `0`).
        #[serde(default, skip_serializing_if = "is_zero_u64")]
        seed: u64,
        /// Unit for particle `mass` entries (default `kg`).
        #[serde(default)]
        mass_unit: MassUnit,
        /// Unit for particle `position` entries (default `m`).
        #[serde(default)]
        length_unit: LengthUnit,
        /// Unit for particle `velocity` entries (default `m_s`).
        #[serde(default)]
        velocity_unit: VelocityUnit,
        /// Ordered particle specifications (`<= MAX_CONFIG_PARTICLES`).
        particles: Vec<ExplicitParticleSpec>,
    },

    /// **Stage B (`PhysicallyMotivated`):** 3D Gaussian random field with the
    /// Eisenstein & Hu (1998) baryonic/CDM linear matter transfer function,
    /// `σ_8` normalization, general-FLRW linear growth `D(a)` & `f(a)`, and
    /// first-order 3D Zel'dovich displacements/velocities on a cell-centered
    /// `n_side³` periodic cubic lattice.
    ///
    /// Requires `initial_condition_class = "physically_motivated"`, a
    /// `comoving_periodic` domain, and explicit `omega_b` and `t_cmb_0_k` in
    /// `[cosmology]`.
    #[serde(rename = "gaussian_zeldovich_3d")]
    GaussianZeldovich3D {
        /// Particles per cubic box edge (even integer `>= 8`, `n_side³ <= MAX_CONFIG_PARTICLES`).
        n_side: u32,
        /// Explicit 64-bit RNG seed (required; no OS entropy is ever used).
        seed: u64,
        /// Optional ChaCha20 64-bit stream ID (default `0`).
        #[serde(default, skip_serializing_if = "is_zero_u64")]
        stream: u64,
        /// Primordial scalar spectral index `n_s` (e.g. `0.9649`, in `[-2, 4]`).
        n_s: f64,
        /// Linear matter RMS fluctuation `σ_8` in `8 h⁻¹ Mpc` top-hat spheres at `z = 0` (`> 0`).
        sigma_8: f64,
        /// Optional toggle to use the smooth Eisenstein & Hu (1998) no-wiggle transfer
        /// fit instead of the full BAO-oscillation transfer function (default `false`).
        #[serde(default, skip_serializing_if = "is_false")]
        no_wiggle: bool,
        /// Matter kind tag assigned to all particles (must not be `test_particle`).
        #[serde(default = "default_matter_kind")]
        matter_kind: MatterKind,
        /// Optional mode-keyed Fourier phases (Stage D Part III §8): when
        /// `true`, each Fourier mode's Gaussian draw is keyed on its
        /// wavevector so different `n_side` grids share amplitudes and
        /// phases for every common mode (the statistical model is
        /// unchanged). Default `false` = historical sequential scheme.
        #[serde(default, skip_serializing_if = "is_false")]
        phase_matched_rng: bool,
    },
}

const fn default_eta() -> f64 {
    0.025
}

fn is_default_eta(v: &f64) -> bool {
    *v == default_eta()
}

const fn default_true() -> bool {
    true
}

fn is_true(v: &bool) -> bool {
    *v
}

fn is_false(v: &bool) -> bool {
    !*v
}

/// Unit used to interpret [`IntegratorConfig::softening`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SofteningUnit {
    /// SI meters (`m`).
    #[default]
    M,
    /// IAU 2012 exact astronomical units (`au`).
    Au,
    /// Kiloparsecs (`kpc`).
    Kpc,
    /// Megaparsecs (`Mpc`).
    Mpc,
    /// Fraction of mean inter-particle spacing `Δq = L / N^{1/3}` (comoving only).
    GridSpacing,
    /// Fraction of periodic box side length `L` (comoving only, `< 0.5`).
    BoxFraction,
}

/// Unit used to interpret [`IntegratorConfig`] time-step bounds (`dt`, `min_dt`, `max_dt`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TimeUnit {
    /// SI seconds (`s`).
    #[default]
    S,
    /// SI days (`86,400 s`).
    Day,
    /// Julian years (`365.25 d`).
    Yr,
    /// Megayears (`10⁶ yr`).
    Myr,
    /// Gigayears (`10⁹ yr`).
    Gyr,
}

impl TimeUnit {
    /// Converts a duration in this unit to SI seconds.
    #[inline]
    #[must_use]
    pub fn to_seconds(self, value: f64) -> f64 {
        use cosmogenesis_core::constants::{GYR_S, JULIAN_DAY_S, JULIAN_YEAR_S, MYR_S};
        match self {
            Self::S => value,
            Self::Day => value * JULIAN_DAY_S,
            Self::Yr => value * JULIAN_YEAR_S,
            Self::Myr => value * MYR_S,
            Self::Gyr => value * GYR_S,
        }
    }
}

/// Timestepping strategy configured under `[integrator]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TimestepModeConfig {
    /// Constant logarithmic scale-factor increment `Δln a > 0` (comoving only; symplectic).
    FixedDlnA,
    /// Constant proper/cosmic time step `Δt > 0` (isolated or comoving; symplectic).
    FixedDt,
    /// Adaptive acceleration/CFL limiter `Δt_acc = √(2 η ε / a_max)` clamped
    /// to `[min_dt, max_dt]` and optional `[min_dln_a, max_dln_a]`
    /// (**not** strictly symplectic).
    AdaptiveCfl,
}

/// Selected periodic comoving gravity solver (`comoving_periodic` only).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GravitySolverConfig {
    /// Direct `O(N²)` real-space + factored reciprocal Ewald summation (reference; opt in explicitly).
    #[default]
    Ewald,
    /// Pure 3D FFT Cloud-in-Cell Particle-Mesh solver (`O(N + N_g³ log N_g)`).
    Pm,
    /// Hybrid P³M (Gaussian-filtered TSC-deconvolved PM + linked-cell PP).
    Pppm,
}

/// Potential-gradient discretization for `pm` and `pppm` solvers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PmGradientConfig {
    /// Spectral `-(2π i h_a)` differentiation with Nyquist zeroed.
    #[default]
    Spectral,
    /// 4th-order central finite difference on the real-space potential grid.
    FourthOrderFd,
}

/// Named accuracy preset for Ewald periodic summation (`comoving_periodic` only).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EwaldPresetConfig {
    /// Balanced production preset (`α = 3.2, r_cut = 1.45, k_cut = 5.5`).
    #[default]
    Standard,
    /// High-precision validation preset (`α = 3.5, r_cut = 1.85, k_cut = 7.0`).
    HighPrecision,
}

/// Optional `[integrator]` section for `schema_version = 1`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IntegratorConfig {
    /// Timestepping strategy (`fixed_dln_a`, `fixed_dt`, or `adaptive_cfl`).
    pub timestep_mode: TimestepModeConfig,
    /// Plummer softening length `ε` in [`Self::softening_unit`].
    /// Must be strictly `> 0` unless `allow_zero_softening = true` on an
    /// `analytic_benchmark` configuration.
    pub softening: f64,
    /// Unit for [`Self::softening`] (default `m`).
    #[serde(default)]
    pub softening_unit: SofteningUnit,
    /// Explicit opt-in allowing `softening = 0.0` (only permitted when
    /// `universe.initial_condition_class = "analytic_benchmark"`).
    #[serde(default, skip_serializing_if = "is_false")]
    pub allow_zero_softening: bool,
    /// Fixed logarithmic scale-factor step `Δln a > 0` (required for `fixed_dln_a`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dln_a: Option<f64>,
    /// Fixed time step `Δt > 0` in [`Self::time_unit`] (required for `fixed_dt`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dt: Option<f64>,
    /// Unit for `dt`, `min_dt`, and `max_dt` (default `s`).
    #[serde(default)]
    pub time_unit: TimeUnit,
    /// Dimensionless acceleration accuracy parameter `η` for `adaptive_cfl`
    /// (`Δt_acc = √(2 η ε / a_max)`, default `0.025`).
    #[serde(default = "default_eta", skip_serializing_if = "is_default_eta")]
    pub eta: f64,
    /// Lower time-step bound in [`Self::time_unit`] (required for `adaptive_cfl`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_dt: Option<f64>,
    /// Upper time-step bound in [`Self::time_unit`] (required for `adaptive_cfl`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_dt: Option<f64>,
    /// Optional lower `Δln a` bound for comoving `adaptive_cfl`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_dln_a: Option<f64>,
    /// Optional upper `Δln a` cap for comoving `adaptive_cfl` (default `0.05`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_dln_a: Option<f64>,
    /// If `true`, return an error instead of clamping when the adaptive
    /// step falls strictly below `min_dt` (default `false`).
    #[serde(default, skip_serializing_if = "is_false")]
    pub error_on_min_dt: bool,
    /// Optional safety cap on steps executed per `run` invocation (`>= 1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_steps: Option<u64>,
    /// Named Ewald preset (comoving only; mutually exclusive with explicit
    /// `ewald_alpha` / `ewald_r_cut` / `ewald_k_cut`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ewald_preset: Option<EwaldPresetConfig>,
    /// Explicit dimensionless Ewald splitting parameter `α ∈ (0, 20]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ewald_alpha: Option<f64>,
    /// Explicit dimensionless Ewald real-space cutoff `r_cut ∈ [0.9, 10]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ewald_r_cut: Option<f64>,
    /// Explicit dimensionless Ewald reciprocal cutoff `k_cut ∈ [1, 32]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ewald_k_cut: Option<f64>,
    /// Periodic comoving gravity solver backend (`ewald`, `pm`, or `pppm`).
    /// Required for comoving-periodic configs. Omitted only for non-comoving domains.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gravity_solver: Option<GravitySolverConfig>,
    /// Mesh cells per side for `pm` / `pppm` (even integer in `8..=256`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pm_grid: Option<usize>,
    /// Potential-gradient discretization for `pm` / `pppm` (`spectral` or `fourth_order_fd`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pm_gradient: Option<PmGradientConfig>,
    /// Optional Gaussian smoothing length in grid cells for pure `pm` (`[0, 16]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pm_smoothing_cells: Option<f64>,
    /// Optional `sinc⁻⁴` CIC deconvolution toggle for pure `pm`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pm_deconvolve_cic: Option<bool>,
    /// Optional Gaussian force-split scale `r_s / h` for `pppm` (`[0.75, 4.0]`, default `1.25`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pppm_split_cells: Option<f64>,
    /// Optional short-range cutoff multiple `r_cut / r_s` for `pppm` (`[3.0, 8.0]`, default `4.5`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pppm_cutoff_factor: Option<f64>,
}

/// Serializable write-policy setting for `[output]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OutputWritePolicy {
    /// Fail if the destination file already exists (default).
    #[default]
    CreateNew,
    /// Atomically copy any existing file to `<path>.bak` before replacing.
    OverwriteWithBackup,
    /// Atomically replace any existing file without keeping a `.bak` copy.
    Overwrite,
}

impl From<OutputWritePolicy> for WritePolicy {
    fn from(value: OutputWritePolicy) -> Self {
        match value {
            OutputWritePolicy::CreateNew => Self::CreateNew,
            OutputWritePolicy::OverwriteWithBackup => Self::OverwriteWithBackup,
            OutputWritePolicy::Overwrite => Self::Overwrite,
        }
    }
}

/// Optional `[output]` section for `schema_version = 1`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OutputConfig {
    /// Optional periodic checkpoint interval in steps (`>= 1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub checkpoint_every_steps: Option<u64>,
    /// Diagnostics sampling interval in steps (`>= 1`, default `1`).
    #[serde(default = "default_one_u64", skip_serializing_if = "is_one_u64")]
    pub diagnostics_every_steps: u64,
    /// Emit pretty-printed JSON snapshots (default `true`).
    #[serde(default = "default_true", skip_serializing_if = "is_true")]
    pub pretty_snapshots: bool,
    /// Default overwrite policy for output files (default `create_new`).
    #[serde(default)]
    pub write_policy: OutputWritePolicy,
    /// Optional default diagnostics CSV output path.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diagnostics_csv: Option<String>,
    /// Optional default chronological event-log JSON output path.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub events_json: Option<String>,
}

const fn default_one_u64() -> u64 {
    1
}

fn is_one_u64(v: &u64) -> bool {
    *v == 1
}

/// Validated configuration ready for inspection, hashing, or downstream runs.
#[derive(Debug, Clone)]
pub struct ValidatedUniverseConfig {
    /// Canonicalized (zero-normalized) parsed source configuration.
    pub source_config: UniverseConfigFile,
    /// Lowercase hex SHA-256 of `source_config`'s compact canonical JSON
    /// encoding (invariant to TOML comments, whitespace, and line endings).
    pub config_sha256: String,
    /// Metadata block.
    pub metadata: UniverseMetadata,
    /// Validated FLRW background parameters.
    pub cosmology: CosmologyParams,
    /// Validated initial scale factor `a_init`.
    pub a_init: ScaleFactor,
    /// Validated initial redshift `z_init`.
    pub z_init: Redshift,
    /// Validated final scale factor `a_final` (`>= a_init`).
    pub a_final: ScaleFactor,
    /// Validated final redshift `z_final`.
    pub z_final: Redshift,
    /// Optional validated spatial domain specification.
    pub domain: Option<ValidatedDomainConfig>,
    /// Optional validated (zero-normalized) initial-conditions specification.
    pub initial_conditions: Option<InitialConditionsConfig>,
    /// Optional validated (zero-normalized) integrator specification.
    pub integrator: Option<IntegratorConfig>,
    /// Optional validated output defaults.
    pub output: Option<OutputConfig>,
    /// Optional validated physical-model declaration (§2 of CORE_REQUIREMENTS).
    pub physical_model: Option<PhysicalModelConfigFile>,
    /// Optional validated universe-evolution model declaration.
    pub universe_evolution: Option<UniverseEvolutionConfig>,
}

/// Reads, parses, and strictly validates a TOML universe configuration file.
pub fn load_and_validate_config(path: &Path) -> Result<ValidatedUniverseConfig, StorageError> {
    let raw = fs::read_to_string(path).map_err(|source| StorageError::io("read", path, source))?;
    parse_and_validate_config(&raw, &path.display().to_string())
}

/// Parses and strictly validates a TOML universe configuration string.
pub fn parse_and_validate_config(
    raw_toml: &str,
    source_label: &str,
) -> Result<ValidatedUniverseConfig, StorageError> {
    let mut parsed: UniverseConfigFile =
        toml::from_str(raw_toml).map_err(|source| StorageError::ConfigParse {
            path: source_label.to_owned(),
            source,
        })?;
    if parsed.schema_version != CONFIG_SCHEMA_VERSION {
        return Err(StorageError::UnsupportedConfigSchemaVersion {
            found: parsed.schema_version,
            expected: CONFIG_SCHEMA_VERSION,
        });
    }
    if parsed.universe.name.trim().is_empty() {
        return Err(StorageError::EmptyUniverseName);
    }

    normalize_config_zeros(&mut parsed);

    if let Some(pm) = &parsed.physical_model {
        validate_physical_model(pm)?;
    }
    if let Some(evo) = &parsed.universe_evolution {
        evo.validate()?;
    }
    let cosmology = parsed.cosmology.validate()?;
    let (a_init, z_init) = resolve_epoch(
        "initial",
        parsed.timeline.initial_redshift,
        parsed.timeline.initial_scale_factor,
    )?;
    let (a_final, z_final) = resolve_epoch(
        "final",
        parsed.timeline.final_redshift,
        parsed.timeline.final_scale_factor,
    )?;

    if a_final.get() < a_init.get() {
        return Err(StorageError::InvalidTimeline(format!(
            "final scale factor a_final ({a_final}) is earlier than a_init ({a_init})"
        )));
    }

    validate_expansion_interval(&cosmology, a_init.get(), a_final.get())?;

    let domain = parsed.domain.as_ref().map(validate_domain).transpose()?;
    if let Some(ic) = parsed.initial_conditions.as_ref() {
        let dom = domain.ok_or_else(|| {
            StorageError::InvalidDomain(
                "`[initial_conditions]` requires a `[domain]` table".to_owned(),
            )
        })?;
        validate_initial_conditions_config(ic, &dom, parsed.universe.initial_condition_class)?;
    }
    if let Some(integ) = parsed.integrator.as_ref() {
        let dom = domain.ok_or_else(|| {
            StorageError::InvalidIntegrator("`[integrator]` requires a `[domain]` table".to_owned())
        })?;
        validate_integrator_config(integ, &dom, parsed.universe.initial_condition_class)?;
    }
    if let Some(out) = parsed.output.as_ref() {
        validate_output_config(out)?;
    }

    // Explicitly selecting Ewald is semantically identical to the historical
    // omitted-field default. Normalize that one legacy-equivalent spelling so
    // existing snapshot/config provenance hashes remain stable; PM/P3M remain
    // distinct canonical settings.
    let mut hash_input = parsed.clone();
    if let Some(integrator) = hash_input.integrator.as_mut() {
        if integrator.gravity_solver == Some(GravitySolverConfig::Ewald) {
            integrator.gravity_solver = None;
        }
    }
    let config_sha256 = hash_canonical_json(&hash_input, "universe config")?;
    let metadata = parsed.universe.clone();
    let initial_conditions = parsed.initial_conditions.clone();
    let integrator = parsed.integrator.clone();
    let output = parsed.output.clone();

    let physical_model = parsed.physical_model.clone();
    let universe_evolution = parsed.universe_evolution.clone();
    Ok(ValidatedUniverseConfig {
        source_config: parsed,
        config_sha256,
        metadata,
        cosmology,
        a_init,
        z_init,
        a_final,
        z_final,
        domain,
        initial_conditions,
        integrator,
        output,
        physical_model,
        universe_evolution,
    })
}

fn validate_domain(dom: &DomainConfig) -> Result<ValidatedDomainConfig, StorageError> {
    match dom.coordinate_frame {
        CoordinateFrame::ComovingPeriodic => {
            let l_mpc = dom.box_size_mpc.ok_or_else(|| {
                StorageError::InvalidDomain(
                    "comoving_periodic domain requires `box_size_mpc`".to_owned(),
                )
            })?;
            if !l_mpc.is_finite() || l_mpc <= 0.0 {
                return Err(StorageError::InvalidDomain(format!(
                    "box_size_mpc must be finite and > 0, got {l_mpc}"
                )));
            }
            let l_m = l_mpc * MEGAPARSEC_M;
            if !l_m.is_finite() || l_m <= 0.0 {
                return Err(StorageError::InvalidDomain(format!(
                    "box_size_mpc ({l_mpc}) overflows when converted to meters"
                )));
            }
            let vel_conv = dom
                .velocity_convention
                .unwrap_or(VelocityConventionV1::CanonicalComoving);
            if vel_conv == VelocityConventionV1::Proper {
                return Err(StorageError::InvalidDomain(
                    "comoving_periodic domain requires `peculiar` or `canonical_comoving` velocity_convention".to_owned(),
                ));
            }
            Ok(ValidatedDomainConfig {
                coordinate_frame: CoordinateFrame::ComovingPeriodic,
                box_size_m: Some(l_m),
                velocity_convention: vel_conv,
            })
        }
        CoordinateFrame::IsolatedCartesian => {
            if dom.box_size_mpc.is_some() {
                return Err(StorageError::InvalidDomain(
                    "isolated_cartesian domain must not set `box_size_mpc`".to_owned(),
                ));
            }
            let vel_conv = dom
                .velocity_convention
                .unwrap_or(VelocityConventionV1::Proper);
            if vel_conv != VelocityConventionV1::Proper {
                return Err(StorageError::InvalidDomain(
                    "isolated_cartesian domain requires `proper` velocity_convention".to_owned(),
                ));
            }
            Ok(ValidatedDomainConfig {
                coordinate_frame: CoordinateFrame::IsolatedCartesian,
                box_size_m: None,
                velocity_convention: vel_conv,
            })
        }
    }
}

fn validate_n_side(n_side: u32) -> Result<usize, StorageError> {
    if n_side == 0 {
        return Err(StorageError::InvalidInitialConditions(
            "n_side must be >= 1".to_owned(),
        ));
    }
    let n_u64 = u64::from(n_side);
    let total = n_u64
        .checked_mul(n_u64)
        .and_then(|v| v.checked_mul(n_u64))
        .ok_or_else(|| {
            StorageError::InvalidInitialConditions(format!(
                "n_side³ overflows u64 for n_side={n_side}"
            ))
        })?;
    let total_usize = usize::try_from(total).unwrap_or(usize::MAX);
    if total_usize > MAX_CONFIG_PARTICLES {
        return Err(StorageError::InvalidInitialConditions(format!(
            "n_side³ = {total} exceeds MAX_CONFIG_PARTICLES ({MAX_CONFIG_PARTICLES})"
        )));
    }
    Ok(total_usize)
}

fn check_non_negative_finite(name: &str, value: f64) -> Result<(), StorageError> {
    if !value.is_finite() || value < 0.0 {
        return Err(StorageError::InvalidInitialConditions(format!(
            "{name} must be finite and >= 0, got {value}"
        )));
    }
    Ok(())
}

fn validate_initial_conditions_config(
    ic: &InitialConditionsConfig,
    dom: &ValidatedDomainConfig,
    ic_class: InitialConditionClass,
) -> Result<(), StorageError> {
    match ic {
        InitialConditionsConfig::UniformLatticePerturbed {
            n_side,
            displacement_sigma_grid,
            velocity_sigma_km_s,
            sinusoid_amplitude_grid,
            sinusoid_mode,
            matter_kind,
            ..
        } => {
            if ic_class != InitialConditionClass::Demonstration {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "uniform_lattice_perturbed is a Stage A generator and must set universe.initial_condition_class = \"demonstration\" (found {ic_class:?})"
                )));
            }
            if dom.coordinate_frame != CoordinateFrame::ComovingPeriodic {
                return Err(StorageError::InvalidInitialConditions(
                    "uniform_lattice_perturbed requires domain.coordinate_frame = \"comoving_periodic\"".to_owned(),
                ));
            }
            validate_n_side(*n_side)?;
            check_non_negative_finite("displacement_sigma_grid", *displacement_sigma_grid)?;
            check_non_negative_finite("velocity_sigma_km_s", *velocity_sigma_km_s)?;
            check_non_negative_finite("sinusoid_amplitude_grid", *sinusoid_amplitude_grid)?;
            if *sinusoid_mode == 0 {
                return Err(StorageError::InvalidInitialConditions(
                    "sinusoid_mode must be >= 1".to_owned(),
                ));
            }
            if *sinusoid_amplitude_grid > 0.0
                && u64::from(*n_side) < 2 * u64::from(*sinusoid_mode) + 1
            {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "sinusoid_mode={sinusoid_mode} requires n_side >= {} to stay strictly below Nyquist (got {n_side})",
                    2 * u64::from(*sinusoid_mode) + 1
                )));
            }
            if *matter_kind == MatterKind::TestParticle {
                return Err(StorageError::InvalidInitialConditions(
                    "uniform_lattice_perturbed matter_kind cannot be `test_particle`".to_owned(),
                ));
            }
        }
        InitialConditionsConfig::ZeldovichPancake1D {
            n_side,
            crossing_redshift,
            crossing_scale_factor,
            mode,
            matter_kind,
            ..
        } => {
            if !matches!(
                ic_class,
                InitialConditionClass::AnalyticBenchmark | InitialConditionClass::Demonstration
            ) {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "zeldovich_pancake_1d must set initial_condition_class to \"analytic_benchmark\" or \"demonstration\" (found {ic_class:?})"
                )));
            }
            if dom.coordinate_frame != CoordinateFrame::ComovingPeriodic {
                return Err(StorageError::InvalidInitialConditions(
                    "zeldovich_pancake_1d requires domain.coordinate_frame = \"comoving_periodic\""
                        .to_owned(),
                ));
            }
            validate_n_side(*n_side)?;
            if *mode == 0 {
                return Err(StorageError::InvalidInitialConditions(
                    "mode must be >= 1".to_owned(),
                ));
            }
            if u64::from(*n_side) < 2 * u64::from(*mode) + 1 {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "mode={mode} requires n_side >= {} to sample below Nyquist (got {n_side})",
                    2 * u64::from(*mode) + 1
                )));
            }
            match (crossing_redshift, crossing_scale_factor) {
                (Some(z), None) if z.is_finite() && *z > -1.0 => {}
                (None, Some(a)) if a.is_finite() && *a > 0.0 => {}
                (Some(_), Some(_)) => {
                    return Err(StorageError::InvalidInitialConditions(
                        "specify either crossing_redshift OR crossing_scale_factor, not both"
                            .to_owned(),
                    ));
                }
                (None, None) => {
                    return Err(StorageError::InvalidInitialConditions(
                        "zeldovich_pancake_1d requires crossing_redshift or crossing_scale_factor"
                            .to_owned(),
                    ));
                }
                _ => {
                    return Err(StorageError::InvalidInitialConditions(
                        "crossing epoch must be finite with z > -1 or a > 0".to_owned(),
                    ));
                }
            }
            if *matter_kind == MatterKind::TestParticle {
                return Err(StorageError::InvalidInitialConditions(
                    "zeldovich_pancake_1d matter_kind cannot be `test_particle`".to_owned(),
                ));
            }
        }
        InitialConditionsConfig::ExplicitParticles { particles, .. } => {
            if !matches!(
                ic_class,
                InitialConditionClass::AnalyticBenchmark | InitialConditionClass::Demonstration
            ) {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "explicit_particles must set initial_condition_class to \"analytic_benchmark\" or \"demonstration\" (found {ic_class:?})"
                )));
            }
            if particles.len() > MAX_CONFIG_PARTICLES {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "explicit_particles length {} exceeds MAX_CONFIG_PARTICLES ({MAX_CONFIG_PARTICLES})",
                    particles.len()
                )));
            }
            let any_id = particles.iter().any(|p| p.id.is_some());
            let all_id = particles.iter().all(|p| p.id.is_some());
            if any_id && !all_id {
                return Err(StorageError::InvalidInitialConditions(
                    "explicit_particles must specify `id` for either all particles or none"
                        .to_owned(),
                ));
            }
            for (i, p) in particles.iter().enumerate() {
                if !p.mass.is_finite() || p.mass < 0.0 {
                    return Err(StorageError::InvalidInitialConditions(format!(
                        "particle {i} mass must be finite and >= 0, got {}",
                        p.mass
                    )));
                }
                if p.position.iter().any(|v| !v.is_finite())
                    || p.velocity.iter().any(|v| !v.is_finite())
                {
                    return Err(StorageError::InvalidInitialConditions(format!(
                        "particle {i} position and velocity must be finite"
                    )));
                }
            }
        }
        InitialConditionsConfig::GaussianZeldovich3D {
            n_side,
            n_s,
            sigma_8,
            matter_kind,
            ..
        } => {
            if ic_class != InitialConditionClass::PhysicallyMotivated {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "gaussian_zeldovich_3d requires initial_condition_class = \"physically_motivated\" (got {ic_class:?})"
                )));
            }
            if dom.coordinate_frame != CoordinateFrame::ComovingPeriodic || dom.box_size_m.is_none()
            {
                return Err(StorageError::InvalidInitialConditions(
                    "gaussian_zeldovich_3d requires a comoving_periodic domain with box_size_mpc"
                        .to_owned(),
                ));
            }
            if *n_side < 8 || *n_side % 2 != 0 {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "gaussian_zeldovich_3d n_side must be an even integer >= 8, got {n_side}"
                )));
            }
            let n_total = u64::from(*n_side).saturating_pow(3);
            if n_total > MAX_CONFIG_PARTICLES as u64 {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "n_side^3 = {n_total} exceeds MAX_CONFIG_PARTICLES ({MAX_CONFIG_PARTICLES})"
                )));
            }
            if !n_s.is_finite() || !(-2.0..=4.0).contains(n_s) {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "n_s must be finite and in [-2, 4], got {n_s}"
                )));
            }
            if !sigma_8.is_finite() || *sigma_8 <= 0.0 || *sigma_8 > 10.0 {
                return Err(StorageError::InvalidInitialConditions(format!(
                    "sigma_8 must be finite and in (0, 10], got {sigma_8}"
                )));
            }
            if *matter_kind == MatterKind::TestParticle {
                return Err(StorageError::InvalidInitialConditions(
                    "gaussian_zeldovich_3d cannot use matter_kind = \"test_particle\"".to_owned(),
                ));
            }
        }
    }
    Ok(())
}

fn validate_integrator_config(
    cfg: &IntegratorConfig,
    dom: &ValidatedDomainConfig,
    ic_class: InitialConditionClass,
) -> Result<(), StorageError> {
    if !cfg.softening.is_finite() || cfg.softening < 0.0 {
        return Err(StorageError::InvalidIntegrator(format!(
            "softening must be finite and >= 0, got {}",
            cfg.softening
        )));
    }
    if cfg.softening == 0.0 {
        if !cfg.allow_zero_softening {
            return Err(StorageError::InvalidIntegrator(
                "softening = 0 requires explicit `allow_zero_softening = true` (analytic benchmarks only)".to_owned(),
            ));
        }
        if ic_class != InitialConditionClass::AnalyticBenchmark {
            return Err(StorageError::InvalidIntegrator(format!(
                "allow_zero_softening = true is only permitted for initial_condition_class = \"analytic_benchmark\" (found {ic_class:?})"
            )));
        }
    }
    let is_comoving = dom.coordinate_frame == CoordinateFrame::ComovingPeriodic;
    match cfg.softening_unit {
        SofteningUnit::GridSpacing | SofteningUnit::BoxFraction if !is_comoving => {
            return Err(StorageError::InvalidIntegrator(format!(
                "softening_unit {:?} is only valid for comoving_periodic domains",
                cfg.softening_unit
            )));
        }
        SofteningUnit::BoxFraction if cfg.softening >= 0.5 => {
            return Err(StorageError::InvalidIntegrator(format!(
                "softening_unit = box_fraction requires softening < 0.5, got {}",
                cfg.softening
            )));
        }
        _ => {}
    }

    if let Some(ms) = cfg.max_steps {
        if ms == 0 {
            return Err(StorageError::InvalidIntegrator(
                "max_steps must be >= 1 when specified".to_owned(),
            ));
        }
    }

    let check_pos = |name: &str, v: f64| -> Result<(), StorageError> {
        if !v.is_finite() || v <= 0.0 {
            Err(StorageError::InvalidIntegrator(format!(
                "{name} must be finite and > 0, got {v}"
            )))
        } else {
            Ok(())
        }
    };

    match cfg.timestep_mode {
        TimestepModeConfig::FixedDlnA => {
            if !is_comoving {
                return Err(StorageError::InvalidIntegrator(
                    "timestep_mode = \"fixed_dln_a\" requires domain.coordinate_frame = \"comoving_periodic\"".to_owned(),
                ));
            }
            let dln_a = cfg.dln_a.ok_or_else(|| {
                StorageError::InvalidIntegrator(
                    "timestep_mode = \"fixed_dln_a\" requires `dln_a`".to_owned(),
                )
            })?;
            check_pos("dln_a", dln_a)?;
            if cfg.dt.is_some() {
                return Err(StorageError::InvalidIntegrator(
                    "do not specify `dt` with timestep_mode = \"fixed_dln_a\"".to_owned(),
                ));
            }
        }
        TimestepModeConfig::FixedDt => {
            let dt = cfg.dt.ok_or_else(|| {
                StorageError::InvalidIntegrator(
                    "timestep_mode = \"fixed_dt\" requires `dt`".to_owned(),
                )
            })?;
            check_pos("dt", dt)?;
            let dt_s = cfg.time_unit.to_seconds(dt);
            check_pos("dt (converted to seconds)", dt_s)?;
            if cfg.dln_a.is_some() {
                return Err(StorageError::InvalidIntegrator(
                    "do not specify `dln_a` with timestep_mode = \"fixed_dt\"".to_owned(),
                ));
            }
        }
        TimestepModeConfig::AdaptiveCfl => {
            check_pos("eta", cfg.eta)?;
            let min_dt = cfg.min_dt.ok_or_else(|| {
                StorageError::InvalidIntegrator(
                    "timestep_mode = \"adaptive_cfl\" requires explicit `min_dt`".to_owned(),
                )
            })?;
            let max_dt = cfg.max_dt.ok_or_else(|| {
                StorageError::InvalidIntegrator(
                    "timestep_mode = \"adaptive_cfl\" requires explicit `max_dt`".to_owned(),
                )
            })?;
            check_pos("min_dt", min_dt)?;
            check_pos("max_dt", max_dt)?;
            let min_s = cfg.time_unit.to_seconds(min_dt);
            let max_s = cfg.time_unit.to_seconds(max_dt);
            check_pos("min_dt (s)", min_s)?;
            check_pos("max_dt (s)", max_s)?;
            if min_s > max_s {
                return Err(StorageError::InvalidIntegrator(format!(
                    "min_dt ({min_dt}) must be <= max_dt ({max_dt})"
                )));
            }
            if let Some(lo) = cfg.min_dln_a {
                check_pos("min_dln_a", lo)?;
            }
            if let Some(hi) = cfg.max_dln_a {
                check_pos("max_dln_a", hi)?;
            }
            if let (Some(lo), Some(hi)) = (cfg.min_dln_a, cfg.max_dln_a) {
                if lo > hi {
                    return Err(StorageError::InvalidIntegrator(format!(
                        "min_dln_a ({lo}) must be <= max_dln_a ({hi})"
                    )));
                }
            }
            if !is_comoving && (cfg.min_dln_a.is_some() || cfg.max_dln_a.is_some()) {
                return Err(StorageError::InvalidIntegrator(
                    "min_dln_a / max_dln_a are only valid for comoving_periodic domains".to_owned(),
                ));
            }
        }
    }

    let any_explicit_ewald =
        cfg.ewald_alpha.is_some() || cfg.ewald_r_cut.is_some() || cfg.ewald_k_cut.is_some();
    if !is_comoving && (cfg.ewald_preset.is_some() || any_explicit_ewald) {
        return Err(StorageError::InvalidIntegrator(
            "ewald_* parameters are only valid for comoving_periodic domains".to_owned(),
        ));
    }
    if any_explicit_ewald {
        if cfg.ewald_preset.is_some() {
            return Err(StorageError::InvalidIntegrator(
                "specify either `ewald_preset` or all three of (`ewald_alpha`, `ewald_r_cut`, `ewald_k_cut`), not both".to_owned(),
            ));
        }
        let (Some(a), Some(rc), Some(kc)) = (cfg.ewald_alpha, cfg.ewald_r_cut, cfg.ewald_k_cut)
        else {
            return Err(StorageError::InvalidIntegrator(
                "explicit Ewald parameters require all three of `ewald_alpha`, `ewald_r_cut`, `ewald_k_cut`".to_owned(),
            ));
        };
        if !a.is_finite() || a <= 0.0 || a > 20.0 {
            return Err(StorageError::InvalidIntegrator(format!(
                "ewald_alpha must be in (0, 20], got {a}"
            )));
        }
        if !rc.is_finite() || !(0.9..=10.0).contains(&rc) {
            return Err(StorageError::InvalidIntegrator(format!(
                "ewald_r_cut must be in [0.9, 10.0], got {rc}"
            )));
        }
        if !kc.is_finite() || !(1.0..=32.0).contains(&kc) {
            return Err(StorageError::InvalidIntegrator(format!(
                "ewald_k_cut must be in [1.0, 32.0], got {kc}"
            )));
        }
    }

    let any_pm = cfg.pm_grid.is_some()
        || cfg.pm_gradient.is_some()
        || cfg.pm_smoothing_cells.is_some()
        || cfg.pm_deconvolve_cic.is_some();
    let any_pppm = cfg.pppm_split_cells.is_some() || cfg.pppm_cutoff_factor.is_some();
    if !is_comoving && (cfg.gravity_solver.is_some() || any_pm || any_pppm) {
        return Err(StorageError::InvalidIntegrator(
            "gravity_solver / pm_* / pppm_* parameters are only valid for comoving_periodic domains"
                .to_owned(),
        ));
    }
    if is_comoving && cfg.gravity_solver.is_none() {
        return Err(StorageError::InvalidIntegrator(
            "comoving_periodic domains require an explicit `gravity_solver` (`ewald` is O(N²) and is reference-only; choose `pm` or `pppm` for larger runs)".to_owned(),
        ));
    }
    match cfg.gravity_solver.unwrap_or(GravitySolverConfig::Ewald) {
        GravitySolverConfig::Ewald => {
            if any_pm || any_pppm {
                return Err(StorageError::InvalidIntegrator(
                    "pm_* / pppm_* parameters are not valid when gravity_solver is `ewald`"
                        .to_owned(),
                ));
            }
        }
        GravitySolverConfig::Pm => {
            if cfg.ewald_preset.is_some() || any_explicit_ewald || any_pppm {
                return Err(StorageError::InvalidIntegrator(
                    "ewald_* and pppm_* parameters are not valid when gravity_solver is `pm`"
                        .to_owned(),
                ));
            }
            let Some(ng) = cfg.pm_grid else {
                return Err(StorageError::InvalidIntegrator(
                    "gravity_solver = `pm` requires `pm_grid`".to_owned(),
                ));
            };
            if !(8..=256).contains(&ng) || ng % 2 != 0 {
                return Err(StorageError::InvalidIntegrator(format!(
                    "pm_grid must be an even integer in 8..=256, got {ng}"
                )));
            }
            if let Some(s) = cfg.pm_smoothing_cells {
                if !s.is_finite() || !(0.0..=16.0).contains(&s) {
                    return Err(StorageError::InvalidIntegrator(format!(
                        "pm_smoothing_cells must be in [0.0, 16.0], got {s}"
                    )));
                }
            }
        }
        GravitySolverConfig::Pppm => {
            if cfg.ewald_preset.is_some()
                || any_explicit_ewald
                || cfg.pm_smoothing_cells.is_some()
                || cfg.pm_deconvolve_cic.is_some()
            {
                return Err(StorageError::InvalidIntegrator(
                    "ewald_*, pm_smoothing_cells, and pm_deconvolve_cic are not valid when gravity_solver is `pppm`"
                        .to_owned(),
                ));
            }
            let Some(ng) = cfg.pm_grid else {
                return Err(StorageError::InvalidIntegrator(
                    "gravity_solver = `pppm` requires `pm_grid`".to_owned(),
                ));
            };
            if !(8..=256).contains(&ng) || ng % 2 != 0 {
                return Err(StorageError::InvalidIntegrator(format!(
                    "pm_grid must be an even integer in 8..=256, got {ng}"
                )));
            }
            let rs = cfg.pppm_split_cells.unwrap_or(1.25);
            let cf = cfg.pppm_cutoff_factor.unwrap_or(4.5);
            if !rs.is_finite() || !(0.75..=4.0).contains(&rs) {
                return Err(StorageError::InvalidIntegrator(format!(
                    "pppm_split_cells must be in [0.75, 4.0], got {rs}"
                )));
            }
            if !cf.is_finite() || !(3.0..=8.0).contains(&cf) {
                return Err(StorageError::InvalidIntegrator(format!(
                    "pppm_cutoff_factor must be in [3.0, 8.0], got {cf}"
                )));
            }
            let r_cut_u = (rs * cf) / (ng as f64);
            if !r_cut_u.is_finite() || r_cut_u >= 0.5 {
                return Err(StorageError::InvalidIntegrator(format!(
                    "pppm r_cut/L = {r_cut_u:.4} must be < 0.5 (increase pm_grid or lower pppm_split_cells/pppm_cutoff_factor)"
                )));
            }
        }
    }
    Ok(())
}

fn validate_output_config(cfg: &OutputConfig) -> Result<(), StorageError> {
    if let Some(every) = cfg.checkpoint_every_steps {
        if every == 0 {
            return Err(StorageError::InvalidOutput(
                "checkpoint_every_steps must be >= 1".to_owned(),
            ));
        }
    }
    if cfg.diagnostics_every_steps == 0 {
        return Err(StorageError::InvalidOutput(
            "diagnostics_every_steps must be >= 1".to_owned(),
        ));
    }
    if let Some(p) = cfg.diagnostics_csv.as_deref() {
        if p.trim().is_empty() {
            return Err(StorageError::InvalidOutput(
                "diagnostics_csv must not be empty".to_owned(),
            ));
        }
    }
    if let Some(p) = cfg.events_json.as_deref() {
        if p.trim().is_empty() {
            return Err(StorageError::InvalidOutput(
                "events_json must not be empty".to_owned(),
            ));
        }
    }
    Ok(())
}

fn resolve_epoch(
    label: &str,
    z_opt: Option<f64>,
    a_opt: Option<f64>,
) -> Result<(ScaleFactor, Redshift), StorageError> {
    match (z_opt, a_opt) {
        (Some(zv), None) => {
            let z = Redshift::new(zv).map_err(|e| StorageError::InvalidTimeline(e.to_string()))?;
            let a = scale_factor::from_redshift(z)?;
            Ok((a, z))
        }
        (None, Some(av)) => {
            let a =
                ScaleFactor::new(av).map_err(|e| StorageError::InvalidTimeline(e.to_string()))?;
            let z = redshift::from_scale_factor(a)?;
            Ok((a, z))
        }
        (Some(_), Some(_)) => Err(StorageError::InvalidTimeline(format!(
            "specify either {label}_redshift OR {label}_scale_factor, not both"
        ))),
        (None, None) => Err(StorageError::InvalidTimeline(format!(
            "missing {label}_redshift or {label}_scale_factor"
        ))),
    }
}

#[inline]
fn norm_zero(v: &mut f64) {
    if *v == 0.0 {
        *v = 0.0;
    }
}

#[inline]
fn norm_opt_zero(v: &mut Option<f64>) {
    if let Some(inner) = v.as_mut() {
        norm_zero(inner);
    }
}

fn normalize_config_zeros(cfg: &mut UniverseConfigFile) {
    let c = &mut cfg.cosmology;
    norm_zero(&mut c.h0_km_s_mpc);
    norm_zero(&mut c.omega_m);
    norm_opt_zero(&mut c.omega_b);
    norm_opt_zero(&mut c.omega_c);
    norm_opt_zero(&mut c.omega_r);
    norm_zero(&mut c.omega_lambda);
    norm_zero(&mut c.omega_k);
    norm_opt_zero(&mut c.t_cmb_0_k);
    norm_opt_zero(&mut c.n_eff);
    norm_opt_zero(&mut c.closure_tolerance);

    let t = &mut cfg.timeline;
    norm_opt_zero(&mut t.initial_redshift);
    norm_opt_zero(&mut t.initial_scale_factor);
    norm_opt_zero(&mut t.final_redshift);
    norm_opt_zero(&mut t.final_scale_factor);

    if let Some(dom) = cfg.domain.as_mut() {
        norm_opt_zero(&mut dom.box_size_mpc);
    }
    if let Some(ic) = cfg.initial_conditions.as_mut() {
        match ic {
            InitialConditionsConfig::UniformLatticePerturbed {
                displacement_sigma_grid,
                velocity_sigma_km_s,
                sinusoid_amplitude_grid,
                ..
            } => {
                norm_zero(displacement_sigma_grid);
                norm_zero(velocity_sigma_km_s);
                norm_zero(sinusoid_amplitude_grid);
            }
            InitialConditionsConfig::ZeldovichPancake1D {
                crossing_redshift,
                crossing_scale_factor,
                ..
            } => {
                norm_opt_zero(crossing_redshift);
                norm_opt_zero(crossing_scale_factor);
            }
            InitialConditionsConfig::ExplicitParticles { particles, .. } => {
                for p in particles {
                    norm_zero(&mut p.mass);
                    for v in &mut p.position {
                        norm_zero(v);
                    }
                    for v in &mut p.velocity {
                        norm_zero(v);
                    }
                }
            }
            InitialConditionsConfig::GaussianZeldovich3D { n_s, sigma_8, .. } => {
                norm_zero(n_s);
                norm_zero(sigma_8);
            }
        }
    }
    if let Some(integ) = cfg.integrator.as_mut() {
        norm_zero(&mut integ.softening);
        norm_opt_zero(&mut integ.dln_a);
        norm_opt_zero(&mut integ.dt);
        norm_zero(&mut integ.eta);
        norm_opt_zero(&mut integ.min_dt);
        norm_opt_zero(&mut integ.max_dt);
        norm_opt_zero(&mut integ.min_dln_a);
        norm_opt_zero(&mut integ.max_dln_a);
        norm_opt_zero(&mut integ.ewald_alpha);
        norm_opt_zero(&mut integ.ewald_r_cut);
        norm_opt_zero(&mut integ.ewald_k_cut);
        norm_opt_zero(&mut integ.pm_smoothing_cells);
        norm_opt_zero(&mut integ.pppm_split_cells);
        norm_opt_zero(&mut integ.pppm_cutoff_factor);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn comoving_periodic_config_requires_explicit_gravity_solver() {
        let source = include_str!("../../../configs/first_cosmology.toml");
        let omitted = source.replace("gravity_solver = \"ewald\"\n", "");
        let err = parse_and_validate_config(&omitted, "missing-solver")
            .expect_err("solver omission must not silently select Ewald");
        assert!(err.to_string().contains("explicit `gravity_solver`"));
    }

    #[test]
    fn config_hash_is_invariant_to_comments_whitespace_and_negative_zero() {
        let a = r#"
# Comment A
schema_version = 1
[universe]
name = "eds"
initial_condition_class = "analytic_benchmark"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
"#;
        let b = "schema_version = 1\r\n[universe]\r\nname = \"eds\"\r\ninitial_condition_class = \"analytic_benchmark\"\r\n[cosmology]\r\nh0_km_s_mpc = 70.0\r\nomega_m = 1.0\r\nomega_r = -0.0\r\nomega_lambda = -0.0\r\nomega_k = -0.0\r\n[timeline]\r\ninitial_redshift = 10.0\r\nfinal_redshift = -0.0\r\n";

        let va = parse_and_validate_config(a, "a").unwrap();
        let vb = parse_and_validate_config(b, "b").unwrap();
        assert_eq!(va.config_sha256, vb.config_sha256);
    }

    #[test]
    fn config_hash_changes_on_semantic_change() {
        let a = r#"
schema_version = 1
[universe]
name = "eds"
initial_condition_class = "analytic_benchmark"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
"#;
        let b = a.replace("70.0", "67.4");
        let va = parse_and_validate_config(a, "a").unwrap();
        let vb = parse_and_validate_config(&b, "b").unwrap();
        assert_ne!(va.config_sha256, vb.config_sha256);
    }

    #[test]
    fn rejects_mislabeled_stage_a_class_and_missing_domain() {
        let missing_dom = r#"
schema_version = 1
[universe]
name = "bad"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = 4
seed = 1
displacement_sigma_grid = 0.05
"#;
        assert!(matches!(
            parse_and_validate_config(missing_dom, "bad"),
            Err(StorageError::InvalidDomain(_))
        ));

        let mislabeled = r#"
schema_version = 1
[universe]
name = "bad_class"
initial_condition_class = "physically_motivated"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 10.0
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = 4
seed = 1
displacement_sigma_grid = 0.05
"#;
        assert!(matches!(
            parse_and_validate_config(mislabeled, "bad_class"),
            Err(StorageError::InvalidInitialConditions(_))
        ));
    }
}
