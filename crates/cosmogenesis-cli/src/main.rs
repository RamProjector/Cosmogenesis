//! Command-line entrypoint for COSMOGENESIS (`validate`, `cosmology`,
//! `recombination`, `init`, `inspect`, `run`, `resume`, `step`, `stats`,
//! `halos`, `power-spectrum`, and `export`).

use std::{
    fs,
    path::{Path, PathBuf},
    process::ExitCode,
};

use clap::{ArgGroup, Args, Parser, Subcommand, ValueEnum};
use cosmogenesis_core::{
    CoordinateFrame, CosmicTime, Redshift, ScaleFactor,
    constants::{GYR_S, JULIAN_DAY_S, JULIAN_YEAR_S, MEGAPARSEC_M, MYR_S, NOMINAL_SOLAR_MASS_KG},
};
use cosmogenesis_cosmology::{
    CosmologyError, PEEBLES_DEFAULT_STEPS, PEEBLES_DEFAULT_Z_INITIAL, PeeblesRecombinationOptions,
    comoving_distance, cosmic_age, critical_density, deceleration_parameter, density_parameters_at,
    dimensionless_hubble, hubble_rate, linear_growth, lookback_time, matter_lambda_equality,
    matter_radiation_equality, redshift, scale_factor, solve_recombination,
};
use cosmogenesis_engine::checkpoints::{CheckpointRotation, find_latest_checkpoint};
use cosmogenesis_engine::{
    ComovingSolverConfig, DEFAULT_ADAPTIVE_ETA, EngineConfig, EventLog, ExportFormat,
    PeriodicCheckpoint, PeriodicHaloDetection, RunSummary, RunTarget, Simulation, SofteningSpec,
    StatsGravityOptions, TimestepController, compute_snapshot_stats, export_snapshot,
    record_halo_catalog_events,
};
use cosmogenesis_gravity::{
    DEFAULT_PPPM_CUTOFF_FACTOR, DEFAULT_PPPM_SPLIT_CELLS, EwaldParams, PmGradient, PmParams,
    PppmParams,
};
use cosmogenesis_initial_conditions::generate_initial_conditions;
use cosmogenesis_matter::PrimordialComposition;
use cosmogenesis_storage::{
    GravitySolverConfig, InitialConditionsConfig, RngStateV1, SofteningUnit,
    UniverseEvolutionConfig, ValidatedUniverseConfig, WritePolicy, estimate_run_memory,
    load_and_validate_config, load_snapshot, save_snapshot,
};
use cosmogenesis_structure::{
    BinSpacing, DEFAULT_BINDING_EXACT_LIMIT, DEFAULT_FOF_LINKING_LENGTH_B,
    DEFAULT_FOF_MIN_PARTICLES, DEFAULT_VIRIAL_OVERDENSITY, FofParams, PowerSpectrumParams,
    compute_cross_power_spectrum, compute_power_spectrum, find_halos_in_snapshot,
};
use cosmogenesis_universe::{CouplerConfig, UniverseCoupler};

/// COSMOGENESIS — deterministic cosmological and universe-evolution simulator.
#[derive(Debug, Parser)]
#[command(name = "cosmogenesis", version, about)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliSofteningUnit {
    M,
    Au,
    Kpc,
    Mpc,
    GridSpacing,
    BoxFraction,
}

impl From<CliSofteningUnit> for SofteningUnit {
    fn from(value: CliSofteningUnit) -> Self {
        match value {
            CliSofteningUnit::M => Self::M,
            CliSofteningUnit::Au => Self::Au,
            CliSofteningUnit::Kpc => Self::Kpc,
            CliSofteningUnit::Mpc => Self::Mpc,
            CliSofteningUnit::GridSpacing => Self::GridSpacing,
            CliSofteningUnit::BoxFraction => Self::BoxFraction,
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliEwaldPreset {
    Standard,
    HighPrecision,
}

impl From<CliEwaldPreset> for EwaldParams {
    fn from(value: CliEwaldPreset) -> Self {
        match value {
            CliEwaldPreset::Standard => Self::standard(),
            CliEwaldPreset::HighPrecision => Self::high_precision(),
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliGravitySolver {
    Ewald,
    Pm,
    Pppm,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliPmGradient {
    Spectral,
    FourthOrderFd,
}

impl From<CliPmGradient> for PmGradient {
    fn from(value: CliPmGradient) -> Self {
        match value {
            CliPmGradient::Spectral => Self::Spectral,
            CliPmGradient::FourthOrderFd => Self::FourthOrderFd,
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliExportFormat {
    ParticlesCsv,
    SummaryJson,
    SnapshotJson,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliBinSpacing {
    Linear,
    Log,
}

impl From<CliBinSpacing> for BinSpacing {
    fn from(v: CliBinSpacing) -> Self {
        match v {
            CliBinSpacing::Linear => Self::Linear,
            CliBinSpacing::Log => Self::Log,
        }
    }
}

#[derive(Debug, Args)]
struct StatsSolverArgs {
    /// Comoving periodic gravity solver for `--with-gravity` (`ewald`, `pm`, `pppm`; default `ewald`).
    #[arg(long, value_enum)]
    gravity_solver: Option<CliGravitySolver>,
    /// Ewald preset when using the Ewald solver (default `standard`).
    #[arg(long, value_enum)]
    ewald_preset: Option<CliEwaldPreset>,
    /// Cubic mesh cells per side for `pm`/`pppm` (even, `8..=256`).
    #[arg(long)]
    pm_grid: Option<usize>,
    /// PM/P³M potential gradient operator (`fd2`, `fd4`, `spectral`).
    #[arg(long, value_enum)]
    pm_gradient: Option<CliPmGradient>,
    /// Pure-PM Gaussian smoothing width in grid cells (default `0.0`).
    #[arg(long)]
    pm_smoothing_cells: Option<f64>,
    /// Enable `sinc⁻⁴` CIC deconvolution for pure-PM.
    #[arg(long)]
    pm_deconvolve_cic: bool,
    /// P³M Gaussian split scale in grid cells.
    #[arg(long)]
    pppm_split_cells: Option<f64>,
    /// P³M short-range cutoff radius in units of `r_s`.
    #[arg(long)]
    pppm_cutoff_factor: Option<f64>,
}

#[derive(Debug, Args)]
#[command(group(
    ArgGroup::new("write_mode")
        .args(["overwrite_with_backup", "overwrite"])
        .required(false)
        .multiple(false)
))]
struct WritePolicyArgs {
    /// Atomically save the previous file to `<path>.bak` before replacing.
    #[arg(long)]
    overwrite_with_backup: bool,
    /// Atomically replace an existing file without keeping a `.bak` copy.
    #[arg(long)]
    overwrite: bool,
}

impl WritePolicyArgs {
    fn policy(&self, default: WritePolicy) -> WritePolicy {
        if self.overwrite_with_backup {
            WritePolicy::OverwriteWithBackup
        } else if self.overwrite {
            WritePolicy::Overwrite
        } else {
            default
        }
    }
}

#[derive(Debug, Args)]
#[command(group(
    ArgGroup::new("stop_condition")
        .args(["steps", "to_z", "to_a", "to_time_s", "to_time_yr", "to_time_gyr"])
        .required(false)
        .multiple(false)
))]
struct StopArgs {
    /// Execute this many additional integration steps.
    #[arg(long)]
    steps: Option<u64>,
    /// Stop at redshift `z > -1` (comoving runs only).
    #[arg(long, allow_hyphen_values = true)]
    to_z: Option<f64>,
    /// Stop at scale factor `a > 0` (comoving runs only).
    #[arg(long)]
    to_a: Option<f64>,
    /// Stop at simulation/cosmic time in seconds.
    #[arg(long)]
    to_time_s: Option<f64>,
    /// Stop at simulation/cosmic time in Julian years.
    #[arg(long)]
    to_time_yr: Option<f64>,
    /// Stop at simulation/cosmic time in gigayears.
    #[arg(long)]
    to_time_gyr: Option<f64>,
}

#[derive(Debug, Args)]
#[command(group(
    ArgGroup::new("dt_override")
        .args(["dln_a", "dt_s", "dt_day", "dt_yr", "dt_myr", "dt_gyr", "adaptive"])
        .required(false)
        .multiple(false)
))]
struct IntegratorOverrideArgs {
    /// Override fixed logarithmic scale-factor step `Δln a > 0` (comoving only).
    #[arg(long)]
    dln_a: Option<f64>,
    /// Override fixed timestep in seconds (`> 0`).
    #[arg(long)]
    dt_s: Option<f64>,
    /// Override fixed timestep in SI days (`> 0`).
    #[arg(long)]
    dt_day: Option<f64>,
    /// Override fixed timestep in Julian years (`> 0`).
    #[arg(long)]
    dt_yr: Option<f64>,
    /// Override fixed timestep in megayears (`> 0`).
    #[arg(long)]
    dt_myr: Option<f64>,
    /// Override fixed timestep in gigayears (`> 0`).
    #[arg(long)]
    dt_gyr: Option<f64>,
    /// Use adaptive CFL/acceleration timestepping `dt = sqrt(2 * eta * eps / a_max)`
    /// (requires `--min-dt-s` and `--max-dt-s`; breaks exact symplecticity).
    #[arg(long)]
    adaptive: bool,
    /// Accuracy factor `eta` for `--adaptive` (default `0.025`).
    #[arg(long)]
    eta: Option<f64>,
    /// Minimum adaptive timestep in seconds (required with `--adaptive`).
    #[arg(long)]
    min_dt_s: Option<f64>,
    /// Maximum adaptive timestep in seconds (required with `--adaptive`).
    #[arg(long)]
    max_dt_s: Option<f64>,
    /// Optional minimum adaptive `Δln a` (comoving only).
    #[arg(long)]
    min_dln_a: Option<f64>,
    /// Optional maximum adaptive `Δln a` (comoving only; default `0.05`).
    #[arg(long)]
    max_dln_a: Option<f64>,
    /// Return an error instead of clamping if adaptive `dt < min_dt_s`.
    #[arg(long)]
    error_on_min_dt: bool,
    /// Override Plummer softening length (in `--softening-unit`, default `m`).
    #[arg(long)]
    softening: Option<f64>,
    /// Unit for `--softening` (default `m`).
    #[arg(long, value_enum)]
    softening_unit: Option<CliSofteningUnit>,
    /// Allow `softening = 0` (only permitted for `analytic_benchmark` runs).
    #[arg(long)]
    allow_zero_softening: bool,
    /// Ewald summation preset (`standard` or `high-precision`, comoving only).
    #[arg(long, value_enum)]
    ewald_preset: Option<CliEwaldPreset>,
    /// Explicit dimensionless Ewald splitting parameter `alpha`.
    #[arg(long)]
    ewald_alpha: Option<f64>,
    /// Explicit dimensionless Ewald real-space cutoff `r_cut`.
    #[arg(long)]
    ewald_r_cut: Option<f64>,
    /// Explicit dimensionless Ewald reciprocal-space cutoff `k_cut`.
    #[arg(long)]
    ewald_k_cut: Option<f64>,
    /// Periodic comoving gravity solver (`ewald`, `pm`, or `pppm`).
    #[arg(long, value_enum)]
    gravity_solver: Option<CliGravitySolver>,
    /// Mesh cells per side for `pm` / `pppm` (even integer in `8..=256`).
    #[arg(long)]
    pm_grid: Option<usize>,
    /// Potential-gradient operator for `pm` / `pppm` (`spectral` or `fourth-order-fd`).
    #[arg(long, value_enum)]
    pm_gradient: Option<CliPmGradient>,
    /// Optional Gaussian smoothing length in grid cells for pure `pm`.
    #[arg(long)]
    pm_smoothing_cells: Option<f64>,
    /// Enable `sinc^-4` CIC deconvolution for pure `pm`.
    #[arg(long)]
    pm_deconvolve_cic: bool,
    /// Gaussian force-split scale `r_s / h` for `pppm` (default `1.25`).
    #[arg(long)]
    pppm_split_cells: Option<f64>,
    /// Short-range cutoff multiple `r_cut / r_s` for `pppm` (default `4.5`).
    #[arg(long)]
    pppm_cutoff_factor: Option<f64>,
    /// Safety cap on steps executed during this invocation (`>= 1`).
    #[arg(long)]
    max_steps: Option<u64>,
    /// Record diagnostics every N steps (`>= 1`, default `1`).
    #[arg(long)]
    diagnostics_every: Option<u64>,
}

#[derive(Debug, Args)]
struct RunOutputArgs {
    /// Save final verified JSON checkpoint to this path.
    #[arg(short = 'o', long, alias = "output")]
    checkpoint: Option<PathBuf>,
    /// Directory for periodic `checkpoint_step_<NNNNNN>.json` files.
    #[arg(long)]
    checkpoint_dir: Option<PathBuf>,
    /// Interval in steps for periodic checkpoints (requires `--checkpoint-dir`).
    #[arg(long)]
    checkpoint_every: Option<u64>,
    /// Two-level rotated checkpoint layout: rolling `recent/` window plus
    /// optional `milestones/` copies (see `--recent-keep` / `--milestone-*`).
    #[arg(long)]
    checkpoint_rotate: bool,
    /// Rolling `recent/` checkpoints kept when rotating (default `4`).
    #[arg(long)]
    recent_keep: Option<usize>,
    /// Keep a milestone copy every `N` steps when rotating (default: off).
    #[arg(long)]
    milestone_every: Option<u64>,
    /// Milestones kept when rotating (default `8`; `0` = keep all).
    #[arg(long)]
    milestone_keep: Option<usize>,
    /// Run live FoF halo detection every `N` steps (emits `HaloDetected` events; optionally saves to `--halos-dir`).
    #[arg(long)]
    halos_every: Option<u64>,
    /// Optional directory for periodic `halos_step_<NNNNNN>.json` files (requires `--halos-every`).
    #[arg(long)]
    halos_dir: Option<PathBuf>,
    /// Dimensionless FoF linking-length fraction `b` for live halo detection (default `0.2`).
    #[arg(long, default_value_t = DEFAULT_FOF_LINKING_LENGTH_B)]
    fof_b: f64,
    /// Minimum particles per halo for live halo detection (default `10`).
    #[arg(long, default_value_t = DEFAULT_FOF_MIN_PARTICLES)]
    fof_min_particles: usize,
    /// Optional minimum halo mass in solar masses for live halo detection.
    #[arg(long)]
    fof_min_mass_msun: Option<f64>,
    /// Keep only gravitationally bound halos during live halo detection.
    #[arg(long)]
    fof_bound_only: bool,
    /// Write per-step SI diagnostics CSV to this path.
    #[arg(long)]
    diagnostics: Option<PathBuf>,
    /// Write chronological event-log JSON to this path.
    #[arg(long)]
    events: Option<PathBuf>,
    /// Write compact single-line JSON checkpoints instead of pretty-printed JSON.
    #[arg(long)]
    compact: bool,
    /// Suppress per-step console diagnostic lines (still prints run summary).
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Debug, Subcommand)]
enum Command {
    /// Parse and strictly validate a universe TOML configuration file.
    Validate {
        /// Path to the TOML configuration file.
        config: PathBuf,
    },
    /// Evaluate FLRW background cosmological quantities at a given redshift or
    /// scale factor.
    #[command(group(
        ArgGroup::new("epoch")
            .args(["z", "a"])
            .required(false)
            .multiple(false)
    ))]
    Cosmology {
        /// Path to the TOML configuration file.
        config: PathBuf,
        /// Redshift `z > -1` at which to evaluate (default: `0.0`).
        #[arg(long, allow_hyphen_values = true)]
        z: Option<f64>,
        /// Scale factor `a > 0` at which to evaluate (mutually exclusive with `--z`).
        #[arg(long, allow_hyphen_values = true)]
        a: Option<f64>,
    },
    /// Solve the Peebles (1968) hydrogen-recombination thermal history for a
    /// validated universe configuration (free-electron fraction, visibility
    /// function, and Compton-coupled baryon temperature).
    Recombination {
        /// Path to the TOML configuration file (requires `omega_b` and `t_cmb_0_k`).
        config: PathBuf,
        /// Initial redshift of the ODE integration (default: `2500`).
        #[arg(long)]
        z_initial: Option<f64>,
        /// Number of uniform integration steps (default: `8192`).
        #[arg(long)]
        steps: Option<usize>,
        /// Hydrogen mass fraction `X` (default: `0.7536`, primordial BBN reference).
        #[arg(long)]
        x_h: Option<f64>,
        /// Helium mass fraction `Y` (default: `0.2464`, primordial BBN reference).
        #[arg(long)]
        y_he: Option<f64>,
        /// Diagnostic-only case-B `α_B` fudge factor (default: `1.0`; RECFAST `f_H = 1.125`).
        #[arg(long)]
        alpha_b_fudge: Option<f64>,
    },
    /// Generate a deterministic initial-condition snapshot (`step = 0`) from
    /// a validated universe TOML configuration and save it atomically.
    Init {
        /// Path to the TOML configuration file (must include `[domain]` and
        /// `[initial_conditions]`).
        config: PathBuf,
        /// Destination path for the output JSON snapshot.
        #[arg(short, long)]
        output: PathBuf,
        #[command(flatten)]
        write: WritePolicyArgs,
        /// Write compact single-line JSON instead of pretty-printed JSON.
        #[arg(long)]
        compact: bool,
    },
    /// Verify a versioned JSON snapshot (format version, SHA-256 digest, and
    /// semantic invariants) and print a summary.
    Inspect {
        /// Path to the JSON snapshot file.
        snapshot: PathBuf,
    },
    /// Run a simulation from a TOML `--config` (generating ICs) or an existing
    /// `--from` snapshot until a stopping condition is reached.
    Run {
        /// Path to a validated universe TOML config (supplies ICs when `--from`
        /// is omitted, and supplies `[integrator]` / timeline defaults).
        #[arg(long)]
        config: Option<PathBuf>,
        /// Path to an existing verified JSON snapshot to start from.
        #[arg(long, conflicts_with = "resume_latest")]
        from: Option<PathBuf>,
        /// Start from the highest-step checkpoint found under this directory
        /// (scans rotated `recent/` + `milestones/` and legacy flat files).
        #[arg(long)]
        resume_latest: Option<PathBuf>,
        #[command(flatten)]
        stop: StopArgs,
        #[command(flatten)]
        integ: IntegratorOverrideArgs,
        #[command(flatten)]
        out: RunOutputArgs,
        #[command(flatten)]
        write: WritePolicyArgs,
    },
    /// Resume a simulation cleanly from a verified JSON checkpoint (`--from`).
    Resume {
        /// Path to an existing verified JSON snapshot checkpoint.
        #[arg(
            long,
            required_unless_present = "resume_latest",
            conflicts_with = "resume_latest"
        )]
        from: Option<PathBuf>,
        /// Resume from the highest-step checkpoint found under this directory
        /// (scans rotated `recent/` + `milestones/` and legacy flat files).
        #[arg(long)]
        resume_latest: Option<PathBuf>,
        /// Optional matching TOML config supplying `[integrator]` / timeline defaults.
        #[arg(long)]
        config: Option<PathBuf>,
        #[command(flatten)]
        stop: StopArgs,
        #[command(flatten)]
        integ: IntegratorOverrideArgs,
        #[command(flatten)]
        out: RunOutputArgs,
        #[command(flatten)]
        write: WritePolicyArgs,
    },
    /// Advance a verified snapshot by `--count` steps (default `1`) and write
    /// the resulting snapshot atomically.
    Step {
        /// Path to an existing verified JSON snapshot.
        #[arg(long)]
        from: PathBuf,
        /// Destination path for the stepped JSON snapshot.
        #[arg(short = 'o', long, alias = "checkpoint")]
        output: PathBuf,
        /// Optional matching TOML config supplying `[integrator]` defaults.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Number of integration steps to take (default `1`).
        #[arg(long, default_value_t = 1)]
        count: u64,
        /// Optional diagnostics CSV path.
        #[arg(long)]
        diagnostics: Option<PathBuf>,
        /// Optional event-log JSON path.
        #[arg(long)]
        events: Option<PathBuf>,
        /// Write compact single-line JSON snapshot.
        #[arg(long)]
        compact: bool,
        #[command(flatten)]
        integ: IntegratorOverrideArgs,
        #[command(flatten)]
        write: WritePolicyArgs,
    },
    /// Compute cosmological and mechanical summary statistics for a verified snapshot.
    Stats {
        /// Path to the JSON snapshot file.
        snapshot: PathBuf,
        /// Emit pretty-printed JSON instead of human-readable text.
        #[arg(long)]
        json: bool,
        /// Also evaluate gravitational potential energy, total energy, and virial ratio.
        #[arg(long)]
        with_gravity: bool,
        /// Plummer softening value for `--with-gravity`.
        #[arg(long)]
        softening: Option<f64>,
        /// Unit for `--softening` (default `m`).
        #[arg(long, value_enum, default_value_t = CliSofteningUnit::M)]
        softening_unit: CliSofteningUnit,
        /// Allow `softening = 0` for `--with-gravity` on `analytic_benchmark` snapshots.
        #[arg(long)]
        allow_zero_softening: bool,
        #[command(flatten)]
        solver: StatsSolverArgs,
    },
    /// Detect Friends-of-Friends (FoF) halos in a verified snapshot with binding check.
    Halos {
        /// Path to the JSON snapshot file.
        snapshot: PathBuf,
        /// Dimensionless FoF linking-length fraction `b` (periodic mode: `l = b * L / N^(1/3)`).
        #[arg(long = "linking-length-b", default_value_t = DEFAULT_FOF_LINKING_LENGTH_B)]
        linking_length_b: f64,
        /// Explicit linking length in Mpc (required for `isolated_cartesian` snapshots).
        #[arg(long = "linking-length-mpc")]
        linking_length_mpc: Option<f64>,
        /// Minimum member particle count `N_min >= 2`.
        #[arg(long = "min-particles", default_value_t = DEFAULT_FOF_MIN_PARTICLES)]
        min_particles: usize,
        /// Minimum total halo mass in nominal solar masses (`>= 0`).
        #[arg(long = "min-mass-msun", default_value_t = 0.0)]
        min_mass_msun: f64,
        /// Overdensity `Delta_c` relative to `rho_crit(a)` for the virial-radius proxy.
        #[arg(long = "virial-overdensity", default_value_t = DEFAULT_VIRIAL_OVERDENSITY)]
        virial_overdensity: f64,
        /// Plummer softening length in Mpc (comoving if periodic) for binding potential `U`.
        #[arg(long = "softening-mpc", default_value_t = 0.0)]
        softening_mpc: f64,
        /// Retain only gravitationally bound halos (`K + U < 0`).
        #[arg(long)]
        bound_only: bool,
        /// Omit per-halo `member_ids` lists from the output catalog JSON.
        #[arg(long)]
        no_member_ids: bool,
        /// Maximum group size for exact `O(k^2)` pairwise binding-potential evaluation.
        #[arg(long, default_value_t = DEFAULT_BINDING_EXACT_LIMIT)]
        binding_exact_limit: usize,
        /// Optional path to save the SHA-256-sealed halo catalog JSON atomically.
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Optional path to save a `HaloDetected` JSON event log atomically.
        #[arg(long)]
        events: Option<PathBuf>,
        /// Emit compact single-line JSON for `--output` / `--events`.
        #[arg(long)]
        compact: bool,
        /// Print the full halo catalog JSON to stdout instead of a summary table.
        #[arg(long)]
        json: bool,
        /// Overwrite policy for `--output` and `--events`.
        #[command(flatten)]
        write: WritePolicyArgs,
    },
    /// Export the read-only observation record of a verified snapshot (Stage
    /// B): versioned JSON with object identities, real properties, model
    /// provenance, causal event references, and honest spatial status —
    /// never invented coordinates.
    Observation {
        /// Path to the JSON snapshot file (fresh, restored, or evolved).
        snapshot: PathBuf,
        /// Validated universe TOML config: supplies the evolution-model
        /// identity and is cross-checked against the snapshot's config hash.
        #[arg(long)]
        config: Option<PathBuf>,
        /// Include Friends-of-Friends halos detected over the particle data
        /// (documented detection; real coordinates).
        #[arg(long)]
        halos: bool,
        /// Dimensionless FoF linking-length fraction `b` (with `--halos`).
        #[arg(long = "linking-length-b", default_value_t = DEFAULT_FOF_LINKING_LENGTH_B)]
        linking_length_b: f64,
        /// Minimum member particle count `N_min >= 2` (with `--halos`).
        #[arg(long = "min-particles", default_value_t = DEFAULT_FOF_MIN_PARTICLES)]
        min_particles: usize,
        /// Destination path for the observation export JSON.
        #[arg(short, long)]
        output: PathBuf,
        /// Emit compact single-line JSON instead of pretty-printed JSON.
        #[arg(long)]
        compact: bool,
        /// Overwrite policy for `--output`.
        #[command(flatten)]
        write: WritePolicyArgs,
    },
    /// Atomically export a verified snapshot to particle CSV, summary JSON, or JSON snapshot.
    Export {
        /// Path to the input JSON snapshot file.
        snapshot: PathBuf,
        /// Destination output file path.
        #[arg(short, long)]
        output: PathBuf,
        /// Output format (`particles-csv`, `summary-json`, or `snapshot-json`).
        #[arg(long, value_enum, default_value_t = CliExportFormat::ParticlesCsv)]
        format: CliExportFormat,
        /// For `snapshot-json`, emit compact single-line JSON.
        #[arg(long)]
        compact: bool,
        /// For `summary-json`, include gravitational potential energy.
        #[arg(long)]
        with_gravity: bool,
        /// Plummer softening value for `--with-gravity`.
        #[arg(long)]
        softening: Option<f64>,
        /// Unit for `--softening` (default `m`).
        #[arg(long, value_enum, default_value_t = CliSofteningUnit::M)]
        softening_unit: CliSofteningUnit,
        /// Allow `softening = 0` for `--with-gravity` on `analytic_benchmark` snapshots.
        #[arg(long)]
        allow_zero_softening: bool,
        #[command(flatten)]
        solver: StatsSolverArgs,
        #[command(flatten)]
        write: WritePolicyArgs,
    },
    /// Compute the isotropic 3D CIC matter power spectrum `P(k)` of a periodic snapshot.
    PowerSpectrum {
        /// Path to the JSON snapshot file (must be `comoving_periodic`).
        snapshot: PathBuf,
        /// Cubic CIC mesh cells per side (even, `8..=256`; default `32`).
        #[arg(long, default_value_t = 32)]
        grid: usize,
        /// Number of radial `k` bins (default `grid / 2`).
        #[arg(long)]
        bins: Option<usize>,
        /// Optional shared maximum analysis wavenumber in Mpc^-1 (no greater than the grid limit).
        #[arg(long)]
        k_max: Option<f64>,
        /// Radial `k`-bin spacing (`linear` or `log`; default `linear`).
        #[arg(long, value_enum, default_value_t = CliBinSpacing::Linear)]
        spacing: CliBinSpacing,
        /// Extend bins past `k_Nyq` up to the cubic corner `√3 k_Nyq`.
        #[arg(long)]
        include_corner_modes: bool,
        /// Disable `sinc⁻⁴` CIC window deconvolution.
        #[arg(long)]
        no_deconvolve: bool,
        /// Interlaced two-grid painting (removes odd aliasing images; Sefusatti et al. 2016).
        #[arg(long)]
        interlaced: bool,
        /// Optional output path for the SHA-256-sealed JSON power spectrum.
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Emit compact single-line JSON when writing `--output`.
        #[arg(long)]
        compact: bool,
        /// Print JSON directly to stdout instead of a formatted table.
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        write: WritePolicyArgs,
    },

    /// Compare Fourier amplitudes/phases for two periodic snapshots at the same box and epoch.
    CrossPowerSpectrum {
        /// First verified JSON snapshot.
        snapshot_a: PathBuf,
        /// Second verified JSON snapshot.
        snapshot_b: PathBuf,
        /// CIC mesh cells per side (even, `8..=256`; default `32`).
        #[arg(long, default_value_t = 32)]
        grid: usize,
        /// Number of radial bins (default `grid / 2`).
        #[arg(long)]
        bins: Option<usize>,
        /// Shared maximum analysis wavenumber in Mpc^-1.
        #[arg(long)]
        k_max: Option<f64>,
        /// Radial bin spacing.
        #[arg(long, value_enum, default_value_t = CliBinSpacing::Linear)]
        spacing: CliBinSpacing,
        /// Extend bins to the cubic corner beyond `k_Nyq`.
        #[arg(long)]
        include_corner_modes: bool,
        /// Disable CIC assignment-window deconvolution.
        #[arg(long)]
        no_deconvolve: bool,
        /// Interlace two half-cell-offset meshes.
        #[arg(long)]
        interlaced: bool,
        /// Optional JSON output path.
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Compact JSON output.
        #[arg(long)]
        compact: bool,
        #[command(flatten)]
        write: WritePolicyArgs,
    },

    /// Deterministic initial-condition Fourier-field diagnostics (Stage D
    /// Part III §7): validates the generated realization directly against
    /// the input power spectrum before any evolution.
    IcDiagnostics {
        /// Path to the universe TOML configuration.
        config: PathBuf,
        /// Optional output path for the JSON diagnostics export.
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Summary only (no per-mode table) when writing JSON.
        #[arg(long)]
        summary_only: bool,
        /// Number of logarithmic target-spectrum samples over 1e-4..2 Mpc^-1 (minimum 2).
        #[arg(long, default_value_t = 32)]
        spectrum_samples: usize,
        #[command(flatten)]
        write: WritePolicyArgs,
    },
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(msg) => {
            eprintln!("error: {msg}");
            ExitCode::FAILURE
        }
    }
}

fn run(cli: Cli) -> Result<(), String> {
    match cli.command {
        Command::Validate { config } => cmd_validate(&config),
        Command::Cosmology { config, z, a } => cmd_cosmology(&config, z, a),
        Command::Recombination {
            config,
            z_initial,
            steps,
            x_h,
            y_he,
            alpha_b_fudge,
        } => cmd_recombination(&config, z_initial, steps, x_h, y_he, alpha_b_fudge),
        Command::Init {
            config,
            output,
            write,
            compact,
        } => cmd_init(
            &config,
            &output,
            write.policy(WritePolicy::CreateNew),
            !compact,
        ),
        Command::Inspect { snapshot } => cmd_inspect(&snapshot),
        Command::Run {
            config,
            from,
            resume_latest,
            stop,
            integ,
            out,
            write,
        } => cmd_run(
            config.as_deref(),
            match (from.as_deref(), resume_latest.as_deref()) {
                (Some(_), Some(_)) => {
                    return Err("`--from` and `--resume-latest` are mutually exclusive".to_owned());
                }
                (Some(p), None) => StartFrom::Snapshot(p),
                (None, Some(d)) => StartFrom::LatestCheckpoint(d),
                (None, None) => StartFrom::None,
            },
            false,
            &stop,
            &integ,
            &out,
            &write,
        ),
        Command::Resume {
            from,
            resume_latest,
            config,
            stop,
            integ,
            out,
            write,
        } => cmd_run(
            config.as_deref(),
            match (from.as_deref(), resume_latest.as_deref()) {
                (Some(_), Some(_)) => {
                    return Err("`--from` and `--resume-latest` are mutually exclusive".to_owned());
                }
                (Some(p), None) => StartFrom::Snapshot(p),
                (None, Some(d)) => StartFrom::LatestCheckpoint(d),
                (None, None) => StartFrom::None,
            },
            true,
            &stop,
            &integ,
            &out,
            &write,
        ),
        Command::Step {
            from,
            output,
            config,
            count,
            diagnostics,
            events,
            compact,
            integ,
            write,
        } => {
            if count == 0 {
                return Err("`step --count` must be >= 1".to_owned());
            }
            let stop = StopArgs {
                steps: Some(count),
                to_z: None,
                to_a: None,
                to_time_s: None,
                to_time_yr: None,
                to_time_gyr: None,
            };
            let out = RunOutputArgs {
                checkpoint: Some(output),
                checkpoint_dir: None,
                checkpoint_every: None,
                checkpoint_rotate: false,
                recent_keep: None,
                milestone_every: None,
                milestone_keep: None,
                halos_every: None,
                halos_dir: None,
                fof_b: DEFAULT_FOF_LINKING_LENGTH_B,
                fof_min_particles: DEFAULT_FOF_MIN_PARTICLES,
                fof_min_mass_msun: None,
                fof_bound_only: false,
                diagnostics,
                events,
                compact,
                quiet: false,
            };
            cmd_run(
                config.as_deref(),
                StartFrom::Snapshot(&from),
                true,
                &stop,
                &integ,
                &out,
                &write,
            )
        }
        Command::Stats {
            snapshot,
            json,
            with_gravity,
            softening,
            softening_unit,
            allow_zero_softening,
            solver,
        } => cmd_stats(
            &snapshot,
            json,
            with_gravity,
            softening,
            softening_unit.into(),
            allow_zero_softening,
            &solver,
        ),
        Command::Halos {
            snapshot,
            linking_length_b,
            linking_length_mpc,
            min_particles,
            min_mass_msun,
            virial_overdensity,
            softening_mpc,
            bound_only,
            no_member_ids,
            binding_exact_limit,
            output,
            events,
            compact,
            json,
            write,
        } => cmd_halos(
            &snapshot,
            FofParams {
                linking_length_b,
                explicit_linking_length_m: linking_length_mpc.map(|x| x * MEGAPARSEC_M),
                min_particles,
                min_mass_kg: min_mass_msun * NOMINAL_SOLAR_MASS_KG,
                virial_overdensity,
                softening_m: softening_mpc * MEGAPARSEC_M,
                bound_only,
                include_member_ids: !no_member_ids,
                binding_exact_limit,
            },
            output.as_deref(),
            events.as_deref(),
            !compact,
            json,
            write.policy(WritePolicy::CreateNew),
        ),
        Command::Observation {
            snapshot,
            config,
            halos,
            linking_length_b,
            min_particles,
            output,
            compact,
            write,
        } => cmd_observation(
            &snapshot,
            config.as_deref(),
            halos.then_some(FofParams {
                linking_length_b,
                explicit_linking_length_m: None,
                min_particles,
                min_mass_kg: 0.0,
                virial_overdensity: DEFAULT_VIRIAL_OVERDENSITY,
                softening_m: 0.0,
                bound_only: false,
                include_member_ids: false,
                binding_exact_limit: DEFAULT_BINDING_EXACT_LIMIT,
            }),
            &output,
            !compact,
            write.policy(WritePolicy::CreateNew),
        ),
        Command::Export {
            snapshot,
            output,
            format,
            compact,
            with_gravity,
            softening,
            softening_unit,
            allow_zero_softening,
            solver,
            write,
        } => cmd_export(
            &snapshot,
            &output,
            format,
            !compact,
            with_gravity,
            softening,
            softening_unit.into(),
            allow_zero_softening,
            &solver,
            write.policy(WritePolicy::CreateNew),
        ),
        Command::PowerSpectrum {
            snapshot,
            grid,
            bins,
            k_max,
            spacing,
            include_corner_modes,
            no_deconvolve,
            interlaced,
            output,
            compact,
            json,
            write,
        } => cmd_power_spectrum(
            &snapshot,
            PowerSpectrumParams {
                n_grid: grid,
                k_max_mpc_inv: k_max,
                n_bins: bins,
                spacing: spacing.into(),
                include_corner_modes,
                deconvolve_cic: !no_deconvolve,
                interlaced,
            },
            output.as_deref(),
            !compact,
            json,
            write.policy(WritePolicy::CreateNew),
        ),
        Command::CrossPowerSpectrum {
            snapshot_a,
            snapshot_b,
            grid,
            bins,
            k_max,
            spacing,
            include_corner_modes,
            no_deconvolve,
            interlaced,
            output,
            compact,
            write,
        } => cmd_cross_power_spectrum(
            &snapshot_a,
            &snapshot_b,
            PowerSpectrumParams {
                n_grid: grid,
                k_max_mpc_inv: k_max,
                n_bins: bins,
                spacing: spacing.into(),
                include_corner_modes,
                deconvolve_cic: !no_deconvolve,
                interlaced,
            },
            output.as_deref(),
            !compact,
            write.policy(WritePolicy::CreateNew),
        ),
        Command::IcDiagnostics {
            config,
            output,
            summary_only,
            spectrum_samples,
            write,
        } => cmd_ic_diagnostics(
            &config,
            output.as_deref(),
            summary_only,
            spectrum_samples,
            write.policy(WritePolicy::CreateNew),
        ),
    }
}

fn ensure_parent_dir(path: &Path) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|e| {
                format!(
                    "failed to create parent directory `{}`: {e}",
                    parent.display()
                )
            })?;
        }
    }
    Ok(())
}

fn apply_integrator_overrides(
    base: &mut EngineConfig,
    ov: &IntegratorOverrideArgs,
) -> Result<(), String> {
    if let Some(dln_a) = ov.dln_a {
        base.timestep = TimestepController::FixedDlnA { dln_a };
    } else if let Some(dt) = ov.dt_s {
        base.timestep = TimestepController::FixedDt { dt_s: dt };
    } else if let Some(dt) = ov.dt_day {
        base.timestep = TimestepController::FixedDt {
            dt_s: dt * JULIAN_DAY_S,
        };
    } else if let Some(dt) = ov.dt_yr {
        base.timestep = TimestepController::FixedDt {
            dt_s: dt * JULIAN_YEAR_S,
        };
    } else if let Some(dt) = ov.dt_myr {
        base.timestep = TimestepController::FixedDt { dt_s: dt * MYR_S };
    } else if let Some(dt) = ov.dt_gyr {
        base.timestep = TimestepController::FixedDt { dt_s: dt * GYR_S };
    } else if ov.adaptive {
        let min_dt_s = ov
            .min_dt_s
            .ok_or_else(|| "`--adaptive` requires `--min-dt-s`".to_owned())?;
        let max_dt_s = ov
            .max_dt_s
            .ok_or_else(|| "`--adaptive` requires `--max-dt-s`".to_owned())?;
        base.timestep = TimestepController::AdaptiveCfl {
            eta: ov.eta.unwrap_or(DEFAULT_ADAPTIVE_ETA),
            min_dt_s,
            max_dt_s,
            min_dln_a: ov.min_dln_a,
            max_dln_a: ov.max_dln_a,
            error_on_min_dt: ov.error_on_min_dt,
        };
    } else if let TimestepController::AdaptiveCfl {
        eta,
        min_dt_s,
        max_dt_s,
        min_dln_a,
        max_dln_a,
        error_on_min_dt,
    } = &mut base.timestep
    {
        if let Some(v) = ov.eta {
            *eta = v;
        }
        if let Some(v) = ov.min_dt_s {
            *min_dt_s = v;
        }
        if let Some(v) = ov.max_dt_s {
            *max_dt_s = v;
        }
        if let Some(v) = ov.min_dln_a {
            *min_dln_a = Some(v);
        }
        if let Some(v) = ov.max_dln_a {
            *max_dln_a = Some(v);
        }
        if ov.error_on_min_dt {
            *error_on_min_dt = true;
        }
    }

    if let Some(val) = ov.softening {
        base.softening.value = val;
    }
    if let Some(unit) = ov.softening_unit {
        base.softening.unit = unit.into();
    }
    if ov.allow_zero_softening {
        base.softening.allow_zero = true;
    }

    let any_exp_ewald =
        ov.ewald_alpha.is_some() || ov.ewald_r_cut.is_some() || ov.ewald_k_cut.is_some();
    let any_pm = ov.pm_grid.is_some()
        || ov.pm_gradient.is_some()
        || ov.pm_smoothing_cells.is_some()
        || ov.pm_deconvolve_cic;
    let any_pppm = ov.pppm_split_cells.is_some() || ov.pppm_cutoff_factor.is_some();
    if ov.ewald_preset.is_some() && any_exp_ewald {
        return Err(
            "specify either `--ewald-preset` or explicit `--ewald-alpha/r-cut/k-cut`, not both"
                .to_owned(),
        );
    }

    let target_kind = match ov.gravity_solver {
        Some(k) => k,
        None => match base.comoving_solver {
            ComovingSolverConfig::Ewald(_) => {
                if any_pppm {
                    CliGravitySolver::Pppm
                } else if any_pm && ov.ewald_preset.is_none() && !any_exp_ewald {
                    return Err(
                        "specify `--gravity-solver pm` or `--gravity-solver pppm` alongside `--pm-*` flags"
                            .to_owned(),
                    );
                } else {
                    CliGravitySolver::Ewald
                }
            }
            ComovingSolverConfig::Pm(_) => CliGravitySolver::Pm,
            ComovingSolverConfig::Pppm(_) => CliGravitySolver::Pppm,
        },
    };

    if ov.gravity_solver.is_some()
        || ov.ewald_preset.is_some()
        || any_exp_ewald
        || any_pm
        || any_pppm
    {
        match target_kind {
            CliGravitySolver::Ewald => {
                if any_pm || any_pppm {
                    return Err("`--pm-*`/`--pppm-*` are incompatible with Ewald solver".to_owned());
                }
                let ewald = if let Some(preset) = ov.ewald_preset {
                    preset.into()
                } else if any_exp_ewald {
                    let (Some(a), Some(rc), Some(kc)) =
                        (ov.ewald_alpha, ov.ewald_r_cut, ov.ewald_k_cut)
                    else {
                        return Err("explicit Ewald override requires all three of `--ewald-alpha`, `--ewald-r-cut`, `--ewald-k-cut`".to_owned());
                    };
                    EwaldParams::new(a, rc, kc).map_err(|e| e.to_string())?
                } else if let ComovingSolverConfig::Ewald(p) = base.comoving_solver {
                    p
                } else {
                    EwaldParams::standard()
                };
                base.comoving_solver = ComovingSolverConfig::Ewald(ewald);
            }
            CliGravitySolver::Pm => {
                if ov.ewald_preset.is_some() || any_exp_ewald || any_pppm {
                    return Err(
                        "`--ewald-*`/`--pppm-*` are incompatible with `--gravity-solver pm`"
                            .to_owned(),
                    );
                }
                let prev = match base.comoving_solver {
                    ComovingSolverConfig::Pm(p) => Some(p),
                    _ => None,
                };
                let ng = ov
                    .pm_grid
                    .or_else(|| prev.map(|p| p.n_grid()))
                    .ok_or_else(|| "`--gravity-solver pm` requires `--pm-grid`".to_owned())?;
                let grad = ov
                    .pm_gradient
                    .map(Into::into)
                    .or_else(|| prev.map(|p| p.gradient()))
                    .unwrap_or(PmGradient::FourthOrderFd);
                let smooth = ov
                    .pm_smoothing_cells
                    .or_else(|| prev.map(|p| p.smoothing_cells()))
                    .unwrap_or(0.0);
                let deconv = ov.pm_deconvolve_cic || prev.is_some_and(|p| p.deconvolve_cic());
                base.comoving_solver = ComovingSolverConfig::Pm(
                    PmParams::new(ng, grad, smooth, deconv).map_err(|e| e.to_string())?,
                );
            }
            CliGravitySolver::Pppm => {
                if ov.ewald_preset.is_some()
                    || any_exp_ewald
                    || ov.pm_smoothing_cells.is_some()
                    || ov.pm_deconvolve_cic
                {
                    return Err(
                        "`--ewald-*`/`--pm-smoothing-cells`/`--pm-deconvolve-cic` are incompatible with `--gravity-solver pppm`"
                            .to_owned(),
                    );
                }
                let prev = match base.comoving_solver {
                    ComovingSolverConfig::Pppm(p) => Some(p),
                    _ => None,
                };
                let ng = ov
                    .pm_grid
                    .or_else(|| prev.map(|p| p.n_grid()))
                    .ok_or_else(|| "`--gravity-solver pppm` requires `--pm-grid`".to_owned())?;
                let grad = ov
                    .pm_gradient
                    .map(Into::into)
                    .or_else(|| prev.map(|p| p.gradient()))
                    .unwrap_or(PmGradient::Spectral);
                let rs = ov
                    .pppm_split_cells
                    .or_else(|| prev.map(|p| p.split_cells()))
                    .unwrap_or(DEFAULT_PPPM_SPLIT_CELLS);
                let cf = ov
                    .pppm_cutoff_factor
                    .or_else(|| prev.map(|p| p.cutoff_factor()))
                    .unwrap_or(DEFAULT_PPPM_CUTOFF_FACTOR);
                base.comoving_solver = ComovingSolverConfig::Pppm(
                    PppmParams::new(ng, rs, cf, grad).map_err(|e| e.to_string())?,
                );
            }
        }
    }

    if let Some(ms) = ov.max_steps {
        if ms == 0 {
            return Err("`--max-steps` must be >= 1".to_owned());
        }
        base.max_steps = Some(ms);
    }
    if let Some(every) = ov.diagnostics_every {
        if every == 0 {
            return Err("`--diagnostics-every` must be >= 1".to_owned());
        }
        base.diagnostics_every_steps = every;
    }
    Ok(())
}

fn has_explicit_timestep(ov: &IntegratorOverrideArgs) -> bool {
    ov.dln_a.is_some()
        || ov.dt_s.is_some()
        || ov.dt_day.is_some()
        || ov.dt_yr.is_some()
        || ov.dt_myr.is_some()
        || ov.dt_gyr.is_some()
        || ov.adaptive
}

fn resolve_stop_target(
    stop: &StopArgs,
    default_a_final: Option<ScaleFactor>,
    frame: CoordinateFrame,
) -> Result<RunTarget, String> {
    if let Some(n) = stop.steps {
        Ok(RunTarget::Steps(n))
    } else if let Some(zv) = stop.to_z {
        Ok(RunTarget::Redshift(
            Redshift::new(zv).map_err(|e| e.to_string())?,
        ))
    } else if let Some(av) = stop.to_a {
        Ok(RunTarget::ScaleFactor(
            ScaleFactor::new(av).map_err(|e| e.to_string())?,
        ))
    } else if let Some(ts) = stop.to_time_s {
        Ok(RunTarget::CosmicTime(
            CosmicTime::from_seconds(ts).map_err(|e| e.to_string())?,
        ))
    } else if let Some(ty) = stop.to_time_yr {
        Ok(RunTarget::CosmicTime(
            CosmicTime::from_yr(ty).map_err(|e| e.to_string())?,
        ))
    } else if let Some(tg) = stop.to_time_gyr {
        Ok(RunTarget::CosmicTime(
            CosmicTime::from_gyr(tg).map_err(|e| e.to_string())?,
        ))
    } else if let Some(a_fin) = default_a_final {
        if frame == CoordinateFrame::ComovingPeriodic {
            Ok(RunTarget::EndOfTimeline(a_fin))
        } else {
            Err("isolated_cartesian runs require an explicit stop flag (`--steps` or `--to-time-*`)".to_owned())
        }
    } else {
        Err("specify a stopping condition (`--steps`, `--to-z`, `--to-a`, or `--to-time-*`), or supply `--config` for comoving timeline end".to_owned())
    }
}

/// Where a `run`/`resume` starts from (exactly one source, resolved up front).
enum StartFrom<'a> {
    /// Generate initial conditions from the config.
    None,
    /// Explicit verified snapshot path.
    Snapshot(&'a Path),
    /// Highest-step checkpoint under this directory.
    LatestCheckpoint(&'a Path),
}

fn cmd_run(
    config_path: Option<&Path>,
    start: StartFrom<'_>,
    resumed: bool,
    stop: &StopArgs,
    integ_ov: &IntegratorOverrideArgs,
    out: &RunOutputArgs,
    write: &WritePolicyArgs,
) -> Result<(), String> {
    // Resolve the start source (`--from` or `--resume-latest`) to a path.
    let latest_owned: Option<PathBuf> = match start {
        StartFrom::None => None,
        StartFrom::Snapshot(p) => Some(p.to_path_buf()),
        StartFrom::LatestCheckpoint(dir) => {
            let found = find_latest_checkpoint(dir).map_err(|e| e.to_string())?;
            Some(found.ok_or_else(|| format!("no checkpoint found under `{}`", dir.display()))?)
        }
    };
    let from_path = latest_owned.as_deref();
    if config_path.is_none() && from_path.is_none() {
        return Err("`run` requires `--config <path>` and/or `--from <snapshot.json>` (or `--resume-latest <dir>`)".to_owned());
    }

    let validated = match config_path {
        Some(p) => Some(load_and_validate_config(p).map_err(|e| e.to_string())?),
        None => None,
    };

    // P13: refuse configurations whose pre-init memory estimate exceeds the
    // budget (never silently lower resolution).
    if let Some(cfg) = &validated {
        let est = estimate_run_memory(cfg);
        if !est.within_budget {
            return Err(format!(
                "P13 memory check failed: estimated {} B peak (init {}, evolve {}, io {}) exceeds budget {} B (N={:?}, G={:?}). Raise COSMOGENESIS_MEMORY_BUDGET_BYTES or reduce the problem size.",
                est.total_bytes,
                est.init_bytes,
                est.evolve_bytes,
                est.io_bytes,
                est.budget_bytes,
                est.n_particles,
                est.pm_grid
            ));
        }
    }

    let (snapshot, owned_from_ic) = match from_path {
        Some(p) => {
            let env = load_snapshot(p).map_err(|e| e.to_string())?;
            if let Some(cfg) = &validated {
                Simulation::verify_config_compatible_with_snapshot(cfg, &env)
                    .map_err(|e| e.to_string())?;
            }
            (env, false)
        }
        None => {
            let cfg = validated.as_ref().expect("checked above");
            let gen_ic = generate_initial_conditions(cfg).map_err(|e| e.to_string())?;
            (gen_ic.snapshot, true)
        }
    };

    let frame = snapshot.payload.state.coordinate_frame;
    let mut engine_cfg = if let Some(cfg) = &validated {
        if cfg.integrator.is_some() {
            EngineConfig::from_validated_config(cfg).map_err(|e| e.to_string())?
        } else if frame == CoordinateFrame::ComovingPeriodic {
            let mut c = EngineConfig::default_for_comoving_snapshot(&snapshot)
                .map_err(|e| e.to_string())?;
            c.expected_config_sha256 = Some(cfg.config_sha256.clone());
            c
        } else if has_explicit_timestep(integ_ov) && integ_ov.softening.is_some() {
            EngineConfig {
                softening: SofteningSpec {
                    value: integ_ov.softening.unwrap(),
                    unit: integ_ov.softening_unit.map_or(SofteningUnit::M, Into::into),
                    allow_zero: integ_ov.allow_zero_softening,
                },
                timestep: TimestepController::FixedDt { dt_s: 1.0 },
                comoving_solver: ComovingSolverConfig::default(),
                max_steps: None,
                diagnostics_every_steps: 1,
                write_policy: WritePolicy::CreateNew,
                pretty_snapshots: true,
                expected_config_sha256: Some(cfg.config_sha256.clone()),
            }
        } else {
            return Err("config has no `[integrator]` section and isolated_cartesian runs require explicit `--dt-*` and `--softening`".to_owned());
        }
    } else if frame == CoordinateFrame::ComovingPeriodic {
        EngineConfig::default_for_comoving_snapshot(&snapshot).map_err(|e| e.to_string())?
    } else if has_explicit_timestep(integ_ov) && integ_ov.softening.is_some() {
        EngineConfig {
            softening: SofteningSpec {
                value: integ_ov.softening.unwrap(),
                unit: integ_ov.softening_unit.map_or(SofteningUnit::M, Into::into),
                allow_zero: integ_ov.allow_zero_softening,
            },
            timestep: TimestepController::FixedDt { dt_s: 1.0 },
            comoving_solver: ComovingSolverConfig::default(),
            max_steps: None,
            diagnostics_every_steps: 1,
            write_policy: WritePolicy::CreateNew,
            pretty_snapshots: true,
            expected_config_sha256: None,
        }
    } else {
        return Err(
            "isolated_cartesian snapshot requires `--config` with `[integrator]` (or explicit `--dt-*` and `--softening`)"
                .to_owned(),
        );
    };

    apply_integrator_overrides(&mut engine_cfg, integ_ov)?;

    let policy = write.policy(engine_cfg.write_policy);
    let pretty = if out.compact {
        false
    } else {
        engine_cfg.pretty_snapshots
    };

    let target = resolve_stop_target(stop, validated.as_ref().map(|c| c.a_final), frame)?;

    let periodic_every = out.checkpoint_every.or_else(|| {
        validated
            .as_ref()
            .and_then(|c| c.output.as_ref())
            .and_then(|o| o.checkpoint_every_steps)
    });
    if out.checkpoint_every.is_some() && out.checkpoint_dir.is_none() {
        return Err("`--checkpoint-every` requires `--checkpoint-dir`".to_owned());
    }
    let rotation = if out.checkpoint_rotate
        || out.recent_keep.is_some()
        || out.milestone_every.is_some()
        || out.milestone_keep.is_some()
    {
        let mut rot = CheckpointRotation::default();
        if let Some(k) = out.recent_keep {
            rot.recent_keep = k;
        }
        if let Some(n) = out.milestone_every {
            rot.milestone_every = n;
        }
        if let Some(m) = out.milestone_keep {
            rot.milestone_keep = m;
        }
        rot.validate().map_err(|e| e.to_string())?;
        Some(rot)
    } else {
        None
    };
    if rotation.is_some() && out.checkpoint_dir.is_none() {
        return Err(
            "`--checkpoint-rotate` / `--recent-keep` / `--milestone-*` require `--checkpoint-dir`"
                .to_owned(),
        );
    }
    let periodic_cfg = if let Some(dir) = out.checkpoint_dir.as_deref() {
        let every = periodic_every
            .ok_or_else(|| "`--checkpoint-dir` requires `--checkpoint-every`".to_owned())?;
        fs::create_dir_all(dir)
            .map_err(|e| format!("failed to create checkpoint dir `{}`: {e}", dir.display()))?;
        Some(PeriodicCheckpoint {
            dir,
            every_steps: every,
            policy,
            pretty,
            rotation,
        })
    } else {
        None
    };

    if out.halos_dir.is_some() && out.halos_every.is_none() {
        return Err("`--halos-dir` requires `--halos-every`".to_owned());
    }
    if let Some(dir) = out.halos_dir.as_deref() {
        fs::create_dir_all(dir)
            .map_err(|e| format!("failed to create halos dir `{}`: {e}", dir.display()))?;
    }

    let mut sim =
        Simulation::from_snapshot(&snapshot, engine_cfg.clone(), resumed && !owned_from_ic)
            .map_err(|e| e.to_string())?;

    if let Some(every) = out.halos_every {
        let fof = FofParams {
            linking_length_b: out.fof_b,
            min_particles: out.fof_min_particles,
            min_mass_kg: out.fof_min_mass_msun.unwrap_or(0.0) * NOMINAL_SOLAR_MASS_KG,
            softening_m: sim.softening_m(),
            bound_only: out.fof_bound_only,
            ..FofParams::default()
        };
        sim.set_periodic_halos(Some(PeriodicHaloDetection {
            every_steps: every,
            params: fof,
            dir: out.halos_dir.clone(),
            policy,
            pretty,
        }))
        .map_err(|e| e.to_string())?;
    }

    if !out.quiet {
        let solver_desc = if sim.coordinate_frame() == CoordinateFrame::ComovingPeriodic {
            sim.config().comoving_solver.describe()
        } else {
            "isolated_direct".to_owned()
        };
        println!(
            "SIMULATION START ({}): frame={:?} solver={} N={} step={} a={:.6e} eps={:.4e} m controller={} symplectic={}",
            if resumed { "resumed" } else { "fresh" },
            sim.coordinate_frame(),
            solver_desc,
            sim.particle_count(),
            sim.step_count(),
            sim.scale_factor().get(),
            sim.softening_m(),
            sim.config().timestep.describe(),
            sim.config().timestep.is_symplectic(),
        );
        if resumed && sim.coordinate_frame() == CoordinateFrame::ComovingPeriodic {
            println!(
                "  note: Layzer-Irvine integral is accumulated starting from this resume epoch."
            );
        }
        if let Some(first) = sim.diagnostics().latest() {
            println!("  {}", first.format_console_line());
        }
    }

    let quiet = out.quiet;
    let print_every = sim.config().diagnostics_every_steps;

    // Integrated universe-evolution path (directive Stage A): when the
    // configuration explicitly declares `[universe_evolution]`, the normal
    // run/step/resume workflow drives the UniverseCoupler so subgrid
    // operators advance per step, emissions are recorded with citations, and
    // ordinary checkpoints preserve all coupling state.
    if let Some(evo) = validated
        .as_ref()
        .and_then(|c| c.universe_evolution.as_ref())
    {
        let cfg = validated
            .as_ref()
            .expect("validated present with evolution");
        let coupler_cfg = build_coupler_config(evo, cfg)?;
        println!(
            "UNIVERSE EVOLUTION: structure={} galaxy={} planetary={} hosts={} base_seed={} (cosmology shared from [cosmology]; sigma_8 shared from [initial_conditions])",
            evo.structure_model, evo.galaxy_model, evo.planetary_model, evo.n_hosts, evo.base_seed
        );
        let mut coupler =
            UniverseCoupler::new(sim, engine_cfg, coupler_cfg).map_err(|e| e.to_string())?;
        let summary = coupler
            .run(target, periodic_cfg.as_ref(), |step_out| {
                if !quiet && (step_out.step % print_every == 0 || step_out.reached_target) {
                    println!("  {}", step_out.diagnostic.format_console_line());
                }
            })
            .map_err(|e| e.to_string())?;
        return finish_run(
            coupler.sim_mut(),
            &summary,
            validated.as_ref(),
            out,
            policy,
            pretty,
        );
    }

    let summary = sim
        .run(target, periodic_cfg.as_ref(), |step_out| {
            if !quiet && (step_out.step % print_every == 0 || step_out.reached_target) {
                println!("  {}", step_out.diagnostic.format_console_line());
            }
        })
        .map_err(|e| e.to_string())?;

    finish_run(&mut sim, &summary, validated.as_ref(), out, policy, pretty)
}

/// Builds the coupler configuration from the explicit `[universe_evolution]`
/// declaration. The model identity strings were validated at config parse
/// time; here the cosmological parameters are taken from the ONE true source
/// (the validated `[cosmology]` block) and `sigma_8` from the validated
/// initial conditions — never from buried defaults.
fn build_coupler_config(
    evo: &UniverseEvolutionConfig,
    cfg: &ValidatedUniverseConfig,
) -> Result<CouplerConfig, String> {
    let (sigma_8, n_s, no_wiggle) = match cfg.initial_conditions.as_ref() {
        Some(InitialConditionsConfig::GaussianZeldovich3D {
            sigma_8,
            n_s,
            no_wiggle,
            ..
        }) => (*sigma_8, *n_s, *no_wiggle),
        _ => {
            return Err(
                "`[universe_evolution]` requires `gaussian_zeldovich_3d` initial conditions (the merger-tree variance model derives its sigma_8, n_s and transfer model from them)"
                    .to_owned(),
            );
        }
    };
    Ok(CouplerConfig {
        n_hosts: evo.n_hosts,
        base_seed: evo.base_seed,
        structure_interval: evo.structure_interval,
        galaxy_interval: evo.galaxy_interval,
        planets_interval: evo.planets_interval,
        halo_mass_threshold_msun: evo.halo_mass_threshold_msun,
        host_mass_msun: evo.host_mass_msun,
        end_redshift: evo.end_redshift,
        mass_resolution_msun: evo.mass_resolution_msun,
        smooth_accretion_frac: evo.smooth_accretion_frac,
        delta_omega: evo.delta_omega,
        sigma8: sigma_8,
        n_s,
        no_wiggle,
        omega_m: cfg.cosmology.omega_m().get(),
        omega_lambda: cfg.cosmology.omega_lambda().get(),
    })
}

/// Post-run artifact writing shared by the plain and coupled run paths:
/// final checkpoint, diagnostics CSV, events JSON, and the DONE summary.
fn finish_run(
    sim: &mut Simulation,
    summary: &RunSummary,
    validated: Option<&ValidatedUniverseConfig>,
    out: &RunOutputArgs,
    policy: WritePolicy,
    pretty: bool,
) -> Result<(), String> {
    if let Some(ckpt_path) = out.checkpoint.as_deref() {
        ensure_parent_dir(ckpt_path)?;
        let ck = sim
            .save_checkpoint(ckpt_path, policy, pretty, None)
            .map_err(|e| e.to_string())?;
        println!(
            "CHECKPOINT SAVED: {} ({} bytes, sha256={})",
            ck.path.display(),
            ck.bytes_written,
            ck.payload_sha256
        );
    }

    let diag_path = out.diagnostics.clone().or_else(|| {
        validated
            .and_then(|c| c.output.as_ref())
            .and_then(|o| o.diagnostics_csv.as_ref().map(PathBuf::from))
    });
    if let Some(dp) = diag_path.as_deref() {
        ensure_parent_dir(dp)?;
        let n_bytes = sim
            .diagnostics()
            .save_csv(dp, policy)
            .map_err(|e| e.to_string())?;
        println!(
            "DIAGNOSTICS CSV: {} ({} rows, {} bytes)",
            dp.display(),
            sim.diagnostics().len(),
            n_bytes
        );
    }

    let events_path = out.events.clone().or_else(|| {
        validated
            .and_then(|c| c.output.as_ref())
            .and_then(|o| o.events_json.as_ref().map(PathBuf::from))
    });
    if let Some(ep) = events_path.as_deref() {
        ensure_parent_dir(ep)?;
        let n_bytes = sim
            .events()
            .save_json(ep, policy, pretty)
            .map_err(|e| e.to_string())?;
        println!(
            "EVENTS JSON: {} ({} events, {} bytes)",
            ep.display(),
            sim.events().len(),
            n_bytes
        );
    }

    println!(
        "DONE: status={:?} steps_executed={} final_step={} softening_breach_steps={} events={} halos_detected={} halo_catalogs={} wall={:.3}s",
        summary.status,
        summary.steps_executed,
        summary.final_step,
        summary.softening_breach_steps,
        sim.events().len(),
        summary.total_halos_detected,
        summary.halo_catalogs_saved,
        summary.wall_time_s
    );
    Ok(())
}

fn resolve_stats_solver(s: &StatsSolverArgs) -> Result<ComovingSolverConfig, String> {
    let any_pm = s.pm_grid.is_some()
        || s.pm_gradient.is_some()
        || s.pm_smoothing_cells.is_some()
        || s.pm_deconvolve_cic;
    let any_pppm = s.pppm_split_cells.is_some() || s.pppm_cutoff_factor.is_some();
    let kind = match s.gravity_solver {
        Some(k) => k,
        None if any_pppm => CliGravitySolver::Pppm,
        None if any_pm && s.ewald_preset.is_none() => {
            return Err(
                "specify `--gravity-solver pm` or `--gravity-solver pppm` alongside `--pm-*` flags"
                    .to_owned(),
            );
        }
        None => CliGravitySolver::Ewald,
    };
    match kind {
        CliGravitySolver::Ewald => {
            if any_pm || any_pppm {
                return Err("`--pm-*`/`--pppm-*` are incompatible with Ewald solver".to_owned());
            }
            let p = s
                .ewald_preset
                .map_or_else(EwaldParams::standard, Into::into);
            Ok(ComovingSolverConfig::Ewald(p))
        }
        CliGravitySolver::Pm => {
            if s.ewald_preset.is_some() || any_pppm {
                return Err(
                    "`--ewald-*`/`--pppm-*` are incompatible with `--gravity-solver pm`".to_owned(),
                );
            }
            let ng = s
                .pm_grid
                .ok_or_else(|| "`--gravity-solver pm` requires `--pm-grid`".to_owned())?;
            let grad = s.pm_gradient.map_or(PmGradient::FourthOrderFd, Into::into);
            let smooth = s.pm_smoothing_cells.unwrap_or(0.0);
            let pm =
                PmParams::new(ng, grad, smooth, s.pm_deconvolve_cic).map_err(|e| e.to_string())?;
            Ok(ComovingSolverConfig::Pm(pm))
        }
        CliGravitySolver::Pppm => {
            if s.ewald_preset.is_some() || s.pm_smoothing_cells.is_some() || s.pm_deconvolve_cic {
                return Err("`--ewald-*`/`--pm-smoothing-cells`/`--pm-deconvolve-cic` are incompatible with `--gravity-solver pppm`".to_owned());
            }
            let ng = s
                .pm_grid
                .ok_or_else(|| "`--gravity-solver pppm` requires `--pm-grid`".to_owned())?;
            let grad = s.pm_gradient.map_or(PmGradient::FourthOrderFd, Into::into);
            let rs = s.pppm_split_cells.unwrap_or(DEFAULT_PPPM_SPLIT_CELLS);
            let cf = s.pppm_cutoff_factor.unwrap_or(DEFAULT_PPPM_CUTOFF_FACTOR);
            let pp = PppmParams::new(ng, rs, cf, grad).map_err(|e| e.to_string())?;
            Ok(ComovingSolverConfig::Pppm(pp))
        }
    }
}

fn build_gravity_stats_opts(
    with_gravity: bool,
    frame: CoordinateFrame,
    softening: Option<f64>,
    softening_unit: SofteningUnit,
    allow_zero: bool,
    solver: &StatsSolverArgs,
) -> Result<Option<StatsGravityOptions>, String> {
    if !with_gravity {
        return Ok(None);
    }
    let spec = if let Some(val) = softening {
        SofteningSpec {
            value: val,
            unit: softening_unit,
            allow_zero,
        }
    } else if frame == CoordinateFrame::ComovingPeriodic {
        SofteningSpec {
            value: cosmogenesis_engine::DEFAULT_COMOVING_SOFTENING_GRID_FRACTION,
            unit: SofteningUnit::GridSpacing,
            allow_zero: false,
        }
    } else {
        return Err(
            "`--with-gravity` on isolated_cartesian snapshot requires `--softening`".to_owned(),
        );
    };
    let comoving_solver = if frame == CoordinateFrame::ComovingPeriodic {
        resolve_stats_solver(solver)?
    } else {
        ComovingSolverConfig::Ewald(EwaldParams::standard())
    };
    Ok(Some(StatsGravityOptions {
        softening: spec,
        comoving_solver,
    }))
}

fn cmd_stats(
    path: &Path,
    as_json: bool,
    with_gravity: bool,
    softening: Option<f64>,
    softening_unit: SofteningUnit,
    allow_zero: bool,
    solver: &StatsSolverArgs,
) -> Result<(), String> {
    let env = load_snapshot(path).map_err(|e| e.to_string())?;
    let gopt = build_gravity_stats_opts(
        with_gravity,
        env.payload.state.coordinate_frame,
        softening,
        softening_unit,
        allow_zero,
        solver,
    )?;
    let stats = compute_snapshot_stats(&env, gopt).map_err(|e| e.to_string())?;
    if as_json {
        let s = serde_json::to_string_pretty(&stats).map_err(|e| e.to_string())?;
        println!("{s}");
        return Ok(());
    }
    println!("STATS: {}", path.display());
    println!("  universe_name   : {}", stats.universe_name);
    println!("  ic_class        : {:?}", stats.initial_condition_class);
    println!("  payload_sha256  : {}", stats.payload_sha256);
    println!("  step            : {}", stats.step);
    println!("  scale_factor a  : {:.12e}", stats.scale_factor);
    println!("  redshift z      : {:.12}", stats.redshift);
    match stats.cosmic_time_gyr {
        Some(g) => println!(
            "  cosmic_time     : {:.9} Gyr ({:.9e} s)",
            g,
            stats.cosmic_time_s.unwrap()
        ),
        None => println!("  cosmic_time     : undefined"),
    }
    println!(
        "  H(a)            : {:.6} km s^-1 Mpc^-1 (E={:.6e}, q={:.6}, dom={})",
        stats.hubble_km_s_mpc,
        stats.dimensionless_hubble,
        stats.deceleration_parameter,
        stats.dominant_component
    );
    println!(
        "  Omega(a)        : r={:.6e} m={:.6} k={:.6} L={:.6}",
        stats.omega_r, stats.omega_m, stats.omega_k, stats.omega_lambda
    );
    println!(
        "  frame / vel     : {:?} / {:?}",
        stats.coordinate_frame, stats.velocity_convention
    );
    if let Some(l) = stats.box_size_m {
        println!(
            "  box_size        : {:.6} Mpc ({:.6e} m)",
            l / MEGAPARSEC_M,
            l
        );
    }
    println!(
        "  particles       : {} (DM={}, B={}, C={}, test={})",
        stats.particle_count,
        stats.kind_counts[0],
        stats.kind_counts[1],
        stats.kind_counts[2],
        stats.kind_counts[3]
    );
    println!("  total_mass_kg   : {:.12e}", stats.total_mass_kg);
    println!("  |P| (kg m s^-1) : {:.12e}", stats.momentum_norm_kg_m_s);
    if let Some(l_norm) = stats.angular_momentum_norm_kg_m2_s {
        println!("  |L| (kg m^2 s-1): {:.12e}", l_norm);
    }
    println!("  K (J)           : {:.12e}", stats.kinetic_energy_j);
    if let (Some(sig), Some(ng)) = (stats.rms_overdensity, stats.overdensity_grid_n) {
        println!("  rms_overdensity : {:.6e} (NGP {ng}^3 grid)", sig);
    }
    if let Some(u) = stats.potential_energy_j {
        println!("  U (J)           : {:.12e}", u);
        println!("  E = K + U (J)   : {:.12e}", stats.total_energy_j.unwrap());
        if let Some(q) = stats.virial_ratio {
            println!("  virial 2K/|U|   : {:.6e}", q);
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn cmd_export(
    snapshot_path: &Path,
    output_path: &Path,
    cli_format: CliExportFormat,
    pretty: bool,
    with_gravity: bool,
    softening: Option<f64>,
    softening_unit: SofteningUnit,
    allow_zero: bool,
    solver: &StatsSolverArgs,
    policy: WritePolicy,
) -> Result<(), String> {
    let env = load_snapshot(snapshot_path).map_err(|e| e.to_string())?;
    let format = match cli_format {
        CliExportFormat::ParticlesCsv => ExportFormat::ParticlesCsv,
        CliExportFormat::SummaryJson => ExportFormat::SummaryJson,
        CliExportFormat::SnapshotJson => ExportFormat::SnapshotJson { pretty },
    };
    let gopt = if matches!(format, ExportFormat::SummaryJson) {
        build_gravity_stats_opts(
            with_gravity,
            env.payload.state.coordinate_frame,
            softening,
            softening_unit,
            allow_zero,
            solver,
        )?
    } else {
        None
    };
    ensure_parent_dir(output_path)?;
    let n = export_snapshot(&env, output_path, format, policy, gopt).map_err(|e| e.to_string())?;
    println!(
        "EXPORTED: {} ({:?}, {} bytes)",
        output_path.display(),
        cli_format,
        n
    );
    Ok(())
}

fn cmd_cross_power_spectrum(
    path_a: &Path,
    path_b: &Path,
    params: PowerSpectrumParams,
    output: Option<&Path>,
    pretty: bool,
    policy: WritePolicy,
) -> Result<(), String> {
    let a = load_snapshot(path_a).map_err(|e| e.to_string())?;
    let b = load_snapshot(path_b).map_err(|e| e.to_string())?;
    let spectrum = compute_cross_power_spectrum(&a, &b, &params).map_err(|e| e.to_string())?;
    if let Some(output_path) = output {
        ensure_parent_dir(output_path)?;
        let outcome = spectrum
            .save_atomic(output_path, policy, pretty)
            .map_err(|e| e.to_string())?;
        println!(
            "CROSS POWER SAVED: {} ({} bytes, sha256={})",
            outcome.path.display(),
            outcome.bytes_written,
            outcome.payload_sha256
        );
    } else {
        let bytes = if pretty {
            serde_json::to_vec_pretty(&spectrum)
        } else {
            serde_json::to_vec(&spectrum)
        }
        .map_err(|e| e.to_string())?;
        println!("{}", String::from_utf8(bytes).map_err(|e| e.to_string())?);
    }
    Ok(())
}

fn cmd_power_spectrum(
    snapshot_path: &Path,
    params: PowerSpectrumParams,
    output: Option<&Path>,
    pretty: bool,
    as_json: bool,
    policy: WritePolicy,
) -> Result<(), String> {
    let env = load_snapshot(snapshot_path).map_err(|e| e.to_string())?;
    let spec = compute_power_spectrum(&env, &params).map_err(|e| e.to_string())?;
    if let Some(out_path) = output {
        ensure_parent_dir(out_path)?;
        let res = spec
            .save_atomic(out_path, policy, pretty)
            .map_err(|e| e.to_string())?;
        if !as_json {
            println!(
                "POWER SPECTRUM SAVED: {} ({} bytes, sha256={})",
                res.path.display(),
                res.bytes_written,
                res.payload_sha256
            );
        }
    }
    if as_json {
        let s = serde_json::to_string_pretty(&spec).map_err(|e| e.to_string())?;
        println!("{s}");
        return Ok(());
    }
    let p = &spec.payload;
    println!("POWER SPECTRUM: {}", snapshot_path.display());
    println!(
        "  universe={} step={} a={:.6e} z={:.6} L={:.4} Mpc N_act={}",
        p.universe_name, p.step, p.scale_factor, p.redshift, p.box_size_mpc, p.active_particles
    );
    println!(
        "  grid={}^3 deconvolve_cic={} spacing={:?} k_f={:.5e} k_Nyq={:.5e} Mpc^-1",
        p.params.n_grid,
        p.params.deconvolve_cic,
        p.params.spacing,
        p.k_fundamental_mpc_inv,
        p.k_nyquist_mpc_inv
    );
    println!(
        "  P_shot={:.5e} Mpc^3  sigma_delta_cic={:.5e}  sha256={}",
        p.shot_noise_mpc3, p.cic_rms_overdensity, spec.spectrum_sha256
    );
    println!(
        "  {:>12} {:>8} {:>14} {:>14}",
        "k_mean", "modes", "P_raw[Mpc^3]", "P_sub[Mpc^3]"
    );
    for b in &p.bins {
        if let (Some(pr), Some(ps)) = (b.power_raw_mpc3, b.power_shot_subtracted_mpc3) {
            println!(
                "  {:>12.5e} {:>8} {:>14.5e} {:>14.5e}",
                b.k_mean_mpc_inv, b.mode_count, pr, ps
            );
        } else {
            println!(
                "  {:>12.5e} {:>8} {:>14} {:>14}",
                b.k_mean_mpc_inv, b.mode_count, "-", "-"
            );
        }
    }
    Ok(())
}

fn cmd_validate(path: &Path) -> Result<(), String> {
    let validated = load_and_validate_config(path).map_err(|e| e.to_string())?;
    let c = &validated.cosmology;
    println!("VALID: {}", path.display());
    println!("  name: {}", validated.metadata.name);
    println!("  config_sha256: {}", validated.config_sha256);
    println!(
        "  ic_class: {:?}",
        validated.metadata.initial_condition_class
    );
    println!("  model_kind: {:?}", c.model_kind());
    println!(
        "  H0: {:.6} km s^-1 Mpc^-1 ({:.6e} s^-1)",
        c.h0().as_km_s_mpc(),
        c.h0().as_inv_seconds()
    );
    println!(
        "  Omega_r: {:.12e}  Omega_m: {:.12}  Omega_k: {:.12}  Omega_Lambda: {:.12}",
        c.omega_r().get(),
        c.omega_m().get(),
        c.omega_k().get(),
        c.omega_lambda().get()
    );
    println!(
        "  closure_residual: {:+.3e} (tol {:.3e}, flat={})",
        c.closure_residual(),
        c.closure_tolerance(),
        c.is_flat()
    );
    println!(
        "  timeline: a = {:.8e} (z = {:.6}) -> a = {:.8e} (z = {:.6})",
        validated.a_init.get(),
        validated.z_init.get(),
        validated.a_final.get(),
        validated.z_final.get()
    );
    if let Some(dom) = validated.domain {
        print!(
            "  domain: {:?} (velocity={:?}",
            dom.coordinate_frame, dom.velocity_convention
        );
        if let Some(l_m) = dom.box_size_m {
            print!(", box={:.6} Mpc", l_m / MEGAPARSEC_M);
        }
        println!(")");
    }
    if let Some(integ) = &validated.integrator {
        let solver_str = match integ.gravity_solver.unwrap_or(GravitySolverConfig::Ewald) {
            GravitySolverConfig::Ewald => "ewald".to_owned(),
            GravitySolverConfig::Pm => format!("pm(n_grid={})", integ.pm_grid.unwrap_or(0)),
            GravitySolverConfig::Pppm => format!("pppm(n_grid={})", integ.pm_grid.unwrap_or(0)),
        };
        println!(
            "  integrator: {:?} (solver={}, softening={} {:?}, allow_zero={})",
            integ.timestep_mode,
            solver_str,
            integ.softening,
            integ.softening_unit,
            integ.allow_zero_softening
        );
    }
    // Softening advisory (non-fatal): compare ε to the mean inter-particle
    // spacing Δq = L / N^{1/3} against the Power et al. (2003) band
    // ε ≈ 4 r₂₀₀/√N (α = 4, over-conservative — the α = 2 revision halves it
    // at equal convergence, Ludlow et al. 2019), with the equal-volume sphere
    // of the box as the r₂₀₀ proxy. Dehnen (2001) and Zhan (2006) minimize
    // force/acceleration error at ε_opt ∝ N^{−0.23..−0.26} (halo-scale).
    // Advisory only; nothing is enforced.
    if let (Some(integ), Some(dom)) = (&validated.integrator, &validated.domain) {
        use cosmogenesis_storage::InitialConditionsConfig as Ic;
        let n_particles: Option<usize> = validated.initial_conditions.as_ref().map(|ic| match ic {
            Ic::UniformLatticePerturbed { n_side, .. }
            | Ic::ZeldovichPancake1D { n_side, .. }
            | Ic::GaussianZeldovich3D { n_side, .. } => (*n_side as usize).pow(3),
            Ic::ExplicitParticles { particles, .. } => particles.len(),
        });
        if let (Some(n), Some(l_m)) = (n_particles, dom.box_size_m) {
            if n > 0 && l_m > 0.0 {
                let spec = SofteningSpec {
                    value: integ.softening,
                    unit: integ.softening_unit,
                    allow_zero: integ.allow_zero_softening,
                };
                if let Ok(eps_m) = spec.resolve_meters(
                    dom.coordinate_frame,
                    Some(l_m),
                    n,
                    validated.metadata.initial_condition_class,
                ) {
                    let spacing_m = l_m / (n as f64).cbrt();
                    let ratio = eps_m / spacing_m;
                    let n_f = n as f64;
                    // Equal-volume sphere radius r_e = L (3/4π)^{1/3} ≈ 0.62035 L
                    // as the r200 proxy: ε = k r_e / √N in Δq units is
                    // k · 0.62035 · N^{1/3} / N^{1/2} = k · 0.62035 · N^{−1/6}.
                    let p03_a2 = 2.0 * 0.620350 * n_f.powf(-1.0 / 6.0);
                    let p03_a4 = 2.0 * p03_a2;
                    println!(
                        "  softening_advisory: eps/dq = {:.4} (dq = L/N^(1/3) = {:.6e} m, N = {})",
                        ratio, spacing_m, n
                    );
                    println!(
                        "    Power et al. (2003) band (equal-volume r200 proxy): {:.4} (alpha=2 revision) .. {:.4} (alpha=4 original)",
                        p03_a2, p03_a4
                    );
                    if ratio > 2.0 * p03_a4 {
                        println!(
                            "    note: eps is large vs the recommended band (force bias may dominate)"
                        );
                    } else if ratio < 0.5 * p03_a2 {
                        println!(
                            "    note: eps is small vs the recommended band (two-body noise may dominate)"
                        );
                    }
                }
            }
        }
    }
    if let Some(out) = &validated.output {
        println!(
            "  output: write_policy={:?}, diagnostics_every={}, pretty={}",
            out.write_policy, out.diagnostics_every_steps, out.pretty_snapshots
        );
    }
    Ok(())
}

fn cmd_cosmology(path: &Path, z_opt: Option<f64>, a_opt: Option<f64>) -> Result<(), String> {
    let validated = load_and_validate_config(path).map_err(|e| e.to_string())?;
    let c = &validated.cosmology;

    let (a, z) = match (z_opt, a_opt) {
        (Some(zv), None) => {
            let z = Redshift::new(zv).map_err(|e| e.to_string())?;
            let a = scale_factor::from_redshift(z).map_err(|e| e.to_string())?;
            (a, z)
        }
        (None, Some(av)) => {
            let a = ScaleFactor::new(av).map_err(|e| e.to_string())?;
            let z = redshift::from_scale_factor(a).map_err(|e| e.to_string())?;
            (a, z)
        }
        (None, None) => (ScaleFactor::PRESENT, Redshift::PRESENT),
        (Some(_), Some(_)) => unreachable!("clap ArgGroup forbids both --z and --a"),
    };

    let e_a = dimensionless_hubble(c, a).map_err(|e| e.to_string())?;
    let h_a = hubble_rate(c, a).map_err(|e| e.to_string())?;
    let rho_c = critical_density(h_a).map_err(|e| e.to_string())?;
    let omegas = density_parameters_at(c, a).map_err(|e| e.to_string())?;
    let q_a = deceleration_parameter(c, a).map_err(|e| e.to_string())?;
    let lb = lookback_time(c, z).map_err(|e| e.to_string())?;
    let chi = comoving_distance(c, z).map_err(|e| e.to_string())?;

    println!("Cosmology: {}", validated.metadata.name);
    println!("  scale_factor a      : {:.12e}", a.get());
    println!("  redshift z          : {:.12}", z.get());
    println!("  E(a) = H(a)/H0      : {:.12e}", e_a);
    println!(
        "  H(a)                : {:.9} km s^-1 Mpc^-1 ({:.9e} s^-1)",
        h_a.as_km_s_mpc(),
        h_a.as_inv_seconds()
    );
    println!(
        "  rho_crit(a)         : {:.9e} kg m^-3 ({:.9e} M_sun Mpc^-3)",
        rho_c.as_kg_m3(),
        rho_c.as_solar_per_mpc3()
    );
    println!("  Omega_r(a)          : {:.12e}", omegas.omega_r);
    println!("  Omega_m(a)          : {:.12}", omegas.omega_m);
    println!("  Omega_k(a)          : {:.12}", omegas.omega_k);
    println!("  Omega_Lambda(a)     : {:.12}", omegas.omega_lambda);
    println!("  q(a)                : {:.12}", q_a);
    println!("  dominant_component  : {}", omegas.dominant());

    match cosmic_age(c, a) {
        Ok(age) => println!(
            "  cosmic_age t(a)     : {:.9} Gyr ({:.9e} s)",
            age.as_gyr(),
            age.as_seconds()
        ),
        Err(CosmologyError::NoFiniteBigBang) => {
            println!("  cosmic_age t(a)     : undefined (no finite-time Big Bang)");
        }
        Err(e) => return Err(e.to_string()),
    }

    println!("  lookback_time(z)    : {:.9} Gyr", lb.as_gyr());
    println!("  comoving_dist chi(z): {:.9} Mpc", chi.as_mpc());
    match linear_growth(c, a) {
        Ok(g) => {
            println!("  linear_growth D/D0  : {:.12e}", g.d_norm);
            println!("  growth_rate f(a)    : {:.12}", g.growth_rate);
        }
        Err(CosmologyError::InvalidGrowthDomain(reason)) => {
            println!("  linear_growth D/D0  : n/a ({reason})");
        }
        Err(e) => {
            println!("  linear_growth D/D0  : n/a ({e})");
        }
    }

    if let Some(a_eq) = matter_radiation_equality(c).map_err(|e| e.to_string())? {
        let z_eq = redshift::from_scale_factor(a_eq).map_err(|e| e.to_string())?;
        println!(
            "  a_eq (rad=matter)   : {:.9e} (z_eq = {:.4})",
            a_eq.get(),
            z_eq.get()
        );
    }
    if let Some(a_ml) = matter_lambda_equality(c).map_err(|e| e.to_string())? {
        let z_ml = redshift::from_scale_factor(a_ml).map_err(|e| e.to_string())?;
        println!(
            "  a_mL (matter=Lambda): {:.9} (z_mL = {:.6})",
            a_ml.get(),
            z_ml.get()
        );
    }

    Ok(())
}

/// Fixed probe redshifts printed by the `recombination` subcommand (skipped
/// when above a user-supplied `--z-initial`).
const RECOMBINATION_PROBE_REDSHIFTS: [f64; 10] = [
    1500.0, 1210.0, 1100.0, 1090.0, 980.0, 820.0, 600.0, 300.0, 100.0, 0.0,
];

fn cmd_recombination(
    path: &Path,
    z_initial: Option<f64>,
    steps: Option<usize>,
    x_h: Option<f64>,
    y_he: Option<f64>,
    alpha_b_fudge: Option<f64>,
) -> Result<(), String> {
    let validated = load_and_validate_config(path).map_err(|e| e.to_string())?;
    let c = &validated.cosmology;
    let omega_b = c
        .omega_b()
        .ok_or("config must carry omega_b (baryon split) for the thermal history")?;
    let t_cmb_0 = c
        .t_cmb_0()
        .ok_or("config must carry t_cmb_0_k for the thermal history")?;

    let reference = PrimordialComposition::reference_bbn();
    let x = x_h.unwrap_or_else(|| reference.hydrogen_mass_fraction());
    let y = y_he.unwrap_or_else(|| reference.helium_mass_fraction());
    let composition =
        PrimordialComposition::from_mass_fractions(x, y).map_err(|e| e.to_string())?;

    let opts = PeeblesRecombinationOptions {
        z_initial: z_initial.unwrap_or(PEEBLES_DEFAULT_Z_INITIAL),
        z_final: 0.0,
        steps: steps.unwrap_or(PEEBLES_DEFAULT_STEPS),
        alpha_b_fudge: alpha_b_fudge.unwrap_or(1.0),
    };
    let hist = solve_recombination(c, &composition, &opts).map_err(|e| e.to_string())?;

    let fmt_opt = |v: Option<f64>| match v {
        Some(z) => format!("{z:.6}"),
        None => "n/a".to_owned(),
    };
    println!("Recombination: {}", validated.metadata.name);
    println!("  model: Peebles (1968) effective three-level atom + Compton T_b");
    println!(
        "  composition: X = {:.9}  Y = {:.9}  Z = {:.9}  f_He = {:.9}",
        composition.hydrogen_mass_fraction(),
        composition.helium_mass_fraction(),
        composition.metals_mass_fraction(),
        hist.f_he
    );
    println!(
        "  omega_b: {:.9}  T_CMB0: {:.6} K",
        omega_b.get(),
        t_cmb_0.as_kelvin()
    );
    println!(
        "  grid: z_initial = {:.6}  z_final = {:.6}  steps = {}",
        opts.z_initial, opts.z_final, opts.steps
    );
    println!("  x_e(initial)    : {:.9e}", hist.x_e_initial);
    println!("  x_e(final)      : {:.9e}", hist.x_e_final);
    println!("  x_e_saha(final) : {:.9e}", hist.x_e_saha_final);
    println!("  T_b(final)      : {:.9e} K", hist.t_b_final_k);
    println!("  z_star          : {:.6}", hist.z_star);
    println!("  visibility_peak : {:.9e}", hist.visibility_peak);
    println!("  z(x_e = 0.5)    : {}", fmt_opt(hist.z_half));
    println!("  z(x_e = 0.1)    : {}", fmt_opt(hist.z_x10));
    println!("  z(x_e = 0.01)   : {}", fmt_opt(hist.z_x100));
    println!("  probes (x_e, x_e_saha, T_b [K], T_r [K], visibility g):");
    for z in RECOMBINATION_PROBE_REDSHIFTS {
        if z > opts.z_initial {
            continue;
        }
        let s = hist.sample_at(z).map_err(|e| e.to_string())?;
        println!(
            "    z = {:<12.6} x_e = {:.6e}  x_e_saha = {:.6e}  T_b = {:.6e}  T_r = {:.6e}  g = {:.6e}",
            z, s.x_e, s.x_e_saha, s.t_b_k, s.t_r_k, s.visibility
        );
    }
    Ok(())
}

fn cmd_init(
    config_path: &Path,
    output_path: &Path,
    policy: WritePolicy,
    pretty: bool,
) -> Result<(), String> {
    let validated = load_and_validate_config(config_path).map_err(|e| e.to_string())?;
    // P13: refuse over-budget configurations before IC generation.
    {
        let est = estimate_run_memory(&validated);
        if !est.within_budget {
            return Err(format!(
                "P13 memory check failed: estimated {} B peak exceeds budget {} B (N={:?}, G={:?}). Raise COSMOGENESIS_MEMORY_BUDGET_BYTES or reduce the problem size.",
                est.total_bytes, est.budget_bytes, est.n_particles, est.pm_grid
            ));
        }
    }
    let generated = generate_initial_conditions(&validated).map_err(|e| e.to_string())?;
    ensure_parent_dir(output_path)?;
    let outcome = save_snapshot(output_path, &generated.snapshot, policy, pretty)
        .map_err(|e| e.to_string())?;

    let p = &generated.snapshot.payload;
    println!("INITIALIZED: {}", outcome.path.display());
    if let Some(bak) = &outcome.backup_path {
        println!("  backup_path     : {}", bak.display());
    }
    println!("  bytes_written   : {}", outcome.bytes_written);
    println!("  universe_name   : {}", p.metadata.universe_name);
    println!(
        "  ic_class        : {:?}",
        p.metadata.initial_condition_class
    );
    println!("  config_sha256   : {}", p.metadata.config_sha256);
    println!("  payload_sha256  : {}", outcome.payload_sha256);
    println!("  scale_factor a  : {:.12e}", p.state.scale_factor.get());
    println!("  particles       : {}", p.particles.len());
    println!(
        "  total_mass_kg   : {:.12e}",
        generated.diagnostics.actual_total_mass_kg
    );
    if let Some(target) = generated.diagnostics.target_total_mass_kg {
        let rel = (generated.diagnostics.actual_total_mass_kg - target) / target;
        println!("  mass_rel_err    : {rel:+.3e}");
    }
    if let Some(max_g) = generated.diagnostics.max_displacement_grid {
        println!("  max_disp_grid   : {max_g:.6} dq");
    }
    if let Some(rms_g) = generated.diagnostics.rms_displacement_grid {
        println!("  rms_disp_grid   : {rms_g:.6} dq");
    }
    if let (Some(d), Some(f)) = (
        generated.diagnostics.growth_factor_init,
        generated.diagnostics.growth_rate_init,
    ) {
        println!("  linear_growth   : D/D0={d:.6e}, f={f:.6}");
    }
    if let Some(rs) = generated.diagnostics.sound_horizon_mpc {
        println!("  sound_horizon   : {rs:.3} Mpc");
    }
    println!(
        "  rng_word_pos    : {} (stream={})",
        generated.rng.word_pos(),
        generated.rng.stream()
    );
    Ok(())
}

fn cmd_ic_diagnostics(
    config_path: &Path,
    output_path: Option<&Path>,
    summary_only: bool,
    spectrum_samples: usize,
    policy: WritePolicy,
) -> Result<(), String> {
    use cosmogenesis_initial_conditions::{
        DeterministicRng, EisensteinHu98, GaussianZeldovich3DParams, LinearPowerSpectrum,
        PhaseMatching, TransferModel, diagnose_gaussian_zeldovich_3d_field,
    };
    if !(2..=1_000_000).contains(&spectrum_samples) {
        return Err("--spectrum-samples must be in 2..=1000000".to_owned());
    }
    let validated = load_and_validate_config(config_path).map_err(|e| e.to_string())?;
    let domain = validated
        .domain
        .ok_or_else(|| "config requires [domain]".to_owned())?;
    let ic = validated
        .initial_conditions
        .as_ref()
        .ok_or_else(|| "config requires [initial_conditions]".to_owned())?;
    let (n_side, seed, stream, n_s, sigma_8, no_wiggle, matter_kind, phase_matching) = match ic {
        InitialConditionsConfig::GaussianZeldovich3D {
            n_side,
            seed,
            stream,
            n_s,
            sigma_8,
            no_wiggle,
            matter_kind,
            phase_matched_rng,
        } => (
            *n_side,
            *seed,
            *stream,
            *n_s,
            *sigma_8,
            *no_wiggle,
            *matter_kind,
            if *phase_matched_rng {
                PhaseMatching::ModeKeyed
            } else {
                PhaseMatching::Sequential
            },
        ),
        _ => {
            return Err("ic-diagnostics currently supports only gaussian_zeldovich_3d".to_owned());
        }
    };
    let params = GaussianZeldovich3DParams {
        n_side,
        box_size_m: domain.box_size_m.ok_or("domain requires box_size_mpc")?,
        n_s,
        sigma_8,
        transfer_model: if no_wiggle {
            cosmogenesis_initial_conditions::TransferModel::EisensteinHu98NoWiggle
        } else {
            cosmogenesis_initial_conditions::TransferModel::EisensteinHu98Bao
        },
        matter_kind,
        velocity_convention: domain.velocity_convention,
        phase_matching,
    };
    let mut rng = DeterministicRng::from_seed_u64(seed, stream);
    let d = diagnose_gaussian_zeldovich_3d_field(
        &validated.cosmology,
        validated.a_init,
        &params,
        &mut rng,
    )
    .map_err(|e| e.to_string())?;

    let transfer_model = if no_wiggle {
        TransferModel::EisensteinHu98NoWiggle
    } else {
        TransferModel::EisensteinHu98Bao
    };
    let spectrum_table: Vec<[f64; 3]> = if spectrum_samples == d.target_spectrum.len() {
        d.target_spectrum.clone()
    } else {
        let transfer =
            EisensteinHu98::from_cosmology(&validated.cosmology).map_err(|e| e.to_string())?;
        let h = validated.cosmology.h0().as_km_s_mpc() / 100.0;
        let spectrum = LinearPowerSpectrum::new(transfer, transfer_model, h, n_s, sigma_8)
            .map_err(|e| e.to_string())?;
        (0..spectrum_samples)
            .map(|i| {
                let k = 1.0e-4_f64 * (2.0e4_f64).powf(i as f64 / (spectrum_samples - 1) as f64);
                [
                    k,
                    transfer.evaluate_scalar(k, transfer_model),
                    spectrum.pk_z0(k),
                ]
            })
            .collect()
    };
    let modes_json: Vec<serde_json::Value> = if summary_only {
        Vec::new()
    } else {
        d.modes
            .iter()
            .map(|m| {
                serde_json::json!({
                    "h": m.h,
                    "k_mpc_inv": m.k_mpc_inv,
                    "target_pk_z0_mpc3": m.target_pk_z0_mpc3,
                    "target_variance": m.target_variance,
                    "delta_re": m.delta_re,
                    "delta_im": m.delta_im,
                    "amp2": m.amp2,
                    "self_conjugate": m.self_conjugate,
                })
            })
            .collect()
    };
    let doc = serde_json::json!({
        "format_version": "cosmogenesis.ic_field_diagnostics.v1",
        "config_path": config_path.display().to_string(),
        "config_sha256": validated.config_sha256,
        "n_side": d.n_side,
        "box_size_m": d.box_size_m,
        "sigma_8_z0": d.sigma_8_z0,
        "n_s": d.n_s,
        "transfer_model": if no_wiggle { "eh98_no_wiggle" } else { "eh98_bao" },
        "cosmology": {
            "h0_km_s_mpc": validated.cosmology.h0().as_km_s_mpc(),
            "omega_m": validated.cosmology.omega_m().get(),
            "omega_b": validated.cosmology.omega_b().map(|v| v.get()),
            "omega_c": validated.cosmology.omega_c().map(|v| v.get()),
            "omega_r": validated.cosmology.omega_r().get(),
            "omega_k": validated.cosmology.omega_k().get(),
            "omega_lambda": validated.cosmology.omega_lambda().get(),
            "t_cmb_0_k": validated.cosmology.t_cmb_0().map(|v| v.as_kelvin()),
            "n_eff": validated.cosmology.n_eff(),
        },
        "phase_matching": format!("{:?}", d.phase_matching).to_ascii_lowercase(),
        "a_init": d.a_init,
        "summary": {
            "realized_variance": d.summary.realized_variance,
            "target_variance": d.summary.target_variance,
            "variance_ratio": d.summary.variance_ratio,
            "sigma8_realized_z0": d.summary.sigma8_realized_z0,
            "sigma8_target_z0_truncated": d.summary.sigma8_target_z0_truncated,
            "hermitian_max_residual": d.summary.hermitian_max_residual,
            "zero_mode_is_zero": d.summary.zero_mode_is_zero,
            "n_modes_sampled": d.summary.n_modes_sampled,
            "n_self_conjugate": d.summary.n_self_conjugate,
            "k_min_mpc_inv": d.summary.k_min_mpc_inv,
            "k_max_mpc_inv": d.summary.k_max_mpc_inv,
            "d_norm_init": d.summary.d_norm_init,
        },
        "target_spectrum": spectrum_table,
        "modes": modes_json,
    });
    let text = serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())?;
    match output_path {
        Some(out) => {
            ensure_parent_dir(out)?;
            match policy {
                WritePolicy::CreateNew => {
                    if out.exists() {
                        return Err(format!(
                            "refusing to overwrite existing file: {}",
                            out.display()
                        ));
                    }
                }
                WritePolicy::Overwrite => {}
                WritePolicy::OverwriteWithBackup => {
                    if out.exists() {
                        let bak = out.with_extension("bak");
                        std::fs::rename(out, &bak).map_err(|e| e.to_string())?;
                    }
                }
            }
            std::fs::write(out, &text).map_err(|e| e.to_string())?;
            println!("IC-DIAGNOSTICS: {}", out.display());
        }
        None => println!("{text}"),
    }
    let s = &d.summary;
    println!("  n_modes_sampled : {}", s.n_modes_sampled);
    println!("  variance_ratio  : {:.6}", s.variance_ratio);
    println!(
        "  sigma8_realized : {:.6} (target truncated {:.6})",
        s.sigma8_realized_z0, s.sigma8_target_z0_truncated
    );
    println!("  hermitian_resid : {:.3e}", s.hermitian_max_residual);
    Ok(())
}

fn cmd_inspect(path: &Path) -> Result<(), String> {
    let env = load_snapshot(path).map_err(|e| e.to_string())?;
    let p = &env.payload;
    let s = &p.state;
    println!("SNAPSHOT OK: {}", path.display());
    println!("  format_version  : {}", env.format_version);
    println!("  software_version: {}", env.software_version);
    println!("  payload_sha256  : {}", env.payload_sha256);
    println!("  universe_name   : {}", p.metadata.universe_name);
    println!("  config_sha256   : {}", p.metadata.config_sha256);
    println!(
        "  ic_class        : {:?}",
        p.metadata.initial_condition_class
    );
    println!("  step            : {}", s.step);
    match s.cosmic_time {
        Some(t) => println!(
            "  cosmic_time     : {:.9} Gyr ({:.9e} s)",
            t.as_gyr(),
            t.as_seconds()
        ),
        None => println!("  cosmic_time     : undefined"),
    }
    println!("  scale_factor a  : {:.12e}", s.scale_factor.get());
    println!("  coordinate_frame: {:?}", s.coordinate_frame);
    if let Some(l) = s.box_size_m {
        println!("  box_size_m      : {:.12e}", l);
    }
    println!("  velocity_conv   : {:?}", s.velocity_convention);
    if let Some([l, m, t]) = s.code_units_si {
        println!("  code_units_si   : [L={l:.6e} m, M={m:.6e} kg, T={t:.6e} s]");
    }
    match &p.rng {
        RngStateV1::ChaCha20 {
            stream, word_pos, ..
        } => println!("  rng             : chacha20 (stream={stream}, word_pos={word_pos})"),
    }
    println!("  particles       : {}", p.particles.len());
    println!("  total_mass_kg   : {:.12e}", p.particles.total_mass_kg());
    Ok(())
}

/// Implements `cosmogenesis observation` (Stage B §8 inspection export).
fn cmd_observation(
    snapshot_path: &Path,
    config_path: Option<&Path>,
    fof: Option<FofParams>,
    output_path: &Path,
    pretty: bool,
    policy: WritePolicy,
) -> Result<(), String> {
    use cosmogenesis_storage::io::write_bytes_atomic;
    let env = load_snapshot(snapshot_path).map_err(|e| e.to_string())?;
    let mut identity = cosmogenesis_storage::ModelIdentity::default();
    if let Some(cfg_path) = config_path {
        let validated = load_and_validate_config(cfg_path).map_err(|e| e.to_string())?;
        if validated.config_sha256 != env.payload.metadata.config_sha256 {
            return Err(format!(
                "config identity mismatch: `{}` has sha {} but the snapshot records {}",
                cfg_path.display(),
                validated.config_sha256,
                env.payload.metadata.config_sha256
            ));
        }
        if let Some(ue) = &validated.universe_evolution {
            identity = cosmogenesis_storage::ModelIdentity {
                structure_model: ue.structure_model.clone(),
                galaxy_model: ue.galaxy_model.clone(),
                planetary_model: ue.planetary_model.clone(),
            };
        }
    }
    let export = cosmogenesis_universe::observation_export(&env, &identity, fof.as_ref())
        .map_err(|e| e.to_string())?;
    export.validate().map_err(|e| e.to_string())?;
    let text = if pretty {
        export.to_json().map_err(|e| e.to_string())?
    } else {
        serde_json::to_string(&export).map_err(|e| e.to_string())?
    };
    write_bytes_atomic(output_path, text.as_bytes(), policy).map_err(|e| e.to_string())?;
    println!("OBSERVATION EXPORT: {}", output_path.display());
    println!("  schema_version  : {}", export.schema_version);
    println!("  simulation_name : {}", export.simulation_name);
    println!("  config_sha256   : {}", export.config_sha256);
    println!("  snapshot_sha256 : {}", export.snapshot_payload_sha256);
    println!("  step            : {}", export.step);
    println!("  scale_factor a  : {:.12e}", export.scale_factor);
    println!("  redshift z      : {:.12e}", export.redshift);
    println!(
        "  model_identity  : structure={} galaxy={} planetary={}",
        export.model_identity.structure_model,
        export.model_identity.galaxy_model,
        export.model_identity.planetary_model
    );
    print!("  counts          :");
    for (category, n) in export.counts_by_category() {
        print!(" {category:?}={n}");
    }
    println!();
    let unplaced = export.unplaced();
    println!("  unplaced        : {} records", unplaced.len());
    for id in unplaced.iter().take(12) {
        println!("    unresolved: {:?}:{}", id.category, id.id);
    }
    if unplaced.len() > 12 {
        println!("    … and {} more", unplaced.len() - 12);
    }
    Ok(())
}

fn cmd_halos(
    snapshot_path: &Path,
    params: FofParams,
    output: Option<&Path>,
    events_path: Option<&Path>,
    pretty: bool,
    as_json: bool,
    policy: WritePolicy,
) -> Result<(), String> {
    let snap = load_snapshot(snapshot_path).map_err(|e| e.to_string())?;
    let catalog = find_halos_in_snapshot(&snap, &params).map_err(|e| e.to_string())?;
    if let Some(advisory) = cosmogenesis_structure::catalog::percolation_advisory(&catalog) {
        eprintln!("{advisory}");
    }
    if let Some(out) = output {
        let outcome = catalog
            .save_atomic(out, policy, pretty)
            .map_err(|e| e.to_string())?;
        if !as_json {
            println!(
                "HALO CATALOG SAVED: {} ({} bytes, sha256={})",
                outcome.path.display(),
                outcome.bytes_written,
                outcome.payload_sha256
            );
        }
    }
    if let Some(ev_path) = events_path {
        let mut log = EventLog::new();
        record_halo_catalog_events(&mut log, &catalog);
        let n_bytes = log
            .save_json(ev_path, policy, pretty)
            .map_err(|e| e.to_string())?;
        if !as_json {
            println!(
                "HALO EVENTS SAVED: {} ({} events, {} bytes)",
                ev_path.display(),
                log.len(),
                n_bytes
            );
        }
    }
    if as_json {
        let text = if pretty {
            serde_json::to_string_pretty(&catalog)
        } else {
            serde_json::to_string(&catalog)
        }
        .map_err(|e| e.to_string())?;
        println!("{text}");
        return Ok(());
    }
    let p = &catalog.payload;
    println!("HALOS: {}", snapshot_path.display());
    println!("  universe        : {}", p.universe_name);
    println!("  step / a        : {} / {:.12e}", p.step, p.scale_factor);
    println!("  frame           : {:?}", p.coordinate_frame);
    println!(
        "  particles       : {} active / {} total",
        p.active_particles, p.total_particles
    );
    println!(
        "  FoF linking     : b={:.4}, l_link={:.6e} m ({:.6} Mpc), N_min={}, M_min={:.3e} Msun",
        p.params.linking_length_b,
        p.linking_length_m,
        p.linking_length_m / MEGAPARSEC_M,
        p.params.min_particles,
        p.params.min_mass_kg / NOMINAL_SOLAR_MASS_KG,
    );
    println!(
        "  halos retained  : {} (bound={}, unassessed={}, pre-filter={}, f_mass={:.4})",
        p.halos.len(),
        p.bound_halo_count,
        p.unassessed_binding_count,
        p.total_fof_groups_before_bound_filter,
        p.mass_fraction_in_halos
    );
    println!("  catalog_sha256  : {}", catalog.catalog_sha256);
    for h in p.halos.iter().take(20) {
        let cm = h.center_of_mass_m.to_array();
        let bound_str = match h.is_bound {
            Some(true) => "bound",
            Some(false) => "unbound",
            None => "skipped",
        };
        let rvir_mpc = h
            .virial_radius_proxy_proper_m
            .map_or_else(|| "n/a".to_owned(), |r| format!("{:.4}", r / MEGAPARSEC_M));
        println!(
            "  id={:>4} N={:>5} M={:.3e} Msun com=({:.3},{:.3},{:.3}) Mpc sig3d={:.1} km/s Rvir_p={} Mpc [{}]{}",
            h.id.get(),
            h.particle_count,
            h.mass_kg / NOMINAL_SOLAR_MASS_KG,
            cm[0] / MEGAPARSEC_M,
            cm[1] / MEGAPARSEC_M,
            cm[2] / MEGAPARSEC_M,
            h.velocity_dispersion_3d_m_s * 1.0e-3,
            rvir_mpc,
            bound_str,
            if h.wraps_box { " WRAPS" } else { "" },
        );
    }
    if p.halos.len() > 20 {
        println!(
            "  ... ({} more halos; use --output or --json to view all)",
            p.halos.len() - 20
        );
    }
    Ok(())
}
