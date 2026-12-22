//! Resolved runtime engine configuration (softening, timestep controller, Ewald
//! parameters, and provenance/output defaults).

use cosmogenesis_core::{
    CoordinateFrame, InitialConditionClass,
    constants::{ASTRONOMICAL_UNIT_M, KILOPARSEC_M, MEGAPARSEC_M},
};
use cosmogenesis_gravity::{
    ComovingSolver, DEFAULT_PPPM_CUTOFF_FACTOR, DEFAULT_PPPM_SPLIT_CELLS, EwaldParams,
    EwaldPeriodicSolver, GravityError, PlummerSoftening, PmGradient, PmParams, PmPeriodicSolver,
    PppmParams, PppmPeriodicSolver,
};
use cosmogenesis_storage::{
    EwaldPresetConfig, GravitySolverConfig, IntegratorConfig, OutputConfig, PmGradientConfig,
    SnapshotEnvelopeV1, SofteningUnit, TimestepModeConfig, ValidatedUniverseConfig, WritePolicy,
};

use crate::EngineError;

/// Default logarithmic scale-factor step `Δln a` when running a comoving
/// snapshot purely from `--from <snapshot.json>` without `--config` or `--dln-a`.
pub const DEFAULT_COMOVING_DLN_A: f64 = 0.02;

/// Default upper `Δln a` cap for comoving `adaptive_cfl` when omitted.
pub const DEFAULT_ADAPTIVE_MAX_DLN_A: f64 = 0.05;

/// Default softening in units of mean inter-particle spacing `L / N^{1/3}` when
/// running a comoving snapshot without `--config` or `--softening`.
pub const DEFAULT_COMOVING_SOFTENING_GRID_FRACTION: f64 = 0.1;

/// Default dimensionless acceleration accuracy parameter `η` (`Δt = √(2ηε/a)`).
pub const DEFAULT_ADAPTIVE_ETA: f64 = 0.025;

/// Softening specification prior to resolution against `(box_size_m, n_particles)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SofteningSpec {
    /// Non-negative value in `unit`.
    pub value: f64,
    /// Unit in which `value` is expressed.
    pub unit: SofteningUnit,
    /// Explicit opt-in allowing `value == 0.0` (only valid on `AnalyticBenchmark`).
    pub allow_zero: bool,
}

impl SofteningSpec {
    /// Resolves `self` to a validated Plummer softening length in meters
    /// (comoving meters when `frame == ComovingPeriodic`).
    pub fn resolve_meters(
        self,
        frame: CoordinateFrame,
        box_size_m: Option<f64>,
        particle_count: usize,
        ic_class: InitialConditionClass,
    ) -> Result<f64, EngineError> {
        if !self.value.is_finite() || self.value < 0.0 {
            return Err(EngineError::InvalidConfig(format!(
                "softening must be finite and >= 0, got {}",
                self.value
            )));
        }
        if self.value == 0.0 {
            if !self.allow_zero {
                return Err(EngineError::InvalidConfig(
                    "softening = 0 requires explicit allow_zero_softening (analytic benchmarks only)"
                        .to_owned(),
                ));
            }
            if ic_class != InitialConditionClass::AnalyticBenchmark {
                return Err(EngineError::InvalidConfig(format!(
                    "zero softening is only allowed for analytic_benchmark (found {ic_class:?})"
                )));
            }
            return Ok(0.0);
        }
        let eps_m = match self.unit {
            SofteningUnit::M => self.value,
            SofteningUnit::Au => self.value * ASTRONOMICAL_UNIT_M,
            SofteningUnit::Kpc => self.value * KILOPARSEC_M,
            SofteningUnit::Mpc => self.value * MEGAPARSEC_M,
            SofteningUnit::GridSpacing => {
                if frame != CoordinateFrame::ComovingPeriodic {
                    return Err(EngineError::InvalidConfig(
                        "softening_unit = grid_spacing requires comoving_periodic frame".to_owned(),
                    ));
                }
                let l = box_size_m.ok_or_else(|| {
                    EngineError::InvalidConfig("missing box_size_m for comoving frame".to_owned())
                })?;
                if particle_count == 0 {
                    return Err(EngineError::InvalidConfig(
                        "softening_unit = grid_spacing requires particle_count >= 1".to_owned(),
                    ));
                }
                let dq = l / (particle_count as f64).cbrt();
                self.value * dq
            }
            SofteningUnit::BoxFraction => {
                if frame != CoordinateFrame::ComovingPeriodic {
                    return Err(EngineError::InvalidConfig(
                        "softening_unit = box_fraction requires comoving_periodic frame".to_owned(),
                    ));
                }
                let l = box_size_m.ok_or_else(|| {
                    EngineError::InvalidConfig("missing box_size_m for comoving frame".to_owned())
                })?;
                self.value * l
            }
        };
        if !eps_m.is_finite() || eps_m < 0.0 {
            return Err(EngineError::InvalidConfig(format!(
                "resolved softening overflowed: {eps_m}"
            )));
        }
        if frame == CoordinateFrame::ComovingPeriodic {
            if let Some(l) = box_size_m {
                if eps_m >= 0.5 * l {
                    return Err(EngineError::InvalidConfig(format!(
                        "resolved periodic softening ({eps_m:.6e} m) must be < 0.5 * box_size_m ({:.6e} m)",
                        0.5 * l
                    )));
                }
            }
        }
        Ok(eps_m)
    }
}

/// Resolved timestep-controller strategy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TimestepController {
    /// Constant logarithmic scale-factor increment `Δln a > 0` (comoving only; symplectic).
    FixedDlnA {
        /// Positive `Δln a` increment.
        dln_a: f64,
    },
    /// Constant proper/cosmic time step `Δt > 0` in SI seconds (symplectic).
    FixedDt {
        /// Positive `Δt` in seconds.
        dt_s: f64,
    },
    /// Adaptive acceleration/CFL limiter `Δt_acc = √(2 η ε / a_max)` clamped
    /// to `[min_dt_s, max_dt_s]` (and `[min_dln_a, max_dln_a]` in comoving mode).
    ///
    /// **Note:** Adaptive steps use the time-reversible symmetric step-size
    /// equation (see [`crate::timestep::solve_reversible_step`]), so the step
    /// sequence retraces exactly under time reversal when no clamp fires.
    /// Min/max clamps and target stops are one-sided and break that symmetry,
    /// and exact symplecticity is still lost.
    AdaptiveCfl {
        /// Dimensionless accuracy parameter `η > 0`.
        eta: f64,
        /// Lower bound on physical time step in seconds (`> 0`).
        min_dt_s: f64,
        /// Upper bound on physical time step in seconds (`>= min_dt_s`).
        max_dt_s: f64,
        /// Optional lower bound on `Δln a` (comoving only).
        min_dln_a: Option<f64>,
        /// Optional upper bound on `Δln a` (comoving only; defaults to `0.05` if `None`).
        max_dln_a: Option<f64>,
        /// Return [`EngineError::TimestepBelowMin`] instead of clamping when
        /// the proposed step falls below `min_dt_s`.
        error_on_min_dt: bool,
    },
}

impl TimestepController {
    /// Returns `true` when this controller uses a constant (symplectic) step size.
    #[inline]
    #[must_use]
    pub const fn is_symplectic(self) -> bool {
        matches!(self, Self::FixedDlnA { .. } | Self::FixedDt { .. })
    }

    /// Short human-readable label for events, logs, and console banners.
    #[must_use]
    pub fn describe(self) -> String {
        match self {
            Self::FixedDlnA { dln_a } => format!("fixed_dln_a(dln_a={dln_a:.6e})"),
            Self::FixedDt { dt_s } => format!("fixed_dt(dt_s={dt_s:.6e})"),
            Self::AdaptiveCfl {
                eta,
                min_dt_s,
                max_dt_s,
                max_dln_a,
                ..
            } => {
                if let Some(hi) = max_dln_a {
                    format!(
                        "adaptive_cfl(eta={eta:.4}, min_dt={min_dt_s:.3e}s, max_dt={max_dt_s:.3e}s, max_dln_a={hi:.4})"
                    )
                } else {
                    format!(
                        "adaptive_cfl(eta={eta:.4}, min_dt={min_dt_s:.3e}s, max_dt={max_dt_s:.3e}s)"
                    )
                }
            }
        }
    }

    /// Validates internal positivity and ordering invariants plus frame compatibility.
    pub fn validate_for_frame(self, frame: CoordinateFrame) -> Result<(), EngineError> {
        let is_comoving = frame == CoordinateFrame::ComovingPeriodic;
        match self {
            Self::FixedDlnA { dln_a } => {
                if !is_comoving {
                    return Err(EngineError::InvalidConfig(
                        "fixed_dln_a requires comoving_periodic coordinate frame".to_owned(),
                    ));
                }
                if !dln_a.is_finite() || dln_a <= 0.0 {
                    return Err(EngineError::InvalidConfig(format!(
                        "dln_a must be finite and > 0, got {dln_a}"
                    )));
                }
            }
            Self::FixedDt { dt_s } => {
                if !dt_s.is_finite() || dt_s <= 0.0 {
                    return Err(EngineError::InvalidConfig(format!(
                        "dt_s must be finite and > 0, got {dt_s}"
                    )));
                }
            }
            Self::AdaptiveCfl {
                eta,
                min_dt_s,
                max_dt_s,
                min_dln_a,
                max_dln_a,
                ..
            } => {
                if !eta.is_finite() || eta <= 0.0 {
                    return Err(EngineError::InvalidConfig(format!(
                        "eta must be finite and > 0, got {eta}"
                    )));
                }
                if !min_dt_s.is_finite() || min_dt_s <= 0.0 {
                    return Err(EngineError::InvalidConfig(format!(
                        "min_dt_s must be finite and > 0, got {min_dt_s}"
                    )));
                }
                if !max_dt_s.is_finite() || max_dt_s < min_dt_s {
                    return Err(EngineError::InvalidConfig(format!(
                        "max_dt_s ({max_dt_s}) must be finite and >= min_dt_s ({min_dt_s})"
                    )));
                }
                if !is_comoving && (min_dln_a.is_some() || max_dln_a.is_some()) {
                    return Err(EngineError::InvalidConfig(
                        "min_dln_a / max_dln_a are only valid in comoving_periodic frame"
                            .to_owned(),
                    ));
                }
                if let Some(lo) = min_dln_a {
                    if !lo.is_finite() || lo <= 0.0 {
                        return Err(EngineError::InvalidConfig(format!(
                            "min_dln_a must be finite and > 0, got {lo}"
                        )));
                    }
                }
                if let Some(hi) = max_dln_a {
                    if !hi.is_finite() || hi <= 0.0 {
                        return Err(EngineError::InvalidConfig(format!(
                            "max_dln_a must be finite and > 0, got {hi}"
                        )));
                    }
                }
                if let (Some(lo), Some(hi)) = (min_dln_a, max_dln_a) {
                    if lo > hi {
                        return Err(EngineError::InvalidConfig(format!(
                            "min_dln_a ({lo}) must be <= max_dln_a ({hi})"
                        )));
                    }
                }
            }
        }
        Ok(())
    }
}

/// Selected periodic comoving gravitational solver (used when `ComovingPeriodic`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ComovingSolverConfig {
    /// Direct `O(N²)` real-space + factored reciprocal Ewald summation (reference).
    Ewald(EwaldParams),
    /// Pure 3D FFT CIC Particle-Mesh (`O(N + N_g³ log N_g)`).
    Pm(PmParams),
    /// Hybrid P³M (Gaussian-filtered TSC-deconvolved PM + linked-cell PP).
    Pppm(PppmParams),
}

impl Default for ComovingSolverConfig {
    fn default() -> Self {
        Self::Ewald(EwaldParams::standard())
    }
}

impl ComovingSolverConfig {
    /// Instantiates the matching runtime [`ComovingSolver`] with `softening`.
    pub fn build(&self, softening: PlummerSoftening) -> Result<ComovingSolver, GravityError> {
        match *self {
            Self::Ewald(p) => Ok(ComovingSolver::Ewald(Box::new(EwaldPeriodicSolver::new(
                softening, p,
            )))),
            Self::Pm(p) => Ok(ComovingSolver::Pm(Box::new(PmPeriodicSolver::new(p)?))),
            Self::Pppm(p) => Ok(ComovingSolver::Pppm(Box::new(PppmPeriodicSolver::new(
                softening, p,
            )?))),
        }
    }

    /// Short human-readable description for logs and CLI headers.
    #[must_use]
    pub fn describe(&self) -> String {
        match *self {
            Self::Ewald(p) => format!(
                "ewald(alpha={:.3},r_cut={:.3},k_cut={:.3})",
                p.alpha(),
                p.r_cut(),
                p.k_cut()
            ),
            Self::Pm(p) => format!(
                "pm(n_grid={},grad={:?},smooth={:.2},deconv={})",
                p.n_grid(),
                p.gradient(),
                p.smoothing_cells(),
                p.deconvolve_cic()
            ),
            Self::Pppm(p) => format!(
                "pppm(n_grid={},r_s={:.2},r_cut={:.2}r_s,grad={:?})",
                p.n_grid(),
                p.split_cells(),
                p.cutoff_factor(),
                p.gradient()
            ),
        }
    }
}

fn map_pm_gradient(g: PmGradientConfig) -> PmGradient {
    match g {
        PmGradientConfig::Spectral => PmGradient::Spectral,
        PmGradientConfig::FourthOrderFd => PmGradient::FourthOrderFd,
    }
}

/// Complete engine execution configuration for a [`crate::Simulation`].
#[derive(Debug, Clone, PartialEq)]
pub struct EngineConfig {
    /// Softening specification (resolved against snapshot geometry at init).
    pub softening: SofteningSpec,
    /// Timestep controller strategy.
    pub timestep: TimestepController,
    /// Periodic comoving gravity solver configuration (used when `ComovingPeriodic`).
    pub comoving_solver: ComovingSolverConfig,
    /// Optional safety cap on steps executed per `run` invocation.
    pub max_steps: Option<u64>,
    /// Diagnostics sampling interval in steps (`>= 1`, default `1`).
    pub diagnostics_every_steps: u64,
    /// Default overwrite policy for output artifacts.
    pub write_policy: WritePolicy,
    /// Emit pretty-printed JSON snapshots by default.
    pub pretty_snapshots: bool,
    /// Optional `config_sha256` from an explicitly supplied TOML config file
    /// (for provenance cross-check against snapshot metadata).
    pub expected_config_sha256: Option<String>,
}

impl EngineConfig {
    /// Builds an [`EngineConfig`] from a validated [`IntegratorConfig`] and
    /// optional [`OutputConfig`].
    pub fn from_integrator_config(
        integ: &IntegratorConfig,
        output: Option<&OutputConfig>,
    ) -> Result<Self, EngineError> {
        let softening = SofteningSpec {
            value: integ.softening,
            unit: integ.softening_unit,
            allow_zero: integ.allow_zero_softening,
        };
        let timestep = match integ.timestep_mode {
            TimestepModeConfig::FixedDlnA => TimestepController::FixedDlnA {
                dln_a: integ.dln_a.ok_or_else(|| {
                    EngineError::InvalidConfig("fixed_dln_a requires dln_a".to_owned())
                })?,
            },
            TimestepModeConfig::FixedDt => {
                let dt = integ
                    .dt
                    .ok_or_else(|| EngineError::InvalidConfig("fixed_dt requires dt".to_owned()))?;
                TimestepController::FixedDt {
                    dt_s: integ.time_unit.to_seconds(dt),
                }
            }
            TimestepModeConfig::AdaptiveCfl => {
                let min_dt = integ.min_dt.ok_or_else(|| {
                    EngineError::InvalidConfig("adaptive_cfl requires min_dt".to_owned())
                })?;
                let max_dt = integ.max_dt.ok_or_else(|| {
                    EngineError::InvalidConfig("adaptive_cfl requires max_dt".to_owned())
                })?;
                TimestepController::AdaptiveCfl {
                    eta: integ.eta,
                    min_dt_s: integ.time_unit.to_seconds(min_dt),
                    max_dt_s: integ.time_unit.to_seconds(max_dt),
                    min_dln_a: integ.min_dln_a,
                    max_dln_a: integ.max_dln_a,
                    error_on_min_dt: integ.error_on_min_dt,
                }
            }
        };
        let selected_solver = integ.gravity_solver.ok_or_else(|| {
            EngineError::InvalidConfig(
                "an explicit `gravity_solver` is required when building a comoving solver; `ewald` is O(N²) and must be selected intentionally".to_owned(),
            )
        })?;
        let comoving_solver = match selected_solver {
            GravitySolverConfig::Ewald => {
                let ewald = if let (Some(a), Some(rc), Some(kc)) =
                    (integ.ewald_alpha, integ.ewald_r_cut, integ.ewald_k_cut)
                {
                    EwaldParams::new(a, rc, kc)?
                } else {
                    match integ.ewald_preset.unwrap_or(EwaldPresetConfig::Standard) {
                        EwaldPresetConfig::Standard => EwaldParams::standard(),
                        EwaldPresetConfig::HighPrecision => EwaldParams::high_precision(),
                    }
                };
                ComovingSolverConfig::Ewald(ewald)
            }
            GravitySolverConfig::Pm => {
                let ng = integ.pm_grid.ok_or_else(|| {
                    EngineError::InvalidConfig("pm solver requires pm_grid".to_owned())
                })?;
                let grad = integ
                    .pm_gradient
                    .map_or(PmGradient::FourthOrderFd, map_pm_gradient);
                let smooth = integ.pm_smoothing_cells.unwrap_or(0.0);
                let deconv = integ.pm_deconvolve_cic.unwrap_or(false);
                ComovingSolverConfig::Pm(PmParams::new(ng, grad, smooth, deconv)?)
            }
            GravitySolverConfig::Pppm => {
                let ng = integ.pm_grid.ok_or_else(|| {
                    EngineError::InvalidConfig("pppm solver requires pm_grid".to_owned())
                })?;
                let grad = integ
                    .pm_gradient
                    .map_or(PmGradient::Spectral, map_pm_gradient);
                let rs = integ.pppm_split_cells.unwrap_or(DEFAULT_PPPM_SPLIT_CELLS);
                let cf = integ
                    .pppm_cutoff_factor
                    .unwrap_or(DEFAULT_PPPM_CUTOFF_FACTOR);
                ComovingSolverConfig::Pppm(PppmParams::new(ng, rs, cf, grad)?)
            }
        };
        let (diagnostics_every_steps, write_policy, pretty_snapshots) = match output {
            Some(o) => (
                o.diagnostics_every_steps.max(1),
                WritePolicy::from(o.write_policy),
                o.pretty_snapshots,
            ),
            None => (1, WritePolicy::CreateNew, true),
        };
        Ok(Self {
            softening,
            timestep,
            comoving_solver,
            max_steps: integ.max_steps,
            diagnostics_every_steps,
            write_policy,
            pretty_snapshots,
            expected_config_sha256: None,
        })
    }

    /// Builds an [`EngineConfig`] from a [`ValidatedUniverseConfig`] (requiring
    /// `[integrator]` to be present).
    pub fn from_validated_config(cfg: &ValidatedUniverseConfig) -> Result<Self, EngineError> {
        let integ = cfg.integrator.as_ref().ok_or_else(|| {
            EngineError::InvalidConfig(
                "config does not contain an `[integrator]` section; pass explicit CLI flags or add `[integrator]`".to_owned(),
            )
        })?;
        let mut isolated_placeholder;
        let effective_integrator = if integ.gravity_solver.is_none()
            && cfg
                .domain
                .as_ref()
                .is_some_and(|d| d.coordinate_frame == cosmogenesis_core::CoordinateFrame::IsolatedCartesian)
        {
            isolated_placeholder = integ.clone();
            // This field is not consulted by the isolated Cartesian solver;
            // retain the legacy inert placeholder without applying it to a
            // comoving simulation.
            isolated_placeholder.gravity_solver = Some(GravitySolverConfig::Ewald);
            &isolated_placeholder
        } else {
            integ
        };
        let mut out = Self::from_integrator_config(effective_integrator, cfg.output.as_ref())?;
        out.expected_config_sha256 = Some(cfg.config_sha256.clone());
        Ok(out)
    }

    /// Returns documented defaults for a **small comoving periodic** snapshot
    /// when no `--config` or explicit integrator flags are supplied. The
    /// implicit Ewald reference solver is limited to at most 512 particles;
    /// larger runs must select `pm` or `pppm` explicitly in a config. This
    /// avoids silently entering an O(N²) force path at production sizes.
    ///
    /// Rejects `IsolatedCartesian` snapshots because no universal isolated
    /// dynamical timescale exists without explicit `dt` and `softening`.
    pub fn default_for_comoving_snapshot(
        snapshot: &SnapshotEnvelopeV1,
    ) -> Result<Self, EngineError> {
        if snapshot.payload.state.coordinate_frame != CoordinateFrame::ComovingPeriodic {
            return Err(EngineError::InvalidConfig(
                "isolated_cartesian runs require an explicit `--config` with `[integrator]` (or explicit `--dt-*` and `--softening` flags) — refusing to fabricate a default isolated timescale".to_owned(),
            ));
        }
        const IMPLICIT_EWALD_MAX_PARTICLES: usize = 512;
        let particle_count = snapshot.payload.particles.len();
        if particle_count > IMPLICIT_EWALD_MAX_PARTICLES {
            return Err(EngineError::InvalidConfig(format!(
                "implicit Ewald default is restricted to <= {IMPLICIT_EWALD_MAX_PARTICLES} particles (snapshot has {particle_count}); provide a config with an explicit PM or P3M solver, or explicitly select Ewald for a bounded reference run"
            )));
        }
        let softening = if snapshot.payload.particles.is_empty() {
            SofteningSpec {
                value: 0.01,
                unit: SofteningUnit::BoxFraction,
                allow_zero: false,
            }
        } else {
            SofteningSpec {
                value: DEFAULT_COMOVING_SOFTENING_GRID_FRACTION,
                unit: SofteningUnit::GridSpacing,
                allow_zero: false,
            }
        };
        Ok(Self {
            softening,
            timestep: TimestepController::FixedDlnA {
                dln_a: DEFAULT_COMOVING_DLN_A,
            },
            comoving_solver: ComovingSolverConfig::default(),
            max_steps: None,
            diagnostics_every_steps: 1,
            write_policy: WritePolicy::CreateNew,
            pretty_snapshots: true,
            expected_config_sha256: None,
        })
    }
}
