//! Deterministic gravitational N-body solvers, internal code-unit scaling,
//! symplectic time integrators, and mechanical diagnostics for COSMOGENESIS.
//!
//! # Scope (Phase 3 & Phase 4 — Slice 4A)
//!
//! Isolated Newtonian and periodic comoving dynamics are strictly separated at
//! the type level so proper velocities, peculiar velocities, and canonical
//! comoving momenta (`p = a² ẋ`) can never be mixed silently:
//!
//! - **Shared foundations:**
//!   - [`CodeUnits`]: validated internal `O(1)` mechanical scaling, including
//!     exact power-of-two scaling ([`CodeUnits::from_si_particles_exact_roundtrip`],
//!     [`CodeUnits::from_comoving_box_exact_roundtrip`]) for 0-ULP `SI ↔ code`
//!     checkpoint round-trips.
//!   - [`PlummerSoftening`], [`ForceEvalReport`], [`GravityError`], [`vec3_norm`].
//! - **Isolated Newtonian mode (`CoordinateFrame::IsolatedCartesian`, Slice 3A):**
//!   - [`GravState`] & [`SiParticleArrays`]: SoA state with gated cached forces.
//!   - [`IsolatedDirectSolver`]: deterministic pair-symmetric direct `O(N²)` solver.
//!   - [`step_kdk_isolated`] & [`step_kdk_isolated_si`]: symplectic KDK leapfrog
//!     with FSAL acceleration reuse.
//!   - [`compute_isolated_diagnostics`]: mass, COM, `P`, `L`, `K`, `U`, `E`, `Q`.
//! - **Periodic comoving mode (`CoordinateFrame::ComovingPeriodic`, Slice 3B):**
//!   - [`ComovingState`] & [`SiComovingArrays`]: SoA state in `[0, L)³` storing
//!     canonical comoving momentum `p = a² ẋ = a v_pec`.
//!   - [`EwaldPeriodicSolver`] & [`EwaldParams`]: Ewald-periodic summation with
//!     neutralizing background subtraction (Hernquist, Bouchet & Suto 1991;
//!     Springel 2005), Ewald-screened Plummer softening (smooth across periodic
//!     faces for both even- and odd-`N` lattices), and factored `O(N · N_k)`
//!     reciprocal-space structure factors.
//!   - [`step_kdk_comoving`], [`step_kdk_comoving_dln_a`], [`step_kdk_comoving_dt`]:
//!     canonical comoving KDK leapfrog integrating drift (`∫ dt / a²`) and kick
//!     (`∫ dt / a`) factors via `cosmogenesis-cosmology` quadrature.
//!   - [`compute_comoving_diagnostics`] & [`LayzerIrvineTracker`]: comoving
//!     momentum, `K_pec`, `U_com`, `U_phys`, and Layzer–Irvine energy residual.
//!
//! - **Scalable periodic solvers (Phase 4 — Slice 4A):**
//!   - [`Fft3dPlan`]: reusable deterministic 3D cubic FFT wrapper over `rustfft`.
//!   - [`PmPeriodicSolver`] & [`PmParams`]: 3D FFT CIC Particle-Mesh solver
//!     (`O(N + N_g³ log N_g)`) with spectral `ik` or 4th-order central FD
//!     gradients, optional `sinc⁻⁴` CIC deconvolution, and optional Gaussian
//!     smoothing.
//!   - [`PppmPeriodicSolver`] & [`PppmParams`]: hybrid P³M combining
//!     Gaussian-filtered TSC-deconvolved (`sinc⁻⁶`) PM long-range forces with
//!     deterministic 3D linked-cell short-range Ewald-screened Plummer pairs.
//!   - [`PeriodicGravitySolver`] & [`ComovingSolver`]: unified interface accepted
//!     by [`step_kdk_comoving`], [`step_kdk_comoving_dln_a`], and
//!     [`step_kdk_comoving_dt`].

#![forbid(unsafe_code)]

pub mod comoving;
pub mod diagnostics;
pub mod direct;
pub mod errors;
pub mod ewald;
pub mod fft3d;
pub mod integrator;
pub mod pm;
pub mod pppm;
pub mod state;
pub mod timings;
pub mod units;

pub use comoving::{
    ComovingDiagnostics, ComovingState, ComovingStepReport, LayzerIrvineStatus,
    LayzerIrvineTracker, PeriodicGravitySolver, SiComovingArrays, compute_comoving_diagnostics,
    step_kdk_comoving, step_kdk_comoving_dln_a, step_kdk_comoving_dt, wrap_periodic_code,
};
pub use diagnostics::{
    IsolatedDiagnostics, IsolatedDiagnosticsSi, compute_isolated_diagnostics, vec3_norm,
};
pub use direct::{ForceEvalReport, IsolatedDirectSolver, PlummerSoftening};
pub use errors::GravityError;
pub use ewald::{EwaldParams, EwaldPeriodicSolver, MIN_EWALD_R_CUT};
pub use fft3d::{Fft3dPlan, Fft3dScratch, MAX_FFT_GRID_N};
pub use integrator::{StepReport, step_kdk_isolated, step_kdk_isolated_si};
pub use pm::{MIN_PM_GRID_N, PmAssignment, PmGradient, PmParams, PmPeriodicSolver};
pub use pppm::{
    DEFAULT_PPPM_CUTOFF_FACTOR, DEFAULT_PPPM_SPLIT_CELLS, PppmParams, PppmPeriodicSolver,
};
pub use state::{GravState, SiParticleArrays};
pub use timings::PhaseTimers;
pub use units::CodeUnits;

/// Runtime-dispatched periodic comoving gravity solver backed by either direct
/// Ewald summation, 3D FFT Particle-Mesh (PM), or hybrid P³M.
#[derive(Debug)]
pub enum ComovingSolver {
    /// Direct `O(N²)` real-space + factored reciprocal Ewald summation (reference solver).
    Ewald(Box<EwaldPeriodicSolver>),
    /// Pure 3D FFT Cloud-in-Cell Particle-Mesh solver (`O(N + N_g³ log N_g)`).
    Pm(Box<PmPeriodicSolver>),
    /// Hybrid P³M: Gaussian-filtered TSC-deconvolved (`sinc⁻⁶`) PM + linked-cell short-range PP.
    Pppm(Box<PppmPeriodicSolver>),
}

impl ComovingSolver {
    /// Evaluates static comoving accelerations and potentials for `state`.
    pub fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        match self {
            Self::Ewald(s) => s.evaluate(state),
            Self::Pm(s) => s.evaluate(state),
            Self::Pppm(s) => s.evaluate(state),
        }
    }

    /// Short human-readable label for diagnostics and logs.
    #[must_use]
    pub fn kind_label(&self) -> &'static str {
        match self {
            Self::Ewald(_) => "ewald",
            Self::Pm(_) => "pm",
            Self::Pppm(_) => "pppm",
        }
    }

    /// Returns the accumulated phase timings without resetting them
    /// (Performance Addendum P2 instrumentation).
    #[must_use]
    pub fn timings(&self) -> crate::timings::PhaseTimers {
        match self {
            Self::Ewald(s) => s.timings(),
            Self::Pm(s) => s.timings(),
            Self::Pppm(s) => s.timings(),
        }
    }

    /// Returns the accumulated phase timings and resets the accumulators.
    pub fn take_timings(&self) -> crate::timings::PhaseTimers {
        match self {
            Self::Ewald(s) => s.take_timings(),
            Self::Pm(s) => s.take_timings(),
            Self::Pppm(s) => s.take_timings(),
        }
    }
}

impl PeriodicGravitySolver for ComovingSolver {
    fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        Self::evaluate(self, state)
    }
}
