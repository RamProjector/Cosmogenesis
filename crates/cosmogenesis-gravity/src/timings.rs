//! Phase wall-time instrumentation (Performance Addendum P2/P14).
//!
//! Timer reads are cheap (one `Instant::now` per phase per force evaluation)
//! and never touch physics state: no floating-point value depends on any
//! timing, so bitwise determinism is preserved (pinned by the u7 suites).
//! Accumulation is per-solver [`std::cell::Cell`] interior mutability, so no
//! force-evaluation signature changes.

use std::time::Duration;

/// Accumulated wall time per physics phase. `Default` is all-zero.
///
/// Gravity phases are filled by the solver internals (`mass_deposit`,
/// `fft_forward`, `green_kernel`, `force_interp`, `short_range`,
/// `direct_sum`, `gravity_total`, `force_evals`). Engine-level fields
/// (`step_wall_total`, `unattributed_wall`, `steps`) are filled by
/// `cosmogenesis-engine::Simulation` during stepping: `unattributed_wall` is
/// step wall time not captured by any gravity phase (drift, kick, timestep
/// control, diagnostics — and, on the isolated path whose direct solver is
/// not instrumented, its force work as well).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct PhaseTimers {
    /// CIC/TSC mass assignment onto the mesh.
    pub mass_deposit: Duration,
    /// Forward 3D FFT(s) of the density mesh.
    pub fft_forward: Duration,
    /// Spectral Green's-function multiply (long-range kernel).
    pub green_kernel: Duration,
    /// Inverse FFT(s) + force interpolation back to particles.
    pub force_interp: Duration,
    /// P³M linked-cell short-range pair pass.
    pub short_range: Duration,
    /// Direct/Ewald O(N²) summation reference path.
    pub direct_sum: Duration,
    /// Total wall time inside gravity force evaluations.
    pub gravity_total: Duration,
    /// Number of force evaluations contributing to the phases above.
    pub force_evals: u64,
    /// Total wall time of engine steps (includes gravity).
    pub step_wall_total: Duration,
    /// Step wall time not captured by any gravity phase.
    pub unattributed_wall: Duration,
    /// Number of engine steps contributing to the walls above.
    pub steps: u64,
}

impl PhaseTimers {
    /// Adds `other`'s gravity phases into `self` (solver-side merge).
    #[must_use]
    pub fn merged(mut self, other: PhaseTimers) -> Self {
        self.mass_deposit += other.mass_deposit;
        self.fft_forward += other.fft_forward;
        self.green_kernel += other.green_kernel;
        self.force_interp += other.force_interp;
        self.short_range += other.short_range;
        self.direct_sum += other.direct_sum;
        self.gravity_total += other.gravity_total;
        self.force_evals += other.force_evals;
        self
    }

    /// Records one engine step: merges the step's gravity phases and books
    /// the step wall time, attributing the remainder to `unattributed_wall`.
    pub fn record_step(&mut self, gravity: PhaseTimers, step_wall: Duration) {
        *self = self.merged(gravity);
        self.step_wall_total += step_wall;
        self.unattributed_wall += step_wall.saturating_sub(gravity.gravity_total);
        self.steps += 1;
    }
}
