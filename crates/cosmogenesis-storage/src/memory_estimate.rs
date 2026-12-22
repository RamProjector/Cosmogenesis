//! Pre-init memory estimation and budget rejection (Performance Addendum
//! P13). Estimates total run memory *before* initial conditions are
//! generated: particle arrays + gravity grids/workspaces + output/checkpoint
//! buffers, per phase, against a configurable or discovered budget.
//!
//! # Formula (all terms explicit; provenance in brackets)
//!
//! With `N = n_side³` particles and PM mesh `G = pm_grid`:
//!
//! - **particle SoA** — `N × 112 B`: `ComovingState` holds 12 `f64` arrays
//!   (`mass, x, y, z, px, py, pz, gx, gy, gz, phi` = 11) plus `ids: u64` and
//!   `kinds` [field inventory, `comoving.rs` ComovingState; 8 B kind slack].
//! - **SI mirror arrays** — `N × 72 B`: `SiComovingArrays`
//!   (`masses_kg`, `positions_m`, `canonical_momenta_m_s` = 5 `f64`-width
//!   columns) where retained [field inventory, `comoving.rs`].
//! - **PM mesh buffers** — `G³ × 88 B`: scratch grid + `phi_k` (`Complex<f64>`
//!   = 16 B each), `phi_real` (8 B) and rustfft plan scratch estimated at
//!   2 × 16 B per cell [`pm.rs` PmScratch + rustfft workspace; upper bound].
//! - **P³M linked cells** — `N × 28 B + n_cell³ × 4 B` with
//!   `n_cell ≈ G / (cutoff_factor × split_cells)` [`pppm.rs` LinkedCellScratch].
//! - **Ewald tables** — 8 MiB flat reserve (lattice shifts + reciprocal
//!   modes grow with cutoffs; bounded by validation ranges) [`ewald.rs`].
//! - **init peak** — `N × (112 + 72 + 112) B`: generated IC envelope
//!   (SI columns) coexists with the converted SoA state during
//!   `Simulation::from_snapshot` [two copies at construction].
//! - **io peak** — evolve footprint + `N × 614 B`: snapshot JSON measured at
//!   177–307 B/particle [`docs/PERFORMANCE_AUDIT.md` §3, 32³ runs]; reserve
//!   2 × 307 B/particle for the buffered serialized form.
//!
//! `total_bytes = max(init, evolve, io)`; the run is rejected when
//! `total_bytes > budget`. The budget is `COSMOGENESIS_MEMORY_BUDGET_BYTES`
//! when set, else 80 % of `MemAvailable` from `/proc/meminfo` (discovered).
//! Estimator-vs-measured reconciliation is Gate F work; constants are
//! deliberately upper bounds.

use crate::config::{GravitySolverConfig, InitialConditionsConfig, ValidatedUniverseConfig};

/// Steady-state engine SoA bytes per particle (12 `f64` + `u64` id + kind).
pub const BYTES_PER_PARTICLE_SOA: u64 = 112;
/// SI mirror columns bytes per particle where retained.
pub const BYTES_PER_PARTICLE_SI: u64 = 72;
/// PM mesh bytes per cell (scratch grid + `phi_k` + `phi_real` + fft plan).
pub const BYTES_PER_GRID_CELL: u64 = 88;
/// P³M per-particle workspace (unit coords + linked-cell next indices).
pub const BYTES_PER_PARTICLE_P3M_WS: u64 = 28;
/// Ewald precomputed-table reserve.
pub const EWALD_TABLE_RESERVE_BYTES: u64 = 8 * 1024 * 1024;
/// Snapshot/checkpoint serialized-form reserve per particle (2 × measured
/// upper bound 307 B/particle).
pub const BYTES_PER_PARTICLE_IO_RESERVE: u64 = 614;
/// Config particle cap (mirrors `MAX_CONFIG_PARTICLES = 64³`).
pub const MAX_ESTIMATE_PARTICLES: u64 = 262_144;

/// Per-phase memory estimate for one run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MemoryEstimate {
    /// Particle count `N = n_side³` (`None` when the config declares no
    /// initial conditions and the count is unknown at estimate time).
    pub n_particles: Option<u64>,
    /// PM mesh side `G` (`None` for solver paths without a mesh).
    pub pm_grid: Option<u64>,
    /// Estimated peak during initial-condition generation/conversion.
    pub init_bytes: u64,
    /// Estimated peak during stepping (state + grids + workspaces).
    pub evolve_bytes: u64,
    /// Estimated peak during snapshot/checkpoint output.
    pub io_bytes: u64,
    /// `max(init, evolve, io)`.
    pub total_bytes: u64,
    /// Budget the estimate was compared against.
    pub budget_bytes: u64,
    /// `total_bytes <= budget_bytes`.
    pub within_budget: bool,
    /// Human-readable formula notes (units + provenance).
    pub notes: Vec<String>,
}

/// Discovered/configured memory budget in bytes:
/// `COSMOGENESIS_MEMORY_BUDGET_BYTES` when set and parseable, else 80 % of
/// `/proc/meminfo` `MemAvailable`, else a documented 512 MiB fallback.
#[must_use]
pub fn memory_budget_bytes() -> u64 {
    if let Ok(v) = std::env::var("COSMOGENESIS_MEMORY_BUDGET_BYTES") {
        if let Ok(b) = v.trim().parse::<u64>() {
            if b > 0 {
                return b;
            }
        }
    }
    if let Ok(meminfo) = std::fs::read_to_string("/proc/meminfo") {
        for line in meminfo.lines() {
            if let Some(rest) = line.strip_prefix("MemAvailable:") {
                if let Some(kb) = rest.trim().strip_suffix("kB") {
                    if let Ok(kb) = kb.trim().parse::<u64>() {
                        return kb.saturating_mul(1024).saturating_mul(4) / 5; // 80 %
                    }
                }
            }
        }
    }
    512 * 1024 * 1024
}

/// Estimates run memory for a validated config against the discovered
/// budget (P13 entry point).
#[must_use]
pub fn estimate_run_memory(cfg: &ValidatedUniverseConfig) -> MemoryEstimate {
    estimate_run_memory_with_budget(cfg, memory_budget_bytes())
}

/// Estimates run memory for a validated config against an explicit budget.
#[must_use]
pub fn estimate_run_memory_with_budget(
    cfg: &ValidatedUniverseConfig,
    budget_bytes: u64,
) -> MemoryEstimate {
    let n_particles = cfg.initial_conditions.as_ref().and_then(|ic| match ic {
        InitialConditionsConfig::GaussianZeldovich3D { n_side, .. }
        | InitialConditionsConfig::UniformLatticePerturbed { n_side, .. }
        | InitialConditionsConfig::ZeldovichPancake1D { n_side, .. } => {
            Some((*n_side as u64).pow(3))
        }
        // Explicit particle lists: count is not a lattice power; leave unknown
        // (grids/workspaces still estimated from the solver config).
        InitialConditionsConfig::ExplicitParticles { .. } => None,
    });
    let integrator = cfg.integrator.as_ref();
    let (pm_grid, solver_label) =
        match integrator.map(|i| i.gravity_solver.unwrap_or(GravitySolverConfig::Ewald)) {
            Some(GravitySolverConfig::Pm) | Some(GravitySolverConfig::Pppm) => (
                integrator.and_then(|i| i.pm_grid).map(|g| g as u64),
                "pm/pppm",
            ),
            _ => (None, "ewald/direct"),
        };
    estimate_phases(n_particles, pm_grid, solver_label, budget_bytes)
}

/// Phase-peak estimate from the raw problem size (usable for resume paths
/// where `N` comes from a snapshot rather than the config).
#[must_use]
pub fn estimate_phases(
    n_particles: Option<u64>,
    pm_grid: Option<u64>,
    solver_label: &str,
    budget_bytes: u64,
) -> MemoryEstimate {
    let mut notes = Vec::new();
    let n = n_particles.unwrap_or(0);
    if n_particles.is_none() {
        notes.push(
            "no particle count known (resume path): grids/workspaces only; \
             pass the snapshot particle count for a full estimate"
                .to_owned(),
        );
    }
    notes.push(format!(
        "particle SoA = N x {BYTES_PER_PARTICLE_SOA} B (12 x f64 + u64 id + kind slack; comoving.rs field inventory)"
    ));
    notes.push(format!(
        "SI mirror = N x {BYTES_PER_PARTICLE_SI} B (masses_kg + Vec3 positions + Vec3 momenta)"
    ));

    let grid_bytes = pm_grid.map_or(0, |g| {
        notes.push(format!(
            "PM mesh = G^3 x {BYTES_PER_GRID_CELL} B (scratch grid + phi_k + phi_real + fft plan; G = {g})"
        ));
        g.pow(3).saturating_mul(BYTES_PER_GRID_CELL)
    });
    let p3m_ws = if solver_label == "pm/pppm" {
        notes.push(format!(
            "P3M workspace = N x {BYTES_PER_PARTICLE_P3M_WS} B + linked-cell heads"
        ));
        n.saturating_mul(BYTES_PER_PARTICLE_P3M_WS)
    } else {
        notes.push("ewald/direct: 8 MiB table reserve".to_owned());
        EWALD_TABLE_RESERVE_BYTES
    };

    let state_bytes = n.saturating_mul(BYTES_PER_PARTICLE_SOA + BYTES_PER_PARTICLE_SI);
    let init_bytes = n
        .saturating_mul(BYTES_PER_PARTICLE_SOA + 2 * BYTES_PER_PARTICLE_SI)
        .saturating_add(grid_bytes);
    let evolve_bytes = state_bytes
        .saturating_add(grid_bytes)
        .saturating_add(p3m_ws);
    notes.push(format!(
        "io reserve = N x {BYTES_PER_PARTICLE_IO_RESERVE} B (2 x measured 307 B/particle snapshot JSON upper bound)"
    ));
    let io_bytes = evolve_bytes.saturating_add(n.saturating_mul(BYTES_PER_PARTICLE_IO_RESERVE));
    let total_bytes = init_bytes.max(evolve_bytes).max(io_bytes);
    let within_budget = total_bytes <= budget_bytes;
    notes.push(format!(
        "budget = {budget_bytes} B (COSMOGENESIS_MEMORY_BUDGET_BYTES or 80% MemAvailable)"
    ));

    MemoryEstimate {
        n_particles,
        pm_grid,
        init_bytes,
        evolve_bytes,
        io_bytes,
        total_bytes,
        budget_bytes,
        within_budget,
        notes,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn estimates_scale_with_particles_and_grid() {
        let small = estimate_phases(Some(4096), Some(64), "pm/pppm", u64::MAX);
        let large = estimate_phases(Some(262_144), Some(64), "pm/pppm", u64::MAX);
        assert!(large.total_bytes > small.total_bytes * 8);
        // io phase dominates for particle-heavy runs (snapshot JSON reserve).
        assert!(large.io_bytes >= large.evolve_bytes);
        assert!(small.within_budget);
    }

    #[test]
    fn grid_cost_scales_with_g_cubed() {
        let g32 = estimate_phases(Some(32_768), Some(32), "pm/pppm", u64::MAX);
        let g128 = estimate_phases(Some(32_768), Some(128), "pm/pppm", u64::MAX);
        assert!(g128.evolve_bytes > g32.evolve_bytes + 100 * 1024 * 1024);
    }

    #[test]
    fn over_budget_is_rejected() {
        let est = estimate_phases(Some(262_144), Some(256), "pm/pppm", 1024);
        assert!(!est.within_budget);
        assert!(est.total_bytes > est.budget_bytes);
    }

    #[test]
    fn ewald_path_has_no_mesh() {
        let est = estimate_phases(Some(4096), None, "ewald/direct", u64::MAX);
        assert_eq!(est.pm_grid, None);
        // evolve = N x (SoA + SI) + Ewald table reserve, nothing else.
        assert!(
            est.evolve_bytes
                <= 4096 * (BYTES_PER_PARTICLE_SOA + BYTES_PER_PARTICLE_SI)
                    + EWALD_TABLE_RESERVE_BYTES
        );
        assert!(est.notes.iter().any(|n| n.contains("8 MiB")));
    }
}
