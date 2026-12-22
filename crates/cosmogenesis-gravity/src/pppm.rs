//! P³M (Particle-Particle / Particle-Mesh) periodic comoving gravity solver.
//!
//! Combines the 3D FFT Particle-Mesh solver ([`PmPeriodicSolver`]) for the
//! smooth Gaussian-filtered long-range Ewald reciprocal potential with a
//! deterministic 3D linked-cell short-range direct sum using the exact same
//! Ewald-screened Plummer kernel as [`crate::EwaldPeriodicSolver`] (Hockney &
//! Eastwood 1981; Springel 2005, §2.2):
//!
//! - Split scale `r_s = split_cells / N_g` (default `1.25 / N_g`), equivalent
//!   to Ewald parameter `α = 1 / (2 r_s) = N_g / (2 · split_cells)`.
//! - **Long-range (PM):** `Ĝ_long(h) = -(1 / (π |h|²)) · sinc⁻⁶ · exp(-(2π |h| r_s)²)`,
//!   which equals the Ewald reciprocal kernel `-(1 / (π |h|²)) exp(-π² |h|² / α²)`
//!   deconvolved for Triangular-Shaped Cloud (TSC, `p = 3`, 3³ = 27 stencil)
//!   deposition and interpolation (reducing mesh-aliasing error by ~30–55× vs CIC).
//! - **Short-range (PP linked cells):** For every minimum-image pair with
//!   `d = |u_j - u_i| <= r_cut = cutoff_factor · r_s < 0.5`, accumulates
//!   `ψ_sr,ε(d) = -erfc(α √(d² + ε_u²)) / √(d² + ε_u²)` and its exact gradient.
//! - **Background & self-potential:** Adds `+(π / α²) M_tot + m_i (2α / √π)`
//!   so `φ_com` and `U_com` match [`crate::EwaldPeriodicSolver`] (no `n ≠ 0`
//!   periodic image can lie inside `r_cut < 0.5`).
//!
//! Because `r_cut < 0.5`, each particle interacts strictly with the unique
//! minimum image of neighbors within `r_cut`. Pair traversal over the
//! linked-cell mesh visits each cell's self-pairs and its 13 forward half-space
//! neighbor cells in fixed `ParticleId` order, preserving exact Newton's third
//! law (`Σ m_i g_i = 0`) and 0-ULP deterministic checkpoint resume.
//!
//! **Softening requirement:** Requires `ε_u < r_cut_u` so every pair with
//! `d < ε` is inspected and `min_separation_below_softening` is exact. For
//! very large softening `ε >= r_cut`, use pure [`PmPeriodicSolver`] or a
//! smaller `n_grid` / larger `split_cells`.

use std::{
    cell::{Cell, RefCell},
    f64::consts::{FRAC_2_SQRT_PI, PI},
    time::Instant,
};

use crate::{
    ComovingState, ForceEvalReport, GravityError, PeriodicGravitySolver, PlummerSoftening,
    ewald::ewald_real_kernel,
    fft3d::MAX_FFT_GRID_N,
    pm::{MIN_PM_GRID_N, PmGradient, PmParams, PmPeriodicSolver, clamp_unit},
};

/// Default P³M Gaussian split scale in PM grid cells (`r_s = 1.25 h`, matching
/// GADGET-2 / Springel 2005).
pub const DEFAULT_PPPM_SPLIT_CELLS: f64 = 1.25;

/// Default P³M short-range cutoff radius in units of `r_s` (`r_cut = 4.5 r_s`,
/// giving `erfc(2.25) ≈ 1.46 × 10⁻³`).
pub const DEFAULT_PPPM_CUTOFF_FACTOR: f64 = 4.5;

/// 13 canonical forward half-space cell neighbor offsets (first non-zero
/// component `> 0`) so every neighboring cell pair is visited exactly once
/// when `n_cell >= 3`.
const FORWARD_OFFSETS: [(isize, isize, isize); 13] = [
    (0, 0, 1),
    (0, 1, -1),
    (0, 1, 0),
    (0, 1, 1),
    (1, -1, -1),
    (1, -1, 0),
    (1, -1, 1),
    (1, 0, -1),
    (1, 0, 0),
    (1, 0, 1),
    (1, 1, -1),
    (1, 1, 0),
    (1, 1, 1),
];

/// Validated configuration parameters for [`PppmPeriodicSolver`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PppmParams {
    /// PM mesh size per side (`N_g`, even, `8..=MAX_FFT_GRID_N`).
    n_grid: usize,
    /// Gaussian force-split scale `r_s` in PM grid cells (`[0.75, 4.0]`).
    split_cells: f64,
    /// Short-range cutoff multiple `r_cut / r_s` (`[3.0, 8.0]`).
    cutoff_factor: f64,
    /// PM gradient operator (default [`PmGradient::Spectral`]).
    gradient: PmGradient,
}

impl PppmParams {
    /// Validates and constructs [`PppmParams`].
    ///
    /// Also enforces `r_cut_u = split_cells * cutoff_factor / n_grid < 0.5`
    /// so every short-range pair is uniquely its single minimum image.
    pub fn new(
        n_grid: usize,
        split_cells: f64,
        cutoff_factor: f64,
        gradient: PmGradient,
    ) -> Result<Self, GravityError> {
        if !(MIN_PM_GRID_N..=MAX_FFT_GRID_N).contains(&n_grid) || n_grid % 2 != 0 {
            return Err(GravityError::InvalidMeshParams(format!(
                "P3M n_grid must be an even integer in {MIN_PM_GRID_N}..={MAX_FFT_GRID_N}, got {n_grid}"
            )));
        }
        if !split_cells.is_finite() || !(0.75..=4.0).contains(&split_cells) {
            return Err(GravityError::InvalidMeshParams(format!(
                "P3M split_cells must be in [0.75, 4.0], got {split_cells}"
            )));
        }
        if !cutoff_factor.is_finite() || !(3.0..=8.0).contains(&cutoff_factor) {
            return Err(GravityError::InvalidMeshParams(format!(
                "P3M cutoff_factor must be in [3.0, 8.0], got {cutoff_factor}"
            )));
        }
        let r_cut_u = (split_cells * cutoff_factor) / (n_grid as f64);
        if !r_cut_u.is_finite() || r_cut_u >= 0.5 {
            return Err(GravityError::InvalidMeshParams(format!(
                "P3M dimensionless cutoff r_cut/L = split_cells*cutoff_factor/n_grid = {r_cut_u:.4} must be < 0.5 (increase n_grid or reduce split_cells/cutoff_factor)"
            )));
        }
        Ok(Self {
            n_grid,
            split_cells,
            cutoff_factor,
            gradient,
        })
    }

    /// Standard balanced P³M preset (`r_s = 1.25 h`, `r_cut = 4.5 r_s`,
    /// spectral gradient).
    pub fn standard(n_grid: usize) -> Result<Self, GravityError> {
        Self::new(
            n_grid,
            DEFAULT_PPPM_SPLIT_CELLS,
            DEFAULT_PPPM_CUTOFF_FACTOR,
            PmGradient::Spectral,
        )
    }

    /// High-precision P³M preset (`r_s = 1.5 h`, `r_cut = 5.5 r_s`,
    /// spectral gradient; typical median force error `~10⁻⁵–10⁻⁴` vs. Ewald).
    pub fn high_precision(n_grid: usize) -> Result<Self, GravityError> {
        Self::new(n_grid, 1.5, 5.5, PmGradient::Spectral)
    }

    /// PM mesh cells per side `N_g`.
    #[inline]
    #[must_use]
    pub fn n_grid(&self) -> usize {
        self.n_grid
    }

    /// Force-split radius `r_s` in PM grid cells.
    #[inline]
    #[must_use]
    pub fn split_cells(&self) -> f64 {
        self.split_cells
    }

    /// Short-range cutoff multiple `r_cut / r_s`.
    #[inline]
    #[must_use]
    pub fn cutoff_factor(&self) -> f64 {
        self.cutoff_factor
    }

    /// PM gradient operator.
    #[inline]
    #[must_use]
    pub fn gradient(&self) -> PmGradient {
        self.gradient
    }

    /// Equivalent dimensionless Ewald splitting parameter `α = N_g / (2 r_s_cells)`.
    #[inline]
    #[must_use]
    pub fn alpha(&self) -> f64 {
        (self.n_grid as f64) / (2.0 * self.split_cells)
    }

    /// Dimensionless short-range cutoff `r_cut / L < 0.5`.
    #[inline]
    #[must_use]
    pub fn r_cut_unit(&self) -> f64 {
        (self.split_cells * self.cutoff_factor) / (self.n_grid as f64)
    }
}

#[derive(Debug, Default)]
struct LinkedCellScratch {
    /// Particle indices grouped by cell (CSR-like flat storage or singly linked list).
    head: Vec<u32>,
    next: Vec<u32>,
    ux: Vec<f64>,
    uy: Vec<f64>,
    uz: Vec<f64>,
}

const EMPTY: u32 = u32::MAX;

/// Deterministic hybrid P³M periodic comoving solver.
#[derive(Debug)]
pub struct PppmPeriodicSolver {
    softening: PlummerSoftening,
    params: PppmParams,
    pm: PmPeriodicSolver,
    n_cell: usize,
    scratch: RefCell<LinkedCellScratch>,
    /// Phase wall-time accumulator for the short-range pass and the whole
    /// evaluation (P2 instrumentation; never affects any floating-point
    /// value). Long-range phases accumulate in `pm`'s own accumulator.
    timings: Cell<crate::timings::PhaseTimers>,
}

impl PppmPeriodicSolver {
    /// Constructs a validated P³M solver with Plummer softening `softening`
    /// and splitting/mesh `params`.
    pub fn new(softening: PlummerSoftening, params: PppmParams) -> Result<Self, GravityError> {
        let pm_params = PmParams::new(params.n_grid, params.gradient, params.split_cells, true)?;
        let pm = PmPeriodicSolver::new_with_assignment(pm_params, crate::pm::PmAssignment::Tsc)?;
        let n_cell = (1.0 / params.r_cut_unit()).floor().max(1.0) as usize;
        let head = if n_cell >= 3 {
            vec![EMPTY; n_cell * n_cell * n_cell]
        } else {
            Vec::new()
        };
        Ok(Self {
            softening,
            params,
            pm,
            n_cell,
            scratch: RefCell::new(LinkedCellScratch {
                head,
                next: Vec::new(),
                ux: Vec::new(),
                uy: Vec::new(),
                uz: Vec::new(),
            }),
            timings: Cell::new(crate::timings::PhaseTimers::default()),
        })
    }

    /// Books one phase wall time into the accumulator (P2 instrumentation).
    #[inline]
    fn record_phase(
        &self,
        started: Instant,
        phase: fn(&mut crate::timings::PhaseTimers) -> &mut std::time::Duration,
    ) {
        let dt = started.elapsed();
        let mut tm = self.timings.get();
        *phase(&mut tm) += dt;
        self.timings.set(tm);
    }

    /// Returns the accumulated phase timings (long-range from the embedded PM
    /// solver plus short-range/total from this solver) without resetting.
    #[must_use]
    pub fn timings(&self) -> crate::timings::PhaseTimers {
        self.pm.timings().merged(self.timings.get())
    }

    /// Returns the accumulated phase timings and resets both accumulators.
    pub fn take_timings(&self) -> crate::timings::PhaseTimers {
        let own = self.timings.get();
        self.timings.set(crate::timings::PhaseTimers::default());
        self.pm.take_timings().merged(own)
    }

    /// Returns the configured Plummer softening in code units.
    #[inline]
    #[must_use]
    pub fn softening(&self) -> PlummerSoftening {
        self.softening
    }

    /// Returns the validated P³M parameters.
    #[inline]
    #[must_use]
    pub fn params(&self) -> PppmParams {
        self.params
    }

    /// Number of short-range linked cells per side (`< 3` uses direct minimum-image scan).
    #[inline]
    #[must_use]
    pub fn linked_cell_grid_n(&self) -> usize {
        self.n_cell
    }

    /// Evaluates periodic comoving accelerations `g_com` and specific
    /// potentials `φ_com` in `state`'s code units.
    pub fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        let t_grav = Instant::now();
        let r = self.evaluate_inner(state);
        let mut tm = self.timings.get();
        tm.gravity_total += t_grav.elapsed();
        tm.force_evals += 1;
        self.timings.set(tm);
        r
    }

    fn evaluate_inner(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        state.accelerations_valid = false;
        let box_l = state.box_size();
        let inv_l = box_l.recip();
        let eps_code = self.softening.as_code();
        let eps_u = eps_code * inv_l;
        let r_cut_u = self.params.r_cut_unit();
        if !eps_u.is_finite() || eps_u >= 0.5 {
            return Err(GravityError::InvalidSoftening(format!(
                "periodic Plummer softening eps={eps_code} must satisfy eps < 0.5 * L (L={box_l})"
            )));
        }
        if eps_u >= r_cut_u {
            return Err(GravityError::InvalidSoftening(format!(
                "P3M requires eps/L ({eps_u:.5}) < r_cut/L ({r_cut_u:.5}); reduce softening, lower n_grid, increase split_cells/cutoff_factor, or use pure PM"
            )));
        }
        let eps_u2 = eps_u * eps_u;
        let rc2 = r_cut_u * r_cut_u;
        let alpha = self.params.alpha();

        let n = state.len();
        state.gx.fill(0.0);
        state.gy.fill(0.0);
        state.gz.fill(0.0);
        state.phi.fill(0.0);

        if n == 0 {
            state.accelerations_valid = true;
            return Ok(ForceEvalReport {
                pair_count: 0,
                min_pair_distance: None,
                max_acceleration: None,
                min_separation_below_softening: false,
            });
        }
        if n >= EMPTY as usize {
            return Err(GravityError::InvalidState(format!(
                "particle count {n} exceeds P3M linked-cell u32 index capacity"
            )));
        }

        let g_code = state.units().g_code();
        let g_over_l = g_code * inv_l;
        let g_over_l2 = g_over_l * inv_l;
        if !inv_l.is_finite() || !g_over_l.is_finite() || !g_over_l2.is_finite() {
            return Err(GravityError::Overflow {
                context: "P3M G/L scaling",
            });
        }

        let mut sc = self.scratch.borrow_mut();
        let sc = &mut *sc;
        sc.ux.clear();
        sc.uy.clear();
        sc.uz.clear();
        let add_x = n.saturating_sub(sc.ux.capacity());
        let add_y = n.saturating_sub(sc.uy.capacity());
        let add_z = n.saturating_sub(sc.uz.capacity());
        sc.ux.reserve(add_x);
        sc.uy.reserve(add_y);
        sc.uz.reserve(add_z);

        let mut total_mass = 0.0_f64;
        for i in 0..n {
            sc.ux.push(clamp_unit(state.x[i] * inv_l));
            sc.uy.push(clamp_unit(state.y[i] * inv_l));
            sc.uz.push(clamp_unit(state.z[i] * inv_l));
            total_mass += state.mass[i];
        }
        if !total_mass.is_finite() {
            return Err(GravityError::Overflow {
                context: "P3M total mass",
            });
        }

        // 1. Long-range Gaussian-filtered, CIC-deconvolved PM pass (unit box).
        if total_mass > 0.0 {
            self.pm.evaluate_unit_box(
                &sc.ux,
                &sc.uy,
                &sc.uz,
                &state.mass,
                &mut state.gx,
                &mut state.gy,
                &mut state.gz,
                &mut state.phi,
            )?;
        }

        let t_sr = Instant::now();
        // 2. Short-range exact minimum-image Ewald-screened Plummer pass.
        let ids = &state.ids;
        let mass = &state.mass;
        let gx = &mut state.gx;
        let gy = &mut state.gy;
        let gz = &mut state.gz;
        let phi = &mut state.phi;

        let mut min_d2 = f64::INFINITY;
        let mut pair_count = 0u64;

        let LinkedCellScratch {
            head,
            next,
            ux,
            uy,
            uz,
        } = &mut *sc;

        if self.n_cell >= 3 {
            let nc = self.n_cell;
            let nc2 = nc * nc;
            let nc_i = nc as isize;
            let nc_f = nc as f64;
            head.fill(EMPTY);
            next.resize(n, EMPTY);

            // Insert in reverse particle order so iterating each bucket visits
            // particles in ascending `ParticleId` order.
            for i in (0..n).rev() {
                let cx = ((ux[i] * nc_f) as usize).min(nc - 1);
                let cy = ((uy[i] * nc_f) as usize).min(nc - 1);
                let cz = ((uz[i] * nc_f) as usize).min(nc - 1);
                let cell = cx * nc2 + cy * nc + cz;
                next[i] = head[cell];
                head[cell] = i as u32;
            }

            for cx in 0..nc {
                let bx = cx * nc2;
                for cy in 0..nc {
                    let bxy = bx + cy * nc;
                    for cz in 0..nc {
                        let c = bxy + cz;
                        let mut i_u = head[c];
                        if i_u == EMPTY {
                            continue;
                        }

                        // 2a. Same-cell pairs (j strictly follows i).
                        while i_u != EMPTY {
                            let i = i_u as usize;
                            let mut j_u = next[i];
                            while j_u != EMPTY {
                                let j = j_u as usize;
                                interact_pair(
                                    i,
                                    j,
                                    ids,
                                    mass,
                                    ux,
                                    uy,
                                    uz,
                                    rc2,
                                    eps_u2,
                                    alpha,
                                    gx,
                                    gy,
                                    gz,
                                    phi,
                                    &mut min_d2,
                                    &mut pair_count,
                                )?;
                                j_u = next[j];
                            }
                            i_u = next[i];
                        }

                        // 2b. 13 forward half-space neighbor cells.
                        for &(odx, ody, odz) in &FORWARD_OFFSETS {
                            let nx = (cx as isize + odx).rem_euclid(nc_i) as usize;
                            let ny = (cy as isize + ody).rem_euclid(nc_i) as usize;
                            let nz = (cz as isize + odz).rem_euclid(nc_i) as usize;
                            let head_n = head[nx * nc2 + ny * nc + nz];
                            if head_n == EMPTY {
                                continue;
                            }
                            let mut i_u2 = head[c];
                            while i_u2 != EMPTY {
                                let i = i_u2 as usize;
                                let mut j_u = head_n;
                                while j_u != EMPTY {
                                    let j = j_u as usize;
                                    interact_pair(
                                        i,
                                        j,
                                        ids,
                                        mass,
                                        ux,
                                        uy,
                                        uz,
                                        rc2,
                                        eps_u2,
                                        alpha,
                                        gx,
                                        gy,
                                        gz,
                                        phi,
                                        &mut min_d2,
                                        &mut pair_count,
                                    )?;
                                    j_u = next[j];
                                }
                                i_u2 = next[i];
                            }
                        }
                    }
                }
            }
        } else {
            // Direct minimum-image fallback when r_cut_u > 1/3 (n_cell < 3).
            for i in 0..n {
                for j in (i + 1)..n {
                    interact_pair(
                        i,
                        j,
                        ids,
                        mass,
                        ux,
                        uy,
                        uz,
                        rc2,
                        eps_u2,
                        alpha,
                        gx,
                        gy,
                        gz,
                        phi,
                        &mut min_d2,
                        &mut pair_count,
                    )?;
                }
            }
        }

        self.record_phase(t_sr, |t| &mut t.short_range);

        // 3. Neutralizing background (+π/α² M_tot), real-space s = 0 self-term
        //    (+2α/√π m_i), and code-unit scaling.
        let bg_term = (PI / (alpha * alpha)) * total_mass;
        let self_const = FRAC_2_SQRT_PI * alpha;
        let mut max_g2 = 0.0_f64;
        for i in 0..n {
            let pi = (phi[i] + bg_term + mass[i] * self_const) * g_over_l;
            let ax = gx[i] * g_over_l2;
            let ay = gy[i] * g_over_l2;
            let az = gz[i] * g_over_l2;
            if !ax.is_finite() || !ay.is_finite() || !az.is_finite() || !pi.is_finite() {
                return Err(GravityError::Overflow {
                    context: "P3M accumulated acceleration or potential",
                });
            }
            phi[i] = pi;
            gx[i] = ax;
            gy[i] = ay;
            gz[i] = az;
            let a2 = ax * ax + ay * ay + az * az;
            if a2 > max_g2 {
                max_g2 = a2;
            }
        }

        state.accelerations_valid = true;
        let min_pair_distance = min_d2.is_finite().then(|| min_d2.sqrt() * box_l);
        let min_separation_below_softening = eps_u > 0.0 && min_d2 < eps_u2;
        let max_acceleration = if max_g2.is_finite() {
            Some(max_g2.sqrt())
        } else {
            let mut m = 0.0_f64;
            for i in 0..n {
                m = m.max(gx[i].hypot(gy[i]).hypot(gz[i]));
            }
            Some(m)
        };

        Ok(ForceEvalReport {
            pair_count,
            min_pair_distance,
            max_acceleration,
            min_separation_below_softening,
        })
    }
}

impl PeriodicGravitySolver for PppmPeriodicSolver {
    fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        Self::evaluate(self, state)
    }
}

#[inline]
fn min_image(mut d: f64) -> f64 {
    if d >= 0.5 {
        d -= 1.0;
    } else if d < -0.5 {
        d += 1.0;
    }
    d
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn interact_pair(
    i: usize,
    j: usize,
    ids: &[cosmogenesis_core::ParticleId],
    mass: &[f64],
    ux: &[f64],
    uy: &[f64],
    uz: &[f64],
    rc2: f64,
    eps_u2: f64,
    alpha: f64,
    gx: &mut [f64],
    gy: &mut [f64],
    gz: &mut [f64],
    phi: &mut [f64],
    min_d2: &mut f64,
    pair_count: &mut u64,
) -> Result<(), GravityError> {
    let dx = min_image(ux[j] - ux[i]);
    let dy = min_image(uy[j] - uy[i]);
    let dz = min_image(uz[j] - uz[i]);
    let d2 = dx * dx + dy * dy + dz * dz;
    if d2 > rc2 {
        return Ok(());
    }
    *pair_count += 1;
    if d2 < *min_d2 {
        *min_d2 = d2;
    }
    let d2_eps = d2 + eps_u2;
    if d2_eps == 0.0 {
        let (first, second) = if ids[i] < ids[j] {
            (ids[i], ids[j])
        } else {
            (ids[j], ids[i])
        };
        return Err(GravityError::ZeroSeparation { first, second });
    }
    let (psi0, f0) = ewald_real_kernel(d2_eps, alpha);
    let mi = mass[i];
    let mj = mass[j];
    let fx = f0 * dx;
    let fy = f0 * dy;
    let fz = f0 * dz;
    gx[i] += mj * fx;
    gy[i] += mj * fy;
    gz[i] += mj * fz;
    gx[j] -= mi * fx;
    gy[j] -= mi * fy;
    gz[j] -= mi * fz;
    phi[i] -= mj * psi0;
    phi[j] -= mi * psi0;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pppm_params_rejects_cutoff_at_or_above_half_box() {
        // n_grid = 8, 1.25 * 4.5 / 8 = 0.703 >= 0.5 -> rejected.
        assert!(PppmParams::standard(8).is_err());
        // n_grid = 16, 1.25 * 4.5 / 16 = 0.3516 < 0.5 -> accepted (direct fallback n_cell = 2).
        let p16 = PppmParams::standard(16).unwrap();
        let s16 = PppmPeriodicSolver::new(PlummerSoftening::unsoftened(), p16).unwrap();
        assert_eq!(s16.linked_cell_grid_n(), 2);
        // n_grid = 32, 1.25 * 4.5 / 32 = 0.1758 -> n_cell = 5.
        let p32 = PppmParams::standard(32).unwrap();
        let s32 = PppmPeriodicSolver::new(PlummerSoftening::unsoftened(), p32).unwrap();
        assert_eq!(s32.linked_cell_grid_n(), 5);
    }
}
