//! 3D FFT Particle-Mesh (PM) periodic comoving gravity solver.
//!
//! Solves the periodic unit-box Poisson equation
//! `∇_u² ψ(u) = 4π [Σ_j m_j δ_per³(u - u_j) - M_tot]` on an `N_g × N_g × N_g`
//! cubic mesh using Cloud-in-Cell (CIC) mass assignment and force
//! interpolation (Hockney & Eastwood 1981):
//!
//! 1. Deposit particle masses `m_j` onto the mesh via CIC (`m_g`).
//! 2. Forward 3D FFT (`rustfft`) → `M̂[h]` (setting `ψ̂[0] = 0` enforces exact
//!    Jeans-swindle background subtraction).
//! 3. Multiply by the periodic Green's function
//!    `Ĝ(h) = -(1 / (π |h|²)) · D_CIC(h) · exp(-(2π |h| r_s / N_g)²)`,
//!    where `D_CIC(h) = Π_a sinc(π h_a / N_g)⁻⁴` (when CIC deconvolution is
//!    enabled) compensates both deposition and interpolation smoothing, and
//!    `r_s` is the optional Gaussian smoothing radius in grid cells.
//! 4. Differentiate `-∇_u ψ` via either Nyquist-zeroed spectral `-(2π i h_a)`
//!    or 4th-order central finite differences (1 inverse FFT instead of 4),
//!    then interpolate `g_com` and `φ_com` back to particles via the same CIC
//!    kernel.
//!
//! Because identical CIC weights are used for deposition and interpolation and
//! both gradient operators are strictly antisymmetric, single-particle
//! self-force vanishes and net momentum `Σ m_i g_i` vanishes to floating-point
//! roundoff (`~1e-15`).
//!
//! **Resolution caveat:** Pure PM does not resolve pairwise forces below the
//! grid spacing `h = L / N_g` (effective softening `~1.5–2 h`) and does not
//! track `min_pair_distance` or `min_separation_below_softening`. Use
//! [`crate::PppmPeriodicSolver`] (or [`crate::EwaldPeriodicSolver`] for small
//! `N`) when sub-grid force accuracy or close-pair detection is required.

use std::{
    cell::{Cell, RefCell},
    f64::consts::{FRAC_1_PI, PI, TAU},
    time::Instant,
};

use rustfft::num_complex::Complex;

use crate::{
    ComovingState, ForceEvalReport, GravityError, PeriodicGravitySolver,
    fft3d::{Fft3dPlan, Fft3dScratch, MAX_FFT_GRID_N},
};

/// Minimum even mesh size for 4th-order finite-difference PM.
pub const MIN_PM_GRID_N: usize = 8;

/// Mesh mass-assignment and force-interpolation kernel (with matching
/// `sinc^{-2p}` deconvolution when enabled).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum PmAssignment {
    /// Cloud-in-Cell (`p = 2`, 2³ = 8 nodes, linear B-spline; `sinc⁻⁴`).
    #[default]
    Cic,
    /// Triangular-Shaped Cloud (`p = 3`, 3³ = 27 nodes, quadratic B-spline;
    /// `sinc⁻⁶`). Suppresses mesh-aliasing error by ~30–55× compared to CIC
    /// at the same grid size (used by [`crate::PppmPeriodicSolver`]).
    Tsc,
}

/// Discrete gradient operator used by [`PmPeriodicSolver`] and
/// [`crate::PppmPeriodicSolver`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum PmGradient {
    /// Spectral differentiation `ĝ_a(h) = -(2π i h_a) ψ̂(h)` with Nyquist
    /// (`q_a = N_g / 2`) zeroed for exact Hermitian / real-space antisymmetry.
    /// Zero differentiation truncation error; performs 4 inverse 3D FFTs
    /// (`gx`, `gy`, `gz`, `φ`).
    #[default]
    Spectral,
    /// 4th-order central finite difference on the real-space potential grid
    /// `g_x = (ψ_{i+2} - 8 ψ_{i+1} + 8 ψ_{i-1} - ψ_{i-2}) / (12 h)`.
    /// Performs only 1 inverse 3D FFT (`φ`); introduces `O((k h)⁴ / 30)`
    /// dispersion error near the Nyquist mode (standard in GADGET-2).
    FourthOrderFd,
}

/// Validated configuration parameters for [`PmPeriodicSolver`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PmParams {
    /// Mesh cells per side (`N_g`, even, `8..=MAX_FFT_GRID_N`).
    n_grid: usize,
    /// Potential-gradient operator.
    gradient: PmGradient,
    /// Optional Gaussian smoothing length in grid cells (`r_s / h >= 0.0`),
    /// multiplying `Ĝ(h)` by `exp(-(2π |h| smoothing_cells / N_g)²)`.
    smoothing_cells: f64,
    /// If `true`, multiply `Ĝ(h)` by `Π_a sinc(π h_a / N_g)⁻⁴` to compensate
    /// CIC deposition and interpolation smoothing.
    deconvolve_cic: bool,
}

impl PmParams {
    /// Validates and constructs [`PmParams`].
    pub fn new(
        n_grid: usize,
        gradient: PmGradient,
        smoothing_cells: f64,
        deconvolve_cic: bool,
    ) -> Result<Self, GravityError> {
        if !(MIN_PM_GRID_N..=MAX_FFT_GRID_N).contains(&n_grid) || n_grid % 2 != 0 {
            return Err(GravityError::InvalidMeshParams(format!(
                "PM n_grid must be an even integer in {MIN_PM_GRID_N}..={MAX_FFT_GRID_N}, got {n_grid}"
            )));
        }
        if !smoothing_cells.is_finite() || !(0.0..=16.0).contains(&smoothing_cells) {
            return Err(GravityError::InvalidMeshParams(format!(
                "PM smoothing_cells must be finite and in [0.0, 16.0], got {smoothing_cells}"
            )));
        }
        Ok(Self {
            n_grid,
            gradient,
            smoothing_cells,
            deconvolve_cic,
        })
    }

    /// Standard pure-PM defaults: `n_grid` mesh, 4th-order finite-difference
    /// gradient, no extra Gaussian smoothing, CIC deconvolution disabled
    /// (avoids amplifying unsmoothed Nyquist aliasing).
    pub fn standard(n_grid: usize) -> Result<Self, GravityError> {
        Self::new(n_grid, PmGradient::FourthOrderFd, 0.0, false)
    }

    /// Mesh cells per side `N_g`.
    #[inline]
    #[must_use]
    pub fn n_grid(&self) -> usize {
        self.n_grid
    }

    /// Selected gradient operator.
    #[inline]
    #[must_use]
    pub fn gradient(&self) -> PmGradient {
        self.gradient
    }

    /// Gaussian smoothing radius in grid cells (`0.0` disables smoothing).
    #[inline]
    #[must_use]
    pub fn smoothing_cells(&self) -> f64 {
        self.smoothing_cells
    }

    /// Whether `sinc⁻⁴` CIC deconvolution is applied.
    #[inline]
    #[must_use]
    pub fn deconvolve_cic(&self) -> bool {
        self.deconvolve_cic
    }
}

#[derive(Debug)]
struct PmScratch {
    fft: Fft3dScratch,
    grid: Vec<Complex<f64>>,
    phi_k: Vec<Complex<f64>>,
    phi_real: Vec<f64>,
}

#[derive(Debug, Default)]
struct PmCoordinateScratch {
    ux: Vec<f64>,
    uy: Vec<f64>,
    uz: Vec<f64>,
}

/// Deterministic 3D FFT Cloud-in-Cell Particle-Mesh solver for periodic cubic
/// comoving domains (`O(N + N_g³ log N_g)`).
#[derive(Debug)]
pub struct PmPeriodicSolver {
    params: PmParams,
    assignment: PmAssignment,
    plan: Fft3dPlan,
    /// Precomputed 1D signed wave indices `h_q`.
    wave_h: Vec<f64>,
    /// Precomputed 1D Nyquist-zeroed spectral derivative factor `2π h_q`.
    deriv_factor: Vec<f64>,
    /// Precomputed 1D Green's modifier `sinc(π h_q / N_g)^{-2p}` (or `1.0`).
    deconv_1d: Vec<f64>,
    /// Precomputed Gaussian factor `exp(-(2π h_q r_s / N_g)²)`.
    gauss_1d: Vec<f64>,
    scratch: RefCell<PmScratch>,
    /// Reused normalized particle coordinate buffers for repeated force calls.
    coordinate_scratch: RefCell<PmCoordinateScratch>,
    /// Phase wall-time accumulator (Performance Addendum P2; never affects
    /// any floating-point value).
    timings: Cell<crate::timings::PhaseTimers>,
}

impl PmPeriodicSolver {
    /// Builds a new CIC PM solver and pre-allocates its FFT plan and reusable
    /// scratch buffers.
    pub fn new(params: PmParams) -> Result<Self, GravityError> {
        Self::new_with_assignment(params, PmAssignment::Cic)
    }

    /// Builds a new PM solver with an explicit [`PmAssignment`] kernel
    /// (`Cic` or `Tsc`), pre-allocating its FFT plan and reusable scratch buffers.
    pub fn new_with_assignment(
        params: PmParams,
        assignment: PmAssignment,
    ) -> Result<Self, GravityError> {
        let n = params.n_grid;
        let plan = Fft3dPlan::new(n)?;
        let n_f = n as f64;
        let half = n / 2;
        let deconv_exp = match assignment {
            PmAssignment::Cic => -4,
            PmAssignment::Tsc => -6,
        };

        let mut wave_h = Vec::with_capacity(n);
        let mut deriv_factor = Vec::with_capacity(n);
        let mut deconv_1d = Vec::with_capacity(n);
        let mut gauss_1d = Vec::with_capacity(n);

        for q in 0..n {
            let h = Fft3dPlan::signed_wave_index(q, n) as f64;
            wave_h.push(h);
            // Zero Nyquist bin so spectral differentiation stays strictly real
            // and antisymmetric (exact momentum conservation & zero self-force).
            deriv_factor.push(if q == half { 0.0 } else { TAU * h });

            let dec = if params.deconvolve_cic && q != 0 {
                let t = PI * h / n_f;
                let sinc = t.sin() / t;
                sinc.powi(deconv_exp)
            } else {
                1.0
            };
            deconv_1d.push(dec);

            let g = if params.smoothing_cells > 0.0 && q != 0 {
                let kr = TAU * h * (params.smoothing_cells / n_f);
                (-kr * kr).exp()
            } else {
                1.0
            };
            gauss_1d.push(g);
        }

        let n3 = plan.total_cells();
        let (phi_k, phi_real) = match params.gradient {
            PmGradient::Spectral => (vec![Complex::new(0.0, 0.0); n3], Vec::new()),
            PmGradient::FourthOrderFd => (Vec::new(), vec![0.0; n3]),
        };

        let scratch = PmScratch {
            fft: plan.make_scratch(),
            grid: vec![Complex::new(0.0, 0.0); n3],
            phi_k,
            phi_real,
        };

        Ok(Self {
            params,
            assignment,
            plan,
            wave_h,
            deriv_factor,
            deconv_1d,
            gauss_1d,
            scratch: RefCell::new(scratch),
            coordinate_scratch: RefCell::new(PmCoordinateScratch::default()),
            timings: Cell::new(crate::timings::PhaseTimers::default()),
        })
    }

    /// Books one phase wall time into the accumulator (P2 instrumentation).
    #[inline]
    pub(crate) fn record_phase(
        &self,
        started: Instant,
        phase: fn(&mut crate::timings::PhaseTimers) -> &mut std::time::Duration,
    ) {
        let dt = started.elapsed();
        let mut tm = self.timings.get();
        *phase(&mut tm) += dt;
        self.timings.set(tm);
    }

    /// Returns the accumulated phase timings without resetting them.
    #[must_use]
    pub fn timings(&self) -> crate::timings::PhaseTimers {
        self.timings.get()
    }

    /// Returns the accumulated phase timings and resets the accumulator.
    pub fn take_timings(&self) -> crate::timings::PhaseTimers {
        let tm = self.timings.get();
        self.timings.set(crate::timings::PhaseTimers::default());
        tm
    }

    /// Returns the configured mesh assignment kernel.
    #[inline]
    #[must_use]
    pub fn assignment(&self) -> PmAssignment {
        self.assignment
    }

    /// Returns the validated solver parameters.
    #[inline]
    #[must_use]
    pub fn params(&self) -> PmParams {
        self.params
    }

    /// Evaluates unit-box (`L = 1`, `G = 1`) PM accelerations and potentials
    /// directly into `gx`, `gy`, `gz`, `phi` (overwriting them) from
    /// fractional particle positions `ux, uy, uz ∈ [0, 1)` and `mass`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn evaluate_unit_box(
        &self,
        ux: &[f64],
        uy: &[f64],
        uz: &[f64],
        mass: &[f64],
        gx: &mut [f64],
        gy: &mut [f64],
        gz: &mut [f64],
        phi: &mut [f64],
    ) -> Result<(), GravityError> {
        let p_count = mass.len();
        let n = self.params.n_grid;
        let n2 = n * n;
        let n_f = n as f64;

        let mut sc = self.scratch.borrow_mut();
        sc.grid.fill(Complex::new(0.0, 0.0));

        // 1. Mass assignment in canonical particle order.
        let t_phase = Instant::now();
        match self.assignment {
            PmAssignment::Cic => {
                deposit_mass::<2>(&mut sc.grid, n, n_f, ux, uy, uz, mass, cic_stencil);
            }
            PmAssignment::Tsc => {
                deposit_mass::<3>(&mut sc.grid, n, n_f, ux, uy, uz, mass, tsc_stencil);
            }
        }
        self.record_phase(t_phase, |t| &mut t.mass_deposit);

        // 2. Forward 3D FFT -> M̂[h].
        let t_phase = Instant::now();
        let PmScratch {
            fft,
            grid,
            phi_k,
            phi_real,
        } = &mut *sc;
        self.plan.forward(grid, fft);
        self.record_phase(t_phase, |t| &mut t.fft_forward);

        // 3. Apply Green's function ψ̂[h] = -(1 / (π |h|²)) * D_CIC * G_smooth * M̂[h].
        //    (Unnormalized inverse FFT then yields exact unit-box ψ[g].)
        let t_phase = Instant::now();
        let pref = -FRAC_1_PI;
        grid[0] = Complex::new(0.0, 0.0);
        for qx in 0..n {
            let hx2 = self.wave_h[qx] * self.wave_h[qx];
            let mx = pref * self.deconv_1d[qx] * self.gauss_1d[qx];
            let bx = qx * n2;
            for qy in 0..n {
                let hxy2 = hx2 + self.wave_h[qy] * self.wave_h[qy];
                let mxy = mx * self.deconv_1d[qy] * self.gauss_1d[qy];
                let bxy = bx + qy * n;
                let z_start = usize::from(qx == 0 && qy == 0);
                for qz in z_start..n {
                    let h2 = hxy2 + self.wave_h[qz] * self.wave_h[qz];
                    let g_hat = (mxy * self.deconv_1d[qz] * self.gauss_1d[qz]) / h2;
                    let idx = bxy + qz;
                    grid[idx] *= g_hat;
                }
            }
        }

        self.record_phase(t_phase, |t| &mut t.green_kernel);

        // 4. Differentiate & interpolate back to particles.
        let t_phase = Instant::now();
        match self.params.gradient {
            PmGradient::Spectral => {
                phi_k.copy_from_slice(grid);

                // Potential φ.
                self.plan.inverse(grid, fft);
                self.interpolate_complex_re(grid, n, n_f, ux, uy, uz, phi);

                // g_x = -∂ψ/∂x  -> -(2π i h_x) (re + i im) = (2π h_x) im - i (2π h_x) re.
                for qx in 0..n {
                    let fac = self.deriv_factor[qx];
                    let bx = qx * n2;
                    for off in 0..n2 {
                        let c = phi_k[bx + off];
                        grid[bx + off] = Complex::new(fac * c.im, -fac * c.re);
                    }
                }
                self.plan.inverse(grid, fft);
                self.interpolate_complex_re(grid, n, n_f, ux, uy, uz, gx);

                // g_y = -∂ψ/∂y.
                for qx in 0..n {
                    let bx = qx * n2;
                    for qy in 0..n {
                        let fac = self.deriv_factor[qy];
                        let bxy = bx + qy * n;
                        for qz in 0..n {
                            let c = phi_k[bxy + qz];
                            grid[bxy + qz] = Complex::new(fac * c.im, -fac * c.re);
                        }
                    }
                }
                self.plan.inverse(grid, fft);
                self.interpolate_complex_re(grid, n, n_f, ux, uy, uz, gy);

                // g_z = -∂ψ/∂z.
                for qxy in 0..n2 {
                    let bxy = qxy * n;
                    for qz in 0..n {
                        let fac = self.deriv_factor[qz];
                        let c = phi_k[bxy + qz];
                        grid[bxy + qz] = Complex::new(fac * c.im, -fac * c.re);
                    }
                }
                self.plan.inverse(grid, fft);
                self.interpolate_complex_re(grid, n, n_f, ux, uy, uz, gz);
            }
            PmGradient::FourthOrderFd => {
                self.plan.inverse(grid, fft);
                for (dst, src) in phi_real.iter_mut().zip(grid.iter()) {
                    *dst = src.re;
                }
                match self.assignment {
                    PmAssignment::Cic => {
                        interp_fd4::<2>(phi_real, n, n_f, ux, uy, uz, gx, gy, gz, phi, cic_stencil);
                    }
                    PmAssignment::Tsc => {
                        interp_fd4::<3>(phi_real, n, n_f, ux, uy, uz, gx, gy, gz, phi, tsc_stencil);
                    }
                }
            }
        }

        self.record_phase(t_phase, |t| &mut t.force_interp);

        // Verify finiteness on outputs? Done by caller after scaling to code units.
        let _ = p_count;
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn interpolate_complex_re(
        &self,
        grid: &[Complex<f64>],
        n: usize,
        n_f: f64,
        ux: &[f64],
        uy: &[f64],
        uz: &[f64],
        out: &mut [f64],
    ) {
        match self.assignment {
            PmAssignment::Cic => interp_complex_re::<2>(grid, n, n_f, ux, uy, uz, out, cic_stencil),
            PmAssignment::Tsc => interp_complex_re::<3>(grid, n, n_f, ux, uy, uz, out, tsc_stencil),
        }
    }

    /// Evaluates periodic comoving accelerations `g_com = -∇_x φ_com` and
    /// specific potentials `φ_com` in `state`'s code units.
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

        let box_l = state.box_size();
        let inv_l = box_l.recip();
        let g_code = state.units().g_code();
        let g_over_l = g_code * inv_l;
        let g_over_l2 = g_over_l * inv_l;
        if !inv_l.is_finite() || !g_over_l.is_finite() || !g_over_l2.is_finite() {
            return Err(GravityError::Overflow {
                context: "PM G/L scaling",
            });
        }

        let mut coords = self.coordinate_scratch.borrow_mut();
        coords.ux.resize(n, 0.0);
        coords.uy.resize(n, 0.0);
        coords.uz.resize(n, 0.0);
        let mut total_mass = 0.0_f64;
        for i in 0..n {
            coords.ux[i] = clamp_unit(state.x[i] * inv_l);
            coords.uy[i] = clamp_unit(state.y[i] * inv_l);
            coords.uz[i] = clamp_unit(state.z[i] * inv_l);
            total_mass += state.mass[i];
        }
        if !total_mass.is_finite() {
            return Err(GravityError::Overflow {
                context: "PM total mass",
            });
        }

        if total_mass > 0.0 {
            self.evaluate_unit_box(
                &coords.ux,
                &coords.uy,
                &coords.uz,
                &state.mass,
                &mut state.gx,
                &mut state.gy,
                &mut state.gz,
                &mut state.phi,
            )?;
        }

        let mut max_g2 = 0.0_f64;
        for i in 0..n {
            let ax = state.gx[i] * g_over_l2;
            let ay = state.gy[i] * g_over_l2;
            let az = state.gz[i] * g_over_l2;
            let pi = state.phi[i] * g_over_l;
            if !ax.is_finite() || !ay.is_finite() || !az.is_finite() || !pi.is_finite() {
                return Err(GravityError::Overflow {
                    context: "PM accumulated acceleration or potential",
                });
            }
            state.gx[i] = ax;
            state.gy[i] = ay;
            state.gz[i] = az;
            state.phi[i] = pi;
            let a2 = ax * ax + ay * ay + az * az;
            if a2 > max_g2 {
                max_g2 = a2;
            }
        }

        state.accelerations_valid = true;
        let max_acceleration = if max_g2.is_finite() {
            Some(max_g2.sqrt())
        } else {
            let mut m = 0.0_f64;
            for i in 0..n {
                m = m.max(state.gx[i].hypot(state.gy[i]).hypot(state.gz[i]));
            }
            Some(m)
        };

        Ok(ForceEvalReport {
            pair_count: 0,
            min_pair_distance: None,
            max_acceleration,
            min_separation_below_softening: false,
        })
    }
}

impl PeriodicGravitySolver for PmPeriodicSolver {
    fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        Self::evaluate(self, state)
    }
}

#[inline]
pub(crate) fn clamp_unit(u: f64) -> f64 {
    if u >= 1.0 || u <= 0.0 { 0.0 } else { u }
}

#[inline]
fn cic_stencil(u: f64, n: usize, n_f: f64) -> ([usize; 2], [f64; 2]) {
    let s = u * n_f;
    let mut i0 = s.floor() as usize;
    let mut f = s - (i0 as f64);
    if i0 >= n {
        i0 = 0;
        f = 0.0;
    } else if f >= 1.0 {
        i0 = if i0 + 1 == n { 0 } else { i0 + 1 };
        f = 0.0;
    } else if f < 0.0 {
        f = 0.0;
    }
    let i1 = if i0 + 1 == n { 0 } else { i0 + 1 };
    ([i0, i1], [1.0 - f, f])
}

#[inline]
fn tsc_stencil(u: f64, n: usize, n_f: f64) -> ([usize; 3], [f64; 3]) {
    let s = u * n_f;
    let center_f = (s + 0.5).floor();
    let mut i0 = (center_f as isize).rem_euclid(n as isize) as usize;
    let mut d = s - center_f;
    if d < -0.5 {
        d += 1.0;
        i0 = if i0 == 0 { n - 1 } else { i0 - 1 };
    } else if d > 0.5 {
        d -= 1.0;
        i0 = if i0 + 1 == n { 0 } else { i0 + 1 };
    }
    let im1 = if i0 == 0 { n - 1 } else { i0 - 1 };
    let ip1 = if i0 + 1 == n { 0 } else { i0 + 1 };
    let wm1 = 0.5 * (0.5 - d) * (0.5 - d);
    let w0 = 0.75 - d * d;
    let wp1 = 0.5 * (0.5 + d) * (0.5 + d);
    ([im1, i0, ip1], [wm1, w0, wp1])
}

type StencilFn<const K: usize> = fn(f64, usize, f64) -> ([usize; K], [f64; K]);

#[allow(clippy::too_many_arguments)]
fn deposit_mass<const K: usize>(
    grid: &mut [Complex<f64>],
    n: usize,
    n_f: f64,
    ux: &[f64],
    uy: &[f64],
    uz: &[f64],
    mass: &[f64],
    stencil: StencilFn<K>,
) {
    let n2 = n * n;
    for i in 0..mass.len() {
        let m = mass[i];
        if m == 0.0 {
            continue;
        }
        let (xs, wxs) = stencil(ux[i], n, n_f);
        let (ys, wys) = stencil(uy[i], n, n_f);
        let (zs, wzs) = stencil(uz[i], n, n_f);
        for a in 0..K {
            let bx = xs[a] * n2;
            let mx = m * wxs[a];
            for b in 0..K {
                let bxy = bx + ys[b] * n;
                let mxy = mx * wys[b];
                for c in 0..K {
                    grid[bxy + zs[c]].re += mxy * wzs[c];
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn interp_complex_re<const K: usize>(
    grid: &[Complex<f64>],
    n: usize,
    n_f: f64,
    ux: &[f64],
    uy: &[f64],
    uz: &[f64],
    out: &mut [f64],
    stencil: StencilFn<K>,
) {
    let n2 = n * n;
    for i in 0..ux.len() {
        let (xs, wxs) = stencil(ux[i], n, n_f);
        let (ys, wys) = stencil(uy[i], n, n_f);
        let (zs, wzs) = stencil(uz[i], n, n_f);
        let mut acc = 0.0_f64;
        for a in 0..K {
            let bx = xs[a] * n2;
            let wx = wxs[a];
            for b in 0..K {
                let bxy = bx + ys[b] * n;
                let wxy = wx * wys[b];
                for c in 0..K {
                    acc += wxy * wzs[c] * grid[bxy + zs[c]].re;
                }
            }
        }
        out[i] = acc;
    }
}

#[allow(clippy::too_many_arguments)]
fn interp_fd4<const K: usize>(
    phi_real: &[f64],
    n: usize,
    n_f: f64,
    ux: &[f64],
    uy: &[f64],
    uz: &[f64],
    gx: &mut [f64],
    gy: &mut [f64],
    gz: &mut [f64],
    phi: &mut [f64],
    stencil: StencilFn<K>,
) {
    let n2 = n * n;
    let fd_scale = n_f / 12.0;
    for i in 0..ux.len() {
        let (xs, wxs) = stencil(ux[i], n, n_f);
        let (ys, wys) = stencil(uy[i], n, n_f);
        let (zs, wzs) = stencil(uz[i], n, n_f);
        let mut acc_x = 0.0_f64;
        let mut acc_y = 0.0_f64;
        let mut acc_z = 0.0_f64;
        let mut acc_p = 0.0_f64;
        for a in 0..K {
            let cx = xs[a];
            let xm2 = wrap_dec(cx, 2, n) * n2;
            let xm1 = wrap_dec(cx, 1, n) * n2;
            let x0 = cx * n2;
            let xp1 = wrap_inc(cx, 1, n) * n2;
            let xp2 = wrap_inc(cx, 2, n) * n2;
            for b in 0..K {
                let cy = ys[b];
                let ym2 = wrap_dec(cy, 2, n) * n;
                let ym1 = wrap_dec(cy, 1, n) * n;
                let y0 = cy * n;
                let yp1 = wrap_inc(cy, 1, n) * n;
                let yp2 = wrap_inc(cy, 2, n) * n;
                let wxy = wxs[a] * wys[b];
                for c in 0..K {
                    let cz = zs[c];
                    let zm2 = wrap_dec(cz, 2, n);
                    let zm1 = wrap_dec(cz, 1, n);
                    let zp1 = wrap_inc(cz, 1, n);
                    let zp2 = wrap_inc(cz, 2, n);
                    let w = wxy * wzs[c];
                    let p0 = phi_real[x0 + y0 + cz];
                    let gx_c = (phi_real[xp2 + y0 + cz] - 8.0 * phi_real[xp1 + y0 + cz]
                        + 8.0 * phi_real[xm1 + y0 + cz]
                        - phi_real[xm2 + y0 + cz])
                        * fd_scale;
                    let gy_c = (phi_real[x0 + yp2 + cz] - 8.0 * phi_real[x0 + yp1 + cz]
                        + 8.0 * phi_real[x0 + ym1 + cz]
                        - phi_real[x0 + ym2 + cz])
                        * fd_scale;
                    let gz_c = (phi_real[x0 + y0 + zp2] - 8.0 * phi_real[x0 + y0 + zp1]
                        + 8.0 * phi_real[x0 + y0 + zm1]
                        - phi_real[x0 + y0 + zm2])
                        * fd_scale;
                    acc_p += w * p0;
                    acc_x += w * gx_c;
                    acc_y += w * gy_c;
                    acc_z += w * gz_c;
                }
            }
        }
        phi[i] = acc_p;
        gx[i] = acc_x;
        gy[i] = acc_y;
        gz[i] = acc_z;
    }
}

#[inline]
fn wrap_inc(i: usize, d: usize, n: usize) -> usize {
    let s = i + d;
    if s >= n { s - n } else { s }
}

#[inline]
fn wrap_dec(i: usize, d: usize, n: usize) -> usize {
    if i >= d { i - d } else { i + n - d }
}

#[cfg(test)]
mod tests {
    use cosmogenesis_core::{MatterKind, ParticleId, ScaleFactor, StepCount};

    use super::*;
    use crate::CodeUnits;

    #[test]
    fn pm_single_particle_has_zero_self_force_and_pair_conserves_momentum() {
        let units = CodeUnits::with_unit_g(1.0, 1.0).unwrap();
        for assignment in [PmAssignment::Cic, PmAssignment::Tsc] {
            for grad in [PmGradient::Spectral, PmGradient::FourthOrderFd] {
                let solver = PmPeriodicSolver::new_with_assignment(
                    PmParams::new(16, grad, 1.25, true).unwrap(),
                    assignment,
                )
                .unwrap();

                // Off-grid single particle.
                let mut st1 = ComovingState::from_code_units(
                    units,
                    1.0,
                    ScaleFactor::PRESENT,
                    StepCount::new(0),
                    vec![ParticleId::new(0)],
                    vec![MatterKind::CombinedMatter],
                    vec![1.0],
                    &[[0.23, 0.71, 0.44]],
                    &[[0.0; 3]],
                )
                .unwrap();
                solver.evaluate(&mut st1).unwrap();
                let g0 = st1.comoving_acceleration(0).unwrap();
                let norm = (g0[0] * g0[0] + g0[1] * g0[1] + g0[2] * g0[2]).sqrt();
                assert!(norm < 1.0e-13, "grad={grad:?} self-force={norm}");

                // Asymmetric 3-body system: net momentum rate Σ m_i g_i == 0.
                let masses = vec![0.3, 1.7, 0.5];
                let mut st3 = ComovingState::from_code_units(
                    units,
                    2.5,
                    ScaleFactor::PRESENT,
                    StepCount::new(0),
                    vec![ParticleId::new(0), ParticleId::new(1), ParticleId::new(2)],
                    vec![MatterKind::CombinedMatter; 3],
                    masses.clone(),
                    &[[0.12, 0.34, 0.56], [1.91, 0.08, 2.22], [1.05, 1.44, 0.89]],
                    &[[0.0; 3]; 3],
                )
                .unwrap();
                solver.evaluate(&mut st3).unwrap();
                let mut net = [0.0; 3];
                for (i, &m) in masses.iter().enumerate() {
                    let g = st3.comoving_acceleration(i).unwrap();
                    for k in 0..3 {
                        net[k] += m * g[k];
                    }
                }
                let net_norm = (net[0] * net[0] + net[1] * net[1] + net[2] * net[2]).sqrt();
                assert!(
                    net_norm < 1.0e-13,
                    "assignment={assignment:?} grad={grad:?} net_force={net_norm}"
                );
            }
        }
    }
}
