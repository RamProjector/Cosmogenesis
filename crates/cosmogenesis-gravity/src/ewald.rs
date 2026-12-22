//! Ewald-periodic direct gravitational summation with neutralizing background
//! subtraction (Jeans swindle) and Plummer softening.
//!
//! References:
//! - Hernquist, L., Bouchet, F. R., & Suto, Y. (1991), *ApJS* **75**, 231–240.
//! - Springel, V. (2005), *MNRAS* **364**, 1105–1134 (GADGET-2 Ewald splitting).
//!
//! # Dimensionless Unit-Box Formulation (`L = 1`)
//!
//! For fractional coordinates `u = x / L ∈ [0, 1)³` and minimum-image
//! displacement `d = wrap_{[-0.5, 0.5)}(u_j - u_i)`, the periodic Green's
//! function solving `∇_u² ψ(d) = 4 π [δ_per³(d) - 1]` with zero cell average is:
//!
//! ```text
//! ψ(d) = -Σ_{n} erfc(α |d + n|) / |d + n|
//!        - (1 / π) Σ_{h ≠ 0} [exp(-π² h² / α²) / h²] cos(2 π h · d)
//!        + π / α²
//! ```
//!
//! and the dimensionless acceleration kernel `f(d) = +∇_d ψ(d)` is:
//!
//! ```text
//! f(d) =  Σ_{n} (s / s³) [erfc(α s) + (2 α s / √π) exp(-α² s²)],   s = d + n
//!       + 2 Σ_{h ≠ 0} [exp(-π² h² / α²) / h²] sin(2 π h · d) h
//! ```
//!
//! # Ewald-Screened Plummer Softening
//!
//! For Plummer softening `ε_u = ε / L ∈ [0, 0.5)`, replacing `|s|` by
//! `s_ε = √(s² + ε_u²)` in the real-space kernel gives
//!
//! ```text
//! ψ_real,ε(s) = -erfc(α s_ε) / s_ε
//! f_real,ε(s) = +s [erfc(α s_ε) + (2 α s_ε / √π) exp(-α² s_ε²)] / s_ε³
//! ```
//!
//! applied uniformly to `n = 0` and all `n ≠ 0` within `r_cut`. This preserves:
//! - Exact unsoftened Ewald when `ε = 0` (strictly `α`-independent).
//! - Exact `f_ε = +∇_d ψ_ε` (strictly Hamiltonian / conservative).
//! - Exact inversion symmetry `f_ε(-s) = -f_ε(s)` and `C^∞` smoothness across
//!   the minimum-image cube faces `|d_i| = 0.5` (up to cutoff `erfc(α r_cut)`),
//!   avoiding the face-tie asymmetry that occurs on even-`N` lattices (`|d_i| = 0.5`)
//!   if only `n = 0` is softened.
//! - Short-range Plummer behavior `ψ_real,ε(s) ≈ -1/√(s² + ε_u²) + 2α/√π` for
//!   `s, ε_u ≪ 1/α`. Note that for `ε_u > 0`, the real-space screening introduces
//!   an `O(α³ ε_u²)` dependence of the softened kernel on `α`; keep `ε_u ≪ 1/α`
//!   and hold `EwaldParams` fixed across a simulation and its checkpoints.
//!
//! # Factored Reciprocal-Space Evaluation (`O(N · N_k)`)
//!
//! The reciprocal-space sum is evaluated algebraically without approximation
//! via half-space structure factors `C_h = Σ_j m_j cos(2 π h · u_j)` and
//! `S_h = Σ_j m_j sin(2 π h · u_j)` in `O(N · N_k)` rather than `O(N² · N_k)`.
//! Including the `j = i` self-interaction term alongside `(π / α²) M_tot` and
//! `m_i [2 α / √π - Σ_{n ≠ 0} erfc(α |n|) / |n|]` includes the exact constant
//! Wigner lattice self-potential (`≈ +2.83729747948062 G m_i / L`), making
//! `φ_com` and `U_com` strictly independent of the splitting parameter `α`.

use core::f64::consts::{FRAC_1_PI, FRAC_2_SQRT_PI, PI, TAU};

use crate::{
    ComovingState, ForceEvalReport, GravityError, PeriodicGravitySolver, PlummerSoftening,
};

/// Minimum allowed real-space cutoff in unit-box coordinates so the entire
/// minimum-image cube `[-0.5, 0.5]³` (`max |d| = √3 / 2 ≈ 0.866`) lies strictly
/// inside `r_cut`.
pub const MIN_EWALD_R_CUT: f64 = 0.9;

/// Configurable dimensionless Ewald splitting and cutoff parameters (in units
/// of the periodic box length `L = 1`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EwaldParams {
    /// Gaussian splitting parameter `α` (dimensionless, `0 < α <= 20`).
    /// Larger `α` shifts work from real space (`O(N²)`) into `k`-space (`O(N)`).
    alpha: f64,
    /// Real-space spherical cutoff `r_cut` (`|d + n| <= r_cut`, `0.9 <= r_cut <= 10`).
    r_cut: f64,
    /// Reciprocal-space spherical cutoff `k_cut` (`|h| <= k_cut`, `1 <= k_cut <= 32`).
    k_cut: f64,
}

impl EwaldParams {
    /// Constructs validated dimensionless Ewald parameters `(alpha, r_cut, k_cut)`.
    pub fn new(alpha: f64, r_cut: f64, k_cut: f64) -> Result<Self, GravityError> {
        if !alpha.is_finite() || alpha <= 0.0 || alpha > 20.0 {
            return Err(GravityError::InvalidEwaldParams(format!(
                "alpha must be in (0, 20], got {alpha}"
            )));
        }
        if !r_cut.is_finite() || !(MIN_EWALD_R_CUT..=10.0).contains(&r_cut) {
            return Err(GravityError::InvalidEwaldParams(format!(
                "r_cut must be in [{MIN_EWALD_R_CUT}, 10.0], got {r_cut}"
            )));
        }
        if !k_cut.is_finite() || !(1.0..=32.0).contains(&k_cut) {
            return Err(GravityError::InvalidEwaldParams(format!(
                "k_cut must be in [1.0, 32.0], got {k_cut}"
            )));
        }
        Ok(Self {
            alpha,
            r_cut,
            k_cut,
        })
    }

    /// Balanced production preset (`α = 3.2`, `r_cut = 1.45`, `k_cut = 5.5`):
    /// 26 real-space lattice shifts (nearest-shell `|n_i| <= 1`) and 369
    /// half-space `k`-modes, achieving relative Ewald force accuracy `~1e-10`.
    #[must_use]
    pub const fn standard() -> Self {
        Self {
            alpha: 3.2,
            r_cut: 1.45,
            k_cut: 5.5,
        }
    }

    /// High-precision preset (`α = 3.5`, `r_cut = 1.85`, `k_cut = 7.0`):
    /// achieves near-IEEE-754-`f64` accuracy (`~1e-15`) for validation and
    /// `α`-invariance benchmarks.
    #[must_use]
    pub const fn high_precision() -> Self {
        Self {
            alpha: 3.5,
            r_cut: 1.85,
            k_cut: 7.0,
        }
    }

    /// Splitting parameter `α`.
    #[inline]
    #[must_use]
    pub const fn alpha(&self) -> f64 {
        self.alpha
    }

    /// Real-space cutoff `r_cut` (in units of `L`).
    #[inline]
    #[must_use]
    pub const fn r_cut(&self) -> f64 {
        self.r_cut
    }

    /// Reciprocal-space integer-wavevector cutoff `k_cut` (`|h| <= k_cut`).
    #[inline]
    #[must_use]
    pub const fn k_cut(&self) -> f64 {
        self.k_cut
    }
}

#[derive(Debug, Clone, Copy)]
struct ReciprocalMode {
    hx: f64,
    hy: f64,
    hz: f64,
    /// `exp(-π² h² / α²) / h²`.
    weight: f64,
}

/// Deterministic Ewald-periodic direct gravitational solver for cubic periodic
/// comoving boxes.
#[derive(Debug, Clone)]
pub struct EwaldPeriodicSolver {
    softening: PlummerSoftening,
    params: EwaldParams,
    real_shifts: Vec<[f64; 3]>,
    k_modes: Vec<ReciprocalMode>,
    /// Real-space self-potential constant `2 α / √π - Σ_{n ≠ 0, |n| <= r_cut} erfc(α |n|) / |n|`.
    self_real_const: f64,
    /// Full dimensionless Wigner lattice self-potential `lim_{d→0} [ψ(d) + 1/d]`.
    psi_self_unit: f64,
    /// Phase wall-time accumulator (P2 instrumentation; never affects any
    /// floating-point value).
    timings: std::cell::Cell<crate::timings::PhaseTimers>,
}

/// Wraps a fractional coordinate difference into `[-0.5, 0.5)`.
#[inline]
fn minimum_image_unit(diff: f64) -> f64 {
    let mut w = diff - diff.floor(); // [0, 1) (guard rounding to 1.0)
    if w >= 1.0 {
        w = 0.0;
    }
    if w >= 0.5 { w - 1.0 } else { w }
}

/// Evaluates the Ewald-screened Plummer real-space kernel `(erfc(α s_ε)/s_ε,
/// [erfc(α s_ε) + (2 α s_ε / √π) exp(-α² s_ε²)] / s_ε³)` for `s2_eps > 0`.
#[inline]
pub(crate) fn ewald_real_kernel(s2_eps: f64, alpha: f64) -> (f64, f64) {
    let s_e = s2_eps.sqrt();
    let y = alpha * s_e;
    let erfc_y = libm::erfc(y);
    let psi_mag = erfc_y / s_e;
    let f_fac = (erfc_y + FRAC_2_SQRT_PI * y * (-y * y).exp()) / (s2_eps * s_e);
    (psi_mag, f_fac)
}

impl EwaldPeriodicSolver {
    /// Constructs a new Ewald-periodic solver and precomputes canonical
    /// real-space lattice shifts and half-space reciprocal-space modes.
    #[must_use]
    pub fn new(softening: PlummerSoftening, params: EwaldParams) -> Self {
        let alpha = params.alpha;
        let rc = params.r_cut;
        let rc2 = rc * rc;
        let n_max = (rc + 0.5).ceil() as i32;

        let mut real_shifts = Vec::new();
        let mut self_real_const = FRAC_2_SQRT_PI * alpha;

        for nx in -n_max..=n_max {
            let min_dx = ((nx.abs() as f64) - 0.5).max(0.0);
            for ny in -n_max..=n_max {
                let min_dy = ((ny.abs() as f64) - 0.5).max(0.0);
                for nz in -n_max..=n_max {
                    if nx == 0 && ny == 0 && nz == 0 {
                        continue;
                    }
                    let min_dz = ((nz.abs() as f64) - 0.5).max(0.0);
                    if min_dx * min_dx + min_dy * min_dy + min_dz * min_dz <= rc2 + 1.0e-12 {
                        let fx = nx as f64;
                        let fy = ny as f64;
                        let fz = nz as f64;
                        real_shifts.push([fx, fy, fz]);
                        let n2 = fx * fx + fy * fy + fz * fz;
                        if n2 <= rc2 {
                            let n_mag = n2.sqrt();
                            self_real_const -= libm::erfc(alpha * n_mag) / n_mag;
                        }
                    }
                }
            }
        }

        let kc = params.k_cut;
        let kc2 = kc * kc;
        let k_max = kc.ceil() as i32;
        let pref = -(PI * PI) / (alpha * alpha);
        let mut k_modes = Vec::new();
        let mut sum_w = 0.0_f64;

        for hx in 0..=k_max {
            for hy in -k_max..=k_max {
                for hz in -k_max..=k_max {
                    // Half-space canonical representative: first non-zero component > 0.
                    let in_half = hx > 0 || (hx == 0 && hy > 0) || (hx == 0 && hy == 0 && hz > 0);
                    if !in_half {
                        continue;
                    }
                    let hxf = hx as f64;
                    let hyf = hy as f64;
                    let hzf = hz as f64;
                    let h2 = hxf * hxf + hyf * hyf + hzf * hzf;
                    if h2 <= kc2 {
                        let weight = (pref * h2).exp() / h2;
                        if weight > 0.0 {
                            sum_w += weight;
                            k_modes.push(ReciprocalMode {
                                hx: hxf,
                                hy: hyf,
                                hz: hzf,
                                weight,
                            });
                        }
                    }
                }
            }
        }

        let bg_const = PI / (alpha * alpha);
        let psi_self_unit = bg_const + self_real_const - 2.0 * FRAC_1_PI * sum_w;

        Self {
            softening,
            params,
            real_shifts,
            k_modes,
            self_real_const,
            psi_self_unit,
            timings: std::cell::Cell::new(crate::timings::PhaseTimers::default()),
        }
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

    /// Returns the configured Plummer softening (in code length units).
    #[inline]
    #[must_use]
    pub const fn softening(&self) -> PlummerSoftening {
        self.softening
    }

    /// Returns the configured dimensionless Ewald parameters.
    #[inline]
    #[must_use]
    pub const fn params(&self) -> EwaldParams {
        self.params
    }

    /// Number of precomputed non-zero real-space lattice shift vectors.
    #[inline]
    #[must_use]
    pub fn real_shift_count(&self) -> usize {
        self.real_shifts.len()
    }

    /// Number of precomputed half-space reciprocal wavevectors.
    #[inline]
    #[must_use]
    pub fn reciprocal_mode_count(&self) -> usize {
        self.k_modes.len()
    }

    /// Dimensionless Wigner lattice self-potential `lim_{d→0} [ψ(d) + 1/d]`
    /// (converges to `≈ +2.83729747948062` for high cutoffs).
    #[inline]
    #[must_use]
    pub const fn psi_self_unit(&self) -> f64 {
        self.psi_self_unit
    }

    /// Evaluates the dimensionless softened Ewald Green's function `ψ_ε(d)` and
    /// acceleration kernel `f_ε(d) = ∇_d ψ_ε(d)` for an arbitrary displacement
    /// `d` in unit-box coordinates (`L = 1`), wrapping `d` to `[-0.5, 0.5)³`.
    pub fn evaluate_unit_pair(
        &self,
        diff: [f64; 3],
        eps_unit: f64,
    ) -> Result<(f64, [f64; 3]), GravityError> {
        if !eps_unit.is_finite() || !(0.0..0.5).contains(&eps_unit) {
            return Err(GravityError::InvalidSoftening(format!(
                "unit-box softening must be in [0, 0.5), got {eps_unit}"
            )));
        }
        let dx = minimum_image_unit(diff[0]);
        let dy = minimum_image_unit(diff[1]);
        let dz = minimum_image_unit(diff[2]);
        let d2 = dx * dx + dy * dy + dz * dz;
        let d2_eps = d2 + eps_unit * eps_unit;
        if d2_eps == 0.0 {
            return Err(GravityError::InvalidSoftening(
                "evaluate_unit_pair requires d != 0 when eps_unit == 0".to_owned(),
            ));
        }

        let alpha = self.params.alpha;
        let rc2 = self.params.r_cut * self.params.r_cut;
        let eps_u2 = eps_unit * eps_unit;
        let (psi0, f0) = ewald_real_kernel(d2_eps, alpha);

        let mut psi = -psi0 + PI / (alpha * alpha);
        let mut fx = f0 * dx;
        let mut fy = f0 * dy;
        let mut fz = f0 * dz;

        for &[nx, ny, nz] in &self.real_shifts {
            let sx = dx + nx;
            let sy = dy + ny;
            let sz = dz + nz;
            let s2 = sx * sx + sy * sy + sz * sz;
            if s2 <= rc2 {
                let (pm, fac) = ewald_real_kernel(s2 + eps_u2, alpha);
                psi -= pm;
                fx += fac * sx;
                fy += fac * sy;
                fz += fac * sz;
            }
        }

        let phi_scale = -2.0 * FRAC_1_PI;
        for m in &self.k_modes {
            let theta = TAU * (m.hx * dx + m.hy * dy + m.hz * dz);
            let (s, c) = theta.sin_cos();
            psi += phi_scale * m.weight * c;
            let fw = 4.0 * m.weight * s;
            fx += fw * m.hx;
            fy += fw * m.hy;
            fz += fw * m.hz;
        }

        Ok((psi, [fx, fy, fz]))
    }

    /// Evaluates periodic comoving accelerations `g_com = -∇_x φ_com` and
    /// specific potentials `φ_com` for all particles in `state`.
    ///
    /// Rejects `softening >= 0.5 * box_size` and coincident pairs when `ε = 0`.
    pub fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        let t_grav = std::time::Instant::now();
        let r = self.evaluate_inner(state);
        let dt = t_grav.elapsed();
        let mut tm = self.timings.get();
        tm.direct_sum += dt;
        tm.gravity_total += dt;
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
        if !eps_u.is_finite() || eps_u >= 0.5 {
            return Err(GravityError::InvalidSoftening(format!(
                "periodic Plummer softening eps={eps_code} must satisfy eps < 0.5 * L (L={box_l})"
            )));
        }
        let eps_u2 = eps_u * eps_u;

        let n = state.len();
        state.gx.fill(0.0);
        state.gy.fill(0.0);
        state.gz.fill(0.0);
        state.phi.fill(0.0);

        let g_code = state.units().g_code();
        let g_over_l = g_code * inv_l;
        let g_over_l2 = g_over_l * inv_l;
        if !g_over_l.is_finite() || !g_over_l2.is_finite() {
            return Err(GravityError::Overflow {
                context: "Ewald G/L scaling",
            });
        }

        let alpha = self.params.alpha;
        let rc2 = self.params.r_cut * self.params.r_cut;

        // Fractional coordinates u ∈ [0, 1)³.
        let mut ux = Vec::with_capacity(n);
        let mut uy = Vec::with_capacity(n);
        let mut uz = Vec::with_capacity(n);
        let mut total_mass = 0.0_f64;
        for i in 0..n {
            ux.push(state.x[i] * inv_l);
            uy.push(state.y[i] * inv_l);
            uz.push(state.z[i] * inv_l);
            total_mass += state.mass[i];
        }

        let ids = &state.ids;
        let mass = &state.mass;
        let gx = &mut state.gx;
        let gy = &mut state.gy;
        let gz = &mut state.gz;
        let phi = &mut state.phi;

        // 1. Pairwise real-space + softened minimum-image term (0 <= i < j < N).
        let mut min_d2 = f64::INFINITY;
        for i in 0..n {
            let uxi = ux[i];
            let uyi = uy[i];
            let uzi = uz[i];
            let mi = mass[i];
            let mut gxi = gx[i];
            let mut gyi = gy[i];
            let mut gzi = gz[i];
            let mut phii = phi[i];

            for j in (i + 1)..n {
                let mut dx = ux[j] - uxi;
                if dx >= 0.5 {
                    dx -= 1.0;
                } else if dx < -0.5 {
                    dx += 1.0;
                }
                let mut dy = uy[j] - uyi;
                if dy >= 0.5 {
                    dy -= 1.0;
                } else if dy < -0.5 {
                    dy += 1.0;
                }
                let mut dz = uz[j] - uzi;
                if dz >= 0.5 {
                    dz -= 1.0;
                } else if dz < -0.5 {
                    dz += 1.0;
                }

                let d2 = dx * dx + dy * dy + dz * dz;
                if d2 < min_d2 {
                    min_d2 = d2;
                }
                let d2_eps = d2 + eps_u2;
                if d2_eps == 0.0 {
                    return Err(GravityError::ZeroSeparation {
                        first: ids[i],
                        second: ids[j],
                    });
                }

                let (psi0, f0) = ewald_real_kernel(d2_eps, alpha);
                let mut psi_pair = -psi0;
                let mut fx = f0 * dx;
                let mut fy = f0 * dy;
                let mut fz = f0 * dz;

                for &[nx, ny, nz] in &self.real_shifts {
                    let sx = dx + nx;
                    let sy = dy + ny;
                    let sz = dz + nz;
                    let s2 = sx * sx + sy * sy + sz * sz;
                    if s2 <= rc2 {
                        let (pm, fac) = ewald_real_kernel(s2 + eps_u2, alpha);
                        psi_pair -= pm;
                        fx += fac * sx;
                        fy += fac * sy;
                        fz += fac * sz;
                    }
                }

                let mj = mass[j];
                gxi += mj * fx;
                gyi += mj * fy;
                gzi += mj * fz;
                gx[j] -= mi * fx;
                gy[j] -= mi * fy;
                gz[j] -= mi * fz;

                phii += mj * psi_pair;
                phi[j] += mi * psi_pair;
            }

            gx[i] = gxi;
            gy[i] = gyi;
            gz[i] = gzi;
            phi[i] = phii;
        }

        // 2. Factored O(N * N_k) reciprocal-space structure-factor sum.
        if n > 0 && total_mass > 0.0 {
            let mut cos_buf = vec![0.0_f64; n];
            let mut sin_buf = vec![0.0_f64; n];
            let phi_pref = -2.0 * FRAC_1_PI;

            for m in &self.k_modes {
                let mut ch = 0.0_f64;
                let mut sh = 0.0_f64;
                for j in 0..n {
                    let theta = TAU * (m.hx * ux[j] + m.hy * uy[j] + m.hz * uz[j]);
                    let (s, c) = theta.sin_cos();
                    cos_buf[j] = c;
                    sin_buf[j] = s;
                    let mj = mass[j];
                    ch += mj * c;
                    sh += mj * s;
                }
                let pw = phi_pref * m.weight;
                let fw = 4.0 * m.weight;
                for i in 0..n {
                    let ci = cos_buf[i];
                    let si = sin_buf[i];
                    phi[i] += pw * (ci * ch + si * sh);
                    let f_dot = fw * (ci * sh - si * ch);
                    gx[i] += f_dot * m.hx;
                    gy[i] += f_dot * m.hy;
                    gz[i] += f_dot * m.hz;
                }
            }
        }

        // 3. Neutralizing background (+pi/alpha^2 * M_tot), real-space self term,
        //    and scale to code units.
        let bg_term = (PI / (alpha * alpha)) * total_mass;
        let mut max_g2 = 0.0_f64;
        for i in 0..n {
            phi[i] = (phi[i] + bg_term + mass[i] * self.self_real_const) * g_over_l;
            gx[i] *= g_over_l2;
            gy[i] *= g_over_l2;
            gz[i] *= g_over_l2;

            let a_x = gx[i];
            let a_y = gy[i];
            let a_z = gz[i];
            let p_i = phi[i];
            if !a_x.is_finite() || !a_y.is_finite() || !a_z.is_finite() || !p_i.is_finite() {
                return Err(GravityError::Overflow {
                    context: "Ewald accumulated acceleration or potential",
                });
            }
            let a2 = a_x * a_x + a_y * a_y + a_z * a_z;
            if a2 > max_g2 {
                max_g2 = a2;
            }
        }

        state.accelerations_valid = true;

        let n_u64 = n as u64;
        let pair_count = n_u64.saturating_mul(n_u64.saturating_sub(1)) / 2;
        let min_pair_distance = (n >= 2).then(|| min_d2.sqrt() * box_l);
        let max_acceleration = if n == 0 {
            None
        } else if max_g2.is_finite() {
            Some(max_g2.sqrt())
        } else {
            let mut max_g = 0.0_f64;
            for i in 0..n {
                max_g = max_g.max(state.gx[i].hypot(state.gy[i]).hypot(state.gz[i]));
            }
            Some(max_g)
        };
        let min_separation_below_softening = eps_u > 0.0 && n >= 2 && min_d2 < eps_u2;

        Ok(ForceEvalReport {
            pair_count,
            min_pair_distance,
            max_acceleration,
            min_separation_below_softening,
        })
    }
}

impl PeriodicGravitySolver for EwaldPeriodicSolver {
    fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        Self::evaluate(self, state)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ewald_self_potential_matches_wigner_lattice_constant() {
        let solver = EwaldPeriodicSolver::new(
            PlummerSoftening::unsoftened(),
            EwaldParams::high_precision(),
        );
        // Simple-cubic Wigner lattice constant xi = 2.837297479480619... (positive for attractive -1/r).
        let xi = 2.837_297_479_480_619;
        assert!(
            (solver.psi_self_unit() - xi).abs() < 1.0e-13,
            "psi_self_unit={} vs {xi}",
            solver.psi_self_unit()
        );
    }

    #[test]
    fn ewald_softened_force_matches_potential_gradient_and_face_symmetry() {
        let solver = EwaldPeriodicSolver::new(
            PlummerSoftening::unsoftened(),
            EwaldParams::high_precision(),
        );
        let eps = 0.02;
        let d = [0.17, -0.31, 0.42];
        let (_, f) = solver.evaluate_unit_pair(d, eps).unwrap();
        let h = 1.0e-6;
        for axis in 0..3 {
            let mut dp = d;
            let mut dm = d;
            dp[axis] += h;
            dm[axis] -= h;
            let (pp, _) = solver.evaluate_unit_pair(dp, eps).unwrap();
            let (pm, _) = solver.evaluate_unit_pair(dm, eps).unwrap();
            let fd = (pp - pm) / (2.0 * h);
            assert!(
                (f[axis] - fd).abs() < 1.0e-9,
                "axis={axis} f={} fd={fd}",
                f[axis]
            );
        }
        // On the exact minimum-image face d = (-0.5, 0, 0), softened force must vanish.
        let (_, f_face) = solver.evaluate_unit_pair([-0.5, 0.0, 0.0], eps).unwrap();
        assert!(
            f_face[0].abs() < 1.0e-15 && f_face[1].abs() < 1.0e-15 && f_face[2].abs() < 1.0e-15
        );
    }

    #[test]
    fn ewald_params_validation_and_unit_pair_alpha_invariance() {
        assert!(EwaldParams::new(0.0, 1.5, 5.0).is_err());
        assert!(EwaldParams::new(3.0, 0.5, 5.0).is_err());
        assert!(EwaldParams::new(3.0, 1.5, 0.5).is_err());

        let s1 = EwaldPeriodicSolver::new(
            PlummerSoftening::unsoftened(),
            EwaldParams::new(2.0, 3.2, 5.0).unwrap(),
        );
        let s2 = EwaldPeriodicSolver::new(
            PlummerSoftening::unsoftened(),
            EwaldParams::new(3.5, 1.85, 7.0).unwrap(),
        );
        let d = [0.17, -0.31, 0.42];
        let (p1, f1) = s1.evaluate_unit_pair(d, 0.0).unwrap();
        let (p2, f2) = s2.evaluate_unit_pair(d, 0.0).unwrap();
        assert!((p1 - p2).abs() < 1.0e-14, "p1={p1} p2={p2}");
        for k in 0..3 {
            assert!(
                (f1[k] - f2[k]).abs() < 1.0e-14,
                "k={k} f1={} f2={}",
                f1[k],
                f2[k]
            );
        }
    }
}
