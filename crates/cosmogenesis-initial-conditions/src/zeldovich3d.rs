//! Stage B (`PhysicallyMotivated`) 3D Gaussian random field + first-order
//! Zel'dovich approximation initial-condition generator (Phase 4 — Slice 4B).
//!
//! # Algorithm
//!
//! 1. Compute `D_norm(a_init) = D(a_init) / D(1)` and `f(a_init) = d ln D / d ln a`
//!    via [`cosmogenesis_cosmology::linear_growth`].
//! 2. Build the `σ_8`-normalized Eisenstein & Hu (1998) linear matter power
//!    spectrum `P(k, a_init) = D_norm(a_init)² P(k, z = 0)` (`Mpc³`).
//! 3. Sample a strictly Hermitian-symmetric discrete Fourier overdensity field
//!    `Δ(h)` on the `n_side³` periodic cubic mesh in canonical lexicographic
//!    half-space order `(qx, qy, qz) <= (cx, cy, cz)` using [`DeterministicRng`]:
//!    - `Δ(0) = 0`.
//!    - Self-conjugate Nyquist corners (`h = -h mod N`): real Gaussian with
//!      variance `P(k, a_init) / V_mpc`.
//!    - Conjugate pairs `(h, -h)`: complex Gaussian `(g_0 + i g_1) √(P(k) / (2 V_mpc))`,
//!      `Δ(-h) = Δ(h)*`.
//!      This ensures `⟨|Δ(h)|²⟩ = P(k, a_init) / V_mpc` and
//!      `⟨δ(q)²⟩ = (1 / V_mpc) Σ_{h ≠ 0} P(k_h, a_init)`.
//! 4. Apply the first-order Zel'dovich displacement `Ψ̂_a(h) = (i k_a / |k|²) Δ(h)`
//!    (zeroing Nyquist `q_a = n_side / 2` for exact real-space antisymmetry),
//!    so `-∇ · Ψ = δ` to machine precision on resolved modes.
//! 5. Run three unnormalized inverse 3D FFTs (`rustfft`, row-major `z`-contiguous)
//!    to obtain `Ψ(q)` at cell-centered Lagrangian coordinates
//!    `q = (i + 0.5) Δq`, subtract any tiny floating-point residual mean, wrap
//!    `x = q + Ψ` into `[0, L)³`, and assign velocities
//!    `v_pec = a H(a) f(a) Ψ` (`p_can = a v_pec = a² H(a) f(a) Ψ`).
//!
//! # Fidelity & Limitations
//!
//! - First-order Lagrangian perturbation theory (1LPT / Zel'dovich); choose
//!   `a_init` early enough that `max_displacement_grid ≪ 1` to avoid initial
//!   shell crossing and 2LPT transients.
//! - Uses a single combined-matter transfer function `T(k)` (`f_b T_b + f_c T_c`)
//!   without separate baryon/CDM relative velocity or 2LPT corrections.

use std::f64::consts::TAU;

use cosmogenesis_core::{MatterKind, ParticleId, ScaleFactor, Vec3, constants::MEGAPARSEC_M};
use cosmogenesis_cosmology::{CosmologyParams, hubble_rate, linear_growth};
use cosmogenesis_storage::{MAX_CONFIG_PARTICLES, ParticleSetV1, VelocityConventionV1};
use rustfft::{Fft, FftPlanner, num_complex::Complex};

use crate::{
    DeterministicRng, GenerationDiagnostics, InitialConditionError,
    lattice::compute_uniform_cosmological_mass,
    transfer::{EisensteinHu98, LinearPowerSpectrum, TransferModel},
    wrap_periodic,
};

/// Minimum even grid size for 3D Zel'dovich Gaussian random field ICs.
pub const MIN_ZELDOVICH3D_N_SIDE: u32 = 8;

/// Validated parameters for [`generate_gaussian_zeldovich_3d`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GaussianZeldovich3DParams {
    /// Particles per cubic box edge (even integer `>= 8`, `n_side³ <= MAX_CONFIG_PARTICLES`).
    pub n_side: u32,
    /// Comoving box side length `L` in meters (`> 0`).
    pub box_size_m: f64,
    /// Primordial scalar spectral index `n_s` (e.g. `0.9649`).
    pub n_s: f64,
    /// Linear top-hat RMS fluctuation `σ_8` at `z = 0` (`> 0`).
    pub sigma_8: f64,
    /// Transfer-function variant (full BAO or smooth no-wiggle).
    pub transfer_model: TransferModel,
    /// Matter kind assigned to every particle (must not be `TestParticle`).
    pub matter_kind: MatterKind,
    /// Velocity convention written into the resulting [`ParticleSetV1`].
    pub velocity_convention: VelocityConventionV1,
    /// Fourier-phase sampling scheme (Stage D Part III §8).
    pub phase_matching: PhaseMatching,
}

/// Fourier-phase sampling scheme for the Gaussian random field (§8).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PhaseMatching {
    /// Historical default: sequential draws in canonical half-space order.
    /// Reproducible for identical `(config, seed)` but does NOT share
    /// phases between different `n_side` grids.
    #[default]
    Sequential,
    /// Mode-keyed draws: each Fourier mode's Gaussian pair is derived from
    /// `(seed, stream, h)` only, so common wavevectors share identical
    /// amplitudes and phases across resolutions. The statistical model is
    /// unchanged (independent Gaussians, same per-mode variance).
    ModeKeyed,
}

#[inline]
fn signed_wave(q: usize, n: usize) -> f64 {
    if q <= n / 2 {
        q as f64
    } else {
        (q as isize - n as isize) as f64
    }
}

/// In-place unnormalized 3D inverse DFT on a row-major (`z`-contiguous) cube.
fn ifft3d_in_place(
    grid: &mut [Complex<f64>],
    n: usize,
    fft: &dyn Fft<f64>,
    lane: &mut [Complex<f64>],
    scratch: &mut [Complex<f64>],
) {
    let n2 = n * n;
    // z-axis (contiguous)
    for row in grid.chunks_exact_mut(n) {
        fft.process_with_scratch(row, scratch);
    }
    // y-axis (stride n)
    for ix in 0..n {
        let bx = ix * n2;
        for iz in 0..n {
            for iy in 0..n {
                lane[iy] = grid[bx + iy * n + iz];
            }
            fft.process_with_scratch(lane, scratch);
            for iy in 0..n {
                grid[bx + iy * n + iz] = lane[iy];
            }
        }
    }
    // x-axis (stride n^2)
    for off in 0..n2 {
        for ix in 0..n {
            lane[ix] = grid[ix * n2 + off];
        }
        fft.process_with_scratch(lane, scratch);
        for ix in 0..n {
            grid[ix * n2 + off] = lane[ix];
        }
    }
}

/// Samples the Hermitian-symmetric Fourier overdensity field `Δ(h)` with
/// `⟨|Δ(h)|²⟩ = P(k, a_init) / V_mpc`, in canonical lexicographic
/// half-space order `(qx, qy, qz) <= (cx, cy, cz)`.
///
/// `PhaseMatching::Sequential` draws from `rng` in iteration order (the
/// historical scheme). `PhaseMatching::ModeKeyed` derives each mode's
/// Gaussian pair from `(seed, stream, h)` only, giving cross-resolution
/// phase matching for every common wavevector with `|h|_∞ < n/2`
/// (self-conjugate Nyquist modes are grid-structural and excluded from any
/// cross-grid match claim).
pub(crate) fn sample_delta_k_field(
    spectrum: &LinearPowerSpectrum,
    d_norm: f64,
    n: usize,
    k_fund: f64,
    inv_vol: f64,
    rng: &mut DeterministicRng,
    phase_matching: PhaseMatching,
) -> Result<Vec<Complex<f64>>, InitialConditionError> {
    let n2 = n * n;
    let n3 = n * n * n;
    let mut delta_k = vec![Complex::new(0.0, 0.0); n3];
    let keyed_seed = match phase_matching {
        PhaseMatching::Sequential => None,
        PhaseMatching::ModeKeyed => Some(rng.seed_u64().ok_or_else(|| {
            InitialConditionError::InvalidParameters(
                "phase_matching = mode_keyed requires an RNG constructed from an explicit u64 seed"
                    .to_owned(),
            )
        })?),
    };
    let stream = rng.stream();
    for qx in 0..n {
        let cx = if qx == 0 { 0 } else { n - qx };
        let kx = signed_wave(qx, n) * k_fund;
        for qy in 0..n {
            let cy = if qy == 0 { 0 } else { n - qy };
            let ky = signed_wave(qy, n) * k_fund;
            for qz in 0..n {
                let cz = if qz == 0 { 0 } else { n - qz };
                if (qx, qy, qz) > (cx, cy, cz) {
                    continue;
                }
                if qx == 0 && qy == 0 && qz == 0 {
                    continue;
                }
                let kz = signed_wave(qz, n) * k_fund;
                let k = (kx * kx + ky * ky + kz * kz).sqrt();
                let var = spectrum.pk_at_growth(k, d_norm) * inv_vol;
                let idx = qx * n2 + qy * n + qz;
                let draw = match keyed_seed {
                    None => rng.standard_normal_pair(),
                    Some(seed) => {
                        // Key on the SIGNED canonical wavevector so common
                        // modes of different grids share the same draw.
                        let h = (
                            qx as i64 - if qx > n / 2 { n as i64 } else { 0 },
                            qy as i64 - if qy > n / 2 { n as i64 } else { 0 },
                            qz as i64 - if qz > n / 2 { n as i64 } else { 0 },
                        );
                        crate::rng::mode_keyed_normal_pair(seed, stream, h)
                    }
                };
                if (qx, qy, qz) == (cx, cy, cz) {
                    let (g0, _) = draw;
                    delta_k[idx] = Complex::new(g0 * var.sqrt(), 0.0);
                } else {
                    let (g0, g1) = draw;
                    let amp = (0.5 * var).sqrt();
                    let val = Complex::new(g0 * amp, g1 * amp);
                    delta_k[idx] = val;
                    delta_k[cx * n2 + cy * n + cz] = val.conj();
                }
            }
        }
    }
    Ok(delta_k)
}

/// Generates a deterministic Stage B 3D Gaussian random field + Zel'dovich
/// displacement [`ParticleSetV1`] in canonical `(ix, iy, iz)` order.
pub fn generate_gaussian_zeldovich_3d(
    cosmology: &CosmologyParams,
    a_init: ScaleFactor,
    params: &GaussianZeldovich3DParams,
    rng: &mut DeterministicRng,
) -> Result<(ParticleSetV1, GenerationDiagnostics), InitialConditionError> {
    if params.n_side < MIN_ZELDOVICH3D_N_SIDE || params.n_side % 2 != 0 {
        return Err(InitialConditionError::InvalidParameters(format!(
            "gaussian_zeldovich_3d n_side must be an even integer >= {MIN_ZELDOVICH3D_N_SIDE}, got {}",
            params.n_side
        )));
    }
    let n_total_u64 = u64::from(params.n_side).checked_pow(3).ok_or(
        InitialConditionError::NumericalOverflow {
            context: "gaussian_zeldovich_3d n_side^3",
        },
    )?;
    if n_total_u64 > MAX_CONFIG_PARTICLES as u64 {
        return Err(InitialConditionError::InvalidParameters(format!(
            "n_side^3 = {n_total_u64} exceeds MAX_CONFIG_PARTICLES ({MAX_CONFIG_PARTICLES})"
        )));
    }
    if params.matter_kind == MatterKind::TestParticle {
        return Err(InitialConditionError::InvalidParameters(
            "gaussian_zeldovich_3d cannot use matter_kind = test_particle".to_owned(),
        ));
    }
    if !params.box_size_m.is_finite() || params.box_size_m <= 0.0 {
        return Err(InitialConditionError::InvalidParameters(format!(
            "box_size_m must be finite and > 0, got {}",
            params.box_size_m
        )));
    }
    let vel_scale = match params.velocity_convention {
        VelocityConventionV1::Peculiar => 1.0,
        VelocityConventionV1::CanonicalComoving => a_init.get(),
        VelocityConventionV1::Proper => {
            return Err(InitialConditionError::InvalidParameters(
                "gaussian_zeldovich_3d requires velocity_convention = peculiar or canonical_comoving"
                    .to_owned(),
            ));
        }
    };

    let n = params.n_side as usize;
    let n2 = n * n;
    let n3 = n * n * n;
    let half = n / 2;

    let (target_total_mass_kg, particle_mass) =
        compute_uniform_cosmological_mass(cosmology, params.box_size_m, n3)?;

    // 1. Linear growth & σ_8-normalized Eisenstein-Hu power spectrum.
    let growth = linear_growth(cosmology, a_init)?;
    let transfer = EisensteinHu98::from_cosmology(cosmology)?;
    let h = cosmology.h0().as_km_s_mpc() / 100.0;
    let spectrum = LinearPowerSpectrum::new(
        transfer,
        params.transfer_model,
        h,
        params.n_s,
        params.sigma_8,
    )?;

    let box_mpc = params.box_size_m / MEGAPARSEC_M;
    let vol_mpc = box_mpc * box_mpc * box_mpc;
    let k_fund = TAU / box_mpc;
    let inv_vol = vol_mpc.recip();
    if !vol_mpc.is_finite() || !inv_vol.is_finite() || !k_fund.is_finite() {
        return Err(InitialConditionError::NumericalOverflow {
            context: "box volume in Mpc^3",
        });
    }

    // 2. Sample Hermitian-symmetric Δ(h) with ⟨|Δ(h)|²⟩ = P(k, a_init) / V_mpc.
    let delta_k = sample_delta_k_field(
        &spectrum,
        growth.d_norm,
        n,
        k_fund,
        inv_vol,
        rng,
        params.phase_matching,
    )?;

    // 3. Inverse-FFT each Zel'dovich displacement component Ψ̂_a(h) = (i k_a / k²) Δ(h).
    let mut planner = FftPlanner::<f64>::new();
    let ifft = planner.plan_fft_inverse(n);
    let mut lane = vec![Complex::new(0.0, 0.0); n];
    let mut scratch = vec![Complex::new(0.0, 0.0); ifft.get_inplace_scratch_len()];
    let mut work = vec![Complex::new(0.0, 0.0); n3];
    let mut disp_m = vec![vec![0.0_f64; n3]; 3];
    let mut sum_disp = [0.0_f64; 3];

    let k_axis: Vec<f64> = (0..n)
        .map(|q| {
            if q == half {
                0.0
            } else {
                signed_wave(q, n) * k_fund
            }
        })
        .collect();
    let k_mag_axis: Vec<f64> = (0..n).map(|q| signed_wave(q, n) * k_fund).collect();

    for axis in 0..3 {
        work.fill(Complex::new(0.0, 0.0));
        for qx in 0..n {
            let kx2 = k_mag_axis[qx] * k_mag_axis[qx];
            let bx = qx * n2;
            for qy in 0..n {
                let kxy2 = kx2 + k_mag_axis[qy] * k_mag_axis[qy];
                let bxy = bx + qy * n;
                let z_start = usize::from(qx == 0 && qy == 0);
                for qz in z_start..n {
                    let ka = match axis {
                        0 => k_axis[qx],
                        1 => k_axis[qy],
                        _ => k_axis[qz],
                    };
                    if ka == 0.0 {
                        continue;
                    }
                    let k2 = kxy2 + k_mag_axis[qz] * k_mag_axis[qz];
                    let fac = ka / k2;
                    let d = delta_k[bxy + qz];
                    // i * fac * (re + i im) = (-fac * im) + i (fac * re).
                    work[bxy + qz] = Complex::new(-fac * d.im, fac * d.re);
                }
            }
        }
        ifft3d_in_place(&mut work, n, ifft.as_ref(), &mut lane, &mut scratch);
        let mut s = 0.0_f64;
        for (dst, src) in disp_m[axis].iter_mut().zip(work.iter()) {
            let v = src.re * MEGAPARSEC_M;
            *dst = v;
            s += v;
        }
        sum_disp[axis] = s;
    }

    // 4. Subtract residual floating-point mean, wrap into [0, L)³, compute Zel'dovich velocities.
    let inv_n3 = (n3 as f64).recip();
    let mean_disp = [
        sum_disp[0] * inv_n3,
        sum_disp[1] * inv_n3,
        sum_disp[2] * inv_n3,
    ];
    let h_init_s_inv = hubble_rate(cosmology, a_init)?.as_inv_seconds();
    let a_h_f = a_init.get() * h_init_s_inv * growth.growth_rate;
    let vel_pref = a_h_f * vel_scale;
    let dq = params.box_size_m / (n as f64);

    if !vel_pref.is_finite() {
        return Err(InitialConditionError::NumericalOverflow {
            context: "Zel'dovich velocity prefactor a H f",
        });
    }

    let mut ids = Vec::with_capacity(n3);
    let mut masses_kg = Vec::with_capacity(n3);
    let mut positions_m = Vec::with_capacity(n3);
    let mut velocities_m_s = Vec::with_capacity(n3);
    let mut kinds = Vec::with_capacity(n3);
    let mut res_sum = [0.0_f64; 3];
    let mut sum_sq = 0.0_f64;
    let mut max_sq = 0.0_f64;

    let mut idx = 0usize;
    for ix in 0..n {
        let qx = (ix as f64 + 0.5) * dq;
        for iy in 0..n {
            let qy = (iy as f64 + 0.5) * dq;
            for iz in 0..n {
                let qz = (iz as f64 + 0.5) * dq;
                let dx = disp_m[0][idx] - mean_disp[0];
                let dy = disp_m[1][idx] - mean_disp[1];
                let dz = disp_m[2][idx] - mean_disp[2];
                res_sum[0] += dx;
                res_sum[1] += dy;
                res_sum[2] += dz;
                let d2 = dx * dx + dy * dy + dz * dz;
                sum_sq += d2;
                if d2 > max_sq {
                    max_sq = d2;
                }
                positions_m.push(Vec3::try_new(
                    wrap_periodic(qx + dx, params.box_size_m),
                    wrap_periodic(qy + dy, params.box_size_m),
                    wrap_periodic(qz + dz, params.box_size_m),
                )?);
                velocities_m_s.push(Vec3::try_new(dx * vel_pref, dy * vel_pref, dz * vel_pref)?);
                ids.push(ParticleId::new(idx as u64));
                masses_kg.push(particle_mass);
                kinds.push(params.matter_kind);
                idx += 1;
            }
        }
    }

    let particles = ParticleSetV1::new(
        ids,
        masses_kg,
        positions_m,
        velocities_m_s,
        kinds,
        Some(params.box_size_m),
    )?;
    let actual_total_mass_kg = particles.total_mass_kg();

    let diagnostics = GenerationDiagnostics {
        target_total_mass_kg: Some(target_total_mass_kg),
        actual_total_mass_kg,
        mean_displacement_m: Some([
            res_sum[0] * inv_n3,
            res_sum[1] * inv_n3,
            res_sum[2] * inv_n3,
        ]),
        max_displacement_grid: Some(max_sq.sqrt() / dq),
        rms_displacement_grid: Some((sum_sq * inv_n3).sqrt() / dq),
        growth_factor_init: Some(growth.d_norm),
        growth_rate_init: Some(growth.growth_rate),
        sound_horizon_mpc: Some(transfer.sound_horizon_mpc()),
    };

    Ok((particles, diagnostics))
}
