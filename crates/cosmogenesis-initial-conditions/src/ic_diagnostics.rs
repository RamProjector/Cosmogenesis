//! Deterministic initial-condition field diagnostics (Stage D Part III §7).
//!
//! Validates the *generated Fourier realization* directly against the
//! intended input power spectrum — before any nonlinear evolution — rather
//! than inferring normalization from a shot-noise-limited particle
//! estimator. Exports, deterministically:
//!
//! * the target transfer function and linear `P(k, z = 0)` table,
//! * every sampled Fourier mode of `Δ(h)` (amplitudes, phases, target
//!   variance),
//! * Hermitian-symmetry verification,
//! * realized vs target variance and the windowed σ₈ equivalent,
//! * Nyquist/finite-box sampling limits of the realized field.
//!
//! The zero-perturbation control is the baseline for lattice discreteness:
//! for a displaced lattice the estimator's discreteness floor is NOT the
//! Poisson `V/N` value and must not be subtracted as if it were.

use std::f64::consts::TAU;

use cosmogenesis_core::ScaleFactor;
use cosmogenesis_cosmology::CosmologyParams;

use crate::{
    DeterministicRng, InitialConditionError,
    transfer::tophat_window,
    zeldovich3d::{GaussianZeldovich3DParams, PhaseMatching, sample_delta_k_field},
};

/// One sampled Fourier mode of the realized overdensity field.
#[derive(Debug, Clone, PartialEq)]
pub struct IcModeDiagnostic {
    /// Signed lattice wavevector `h` (units of `2π/L`).
    pub h: [i64; 3],
    /// Wavevector magnitude, Mpc⁻¹.
    pub k_mpc_inv: f64,
    /// Target linear `P(k, z = 0)`, Mpc³.
    pub target_pk_z0_mpc3: f64,
    /// Target per-mode variance `P(k, a_init) / V`, Mpc⁰ (same units as `|Δ|²`).
    pub target_variance: f64,
    /// Realized `Re Δ(h)`.
    pub delta_re: f64,
    /// Realized `Im Δ(h)`.
    pub delta_im: f64,
    /// Realized `|Δ(h)|²`.
    pub amp2: f64,
    /// True for self-conjugate Nyquist modes (real-valued by construction).
    pub self_conjugate: bool,
}

/// Summary statistics of the realized field.
#[derive(Debug, Clone, PartialEq)]
pub struct IcFieldSummary {
    /// Realized variance `Σ |Δ(h)|²` over `h ≠ 0`.
    pub realized_variance: f64,
    /// Target variance `Σ P(k_h, a_init) / V` over `h ≠ 0`.
    pub target_variance: f64,
    /// `realized_variance / target_variance`.
    pub variance_ratio: f64,
    /// Windowed σ₈ equivalent at `z = 0` from the realized modes:
    /// `√(Σ |Δ(h)|² W(k_h R₈)²) / D_norm(a_init)`.
    pub sigma8_realized_z0: f64,
    /// Windowed σ₈ target at `z = 0` from the input spectrum
    /// (`= σ₈` up to band truncation at the particle Nyquist).
    pub sigma8_target_z0_truncated: f64,
    /// Maximum `|Δ(-h) − conj(Δ(h))|` over all stored modes (0 expected).
    pub hermitian_max_residual: f64,
    /// `Δ(0) = 0` holds.
    pub zero_mode_is_zero: bool,
    /// Number of sampled non-zero modes (canonical half-space count).
    pub n_modes_sampled: u64,
    /// Number of self-conjugate Nyquist modes among them.
    pub n_self_conjugate: u64,
    /// Smallest sampled `|k|`, Mpc⁻¹.
    pub k_min_mpc_inv: f64,
    /// Largest sampled `|k|` (lattice band corner `√3·k_Nyq`), Mpc⁻¹.
    pub k_max_mpc_inv: f64,
    /// `D_norm(a_init) = D(a_init)/D(1)` used for the target variance.
    pub d_norm_init: f64,
}

/// Full deterministic field export.
#[derive(Debug, Clone, PartialEq)]
pub struct IcFieldDiagnosticsV1 {
    /// Experiment echo.
    pub n_side: u32,
    /// Experiment echo (meters).
    pub box_size_m: f64,
    /// Experiment echo.
    pub sigma_8_z0: f64,
    /// Experiment echo.
    pub n_s: f64,
    /// Phase-sampling scheme used.
    pub phase_matching: PhaseMatching,
    /// Scale factor the field was generated at.
    pub a_init: f64,
    /// Summary statistics.
    pub summary: IcFieldSummary,
    /// Target spectrum table: `(k_mpc_inv, T(k), P(k, z=0) [Mpc³])`.
    pub target_spectrum: Vec<[f64; 3]>,
    /// Per-mode realized field.
    pub modes: Vec<IcModeDiagnostic>,
}

/// Deterministically generates and analyzes the Fourier realization that
/// [`crate::zeldovich3d::generate_gaussian_zeldovich_3d`] would sample for
/// the same `(params, rng)` state (the rng is advanced identically).
///
/// # Errors
/// Propagates parameter validation and spectrum-construction errors.
pub fn diagnose_gaussian_zeldovich_3d_field(
    cosmology: &CosmologyParams,
    a_init: ScaleFactor,
    params: &GaussianZeldovich3DParams,
    rng: &mut DeterministicRng,
) -> Result<IcFieldDiagnosticsV1, InitialConditionError> {
    use crate::zeldovich3d::MIN_ZELDOVICH3D_N_SIDE;
    if params.n_side < MIN_ZELDOVICH3D_N_SIDE || params.n_side % 2 != 0 {
        return Err(InitialConditionError::InvalidParameters(format!(
            "n_side must be an even integer >= {MIN_ZELDOVICH3D_N_SIDE}, got {}",
            params.n_side
        )));
    }
    let n = params.n_side as usize;
    let growth = cosmogenesis_cosmology::linear_growth(cosmology, a_init)?;
    let transfer = crate::transfer::EisensteinHu98::from_cosmology(cosmology)?;
    let h = cosmology.h0().as_km_s_mpc() / 100.0;
    let spectrum = crate::transfer::LinearPowerSpectrum::new(
        transfer,
        params.transfer_model,
        h,
        params.n_s,
        params.sigma_8,
    )?;

    let box_mpc = params.box_size_m / cosmogenesis_core::constants::MEGAPARSEC_M;
    let vol_mpc = box_mpc * box_mpc * box_mpc;
    let k_fund = TAU / box_mpc;
    let inv_vol = vol_mpc.recip();
    let delta_k = sample_delta_k_field(
        &spectrum,
        growth.d_norm,
        n,
        k_fund,
        inv_vol,
        rng,
        params.phase_matching,
    )?;

    // Analyze.
    let r8 = 8.0 / h; // 8 h⁻¹ Mpc
    let mut realized_variance = 0.0_f64;
    let mut target_variance = 0.0_f64;
    let mut sigma8_real_z0 = 0.0_f64;
    let mut sigma8_tgt_z0 = 0.0_f64;
    let mut herm = 0.0_f64;
    let mut k_min = f64::INFINITY;
    let mut k_max = 0.0_f64;
    let mut n_self = 0_u64;
    let mut modes = Vec::new();
    let n2 = n * n;
    let signed = |q: usize| -> i64 {
        if q <= n / 2 {
            q as i64
        } else {
            q as i64 - n as i64
        }
    };
    for qx in 0..n {
        for qy in 0..n {
            for qz in 0..n {
                let idx = qx * n2 + qy * n + qz;
                let val = delta_k[idx];
                if qx == 0 && qy == 0 && qz == 0 {
                    continue;
                }
                let hvec = [signed(qx), signed(qy), signed(qz)];
                let k = ((hvec[0].pow(2) + hvec[1].pow(2) + hvec[2].pow(2)) as f64).sqrt() * k_fund;
                let cx = if qx == 0 { 0 } else { n - qx };
                let cy = if qy == 0 { 0 } else { n - qy };
                let cz = if qz == 0 { 0 } else { n - qz };
                let self_conj = (qx, qy, qz) == (cx, cy, cz);
                if self_conj {
                    n_self += 1;
                }
                let pk0 = spectrum.pk_z0(k);
                let var_target = spectrum.pk_at_growth(k, growth.d_norm) * inv_vol;
                let amp2 = val.norm_sqr();
                realized_variance += amp2;
                target_variance += var_target;
                let w = tophat_window(k * r8);
                sigma8_real_z0 += amp2 * w * w / (growth.d_norm * growth.d_norm);
                sigma8_tgt_z0 += pk0 * inv_vol * w * w;
                if k < k_min {
                    k_min = k;
                }
                if k > k_max {
                    k_max = k;
                }
                // Hermitian residual against the stored conjugate.
                let conj_val = delta_k[cx * n2 + cy * n + cz].conj();
                let res = (val - conj_val).norm();
                if res > herm {
                    herm = res;
                }
                // One representative per conjugate pair (canonical half-space).
                if (qx, qy, qz) <= (cx, cy, cz) {
                    modes.push(IcModeDiagnostic {
                        h: hvec,
                        k_mpc_inv: k,
                        target_pk_z0_mpc3: pk0,
                        target_variance: var_target,
                        delta_re: val.re,
                        delta_im: val.im,
                        amp2,
                        self_conjugate: self_conj,
                    });
                }
            }
        }
    }
    let zero_mode_is_zero = delta_k[0].norm_sqr() == 0.0;
    let summary = IcFieldSummary {
        realized_variance,
        target_variance,
        variance_ratio: if target_variance > 0.0 {
            realized_variance / target_variance
        } else {
            0.0
        },
        sigma8_realized_z0: sigma8_real_z0.sqrt(),
        sigma8_target_z0_truncated: sigma8_tgt_z0.sqrt(),
        hermitian_max_residual: herm,
        zero_mode_is_zero,
        n_modes_sampled: modes.len() as u64,
        n_self_conjugate: n_self,
        k_min_mpc_inv: k_min,
        k_max_mpc_inv: k_max,
        d_norm_init: growth.d_norm,
    };

    // Target spectrum table (32 log rows from 1e-4 to 2 Mpc⁻¹).
    let mut target_spectrum = Vec::new();
    for i in 0..32 {
        let k = 1.0e-4_f64 * (2.0e4_f64).powf(i as f64 / 31.0);
        target_spectrum.push([
            k,
            spectrum
                .transfer()
                .evaluate_scalar(k, params.transfer_model),
            spectrum.pk_z0(k),
        ]);
    }

    Ok(IcFieldDiagnosticsV1 {
        n_side: params.n_side,
        box_size_m: params.box_size_m,
        sigma_8_z0: params.sigma_8,
        n_s: params.n_s,
        phase_matching: params.phase_matching,
        a_init: a_init.get(),
        summary,
        target_spectrum,
        modes,
    })
}
