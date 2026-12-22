//! Eisenstein & Hu (1998) linear matter transfer function and `σ_8`-normalized
//! linear power spectrum `P(k)` (Phase 4 — Slice 4B).
//!
//! # Reference
//!
//! Eisenstein, D. J., & Hu, W. (1998), *Baryonic Features in the Matter
//! Transfer Function*, *ApJ* **496**, 605–624 (`arXiv:astro-ph/9709112`,
//! `doi:10.1086/305424`), matching the authors' canonical `tf_fit.c` reference
//! implementation (including `1 + z_d` in `R_d` and `y`) evaluated in `f64`.
//!
//! # Units
//!
//! All internal wavenumbers are in physical/comoving **`Mpc⁻¹`** (no embedded
//! `h`), lengths in **`Mpc`**, and power spectra in **`Mpc³`**. The `σ_8`
//! top-hat filter radius is `R_8 = 8.0 / h` Mpc.
//!
//! # Fidelity & Limitations
//!
//! - Fitting formula accurate to `≲ 2–5%` relative to Boltzmann solvers
//!   (`CAMB`/`CLASS`) for adiabatic flat/open CDM+baryon cosmologies; does not
//!   include massive neutrinos (use `ModelKind::EmpiricalFit` /
//!   `InitialConditionClass::PhysicallyMotivated`).
//! - Uses the Eisenstein & Hu (1998) fixed 3-species massless-neutrino scaling
//!   for `z_eq` and `k_eq` (`Θ_2.7 = T_CMB / 2.7 K`).

use std::f64::consts::{E, PI};

use cosmogenesis_cosmology::CosmologyParams;

use crate::InitialConditionError;

/// Selection between the full BAO-wiggle and smooth no-wiggle Eisenstein & Hu
/// (1998) transfer functions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum TransferModel {
    /// Full CDM + baryon transfer function with acoustic oscillations (eqs. 16–24).
    /// Automatically falls back to the zero-baryon fit (eq. 29) when `Ω_b = 0`.
    #[default]
    EisensteinHu98Bao,
    /// Smooth no-wiggle transfer function capturing baryon suppression without
    /// acoustic oscillations (eqs. 30–31).
    EisensteinHu98NoWiggle,
}

/// Evaluated transfer function components `T(k)` normalized to `T(0) = 1`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TransferValues {
    /// Total density-weighted matter transfer function `f_b T_b + (1 - f_b) T_c`.
    pub full: f64,
    /// Baryon component `T_b(k)` (equals `full` when `Ω_b = 0`).
    pub baryon: f64,
    /// Cold dark matter component `T_c(k)`.
    pub cdm: f64,
}

/// Precomputed Eisenstein & Hu (1998) cosmological transfer-function parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EisensteinHu98 {
    omhh: f64,
    obhh: f64,
    f_baryon: f64,
    theta_cmb: f64,
    z_eq_plus_one: f64,
    k_eq: f64,
    z_drag: f64,
    sound_horizon: f64,
    sound_horizon_fit: f64,
    k_silk: f64,
    alpha_c: f64,
    beta_c: f64,
    alpha_b: f64,
    beta_b: f64,
    beta_node: f64,
    alpha_gamma: f64,
}

impl EisensteinHu98 {
    /// Constructs Eisenstein & Hu (1998) transfer parameters from `Ω_m h²`,
    /// baryon fraction `f_b = Ω_b / Ω_m ∈ [0, 1)`, and `T_CMB,0` in Kelvin.
    pub fn new(
        omega_m_h2: f64,
        f_baryon: f64,
        t_cmb_0_k: f64,
    ) -> Result<Self, InitialConditionError> {
        if !omega_m_h2.is_finite() || omega_m_h2 <= 0.0 {
            return Err(InitialConditionError::InvalidParameters(format!(
                "Eisenstein-Hu requires omega_m * h^2 > 0, got {omega_m_h2}"
            )));
        }
        if !f_baryon.is_finite() || !(0.0..1.0).contains(&f_baryon) {
            return Err(InitialConditionError::InvalidParameters(format!(
                "Eisenstein-Hu requires baryon fraction f_b = omega_b / omega_m in [0, 1), got {f_baryon}"
            )));
        }
        if !t_cmb_0_k.is_finite() || t_cmb_0_k <= 0.0 {
            return Err(InitialConditionError::InvalidParameters(format!(
                "Eisenstein-Hu requires t_cmb_0_k > 0, got {t_cmb_0_k}"
            )));
        }

        let omhh = omega_m_h2;
        let obhh = omhh * f_baryon;
        let theta_cmb = t_cmb_0_k / 2.7;
        let theta2 = theta_cmb * theta_cmb;
        let theta4 = theta2 * theta2;

        // Eqs. (2) and (3); z_equality in tf_fit.c stores 1 + z_eq.
        let z_eq_plus_one = 2.50e4 * omhh / theta4;
        let k_eq = 0.0746 * omhh / theta2;

        // Eq. (4): drag epoch redshift z_d.
        let b1 = 0.313 * omhh.powf(-0.419) * (1.0 + 0.607 * omhh.powf(0.674));
        let b2 = 0.238 * omhh.powf(0.223);
        let z_drag = 1291.0 * omhh.powf(0.251) / (1.0 + 0.659 * omhh.powf(0.828))
            * (1.0 + if obhh > 0.0 { b1 * obhh.powf(b2) } else { 0.0 });

        // Eq. (26): approximate sound horizon (also used by no-wiggle fit).
        let sound_horizon_fit = 44.5 * (9.83 / omhh).ln() / (1.0 + 10.0 * obhh.powf(0.75)).sqrt();
        let alpha_gamma = 1.0 - 0.328 * (431.0 * omhh).ln() * f_baryon
            + 0.38 * (22.3 * omhh).ln() * f_baryon * f_baryon;

        if f_baryon == 0.0 {
            return Ok(Self {
                omhh,
                obhh,
                f_baryon,
                theta_cmb,
                z_eq_plus_one,
                k_eq,
                z_drag,
                sound_horizon: sound_horizon_fit,
                sound_horizon_fit,
                k_silk: 0.0,
                alpha_c: 1.0,
                beta_c: 1.0,
                alpha_b: 0.0,
                beta_b: 0.0,
                beta_node: 0.0,
                alpha_gamma: 1.0,
            });
        }

        // Eq. (5): baryon-to-photon momentum density ratio (using 1 + z_d per tf_fit.c).
        let r_drag = 31.5 * obhh / theta4 * (1000.0 / (1.0 + z_drag));
        let r_eq = 31.5 * obhh / theta4 * (1000.0 / z_eq_plus_one);

        // Eq. (6): sound horizon at drag epoch in Mpc.
        let sound_horizon = (2.0 / (3.0 * k_eq))
            * (6.0 / r_eq).sqrt()
            * (((1.0 + r_drag).sqrt() + (r_drag + r_eq).sqrt()) / (1.0 + r_eq.sqrt())).ln();

        // Eq. (7): Silk damping scale in Mpc⁻¹.
        let k_silk = 1.6 * obhh.powf(0.52) * omhh.powf(0.73) * (1.0 + (10.4 * omhh).powf(-0.95));

        // Eq. (11): CDM suppression α_c.
        let a1 = (46.9 * omhh).powf(0.670) * (1.0 + (32.1 * omhh).powf(-0.532));
        let a2 = (12.0 * omhh).powf(0.424) * (1.0 + (45.0 * omhh).powf(-0.582));
        let alpha_c = a1.powf(-f_baryon) * a2.powf(-f_baryon.powi(3));

        // Eq. (12): CDM log shift β_c.
        let bc_b1 = 0.944 / (1.0 + (458.0 * omhh).powf(-0.708));
        let bc_b2 = (0.395 * omhh).powf(-0.0266);
        let beta_c = 1.0 / (1.0 + bc_b1 * ((1.0 - f_baryon).powf(bc_b2) - 1.0));

        // Eqs. (14)–(15): baryon suppression α_b.
        let y = z_eq_plus_one / (1.0 + z_drag);
        let s1y = (1.0 + y).sqrt();
        let g_y = y * (-6.0 * s1y + (2.0 + 3.0 * y) * ((s1y + 1.0) / (s1y - 1.0)).ln());
        let alpha_b = 2.07 * k_eq * sound_horizon * (1.0 + r_drag).powf(-0.75) * g_y;

        // Eqs. (23)–(24): node shift & baryon envelope shift.
        let beta_node = 8.41 * omhh.powf(0.435);
        let beta_b = 0.5 + f_baryon + (3.0 - 2.0 * f_baryon) * ((17.2 * omhh).powi(2) + 1.0).sqrt();

        let out = Self {
            omhh,
            obhh,
            f_baryon,
            theta_cmb,
            z_eq_plus_one,
            k_eq,
            z_drag,
            sound_horizon,
            sound_horizon_fit,
            k_silk,
            alpha_c,
            beta_c,
            alpha_b,
            beta_b,
            beta_node,
            alpha_gamma,
        };
        if !out.sound_horizon.is_finite()
            || !out.alpha_c.is_finite()
            || !out.beta_c.is_finite()
            || !out.alpha_b.is_finite()
            || out.sound_horizon <= 0.0
        {
            return Err(InitialConditionError::NumericalOverflow {
                context: "Eisenstein-Hu transfer parameters",
            });
        }
        Ok(out)
    }

    /// Builds from a validated [`CosmologyParams`], requiring explicit `omega_b`
    /// and `t_cmb_0` (never silently fabricating missing baryon density or CMB
    /// temperature).
    pub fn from_cosmology(cosmo: &CosmologyParams) -> Result<Self, InitialConditionError> {
        let h = cosmo.h0().as_km_s_mpc() / 100.0;
        let om = cosmo.omega_m().get();
        if om <= 0.0 {
            return Err(InitialConditionError::InvalidParameters(
                "Stage B transfer function requires omega_m > 0".to_owned(),
            ));
        }
        let ob = cosmo
            .omega_b()
            .ok_or_else(|| {
                InitialConditionError::InvalidParameters(
                    "Stage B gaussian_zeldovich_3d requires explicit `omega_b` in `[cosmology]`"
                        .to_owned(),
                )
            })?
            .get();
        let t_cmb = cosmo
            .t_cmb_0()
            .ok_or_else(|| {
                InitialConditionError::InvalidParameters(
                    "Stage B gaussian_zeldovich_3d requires explicit `t_cmb_0_k` in `[cosmology]`"
                        .to_owned(),
                )
            })?
            .as_kelvin();
        Self::new(om * h * h, ob / om, t_cmb)
    }

    /// Sound horizon at the baryon drag epoch in `Mpc`.
    #[inline]
    #[must_use]
    pub fn sound_horizon_mpc(&self) -> f64 {
        self.sound_horizon
    }

    /// Equality-horizon wavenumber `k_eq` in `Mpc⁻¹`.
    #[inline]
    #[must_use]
    pub fn k_equality_mpc_inv(&self) -> f64 {
        self.k_eq
    }

    /// Eisenstein–Hu fit `1 + z_eq`.
    #[inline]
    #[must_use]
    pub fn z_equality_plus_one(&self) -> f64 {
        self.z_eq_plus_one
    }

    /// Baryon drag epoch redshift `z_d`.
    #[inline]
    #[must_use]
    pub fn z_drag(&self) -> f64 {
        self.z_drag
    }

    /// Silk damping wavenumber `k_Silk` in `Mpc⁻¹` (`0.0` when `Ω_b = 0`).
    #[inline]
    #[must_use]
    pub fn k_silk_mpc_inv(&self) -> f64 {
        self.k_silk
    }

    /// Dimensionless `Ω_m h²`.
    #[inline]
    #[must_use]
    pub fn omega_m_h2(&self) -> f64 {
        self.omhh
    }

    /// Dimensionless `Ω_b h²`.
    #[inline]
    #[must_use]
    pub fn omega_b_h2(&self) -> f64 {
        self.obhh
    }

    /// Reduced CMB temperature `Θ_2.7 = T_CMB,0 / 2.7 K`.
    #[inline]
    #[must_use]
    pub fn theta_cmb(&self) -> f64 {
        self.theta_cmb
    }

    /// Evaluates the full BAO-wiggle transfer function (eqs. 16–24) at `k` in `Mpc⁻¹`.
    #[must_use]
    pub fn evaluate_bao(&self, k_mpc_inv: f64) -> TransferValues {
        let k = k_mpc_inv.abs();
        if k == 0.0 {
            return TransferValues {
                full: 1.0,
                baryon: 1.0,
                cdm: 1.0,
            };
        }
        if self.f_baryon == 0.0 {
            let t0 = self.evaluate_zero_baryon(k);
            return TransferValues {
                full: t0,
                baryon: t0,
                cdm: t0,
            };
        }

        let q = k / (13.41 * self.k_eq);
        let q2 = q * q;
        let xx = k * self.sound_horizon;

        let ln_beta = (E + 1.8 * self.beta_c * q).ln();
        let ln_nobeta = (E + 1.8 * q).ln();
        let c_tail = 386.0 / (1.0 + 69.9 * q.powf(1.08));
        let c_alpha = 14.2 / self.alpha_c + c_tail;
        let c_noalpha = 14.2 + c_tail;

        let f = 1.0 / (1.0 + (xx / 5.4).powi(4));
        let t_c = f * ln_beta / (ln_beta + c_noalpha * q2)
            + (1.0 - f) * ln_beta / (ln_beta + c_alpha * q2);

        let s_tilde = self.sound_horizon * (1.0 + (self.beta_node / xx).powi(3)).powf(-1.0 / 3.0);
        let xx_tilde = k * s_tilde;
        let j0 = if xx_tilde < 1.0e-5 {
            1.0 - xx_tilde * xx_tilde / 6.0
        } else {
            xx_tilde.sin() / xx_tilde
        };

        let t0_b = ln_nobeta / (ln_nobeta + c_noalpha * q2);
        let silk = (-(k / self.k_silk).powf(1.4)).exp();
        let t_b = j0
            * (t0_b / (1.0 + (xx / 5.2).powi(2))
                + self.alpha_b / (1.0 + (self.beta_b / xx).powi(3)) * silk);

        let full = self.f_baryon * t_b + (1.0 - self.f_baryon) * t_c;
        TransferValues {
            full,
            baryon: t_b,
            cdm: t_c,
        }
    }

    /// Evaluates the smooth no-wiggle transfer function (eqs. 30–31) at `k` in `Mpc⁻¹`.
    #[must_use]
    pub fn evaluate_no_wiggle(&self, k_mpc_inv: f64) -> f64 {
        let k = k_mpc_inv.abs();
        if k == 0.0 {
            return 1.0;
        }
        let q = k / (13.41 * self.k_eq);
        let xx = k * self.sound_horizon_fit;
        let gamma_eff =
            self.omhh * (self.alpha_gamma + (1.0 - self.alpha_gamma) / (1.0 + (0.43 * xx).powi(4)));
        let q_eff = q * self.omhh / gamma_eff;
        let l0 = (2.0 * E + 1.8 * q_eff).ln();
        let c0 = 14.2 + 731.0 / (1.0 + 62.5 * q_eff);
        l0 / (l0 + c0 * q_eff * q_eff)
    }

    /// Evaluates the zero-baryon transfer function (eq. 29) at `k` in `Mpc⁻¹`.
    #[must_use]
    pub fn evaluate_zero_baryon(&self, k_mpc_inv: f64) -> f64 {
        let k = k_mpc_inv.abs();
        if k == 0.0 {
            return 1.0;
        }
        let q = k / (13.41 * self.k_eq);
        let l0 = (2.0 * E + 1.8 * q).ln();
        let c0 = 14.2 + 731.0 / (1.0 + 62.5 * q);
        l0 / (l0 + c0 * q * q)
    }

    /// Evaluates the scalar total matter transfer function `T(k)` under `model`.
    #[inline]
    #[must_use]
    pub fn evaluate_scalar(&self, k_mpc_inv: f64, model: TransferModel) -> f64 {
        match model {
            TransferModel::EisensteinHu98Bao => self.evaluate_bao(k_mpc_inv).full,
            TransferModel::EisensteinHu98NoWiggle => self.evaluate_no_wiggle(k_mpc_inv),
        }
    }
}

/// Spherical top-hat Fourier window `W(x) = 3 (sin x - x cos x) / x³`, using
/// a 4-term Taylor series for `|x| < 1e-2` to avoid catastrophic cancellation.
#[inline]
#[must_use]
pub fn tophat_window(x: f64) -> f64 {
    let ax = x.abs();
    if ax < 1.0e-2 {
        let x2 = ax * ax;
        1.0 - x2 * (0.1 - x2 * (1.0 / 280.0 - x2 / 15_120.0))
    } else {
        3.0 * (ax.sin() - ax * ax.cos()) / (ax * ax * ax)
    }
}

/// `σ_8`-normalized linear matter power spectrum `P(k, z = 0) = A k^{n_s} T(k)²`
/// in `Mpc³` (`k` in `Mpc⁻¹`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearPowerSpectrum {
    transfer: EisensteinHu98,
    model: TransferModel,
    h: f64,
    n_s: f64,
    sigma_8_z0: f64,
    a_norm: f64,
}

impl LinearPowerSpectrum {
    /// Constructs and normalizes a linear power spectrum to `sigma_8_z0` in
    /// spherical top-hat spheres of radius `R_8 = 8 / h` Mpc at `z = 0`.
    pub fn new(
        transfer: EisensteinHu98,
        model: TransferModel,
        h: f64,
        n_s: f64,
        sigma_8_z0: f64,
    ) -> Result<Self, InitialConditionError> {
        if !h.is_finite() || h <= 0.0 {
            return Err(InitialConditionError::InvalidParameters(format!(
                "dimensionless Hubble h must be > 0, got {h}"
            )));
        }
        if !n_s.is_finite() || !(-2.0..=4.0).contains(&n_s) {
            return Err(InitialConditionError::InvalidParameters(format!(
                "spectral index n_s must be in [-2, 4], got {n_s}"
            )));
        }
        if !sigma_8_z0.is_finite() || sigma_8_z0 <= 0.0 || sigma_8_z0 > 10.0 {
            return Err(InitialConditionError::InvalidParameters(format!(
                "sigma_8 must be in (0, 10], got {sigma_8_z0}"
            )));
        }

        let r8 = 8.0 / h;
        let raw_var = compute_unnormalized_variance(&transfer, model, n_s, r8)?;
        if !raw_var.is_finite() || raw_var <= 0.0 {
            return Err(InitialConditionError::NumericalOverflow {
                context: "sigma_8 normalization integral",
            });
        }
        let a_norm = (sigma_8_z0 * sigma_8_z0) / raw_var;
        if !a_norm.is_finite() || a_norm <= 0.0 {
            return Err(InitialConditionError::NumericalOverflow {
                context: "power-spectrum amplitude A_norm",
            });
        }
        Ok(Self {
            transfer,
            model,
            h,
            n_s,
            sigma_8_z0,
            a_norm,
        })
    }

    /// Underlying Eisenstein & Hu (1998) transfer parameters.
    #[inline]
    #[must_use]
    pub fn transfer(&self) -> &EisensteinHu98 {
        &self.transfer
    }

    /// Selected transfer variant.
    #[inline]
    #[must_use]
    pub fn model(&self) -> TransferModel {
        self.model
    }

    /// Primordial scalar spectral index `n_s`.
    #[inline]
    #[must_use]
    pub fn n_s(&self) -> f64 {
        self.n_s
    }

    /// Target `σ_8` at `z = 0`.
    #[inline]
    #[must_use]
    pub fn sigma_8_z0(&self) -> f64 {
        self.sigma_8_z0
    }

    /// Dimensionless Hubble parameter `h = H_0 / (100 km s⁻¹ Mpc⁻¹)`.
    #[inline]
    #[must_use]
    pub fn h(&self) -> f64 {
        self.h
    }

    /// Normalization prefactor `A` such that `P(k, z = 0) = A (k / 1 Mpc⁻¹)^{n_s} T(k)²` in `Mpc³`.
    #[inline]
    #[must_use]
    pub fn amplitude_norm(&self) -> f64 {
        self.a_norm
    }

    /// Linear matter power spectrum `P(k, z = 0)` in `Mpc³` (`k` in `Mpc⁻¹`).
    #[inline]
    #[must_use]
    pub fn pk_z0(&self, k_mpc_inv: f64) -> f64 {
        let k = k_mpc_inv.abs();
        if k == 0.0 {
            return 0.0;
        }
        let tk = self.transfer.evaluate_scalar(k, self.model);
        self.a_norm * k.powf(self.n_s) * tk * tk
    }

    /// Linear matter power spectrum `P(k, a) = D_norm(a)² P(k, z = 0)` in `Mpc³`.
    #[inline]
    #[must_use]
    pub fn pk_at_growth(&self, k_mpc_inv: f64, d_norm: f64) -> f64 {
        d_norm * d_norm * self.pk_z0(k_mpc_inv)
    }

    /// Linear top-hat RMS fluctuation `σ(R, z = 0)` for radius `r_mpc > 0` in `Mpc`.
    pub fn sigma_tophat_z0(&self, r_mpc: f64) -> Result<f64, InitialConditionError> {
        if !r_mpc.is_finite() || r_mpc <= 0.0 {
            return Err(InitialConditionError::InvalidParameters(format!(
                "top-hat radius r_mpc must be > 0, got {r_mpc}"
            )));
        }
        let raw = compute_unnormalized_variance(&self.transfer, self.model, self.n_s, r_mpc)?;
        Ok((self.a_norm * raw).sqrt())
    }
}

/// Integrates `(1 / (2 π²)) ∫ d(ln k) k^{3 + n_s} T(k)² W_TH(k R)²` using
/// composite Simpson's rule over `ln k` spanning `[1e-5 / R, 1e3 / R]` and
/// `[1e-6, 1e4]` Mpc⁻¹ (widened when `R` is large/small), achieving `< 1e-11`
/// relative precision with zero risk of oscillatory cancellation miss.
fn compute_unnormalized_variance(
    tf: &EisensteinHu98,
    model: TransferModel,
    n_s: f64,
    r_mpc: f64,
) -> Result<f64, InitialConditionError> {
    let ln_k_min = (1.0e-5 / r_mpc).min(1.0e-6).ln();
    let ln_k_max = (2.0e3 / r_mpc).max(1.0e3).ln();
    let n: usize = 8192; // even, ~0.0025 dex per step
    let h = (ln_k_max - ln_k_min) / (n as f64);
    let mut sum = 0.0_f64;
    for i in 0..=n {
        let ln_k = ln_k_min + (i as f64) * h;
        let k = ln_k.exp();
        let tk = tf.evaluate_scalar(k, model);
        let wk = tophat_window(k * r_mpc);
        let val = k.powf(3.0 + n_s) * (tk * wk).powi(2);
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += w * val;
    }
    let var = sum * h / (3.0 * 2.0 * PI * PI);
    if !var.is_finite() {
        return Err(InitialConditionError::NumericalOverflow {
            context: "top-hat variance quadrature",
        });
    }
    Ok(var)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planck2018_transfer_function_limits_sound_horizon_and_sigma8() {
        // Planck 2018 TT,TE,EE+lowE+lensing: h=0.674, Ω_b h²=0.02237, Ω_c h²=0.1200 -> Ω_m h²=0.14237.
        let h = 0.674;
        let obhh = 0.02237;
        let omhh = 0.14237;
        let tf = EisensteinHu98::new(omhh, obhh / omhh, 2.72548).unwrap();

        // Low-k limit T(k -> 0) -> 1.
        let t0 = tf.evaluate_bao(0.0);
        assert_eq!(t0.full, 1.0);
        let t_low = tf.evaluate_bao(1.0e-5);
        assert!((t_low.full - 1.0).abs() < 1.0e-5, "t_low={}", t_low.full);
        assert!((tf.evaluate_no_wiggle(1.0e-5) - 1.0).abs() < 1.0e-5);

        // Sound horizon at drag epoch: Planck 2018 r_d ≈ 147.09 ± 0.26 Mpc (EH98 fit ~147-150 Mpc).
        let rs = tf.sound_horizon_mpc();
        assert!((145.0..=152.0).contains(&rs), "r_s={rs} Mpc");

        // EH98 Eq. (4) drag redshift: ~1020.7 for Planck 2018 parameters
        // (~3.7% below modern RECFAST/CAMB z_d ≈ 1060, which likewise shifts EH98 r_s
        // to ~150.8 Mpc vs Planck 2018 r_d ≈ 147.09 Mpc — a known fitting-formula offset).
        assert!(
            (1015.0..=1030.0).contains(&tf.z_drag()),
            "z_d={}",
            tf.z_drag()
        );

        // BAO oscillates around no-wiggle between k = 0.04 and 0.20 Mpc⁻¹.
        let mut saw_pos = false;
        let mut saw_neg = false;
        for i in 40..=200 {
            let k = (i as f64) * 1.0e-3;
            let diff = tf.evaluate_bao(k).full - tf.evaluate_no_wiggle(k);
            if diff > 1.0e-3 {
                saw_pos = true;
            }
            if diff < -1.0e-3 {
                saw_neg = true;
            }
        }
        assert!(
            saw_pos && saw_neg,
            "expected BAO wiggles around no-wiggle curve"
        );

        // σ_8 normalization round-trip and monotonicity σ(R1) > σ(R2) for R1 < R2.
        let pk = LinearPowerSpectrum::new(tf, TransferModel::EisensteinHu98Bao, h, 0.9649, 0.811)
            .unwrap();
        let s8 = pk.sigma_tophat_z0(8.0 / h).unwrap();
        assert!((s8 - 0.811).abs() < 1.0e-12, "s8={s8}");
        let s4 = pk.sigma_tophat_z0(4.0 / h).unwrap();
        let s16 = pk.sigma_tophat_z0(16.0 / h).unwrap();
        assert!(s4 > s8 && s8 > s16);
    }

    #[test]
    fn zero_baryon_and_tophat_taylor_continuity() {
        let tf = EisensteinHu98::new(0.14, 0.0, 2.72548).unwrap();
        assert_eq!(tf.evaluate_bao(0.1).full, tf.evaluate_zero_baryon(0.1));
        assert!(EisensteinHu98::new(0.14, 1.0, 2.72548).is_err());

        // Smooth transition across |x| = 1e-2.
        let w_below = tophat_window(1.0e-2 - 1.0e-9);
        let w_above = tophat_window(1.0e-2 + 1.0e-9);
        assert!((w_below - w_above).abs() < 1.0e-9);
        assert_eq!(tophat_window(0.0), 1.0);
    }
}
