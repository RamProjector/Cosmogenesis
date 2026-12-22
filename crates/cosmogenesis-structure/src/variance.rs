//! Mass-variance models `S(M) = σ²(M)` for the merger-tree generator.
//!
//! Real cosmology enters through [`BbksVariance`]: the BBKS CDM transfer
//! function (Bardeen et al. 1986) with the Sugiyama shape parameter,
//! normalized to `σ₈`, integrated through the spherical top-hat window
//! `W(x) = 3(sin x − x cos x)/x³`:
//! `σ²(R) = (1/2π²) ∫ k² P(k) W²(kR) dk`, `R(M) = (3M/(4πρ̄))^(1/3)`.

use cosmogenesis_core::CoreError;

/// Linear density variance as a function of halo mass.
pub trait MassVariance {
    /// `S(M) = σ²(M)`, the mass variance (dimensionless).
    fn s_of_m(&self, mass_msun: f64) -> f64;
    /// Inverse of [`Self::s_of_m`] (solar masses).
    fn m_of_s(&self, s: f64) -> f64;
}

/// Power-law variance `S(M) = σ₀² · (M/M₀)^(−slope)` (analytic model).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PowerLawVariance {
    /// `S = σ²` at the pivot mass.
    pub sigma_sq_at_m0: f64,
    /// Pivot mass, solar masses.
    pub m0_msun: f64,
    /// Slope: `S ∝ M^(−slope)`.
    pub slope: f64,
}

impl MassVariance for PowerLawVariance {
    fn s_of_m(&self, mass_msun: f64) -> f64 {
        self.sigma_sq_at_m0 * (mass_msun / self.m0_msun).powf(-self.slope)
    }
    fn m_of_s(&self, s: f64) -> f64 {
        self.m0_msun * (s / self.sigma_sq_at_m0).powf(-1.0 / self.slope)
    }
}

/// Log–log interpolated table of `S(M)` (deterministic; clamped at the
/// boundaries). Samples must have positive finite masses and variances.
#[derive(Debug, Clone, PartialEq)]
pub struct TabulatedVariance {
    ln_m: Vec<f64>,
    ln_s: Vec<f64>,
}

impl TabulatedVariance {
    /// Builds a table from `(mass_msun, S)` samples (sorted internally).
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for empty input or non-positive/non-finite
    /// values.
    pub fn from_samples(mut samples: Vec<(f64, f64)>) -> Result<Self, CoreError> {
        if samples.is_empty() {
            return Err(CoreError::OutOfRange {
                quantity: "variance samples",
                constraint: "non-empty",
                value: 0.0,
            });
        }
        for (m, s) in &samples {
            if !(m.is_finite() && *m > 0.0 && s.is_finite() && *s > 0.0) {
                return Err(CoreError::OutOfRange {
                    quantity: "variance sample",
                    constraint: "finite and > 0",
                    value: *m,
                });
            }
        }
        samples.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let ln_m = samples.iter().map(|(m, _)| m.ln()).collect();
        let ln_s = samples.iter().map(|(_, s)| s.ln()).collect();
        Ok(Self { ln_m, ln_s })
    }

    fn interp_ln_s(&self, ln_m: f64) -> f64 {
        let n = self.ln_m.len();
        if n == 1 || ln_m <= self.ln_m[0] {
            return self.ln_s[0];
        }
        if ln_m >= self.ln_m[n - 1] {
            return self.ln_s[n - 1];
        }
        let mut k = 1;
        while k < n && self.ln_m[k] < ln_m {
            k += 1;
        }
        let (m_lo, s_lo) = (self.ln_m[k - 1], self.ln_s[k - 1]);
        let (m_hi, s_hi) = (self.ln_m[k], self.ln_s[k]);
        let t = (ln_m - m_lo) / (m_hi - m_lo);
        s_lo + t * (s_hi - s_lo)
    }
}

impl MassVariance for TabulatedVariance {
    fn s_of_m(&self, mass_msun: f64) -> f64 {
        self.interp_ln_s(mass_msun.ln()).exp()
    }
    fn m_of_s(&self, s: f64) -> f64 {
        // S decreases with M: invert the same log–log table.
        let target = s.ln();
        let n = self.ln_s.len();
        if n == 1 {
            return self.ln_m[0].exp();
        }
        for k in 1..n {
            let (s_hi, s_lo) = (self.ln_s[k - 1], self.ln_s[k]);
            if target <= s_hi && target >= s_lo {
                let t = if (s_hi - s_lo).abs() > 0.0 {
                    (s_hi - target) / (s_hi - s_lo)
                } else {
                    0.5
                };
                let ln_m = self.ln_m[k - 1] + t * (self.ln_m[k] - self.ln_m[k - 1]);
                return ln_m.exp();
            }
        }
        if target > self.ln_s[0] {
            self.ln_m[0].exp()
        } else {
            self.ln_m[n - 1].exp()
        }
    }
}

/// Cosmological parameters for [`BbksVariance`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BbksParams {
    /// Matter density parameter `Ω_m`.
    pub omega_m: f64,
    /// Baryon density parameter `Ω_b` (Sugiyama shape correction).
    pub omega_b: f64,
    /// Hubble parameter `h = H₀ / 100 km s⁻¹ Mpc⁻¹`.
    pub h: f64,
    /// Scalar spectral index `n_s`.
    pub n_s: f64,
    /// Linear amplitude on `R = 8 h⁻¹ Mpc` at `z = 0`.
    pub sigma8: f64,
}

impl Default for BbksParams {
    fn default() -> Self {
        // Planck-2018-like flat ΛCDM (documented defaults).
        Self {
            omega_m: 0.315,
            omega_b: 0.049,
            h: 0.674,
            n_s: 0.965,
            sigma8: 0.811,
        }
    }
}

/// BBKS CDM transfer function normalized to `σ₈` (Bardeen et al. 1986;
/// Sugiyama shape parameter), tabulated in `S(M)` at construction.
#[derive(Debug, Clone, PartialEq)]
pub struct BbksVariance {
    params: BbksParams,
    inner: TabulatedVariance,
}

impl BbksVariance {
    /// Number of `k` samples in the `σ²(R)` integral (fixed: determinism).
    const K_SAMPLES: usize = 4096;
    /// Number of `M` samples in the `S(M)` table (fixed: determinism).
    const M_SAMPLES: usize = 256;

    /// BBKS transfer function `T(q)` with `q = k/Γ`,
    /// `Γ = Ω_m h exp(−Ω_b(1 + 2h/Ω_m))` (k in Mpc⁻¹).
    fn transfer(k_mpc_inv: f64, gamma_mpc_inv: f64) -> f64 {
        let q = k_mpc_inv / gamma_mpc_inv;
        let l = (1.0 + 2.34 * q).ln();
        let denom = 2.34
            * q
            * (1.0 + 3.89 * q + (16.1 * q).powi(2) + (5.46 * q).powi(3) + (6.71 * q).powi(4))
                .powf(0.25);
        if denom == 0.0 { 1.0 } else { l / denom }
    }

    fn top_hat_w(x: f64) -> f64 {
        if x.abs() < 1.0e-4 {
            1.0 - x * x / 10.0
        } else {
            3.0 * (x.sin() - x * x.cos()) / (x * x * x)
        }
    }

    /// Unnormalized `σ²(R) = (1/2π²) ∫ k² k^{n_s} T²(k) W²(kR) dk`
    /// over the fixed log-k grid (deterministic).
    fn sigma_sq_unnorm(r_mpc: f64, gamma_mpc_inv: f64, n_s: f64) -> f64 {
        let ln_k_lo = (1.0e-5_f64).ln();
        let ln_k_hi = (1.0e3_f64).ln();
        let n = Self::K_SAMPLES;
        let mut total = 0.0;
        let mut prev = 0.0;
        for i in 0..=n {
            let ln_k = ln_k_lo + (ln_k_hi - ln_k_lo) * (i as f64 / n as f64);
            let k = ln_k.exp();
            let p_unnorm = k.powf(n_s) * Self::transfer(k, gamma_mpc_inv).powi(2);
            let w = k * k * p_unnorm * Self::top_hat_w(k * r_mpc).powi(2) * k; // dk = k dlnk
            if i > 0 {
                total += 0.5 * (prev + w) * (ln_k_hi - ln_k_lo) / n as f64;
            }
            prev = w;
        }
        total / (2.0 * std::f64::consts::PI * std::f64::consts::PI)
    }

    /// Builds the normalized `S(M)` table from the cosmology.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for non-positive/non-finite parameters.
    pub fn new(params: BbksParams) -> Result<Self, CoreError> {
        for (name, v) in [
            ("omega_m", params.omega_m),
            ("omega_b", params.omega_b),
            ("h", params.h),
            ("n_s", params.n_s),
            ("sigma8", params.sigma8),
        ] {
            if !(v.is_finite() && v > 0.0) {
                return Err(CoreError::OutOfRange {
                    quantity: name,
                    constraint: "finite and > 0",
                    value: v,
                });
            }
        }
        let gamma = params.omega_m
            * params.h
            * (-params.omega_b * (1.0 + 2.0 * params.h / params.omega_m)).exp();
        // ρ̄ = Ω_m ρ_crit, ρ_crit = 2.775e11 h² M⊙/Mpc³.
        let rho_bar = params.omega_m * 2.775e11 * params.h * params.h;
        let r8_mpc = 8.0 / params.h;
        let s8_unnorm = Self::sigma_sq_unnorm(r8_mpc, gamma, params.n_s);
        if s8_unnorm <= 0.0 {
            return Err(CoreError::OutOfRange {
                quantity: "sigma8 integral",
                constraint: "> 0",
                value: s8_unnorm,
            });
        }
        let amp = (params.sigma8 * params.sigma8) / s8_unnorm;

        let mut samples = Vec::with_capacity(Self::M_SAMPLES);
        for i in 0..Self::M_SAMPLES {
            let t = i as f64 / (Self::M_SAMPLES - 1) as f64;
            let ln_m = (1.0e6_f64).ln() + t * ((1.0e18_f64).ln() - (1.0e6_f64).ln());
            let m = ln_m.exp();
            let r_mpc = (3.0 * m / (4.0 * std::f64::consts::PI * rho_bar)).cbrt();
            samples.push((m, amp * Self::sigma_sq_unnorm(r_mpc, gamma, params.n_s)));
        }
        Ok(Self {
            params,
            inner: TabulatedVariance::from_samples(samples)?,
        })
    }

    /// The cosmology used.
    #[must_use]
    pub fn params(&self) -> &BbksParams {
        &self.params
    }

    /// `σ(R)` from the normalized integral itself (same fixed quadrature as
    /// construction — exact for `R = 8 h⁻¹ Mpc` by construction of `amp`).
    #[must_use]
    pub fn sigma_sq_at_radius_mpc(&self, r_mpc: f64) -> f64 {
        let gamma = self.params.omega_m
            * self.params.h
            * (-self.params.omega_b * (1.0 + 2.0 * self.params.h / self.params.omega_m)).exp();
        let r8 = 8.0 / self.params.h;
        let s8_unnorm = Self::sigma_sq_unnorm(r8, gamma, self.params.n_s);
        let amp = (self.params.sigma8 * self.params.sigma8) / s8_unnorm;
        amp * Self::sigma_sq_unnorm(r_mpc, gamma, self.params.n_s)
    }
}

impl MassVariance for BbksVariance {
    fn s_of_m(&self, mass_msun: f64) -> f64 {
        self.inner.s_of_m(mass_msun)
    }
    fn m_of_s(&self, s: f64) -> f64 {
        self.inner.m_of_s(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// σ(R = 8 h⁻¹ Mpc) equals σ₈ by construction of `amp` (same fixed
    /// quadrature both sides — exact to machine precision).
    #[test]
    fn bbks_sigma8_normalization_round_trip() {
        let p = BbksParams::default();
        let v = BbksVariance::new(p).unwrap();
        let r8 = 8.0 / p.h;
        let s8 = v.sigma_sq_at_radius_mpc(r8);
        assert!(
            (s8 - p.sigma8 * p.sigma8).abs() <= 1.0e-12 * p.sigma8 * p.sigma8,
            "σ²(8 h⁻¹ Mpc) = {s8} must equal σ₈² = {}",
            p.sigma8 * p.sigma8
        );
    }

    /// `S(M)` is positive, finite, and strictly decreasing across the
    /// tabulated mass range; `m_of_s` inverts `s_of_m`.
    #[test]
    fn bbks_s_of_m_decreases_and_inverts() {
        let v = BbksVariance::new(BbksParams::default()).unwrap();
        let mut prev = f64::INFINITY;
        for e in 8..17 {
            let m = 10_f64.powi(e);
            let s = v.s_of_m(m);
            assert!(s.is_finite() && s > 0.0, "S({m}) = {s}");
            assert!(s < prev, "S(M) must decrease: S({m}) = {s} vs {prev}");
            prev = s;
            let back = v.m_of_s(s);
            let rel = (back - m).abs() / m;
            assert!(rel < 1.0e-2, "m_of_s(s_of_m({m})) = {back}, rel {rel}");
        }
    }

    /// Rejected inputs: non-positive/non-finite parameters and empty or
    /// invalid tabulated samples.
    #[test]
    fn rejects_non_physical_inputs() {
        assert!(
            BbksVariance::new(BbksParams {
                sigma8: 0.0,
                ..BbksParams::default()
            })
            .is_err()
        );
        assert!(TabulatedVariance::from_samples(vec![]).is_err());
        assert!(TabulatedVariance::from_samples(vec![(1.0e12, -1.0)]).is_err());
        assert!(
            PowerLawVariance {
                sigma_sq_at_m0: 0.25,
                m0_msun: 1.0e12,
                slope: 1.0,
            }
            .m_of_s(0.25)
            .is_finite()
        );
    }

    /// Single-sample tables are constant maps (boundary clamp).
    #[test]
    fn tabulated_single_sample_clamps() {
        let t = TabulatedVariance::from_samples(vec![(1.0e12, 0.5)]).unwrap();
        let s = t.s_of_m(1.0);
        assert!((s - 0.5).abs() <= 1.0e-12, "got {s}");
        let back = t.m_of_s(9.0);
        assert!((back - 1.0e12).abs() <= 1.0e-9 * 1.0e12, "got {back}");
    }
}
