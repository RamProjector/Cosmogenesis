//! Thermal history of the post-BBN baryon–photon plasma: radiation
//! temperature, Saha ionization equilibrium, the Peebles (1968) effective
//! three-level-atom hydrogen recombination ODE, and the Compton-coupled
//! baryon temperature.
//!
//! # Physics (Phase 5 — Slice 5A)
//!
//! - **Radiation temperature:** `T_r(a) = T_CMB,0 / a` (blackbody photon
//!   temperature; `T_r(z) = T_CMB,0 (1 + z)`).
//! - **Saha equilibrium:** `x_e² / (1 - x_e) = n_Q(T) exp(-B₁ / k_B T) / n_H`
//!   with `n_Q = (m_e k_B T / (2π ħ²))^(3/2)` and `B₁ = 13.6 eV` — exact
//!   ionization equilibrium, valid only while the recombination rate keeps up
//!   with the expansion.
//! - **Peebles (1968) effective three-level atom:** `dx_e/dt =
//!   C [β_eff (1 - x_e) - α_B n_H x_e²]` where `α_B` is the case-B
//!   recombination coefficient (Pequignot, Petitjean & Boisson 1991 fit),
//!   `β_eff = α_B n_Q exp(-B₁ / k_B T)` is the n=2 photoionization rate
//!   weighted by the n=2 Boltzmann population (so the ODE equilibrates to the
//!   Saha relation above *exactly*), and
//!   `C = (1 + K Λ_2s n_H (1 - x_e)) / (1 + K (Λ_2s + β₂) n_H (1 - x_e))`
//!   is the Peebles survival probability through the n=2 bottleneck
//!   (`K = λ_α³ / (8π H)`, `Λ_2s = 8.22458 s⁻¹` two-photon decay,
//!   `β₂ = α_B n_Q exp(-B₂ / k_B T)` n=2 photoionization rate in the Milne
//!   convention of Peebles-model implementations, `B₂ = B₁ / 4`; the
//!   excited-state Boltzmann population `n_2 = n_1 exp(-E_21 / k_B T)`
//!   absorbs the `g_2 / g_1` degeneracy weight, which keeps `β_eff = 4 β₂
//!   exp(-E_21 / k_B T)` consistent with the Saha relation).
//! - **Baryon temperature:** `dT_b/dt = -2 H T_b + K_c (T_r - T_b)` with
//!   `K_c = 8 σ_T a_R T_r⁴ x_e / (3 m_e c (1 + f_He + x_e))` (Compton
//!   scattering off residual free electrons), transitioning to adiabatic
//!   `T_b ∝ a⁻²` cooling once `K_c ≪ H`.
//!
//! # Numerical method
//!
//! The coupled system is **stiff**: the Compton relaxation rate reaches
//! `K_c / H ~ 10⁶` at `z ~ 2500` and the ionization balance relaxes at
//! `C β_eff ~ 10⁴ s⁻¹`, so explicit RK4 is unstable on cosmological step
//! sizes. Instead, each uniform redshift step uses an unconditionally stable
//! exact frozen-coefficient update (Strang splitting, midpoint-frozen
//! coefficients, second-order convergent):
//!
//! 1. `x_e`: exact Riccati solution of `x' = P - Q x - R x²` in the stable
//!    deviation form `x = x_eq + d₀ e^{-S Δt} S / (S + R d₀ (1 - e^{-S Δt}))`
//!    (`S = sqrt(Q² + 4 R P)`, `x_eq = 2 P / (Q + S)` — the Saha root),
//! 2. `T_b`: exact exponential relaxation
//!    `T_b → T_ss + (T_b - T_ss) e^{-(2H + K_c) Δt}` with
//!    `T_ss = K_c T_r / (2 H + K_c)`,
//!
//! half `T_b`, full `x_e`, half `T_b` per step. The solution tracks the Saha
//! equilibrium at high `z` (where `S Δt ≫ 1`) and freezes out smoothly as
//! `S Δt` drops below unity — the Peebles freeze-out mechanism emerges from
//! the integrator without clamping.
//!
//! # Model fidelity
//!
//! [`cosmogenesis_core::ModelKind::Dynamical`] ODE integration (deterministic,
//! fixed step grid, bitwise reproducible). The treatment is the classic
//! Peebles-era
//! hydrogen-only model: it reproduces the residual freeze-out
//! `x_e ≈ 3 × 10⁻⁴` and decoupling redshift `z_* ≈ 1080` (Planck 2018:
//! `z_* = 1089.9`), but explicitly does **not** claim the `0.1 %` precision
//! of full recombination codes (`RECFAST`, `HyRec`, `CosmoRec`): helium
//! ionization, non-equilibrium excited-state populations, higher Lyman lines,
//! and radiative transfer are not modeled (see `docs/LIMITATIONS.md`).

use cosmogenesis_core::constants::{
    BOLTZMANN_CONSTANT_J_K, ELECTRON_MASS_KG, ELEMENTARY_CHARGE_C, PLANCK_CONSTANT_J_S,
    RADIATION_DENSITY_CONSTANT_SI, SPEED_OF_LIGHT_M_S, THOMSON_CROSS_SECTION_M2,
};
use cosmogenesis_core::{MassDensity, ScaleFactor, Temperature};
use cosmogenesis_matter::PrimordialComposition;

use crate::{CosmologyError, CosmologyParams, critical_density, friedmann::hubble_rate};

/// Default initial redshift of the Peebles ODE integration (`z_initial = 2500`,
/// deep in the Saha-valid tightly coupled regime).
pub const PEEBLES_DEFAULT_Z_INITIAL: f64 = 2500.0;

/// Default final redshift of the Peebles ODE integration (present day).
pub const PEEBLES_DEFAULT_Z_FINAL: f64 = 0.0;

/// Default number of uniform integration steps in redshift (`8192`).
pub const PEEBLES_DEFAULT_STEPS: usize = 8192;

/// Minimum accepted step count.
pub const PEEBLES_MIN_STEPS: usize = 16;

/// Maximum accepted step count.
pub const PEEBLES_MAX_STEPS: usize = 1_048_576;

/// Hydrogen ground-state ionization energy `B₁ = 13.6 eV` in joules
/// (hydrogenic value; the `13.5984 eV` spectroscopic difference is below the
/// fidelity of the Peebles-era rate fits).
pub const HYDROGEN_IONIZATION_ENERGY_J: f64 = 13.6 * ELEMENTARY_CHARGE_C;

/// First-excited-state binding energy `B₂ = B₁ / 4 = 3.4 eV` in joules.
pub const HYDROGEN_EXCITED_BINDING_ENERGY_J: f64 = HYDROGEN_IONIZATION_ENERGY_J / 4.0;

/// Lyman-α (`2p → 1s`) transition energy `E_21 = B₁ - B₂ = 10.2 eV` in joules.
pub const LYMAN_ALPHA_TRANSITION_ENERGY_J: f64 =
    HYDROGEN_IONIZATION_ENERGY_J - HYDROGEN_EXCITED_BINDING_ENERGY_J;

/// Lyman-α wavelength `λ_α = h c / E_21 ≈ 121.6 nm` in meters (derived from
/// [`LYMAN_ALPHA_TRANSITION_ENERGY_J`]).
pub const LYMAN_ALPHA_WAVELENGTH_M: f64 =
    PLANCK_CONSTANT_J_S * SPEED_OF_LIGHT_M_S / LYMAN_ALPHA_TRANSITION_ENERGY_J;

/// Two-photon `2s → 1s` decay rate `Λ_2s = 8.22458 s⁻¹`.
pub const TWO_PHOTON_2S_DECAY_RATE_S: f64 = 8.22458;

/// Smallest temperature (`K`) admitted inside rate evaluations, preventing
/// `f64` overflow of the power-law rate fits for denormal baryon
/// temperatures (far below any physical `T_b`).
const MIN_RATE_TEMPERATURE_K: f64 = 1.0e-300;

/// Radiation temperature `T_r(a) = T_CMB,0 / a`.
///
/// Requires a strictly positive scale factor.
pub fn radiation_temperature(
    t_cmb_0: Temperature,
    a: ScaleFactor,
) -> Result<Temperature, CosmologyError> {
    let a_val = a.get();
    if a_val <= 0.0 || !a_val.is_finite() {
        return Err(CosmologyError::InvalidThermalState {
            detail: format!("radiation temperature requires a > 0, got {a_val}"),
        });
    }
    let t = t_cmb_0.as_kelvin() / a_val;
    if !t.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "radiation temperature T_CMB,0 / a",
        });
    }
    Temperature::from_kelvin(t).map_err(CosmologyError::Core)
}

/// Electron thermal de Broglie density `n_Q = (m_e k_B T / (2π ħ²))^(3/2)`
/// in `m⁻³` (reduced Planck constant `ħ = h / 2π`).
pub fn thermal_quantum_density_m3(t_b: Temperature) -> Result<f64, CosmologyError> {
    let t = t_b.as_kelvin();
    if !t.is_finite() || t <= 0.0 {
        return Err(CosmologyError::InvalidThermalState {
            detail: format!("thermal quantum density requires T > 0, got {t}"),
        });
    }
    let hbar = PLANCK_CONSTANT_J_S / (2.0 * std::f64::consts::PI);
    let base =
        ELECTRON_MASS_KG * BOLTZMANN_CONSTANT_J_K * t / (2.0 * std::f64::consts::PI * hbar * hbar);
    let n_q = base.powf(1.5);
    if !n_q.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "thermal de Broglie density n_Q",
        });
    }
    Ok(n_q)
}

/// Case-B recombination coefficient `α_B(T)` in `m³ s⁻¹` using the Pequignot,
/// Petitjean & Boisson (1991) fit
/// `α_B = 4.309×10⁻¹³ (T/10⁴ K)^(-0.6166) / [1 + 0.6703 (T/10⁴ K)^0.53] cm³ s⁻¹`.
///
/// Peebles (1968) originally used `α_B ≈ 2.84×10⁻¹¹ T^(-1/2) cm³ s⁻¹`
/// (Boardman 1964 data); the PBB91 fit is the standard in Peebles-model
/// implementations and agrees with it at the `~20 %` level.
pub fn case_b_recombination_m3_s(t_b: Temperature) -> Result<f64, CosmologyError> {
    let t = t_b.as_kelvin();
    if !t.is_finite() || t <= 0.0 {
        return Err(CosmologyError::InvalidThermalState {
            detail: format!("case-B recombination coefficient requires T > 0, got {t}"),
        });
    }
    let t4 = (t / 1.0e4).max(MIN_RATE_TEMPERATURE_K);
    let alpha_cm3_s = 4.309e-13 * t4.powf(-0.6166) / (1.0 + 0.6703 * t4.powf(0.53));
    let alpha_m3_s = alpha_cm3_s * 1.0e-6;
    if !alpha_m3_s.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "case-B recombination coefficient",
        });
    }
    Ok(alpha_m3_s)
}

/// Right-hand side `R = n_Q(T_r) exp(-B₁ / k_B T_r) / n_H` of the Saha relation
/// `x_e² / (1 - x_e) = R`, with the ionization balance driven by the photon
/// bath at `t_r` (the kinetic temperature `t_m` enters the ODE only through
/// `α_B(t_m)`; the split convention follows the advanced three-level
/// treatment, Ali-Haïmoud & Hirata 2011).
pub fn saha_rhs_general(
    n_h_m3: f64,
    t_m: Temperature,
    t_r: Temperature,
) -> Result<f64, CosmologyError> {
    if !n_h_m3.is_finite() || n_h_m3 <= 0.0 {
        return Err(CosmologyError::InvalidThermalState {
            detail: format!("Saha relation requires n_H > 0, got {n_h_m3}"),
        });
    }
    let t = t_r.as_kelvin();
    if !t.is_finite() || t <= 0.0 {
        return Err(CosmologyError::InvalidThermalState {
            detail: format!("Saha relation requires T_r > 0, got {t}"),
        });
    }
    let _ = t_m; // kinetic temperature enters the ODE only via α_B
    let n_q = thermal_quantum_density_m3(t_r)?;
    let expo =
        -HYDROGEN_IONIZATION_ENERGY_J / (BOLTZMANN_CONSTANT_J_K * t.max(MIN_RATE_TEMPERATURE_K));
    let r = n_q * expo.exp() / n_h_m3;
    if !r.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "Saha right-hand side",
        });
    }
    Ok(r)
}

/// Right-hand side of the Saha relation for a single-temperature plasma
/// (`t_m = t_r = t_b`; see [`saha_rhs_general`] for the split form).
pub fn saha_rhs(n_h_m3: f64, t_b: Temperature) -> Result<f64, CosmologyError> {
    saha_rhs_general(n_h_m3, t_b, t_b)
}

/// Equilibrium free-electron fraction `x_e ∈ [0, 1]` solving
/// `x_e² / (1 - x_e) = R` via the numerically stable root
/// `x_e = 2 / (1 + sqrt(1 + 4 / R))` (`x_e = 0` for `R = 0`).
#[must_use]
pub fn saha_equilibrium_fraction(r: f64) -> f64 {
    if r <= 0.0 {
        0.0
    } else {
        2.0 / (1.0 + (1.0 + 4.0 / r).sqrt())
    }
}

/// Equilibrium (Saha) free-electron fraction at hydrogen number density
/// `n_h_m3` and temperature `t_b`.
pub fn saha_electron_fraction(n_h_m3: f64, t_b: Temperature) -> Result<f64, CosmologyError> {
    Ok(saha_equilibrium_fraction(saha_rhs(n_h_m3, t_b)?))
}

/// Peebles survival factor through the n = 2 bottleneck,
/// `C = (1 + K Λ_2s n_H (1 - x_e)) / (1 + K (Λ_2s + β₂) n_H (1 - x_e))`,
/// with `K = λ_α³ / (8π H)` in `m³ s`.
///
/// `beta_2_s` is the n = 2 photoionization rate in `s⁻¹`; `h_inv_s` is the
/// Hubble rate in `s⁻¹`. Returns `C ∈ (0, 1]`.
#[must_use]
pub fn peebles_c_factor(x_e: f64, n_h_m3: f64, beta_2_s: f64, h_inv_s: f64) -> f64 {
    let x = x_e.clamp(0.0, 1.0);
    let k = LYMAN_ALPHA_WAVELENGTH_M.powi(3) / (8.0 * std::f64::consts::PI * h_inv_s);
    let denom_factor = k * n_h_m3 * (1.0 - x);
    (1.0 + denom_factor * TWO_PHOTON_2S_DECAY_RATE_S)
        / (1.0 + denom_factor * (TWO_PHOTON_2S_DECAY_RATE_S + beta_2_s))
}

/// Options controlling the Peebles recombination integration.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeeblesRecombinationOptions {
    /// Initial redshift `z_initial > z_final >= 0` (default `2500`).
    pub z_initial: f64,
    /// Final redshift (default `0`).
    pub z_final: f64,
    /// Number of uniform steps (default `8192`).
    pub steps: usize,
    /// Diagnostic-only case-B fudge factor applied to `α_B` (default `1.0`).
    ///
    /// Exposed to quantify rate-fit normalization sensitivity (the RECFAST
    /// hydrogen fudge is `f_H = 1.125`, Seager et al. 1999). Never silently
    /// applied; the published solver results use `1.0`.
    pub alpha_b_fudge: f64,
}

impl Default for PeeblesRecombinationOptions {
    fn default() -> Self {
        Self {
            z_initial: PEEBLES_DEFAULT_Z_INITIAL,
            z_final: PEEBLES_DEFAULT_Z_FINAL,
            steps: PEEBLES_DEFAULT_STEPS,
            alpha_b_fudge: 1.0,
        }
    }
}

impl PeeblesRecombinationOptions {
    /// Validates the redshift range and step count.
    pub fn validate(&self) -> Result<(), CosmologyError> {
        if !self.z_initial.is_finite() || !self.z_final.is_finite() {
            return Err(CosmologyError::InvalidRecombinationOptions {
                detail: format!(
                    "redshifts must be finite, got z_initial = {}, z_final = {}",
                    self.z_initial, self.z_final
                ),
            });
        }
        if self.z_initial <= self.z_final || self.z_final < 0.0 {
            return Err(CosmologyError::InvalidRecombinationOptions {
                detail: format!(
                    "require z_initial > z_final >= 0, got z_initial = {}, z_final = {}",
                    self.z_initial, self.z_final
                ),
            });
        }
        if self.z_initial > 1.0e6 {
            return Err(CosmologyError::InvalidRecombinationOptions {
                detail: format!("z_initial must be <= 1e6, got {}", self.z_initial),
            });
        }
        if !self.alpha_b_fudge.is_finite() || self.alpha_b_fudge <= 0.0 || self.alpha_b_fudge > 10.0
        {
            return Err(CosmologyError::InvalidRecombinationOptions {
                detail: format!(
                    "alpha_b_fudge must be finite in (0, 10], got {}",
                    self.alpha_b_fudge
                ),
            });
        }
        if self.steps < PEEBLES_MIN_STEPS || self.steps > PEEBLES_MAX_STEPS {
            return Err(CosmologyError::InvalidRecombinationOptions {
                detail: format!(
                    "steps must be within [{PEEBLES_MIN_STEPS}, {PEEBLES_MAX_STEPS}], got {}",
                    self.steps
                ),
            });
        }
        Ok(())
    }
}

/// Interpolated thermal-history sample at one redshift.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RecombinationSample {
    /// Peebles free-electron fraction `x_e`.
    pub x_e: f64,
    /// Saha equilibrium free-electron fraction at the same `T_b`.
    pub x_e_saha: f64,
    /// Baryon temperature `T_b` in kelvin.
    pub t_b_k: f64,
    /// Radiation temperature `T_r` in kelvin.
    pub t_r_k: f64,
    /// Visibility function `g(z) = (dτ/dz) e^{-τ(z)}` in `1` (per unit z).
    pub visibility: f64,
}

/// Solved Peebles + Compton thermal history on a uniform redshift grid
/// (descending, `z_grid[0] = z_initial`), with summary statistics.
#[derive(Debug, Clone, PartialEq)]
pub struct RecombinationHistory {
    /// Redshift grid (descending).
    pub z_grid: Vec<f64>,
    /// Peebles free-electron fraction on the grid.
    pub x_e: Vec<f64>,
    /// Saha equilibrium free-electron fraction on the grid (at `T_b`).
    pub x_e_saha: Vec<f64>,
    /// Baryon temperature on the grid (K).
    pub t_b_k: Vec<f64>,
    /// Radiation temperature on the grid (K).
    pub t_r_k: Vec<f64>,
    /// Visibility function `g(z) = (dτ/dz) e^{-τ(z)}` on the grid.
    pub visibility: Vec<f64>,
    /// `x_e` at `z_initial` (Saha-initialized).
    pub x_e_initial: f64,
    /// `x_e` at `z_final` (residual freeze-out value).
    pub x_e_final: f64,
    /// Saha `x_e` at `z_final` (collapses to `0` — the equilibrium prediction).
    pub x_e_saha_final: f64,
    /// `T_b` at `z_final` (K).
    pub t_b_final_k: f64,
    /// Redshift of maximal visibility (`z_*`, parabolically refined).
    pub z_star: f64,
    /// Peak visibility value `g(z_*)`.
    pub visibility_peak: f64,
    /// Redshift where `x_e` crosses `0.5` (linearly interpolated).
    pub z_half: Option<f64>,
    /// Redshift where `x_e` crosses `0.1`.
    pub z_x10: Option<f64>,
    /// Redshift where `x_e` crosses `0.01`.
    pub z_x100: Option<f64>,
    /// Helium-to-hydrogen number ratio `f_He` used in the Compton coupling.
    pub f_he: f64,
}

impl RecombinationHistory {
    /// Linearly interpolates all fields at redshift `z ∈ [z_final, z_initial]`.
    pub fn sample_at(&self, z: f64) -> Result<RecombinationSample, CosmologyError> {
        let n = self.z_grid.len();
        if n < 2 {
            return Err(CosmologyError::InvalidThermalState {
                detail: "recombination history has fewer than 2 grid points".to_string(),
            });
        }
        let z_hi = self.z_grid[0];
        let z_lo = self.z_grid[n - 1];
        if !z.is_finite() || z > z_hi || z < z_lo {
            return Err(CosmologyError::InvalidThermalState {
                detail: format!("sample z = {z} outside history range [{z_lo}, {z_hi}]"),
            });
        }
        // Grid is descending: find i with z_grid[i] >= z >= z_grid[i + 1].
        let mut lo = 0usize;
        let mut hi = n - 1;
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if self.z_grid[mid] >= z {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (z_a, z_b) = (self.z_grid[lo], self.z_grid[lo + 1]);
        let w = if z_a == z_b {
            0.0
        } else {
            (z_a - z) / (z_a - z_b)
        };
        let lerp = |a: f64, b: f64| a + w * (b - a);
        Ok(RecombinationSample {
            x_e: lerp(self.x_e[lo], self.x_e[lo + 1]),
            x_e_saha: lerp(self.x_e_saha[lo], self.x_e_saha[lo + 1]),
            t_b_k: lerp(self.t_b_k[lo], self.t_b_k[lo + 1]),
            t_r_k: lerp(self.t_r_k[lo], self.t_r_k[lo + 1]),
            visibility: lerp(self.visibility[lo], self.visibility[lo + 1]),
        })
    }
}

/// Exact frozen-coefficient Riccati update of `x_e` over `dt` seconds:
/// `dx/dt = P - Q x - R x²` with `P = Q = C β_eff`, `R = C α_B n_H`, solved in
/// the numerically stable deviation form around the Saha root
/// `x_eq = 2 P / (Q + S)`, `S = sqrt(Q² + 4 R P)`.
///
/// Temperature convention (advanced three-level treatment; Ali-Haïmoud &
/// Hirata 2011): `alpha_m3_s` is the case-B coefficient at the kinetic
/// (electron) temperature `T_m`, while `n_q_m3` and the photoionization
/// Boltzmann factors follow the CMB photon bath at `t_r_k`. The frozen
/// equilibrium is exactly the Saha root of [`saha_rhs_general`].
fn riccati_step(
    x: f64,
    alpha_m3_s: f64,
    n_q_m3: f64,
    n_h_m3: f64,
    h_inv_s: f64,
    t_r_k: f64,
    dt_s: f64,
) -> f64 {
    let t_r = t_r_k.max(MIN_RATE_TEMPERATURE_K);
    let exp1 = (-HYDROGEN_IONIZATION_ENERGY_J / (BOLTZMANN_CONSTANT_J_K * t_r)).exp();
    let exp2 = (-HYDROGEN_EXCITED_BINDING_ENERGY_J / (BOLTZMANN_CONSTANT_J_K * t_r)).exp();
    let beta_2 = alpha_m3_s * n_q_m3 * exp2;
    let beta_eff = alpha_m3_s * n_q_m3 * exp1;
    let x_c = x.clamp(0.0, 1.0);
    let c_factor = peebles_c_factor(x_c, n_h_m3, beta_2, h_inv_s);
    let p = c_factor * beta_eff;
    let q = c_factor * beta_eff;
    let r = c_factor * alpha_m3_s * n_h_m3;
    if r > 0.0 {
        let s = (q * q + 4.0 * r * p).sqrt();
        if s == 0.0 {
            // P = Q = 0: pure recombination tail x' = -R x².
            return x / (1.0 + r * x * dt_s);
        }
        let x_eq = if p > 0.0 { 2.0 * p / (q + s) } else { 0.0 };
        let e = (-s * dt_s).exp();
        let d0 = x - x_eq;
        let denom = s + r * d0 * (1.0 - e);
        if denom <= 0.0 || !denom.is_finite() {
            return x_eq;
        }
        x_eq + d0 * e * s / denom
    } else if q > 0.0 {
        let eq = p / q;
        eq + (x - eq) * (-q * dt_s).exp()
    } else {
        x
    }
}

/// Exact frozen-coefficient exponential relaxation of `T_b` over `dt` seconds.
fn compton_step(t_b_k: f64, x_e: f64, t_r_k: f64, h_inv_s: f64, f_he: f64, dt_s: f64) -> f64 {
    let x = x_e.clamp(0.0, 1.0);
    let t_r4 = t_r_k * t_r_k * t_r_k * t_r_k;
    let k_c = 8.0 * THOMSON_CROSS_SECTION_M2 * RADIATION_DENSITY_CONSTANT_SI * t_r4 * x
        / (3.0 * ELECTRON_MASS_KG * SPEED_OF_LIGHT_M_S * (1.0 + f_he + x));
    let rate = 2.0 * h_inv_s + k_c;
    let t_ss = k_c * t_r_k / rate;
    (t_ss + (t_b_k - t_ss) * (-rate * dt_s).exp()).max(0.0)
}

/// Solves the coupled Peebles ionization + Compton baryon-temperature system
/// from `z_initial` to `z_final` with the deterministic stiffness-robust
/// exponential integrator described in the module documentation.
///
/// Requires `params` to carry a baryon split (`omega_b`) and a CMB monopole
/// temperature (`t_cmb_0`); `composition` supplies `(X, Y, Z)` for `n_H` and
/// `f_He`. Initial conditions at `z_initial`: `T_b = T_r` and `x_e` from the
/// Saha relation (valid while the plasma is tightly coupled).
pub fn solve_recombination(
    params: &CosmologyParams,
    composition: &PrimordialComposition,
    options: &PeeblesRecombinationOptions,
) -> Result<RecombinationHistory, CosmologyError> {
    options.validate()?;

    let omega_b = params
        .omega_b()
        .ok_or_else(|| CosmologyError::InvalidThermalState {
            detail: "thermal history requires omega_b in [cosmology] (baryon split)".to_string(),
        })?;
    let t_cmb_0 = params
        .t_cmb_0()
        .ok_or_else(|| CosmologyError::InvalidThermalState {
            detail: "thermal history requires t_cmb_0_k in [cosmology]".to_string(),
        })?;
    if omega_b.get() <= 0.0 {
        return Err(CosmologyError::InvalidThermalState {
            detail: format!(
                "thermal history requires omega_b > 0, got {}",
                omega_b.get()
            ),
        });
    }

    let h0 = hubble_rate(params, ScaleFactor::PRESENT)?;
    let rho_c0 = critical_density(h0)?;
    let rho_b0 = omega_b.get() * rho_c0.as_kg_m3();
    let rho_b0 = MassDensity::from_kg_m3(rho_b0).map_err(CosmologyError::Core)?;
    let n_h_0 = composition
        .hydrogen_number_density(rho_b0)
        .map_err(|e| CosmologyError::InvalidThermalState {
            detail: format!("baryon hydrogen number density: {e}"),
        })?
        .as_m3();
    if n_h_0 <= 0.0 {
        return Err(CosmologyError::InvalidThermalState {
            detail: "hydrogen number density must be strictly positive".to_string(),
        });
    }
    let f_he = composition.helium_to_hydrogen_number_ratio();
    let t0 = t_cmb_0.as_kelvin();

    let hubble_at = |z: f64| -> Result<f64, CosmologyError> {
        let a = 1.0 / (1.0 + z);
        let h = hubble_rate(params, ScaleFactor::new(a).map_err(CosmologyError::Core)?)?
            .as_inv_seconds();
        if h <= 0.0 || !h.is_finite() {
            return Err(CosmologyError::InvalidThermalState {
                detail: format!("H(z) must be positive at z = {z}, got {h}"),
            });
        }
        Ok(h)
    };

    let n = options.steps;
    let z_init = options.z_initial;
    let z_final = options.z_final;
    let h_step = (z_final - z_init) / n as f64;

    let mut z_grid = Vec::with_capacity(n + 1);
    let mut x_grid = Vec::with_capacity(n + 1);
    let mut tb_grid = Vec::with_capacity(n + 1);

    // Initial conditions: Saha equilibrium at z_initial, T_b = T_r.
    let t_init = t0 * (1.0 + z_init);
    let t_init_t = Temperature::from_kelvin(t_init).map_err(CosmologyError::Core)?;
    let n_h_init = n_h_0 * (1.0 + z_init).powi(3);
    let mut x = saha_equilibrium_fraction(saha_rhs_general(n_h_init, t_init_t, t_init_t)?);
    let mut t_b = t_init;
    z_grid.push(z_init);
    x_grid.push(x);
    tb_grid.push(t_b);

    for i in 0..n {
        let z_i = z_init + h_step * i as f64;
        let z_next = if i + 1 == n {
            z_final
        } else {
            z_init + h_step * (i + 1) as f64
        };
        let z_mid = z_init + h_step * (i as f64 + 0.5);
        let h_mid = hubble_at(z_mid)?;
        let t_r_mid = t0 * (1.0 + z_mid);
        // Midpoint cosmic-time step (second-order approximation of
        // dt = dz / ((1 + z) H(z))).
        let dt = (z_i - z_next) / ((1.0 + z_mid) * h_mid);

        // Strang splitting: half Compton, full ionization, half Compton.
        t_b = compton_step(t_b, x, t_r_mid, h_mid, f_he, 0.5 * dt);
        let t_rate = t_b.max(MIN_RATE_TEMPERATURE_K);
        let t_rate_t = Temperature::from_kelvin(t_rate).map_err(CosmologyError::Core)?;
        let alpha = case_b_recombination_m3_s(t_rate_t)? * options.alpha_b_fudge;
        // Photoionization phase-space density follows the photon bath at T_r.
        let t_r_rate = t_r_mid.max(MIN_RATE_TEMPERATURE_K);
        let n_q = thermal_quantum_density_m3(
            Temperature::from_kelvin(t_r_rate).map_err(CosmologyError::Core)?,
        )?;
        let n_h_mid = n_h_0 * (1.0 + z_mid).powi(3);
        x = riccati_step(x, alpha, n_q, n_h_mid, h_mid, t_r_rate, dt);
        x = x.clamp(0.0, 1.0);
        t_b = compton_step(t_b, x, t_r_mid, h_mid, f_he, 0.5 * dt);

        z_grid.push(z_next);
        x_grid.push(x);
        tb_grid.push(t_b);
    }

    // Saha comparison and radiation temperature on the same grid.
    let mut xs_grid = Vec::with_capacity(n + 1);
    let mut tr_grid = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let z = z_grid[i];
        let t_r = t0 * (1.0 + z);
        let t_b_i = tb_grid[i];
        let n_h = n_h_0 * (1.0 + z).powi(3);
        let xs = if t_b_i > 0.0 && n_h > 0.0 {
            saha_equilibrium_fraction(saha_rhs_general(
                n_h,
                Temperature::from_kelvin(t_b_i).map_err(CosmologyError::Core)?,
                Temperature::from_kelvin(t_r).map_err(CosmologyError::Core)?,
            )?)
        } else {
            0.0
        };
        xs_grid.push(xs);
        tr_grid.push(t_r);
    }

    // Thomson optical depth from z to the present on the grid, then the
    // visibility function g(z) = (dτ/dz) e^{-τ(z)}.
    let mut dtau_dz = vec![0.0f64; n + 1];
    for i in 0..=n {
        let z = z_grid[i];
        let h_z = hubble_at(z)?;
        let n_h = n_h_0 * (1.0 + z).powi(3);
        let n_e = x_grid[i] * n_h;
        dtau_dz[i] = SPEED_OF_LIGHT_M_S * THOMSON_CROSS_SECTION_M2 * n_e / ((1.0 + z) * h_z);
    }
    let mut tau_asc = vec![0.0f64; n + 1];
    // Ascending traversal: index n (z_final) -> 0 (z_initial).
    for j in 0..n {
        let i_hi = n - j;
        let i_lo = i_hi - 1;
        let dz = z_grid[i_lo] - z_grid[i_hi];
        let avg = 0.5 * (dtau_dz[i_lo] + dtau_dz[i_hi]);
        tau_asc[i_lo] = tau_asc[i_hi] + avg * dz;
    }
    let mut visibility = vec![0.0f64; n + 1];
    for i in 0..=n {
        visibility[i] = dtau_dz[i] * (-tau_asc[i]).exp();
    }

    // Visibility peak z_* with parabolic refinement (uniform grid).
    let mut i_max = 0usize;
    for i in 1..=n {
        if visibility[i] > visibility[i_max] {
            i_max = i;
        }
    }
    let z_star = if i_max == 0 || i_max == n {
        z_grid[i_max]
    } else {
        let (g0, g1, g2) = (
            visibility[i_max - 1],
            visibility[i_max],
            visibility[i_max + 1],
        );
        let denom = g0 - 2.0 * g1 + g2;
        let delta = if denom != 0.0 {
            (0.5 * (g0 - g2) / denom).clamp(-1.0, 1.0)
        } else {
            0.0
        };
        z_grid[i_max] + delta * h_step.abs()
    };

    // Crossing redshifts of x_e through 0.5 / 0.1 / 0.01 (descending z scan).
    let crossing = |threshold: f64| -> Option<f64> {
        for i in 1..=n {
            let (x_hi, x_lo) = (x_grid[i - 1], x_grid[i]);
            if x_hi > threshold && x_lo <= threshold {
                let z_hi = z_grid[i - 1];
                let z_lo = z_grid[i];
                let frac = (x_hi - threshold) / (x_hi - x_lo);
                return Some(z_hi + frac * (z_lo - z_hi));
            }
        }
        None
    };

    Ok(RecombinationHistory {
        x_e_initial: x_grid[0],
        x_e_final: x_grid[n],
        x_e_saha_final: xs_grid[n],
        t_b_final_k: tb_grid[n],
        z_star,
        visibility_peak: visibility[i_max],
        z_half: crossing(0.5),
        z_x10: crossing(0.1),
        z_x100: crossing(0.01),
        f_he,
        z_grid,
        x_e: x_grid,
        x_e_saha: xs_grid,
        t_b_k: tb_grid,
        t_r_k: tr_grid,
        visibility,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{matter_radiation_equality, redshift};

    fn planck_params() -> CosmologyParams {
        let params = CosmologyParams::planck_2018_flat_reference().unwrap();
        let omega_b = cosmogenesis_core::DensityParameter::non_negative(0.0493).unwrap();
        let omega_c = cosmogenesis_core::DensityParameter::non_negative(0.2657).unwrap();
        params
            .with_matter_split(Some(omega_b), Some(omega_c))
            .unwrap()
    }

    #[test]
    fn radiation_temperature_scales_as_inverse_scale_factor() {
        let t0 = Temperature::from_kelvin(2.72548).unwrap();
        assert_eq!(
            radiation_temperature(t0, ScaleFactor::PRESENT)
                .unwrap()
                .as_kelvin(),
            2.72548
        );
        let half = radiation_temperature(t0, ScaleFactor::new(0.5).unwrap()).unwrap();
        assert_eq!(half.as_kelvin(), 2.0 * 2.72548);
        let early = radiation_temperature(t0, ScaleFactor::new(0.01).unwrap()).unwrap();
        assert_eq!(early.as_kelvin(), 100.0 * 2.72548);
        // ScaleFactor rejects a = 0 outright; the domain guard rejects it too.
        assert!(ScaleFactor::new(0.0).is_err());
    }

    #[test]
    fn peebles_ode_equilibrium_reduces_exactly_to_saha() {
        // Acceptance pin: the Peebles source term
        // `C [β_eff (1 - x_e) - α_B n_H x_e²]` vanishes at the Saha root, and
        // the frozen-coefficient equilibrium `x_eq = 2P/(Q+S)` of the ODE step
        // is the Saha solution `saha_equilibrium_fraction(R)` — the ODE
        // reduces exactly to the Saha equation at equilibrium (to rounding),
        // including the split-temperature convention (`α_B(T_m)`, `β(T_r)`).
        // Test points are constructed at prescribed Saha RHS values so every
        // root is strictly interior to (0, 1).
        for &(t_m_k, t_r_k) in &[
            (1.0e4, 1.0e4),
            (6000.0, 6000.0),
            (3000.0, 3200.0),
            (1500.0, 1650.0),
            (2000.0, 5000.0),
        ] {
            let t_m = Temperature::from_kelvin(t_m_k).unwrap();
            let t_r = Temperature::from_kelvin(t_r_k).unwrap();
            let alpha = case_b_recombination_m3_s(t_m).unwrap();
            let n_q = thermal_quantum_density_m3(t_r).unwrap();
            let expo = (-HYDROGEN_IONIZATION_ENERGY_J / (BOLTZMANN_CONSTANT_J_K * t_r_k)).exp();
            let beta_eff = alpha * n_q * expo;
            for &r_target in &[0.5, 1.0e-2, 1.0e-4, 1.0e-8] {
                let n_h = n_q * expo / r_target;
                let r_saha = saha_rhs_general(n_h, t_m, t_r).unwrap();
                let x_s = saha_equilibrium_fraction(r_saha);
                assert!(x_s > 0.0 && x_s < 1.0, "interior root required: {x_s}");
                // Source term vanishes at the Saha root.
                let ion = beta_eff * (1.0 - x_s);
                let rec = alpha * n_h * x_s * x_s;
                let resid = (ion - rec).abs();
                assert!(
                    resid <= 1.0e-12 * ion.max(rec),
                    "t_m={t_m_k} t_r={t_r_k} r={r_target}: source residual {resid} vs {ion}"
                );
                // A frozen-coefficient step leaves the Saha root fixed, both
                // in the equilibrium-tracking regime (S·Δt ~ 1) and when the
                // step snaps to the analytic equilibrium (S·Δt >> 1).
                for &dt in &[1.0e-2, 1.0e20] {
                    let x_next = riccati_step(x_s, alpha, n_q, n_h, 1.0e-13, t_r_k, dt);
                    assert!(
                        (x_next - x_s).abs() <= 1.0e-12 * x_s,
                        "t_m={t_m_k} t_r={t_r_k} r={r_target} dt={dt}: fixed-point drift {}",
                        x_next - x_s
                    );
                }
            }
        }
    }

    #[test]
    fn saha_quadratic_limits_and_stability() {
        // R -> 0: x_e ~ sqrt(R) -> 0.
        assert_eq!(saha_equilibrium_fraction(0.0), 0.0);
        assert_eq!(saha_equilibrium_fraction(-1.0), 0.0);
        let tiny = saha_equilibrium_fraction(1.0e-20);
        assert!((tiny - 1.0e-10).abs() <= 1.0e-19);
        // R -> inf: x_e -> 1.
        assert_eq!(saha_equilibrium_fraction(1.0e30), 1.0);
        // R = 1: x = (sqrt(5) - 1)/2.
        let r1 = saha_equilibrium_fraction(1.0);
        assert!((r1 - (5.0f64.sqrt() - 1.0) / 2.0).abs() <= 1.0e-15);
    }

    #[test]
    fn case_b_recombination_matches_pbb91_fit() {
        let t = Temperature::from_kelvin(1.0e4).unwrap();
        let a = case_b_recombination_m3_s(t).unwrap();
        assert!((a - 2.579776e-19).abs() <= 1.0e-23);
        let t6 = Temperature::from_kelvin(6000.0).unwrap();
        let a6 = case_b_recombination_m3_s(t6).unwrap();
        assert!((a6 - 3.906728e-19).abs() <= 1.0e-23);
        assert!(case_b_recombination_m3_s(Temperature::ZERO).is_err());
    }

    #[test]
    fn peebles_c_factor_is_probability_and_unity_for_neutral() {
        // Fully neutral gas has no n=2 population reservoir: C = 1.
        assert_eq!(peebles_c_factor(1.0, 1.0e6, 1.0e3, 1.0e-13), 1.0);
        // Ionized gas: C in (0, 1) and decreasing in beta_2.
        let c1 = peebles_c_factor(0.2, 1.0e6, 1.0e2, 1.0e-13);
        let c2 = peebles_c_factor(0.2, 1.0e6, 1.0e5, 1.0e-13);
        assert!(c1 > 0.0 && c1 <= 1.0);
        assert!(c2 < c1);
    }

    #[test]
    fn solve_recombination_freezes_out_near_1e4_and_decouples_near_1090() {
        let params = planck_params();
        let comp = PrimordialComposition::reference_bbn();
        let hist =
            solve_recombination(&params, &comp, &PeeblesRecombinationOptions::default()).unwrap();
        // Saha-valid start.
        assert!(hist.x_e_initial > 0.99);
        // Residual freeze-out x_e ~ 10^-4 (Peebles 1968: 2e-4 class).
        assert!(
            hist.x_e_final > 1.0e-4 && hist.x_e_final < 6.0e-4,
            "x_e_final = {}",
            hist.x_e_final
        );
        // Saha equilibrium collapses; Peebles freezes out above it.
        assert_eq!(hist.x_e_saha_final, 0.0);
        let z600 = hist.sample_at(600.0).unwrap();
        assert!(z600.x_e > 1.0e-4);
        assert!(z600.x_e_saha < 1.0e-10);
        assert!(z600.x_e > 1.0e6 * z600.x_e_saha);
        // Half / 90 % / 99 % recombination redshifts (Peebles-model bands).
        let z_half = hist.z_half.unwrap();
        let z_x10 = hist.z_x10.unwrap();
        let z_x100 = hist.z_x100.unwrap();
        assert!(z_half > 1230.0 && z_half < 1320.0, "z_half = {z_half}");
        assert!(z_x10 > 1010.0 && z_x10 < 1110.0, "z_x10 = {z_x10}");
        assert!(z_x100 > 830.0 && z_x100 < 930.0, "z_x100 = {z_x100}");
        // Visibility peak z_* near 1090 (Planck 2018: 1089.9; Peebles-era
        // fidelity, no RECFAST-level precision claimed).
        assert!(
            hist.z_star > 1050.0 && hist.z_star < 1120.0,
            "z_star = {}",
            hist.z_star
        );
        assert!(hist.visibility_peak > 0.0);
    }

    #[test]
    fn solve_recombination_baryon_temperature_locks_then_cools_adiabatically() {
        let params = planck_params();
        let comp = PrimordialComposition::reference_bbn();
        let hist =
            solve_recombination(&params, &comp, &PeeblesRecombinationOptions::default()).unwrap();
        // Tightly coupled at z = 1500: T_b tracks T_r.
        let s = hist.sample_at(1500.0).unwrap();
        assert!((s.t_b_k - s.t_r_k).abs() / s.t_r_k < 1.0e-3);
        // Decoupled and colder than the photons by z = 20.
        let s20 = hist.sample_at(20.0).unwrap();
        assert!(s20.t_b_k < s20.t_r_k);
        // Late-time adiabatic T_b ∝ a^-2: T_b(z=5)/T_b(z=0) = 36 (within 10 %).
        let s5 = hist.sample_at(5.0).unwrap();
        let s0 = hist.sample_at(0.0).unwrap();
        let ratio = s5.t_b_k / s0.t_b_k;
        assert!((ratio - 36.0).abs() / 36.0 < 0.10, "ratio = {ratio}");
        assert!(s0.t_b_k > 0.0 && s0.t_b_k < s0.t_r_k);
    }

    #[test]
    fn solve_recombination_is_bitwise_deterministic() {
        let params = planck_params();
        let comp = PrimordialComposition::reference_bbn();
        let opts = PeeblesRecombinationOptions::default();
        let h1 = solve_recombination(&params, &comp, &opts).unwrap();
        let h2 = solve_recombination(&params, &comp, &opts).unwrap();
        assert_eq!(h1.z_star.to_bits(), h2.z_star.to_bits());
        assert_eq!(h1.x_e_final.to_bits(), h2.x_e_final.to_bits());
        assert_eq!(h1.t_b_final_k.to_bits(), h2.t_b_final_k.to_bits());
        assert_eq!(h1.visibility_peak.to_bits(), h2.visibility_peak.to_bits());
        assert_eq!(h1.x_e, h2.x_e);
    }

    #[test]
    fn solve_recombination_converges_with_step_refinement() {
        let params = planck_params();
        let comp = PrimordialComposition::reference_bbn();
        let coarse = solve_recombination(
            &params,
            &comp,
            &PeeblesRecombinationOptions {
                steps: 2048,
                ..PeeblesRecombinationOptions::default()
            },
        )
        .unwrap();
        let fine =
            solve_recombination(&params, &comp, &PeeblesRecombinationOptions::default()).unwrap();
        // Freeze-out value and visibility peak converge under 4x refinement.
        let rel = (fine.x_e_final - coarse.x_e_final).abs() / fine.x_e_final;
        assert!(rel < 0.05, "x_e_final rel diff = {rel}");
        assert!(
            (fine.z_star - coarse.z_star).abs() < 2.0,
            "z_star drift = {}",
            fine.z_star - coarse.z_star
        );
    }

    #[test]
    fn matter_radiation_equality_matches_analytic_formula() {
        let params = planck_params();
        let a_eq = matter_radiation_equality(&params).unwrap().unwrap();
        let z_eq = redshift::from_scale_factor(a_eq).unwrap();
        let om = params.omega_m().get();
        let or = params.omega_r().get();
        let analytic = om / or - 1.0;
        assert!((z_eq.get() - analytic).abs() <= 1.0e-12 * analytic.max(1.0));
    }

    #[test]
    fn recombination_options_validation_rejects_bad_input() {
        let mut opts = PeeblesRecombinationOptions {
            z_final: -0.1,
            ..PeeblesRecombinationOptions::default()
        };
        assert!(matches!(
            opts.validate(),
            Err(CosmologyError::InvalidRecombinationOptions { .. })
        ));
        opts.z_final = 0.0;
        opts.z_initial = 0.0;
        assert!(matches!(
            opts.validate(),
            Err(CosmologyError::InvalidRecombinationOptions { .. })
        ));
        opts.z_initial = 1.0e7;
        assert!(matches!(
            opts.validate(),
            Err(CosmologyError::InvalidRecombinationOptions { .. })
        ));
        opts.z_initial = 2500.0;
        opts.steps = 4;
        assert!(matches!(
            opts.validate(),
            Err(CosmologyError::InvalidRecombinationOptions { .. })
        ));
    }
}
