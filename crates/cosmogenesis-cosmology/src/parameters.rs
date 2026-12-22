//! Validated FLRW cosmological parameter definitions and configuration DTOs.
//!
//! No density parameter or background temperature is silently defaulted inside
//! [`CosmologyParams`] or [`CosmologyConfig`]: every universe configuration
//! must supply `H_0`, `Ω_m`, `Ω_k`, `Ω_Λ`, and either an explicit `Ω_r` or the
//! pair `(T_CMB,0, N_eff)` used to compute massless relativistic radiation.

use cosmogenesis_core::{
    DensityParameter, HubbleRate, ModelKind, Temperature,
    constants::{
        NEUTRINO_TO_PHOTON_ENERGY_FACTOR, PLANCK_2018_N_EFF, RADIATION_DENSITY_CONSTANT_SI,
        REFERENCE_CMB_TEMP_K, SPEED_OF_LIGHT_M_S,
    },
};
use serde::{Deserialize, Serialize};

use crate::{CosmologyError, friedmann::critical_density};

/// Default absolute tolerance on the FLRW closure identity
/// `Ω_r + Ω_m + Ω_k + Ω_Λ = 1`.
pub const DEFAULT_CLOSURE_TOLERANCE: f64 = 1.0e-6;

/// Maximum permitted user-configured closure tolerance (`1%`).
pub const MAX_CLOSURE_TOLERANCE: f64 = 1.0e-2;

/// Unvalidated configuration representation matching TOML/JSON `[cosmology]`
/// tables. Unknown fields are rejected strictly (`deny_unknown_fields`).
///
/// Convert into a validated [`CosmologyParams`] via [`CosmologyConfig::validate`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CosmologyConfig {
    /// Present-day Hubble constant `H_0` in `km s⁻¹ Mpc⁻¹` (`> 0`).
    pub h0_km_s_mpc: f64,
    /// Present-day total non-relativistic matter density parameter `Ω_m` (`>= 0`).
    pub omega_m: f64,
    /// Optional present-day baryon density parameter `Ω_b` (`>= 0`, `<= Ω_m`).
    pub omega_b: Option<f64>,
    /// Optional present-day cold dark matter density parameter `Ω_c` (`>= 0`, `<= Ω_m`).
    pub omega_c: Option<f64>,
    /// Optional explicit present-day radiation density parameter `Ω_r` (`>= 0`).
    ///
    /// Mutually exclusive with `(t_cmb_0_k, n_eff)`.
    pub omega_r: Option<f64>,
    /// Present-day dark energy (cosmological constant, `w = -1`) density parameter `Ω_Λ`.
    pub omega_lambda: f64,
    /// Present-day spatial curvature density parameter `Ω_k`.
    pub omega_k: f64,
    /// Optional present-day CMB temperature `T_CMB,0` in kelvin (`>= 0`).
    ///
    /// Must be paired with `n_eff` when `omega_r` is omitted.
    pub t_cmb_0_k: Option<f64>,
    /// Optional effective number of massless relativistic neutrino species `N_eff` (`>= 0`).
    ///
    /// Must be paired with `t_cmb_0_k` when `omega_r` is omitted.
    pub n_eff: Option<f64>,
    /// Optional override for `|Ω_r + Ω_m + Ω_k + Ω_Λ - 1|` tolerance
    /// (default: [`DEFAULT_CLOSURE_TOLERANCE`]).
    pub closure_tolerance: Option<f64>,
}

impl CosmologyConfig {
    /// Validates all parameters and builds a [`CosmologyParams`] instance.
    pub fn validate(&self) -> Result<CosmologyParams, CosmologyError> {
        let tolerance = self.closure_tolerance.unwrap_or(DEFAULT_CLOSURE_TOLERANCE);
        validate_closure_tolerance(tolerance)?;

        if !self.h0_km_s_mpc.is_finite() || self.h0_km_s_mpc <= 0.0 {
            return Err(CosmologyError::NonPositiveHubbleConstant {
                value: self.h0_km_s_mpc,
            });
        }
        let h0 = HubbleRate::positive_km_s_mpc(self.h0_km_s_mpc)?;

        let (omega_r, t_cmb_0, n_eff) = match (self.omega_r, self.t_cmb_0_k, self.n_eff) {
            (Some(val), None, None) => (DensityParameter::non_negative(val)?, None, None),
            (None, Some(t_k), Some(ne)) => {
                let temp = Temperature::from_kelvin(t_k)?;
                let derived = compute_radiation_density_parameter(h0, temp, ne)?;
                (derived, Some(temp), Some(ne))
            }
            (Some(_), _, _) => return Err(CosmologyError::AmbiguousRadiationSpecification),
            (None, _, _) => return Err(CosmologyError::MissingRadiationSpecification),
        };

        let omega_m = DensityParameter::non_negative(self.omega_m)?;
        let omega_k = DensityParameter::new(self.omega_k)?;
        let omega_lambda = DensityParameter::new(self.omega_lambda)?;

        let mut params =
            CosmologyParams::new(h0, omega_r, omega_m, omega_k, omega_lambda, tolerance)?;
        params.t_cmb_0 = t_cmb_0;
        params.n_eff = n_eff;

        let omega_b = self
            .omega_b
            .map(DensityParameter::non_negative)
            .transpose()?;
        let omega_c = self
            .omega_c
            .map(DensityParameter::non_negative)
            .transpose()?;
        if omega_b.is_some() || omega_c.is_some() {
            params = params.with_matter_split(omega_b, omega_c)?;
        }

        Ok(params)
    }
}

/// Computes the present-day radiation density parameter `Ω_r,0` for blackbody
/// photons at `T_CMB,0` plus `N_eff` massless relativistic neutrino species
/// after instantaneous `e⁺e⁻` annihilation:
///
/// `Ω_r,0 = (a_rad T_CMB,0⁴ / c²) · (1 + N_eff · (7/8)(4/11)^(4/3)) / ρ_crit,0`.
///
/// # Limitations
///
/// Treats all `N_eff` neutrino species as strictly massless (`ρ_r ∝ a⁻⁴`).
/// Finite neutrino masses (e.g., `Σm_ν = 0.06 eV` in Planck 2018) are not
/// modeled.
pub fn compute_radiation_density_parameter(
    h0: HubbleRate,
    t_cmb_0: Temperature,
    n_eff: f64,
) -> Result<DensityParameter, CosmologyError> {
    if !h0.as_inv_seconds().is_finite() || h0.as_inv_seconds() <= 0.0 {
        return Err(CosmologyError::NonPositiveHubbleConstant {
            value: h0.as_km_s_mpc(),
        });
    }
    if !n_eff.is_finite() || n_eff < 0.0 {
        return Err(CosmologyError::InvalidNEff { value: n_eff });
    }

    let t = t_cmb_0.as_kelvin();
    let t4 = t * t * t * t;
    let c2 = SPEED_OF_LIGHT_M_S * SPEED_OF_LIGHT_M_S;
    let rho_gamma = RADIATION_DENSITY_CONSTANT_SI * t4 / c2;
    let rel_factor = 1.0 + n_eff * NEUTRINO_TO_PHOTON_ENERGY_FACTOR;
    let rho_r = rho_gamma * rel_factor;
    let rho_crit = critical_density(h0)?;
    if rho_crit.as_kg_m3() <= 0.0 {
        return Err(CosmologyError::NumericalOverflow {
            context: "critical density in radiation parameter",
        });
    }
    let omega_r = rho_r / rho_crit.as_kg_m3();
    if !omega_r.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "omega_r from CMB temperature",
        });
    }
    Ok(DensityParameter::non_negative(omega_r)?)
}

/// Validated present-day FLRW background cosmological parameters (with
/// `a_0 = 1` and constant dark energy equation of state `w = -1`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "CosmologyParamsRepr")]
pub struct CosmologyParams {
    h0: HubbleRate,
    omega_r: DensityParameter,
    omega_m: DensityParameter,
    omega_k: DensityParameter,
    omega_lambda: DensityParameter,
    omega_b: Option<DensityParameter>,
    omega_c: Option<DensityParameter>,
    t_cmb_0: Option<Temperature>,
    n_eff: Option<f64>,
    closure_tolerance: f64,
}

impl CosmologyParams {
    /// Constructs a validated `CosmologyParams` without silently altering any
    /// density parameter.
    ///
    /// Rejects `H_0 ≤ 0`, negative `Ω_r` or `Ω_m`, invalid closure tolerances,
    /// and parameter tuples violating `|Ω_r + Ω_m + Ω_k + Ω_Λ - 1| ≤ tolerance`.
    pub fn new(
        h0: HubbleRate,
        omega_r: DensityParameter,
        omega_m: DensityParameter,
        omega_k: DensityParameter,
        omega_lambda: DensityParameter,
        closure_tolerance: f64,
    ) -> Result<Self, CosmologyError> {
        validate_closure_tolerance(closure_tolerance)?;
        if h0.as_inv_seconds() <= 0.0 {
            return Err(CosmologyError::NonPositiveHubbleConstant {
                value: h0.as_km_s_mpc(),
            });
        }
        let omega_r = DensityParameter::non_negative(omega_r.get())?;
        let omega_m = DensityParameter::non_negative(omega_m.get())?;

        let sum = omega_r.get() + omega_m.get() + omega_k.get() + omega_lambda.get();
        let residual = sum - 1.0;
        if !residual.is_finite() || residual.abs() > closure_tolerance {
            return Err(CosmologyError::ClosureViolation {
                sum,
                residual,
                tolerance: closure_tolerance,
            });
        }

        Ok(Self {
            h0,
            omega_r,
            omega_m,
            omega_k,
            omega_lambda,
            omega_b: None,
            omega_c: None,
            t_cmb_0: None,
            n_eff: None,
            closure_tolerance: if closure_tolerance == 0.0 {
                0.0
            } else {
                closure_tolerance
            },
        })
    }

    /// Attaches optional baryon (`Ω_b`) and cold dark matter (`Ω_c`)
    /// sub-components, validating consistency with `Ω_m` within
    /// `closure_tolerance`.
    pub fn with_matter_split(
        mut self,
        omega_b: Option<DensityParameter>,
        omega_c: Option<DensityParameter>,
    ) -> Result<Self, CosmologyError> {
        let om = self.omega_m.get();
        let tol = self.closure_tolerance;
        if let Some(ob) = omega_b {
            if ob.get() < 0.0 {
                return Err(CosmologyError::InconsistentMatterSplit {
                    detail: format!("omega_b must be >= 0, got {}", ob.get()),
                });
            }
            if ob.get() > om + tol {
                return Err(CosmologyError::InconsistentMatterSplit {
                    detail: format!("omega_b ({}) exceeds omega_m ({om})", ob.get()),
                });
            }
        }
        if let Some(oc) = omega_c {
            if oc.get() < 0.0 {
                return Err(CosmologyError::InconsistentMatterSplit {
                    detail: format!("omega_c must be >= 0, got {}", oc.get()),
                });
            }
            if oc.get() > om + tol {
                return Err(CosmologyError::InconsistentMatterSplit {
                    detail: format!("omega_c ({}) exceeds omega_m ({om})", oc.get()),
                });
            }
        }
        if let (Some(ob), Some(oc)) = (omega_b, omega_c) {
            let diff = (ob.get() + oc.get()) - om;
            if diff.abs() > tol {
                return Err(CosmologyError::InconsistentMatterSplit {
                    detail: format!(
                        "omega_b ({}) + omega_c ({}) = {} differs from omega_m ({om}) by {diff:+.3e} (tolerance {tol:.3e})",
                        ob.get(),
                        oc.get(),
                        ob.get() + oc.get()
                    ),
                });
            }
        }
        self.omega_b = omega_b;
        self.omega_c = omega_c;
        Ok(self)
    }

    /// Validates and builds from a [`CosmologyConfig`].
    pub fn from_config(config: &CosmologyConfig) -> Result<Self, CosmologyError> {
        config.validate()
    }

    /// Reference flat ΛCDM parameter set based on Planck 2018
    /// (`TT,TE,EE+lowE+lensing`, Planck Collaboration VI, A&A 641, A6, 2020):
    ///
    /// - `H_0 = 67.4 km s⁻¹ Mpc⁻¹`
    /// - `Ω_m = 0.315`
    /// - `Ω_k = 0.0`
    /// - `Ω_r` derived from `T_CMB,0 = 2.72548 K` (Fixsen 2009) and
    ///   `N_eff = 3.046` (massless neutrino approximation)
    /// - `Ω_Λ = 1 - Ω_m - Ω_r`
    ///
    /// Note: Planck 2018's baseline assumes `Σm_ν = 0.06 eV`; here all radiation
    /// is treated as massless.
    pub fn planck_2018_flat_reference() -> Result<Self, CosmologyError> {
        let h0 = HubbleRate::positive_km_s_mpc(67.4)?;
        let t_cmb = Temperature::from_kelvin(REFERENCE_CMB_TEMP_K)?;
        let n_eff = PLANCK_2018_N_EFF;
        let omega_r = compute_radiation_density_parameter(h0, t_cmb, n_eff)?;
        let omega_m = DensityParameter::non_negative(0.315)?;
        let omega_k = DensityParameter::ZERO;
        let omega_lambda = DensityParameter::new(1.0 - omega_m.get() - omega_r.get())?;
        let mut params = Self::new(
            h0,
            omega_r,
            omega_m,
            omega_k,
            omega_lambda,
            DEFAULT_CLOSURE_TOLERANCE,
        )?;
        params.t_cmb_0 = Some(t_cmb);
        params.n_eff = Some(n_eff);
        Ok(params)
    }

    /// Flat matter-only Einstein–de Sitter universe (`Ω_m = 1`, others `0`).
    pub fn einstein_de_sitter(h0: HubbleRate) -> Result<Self, CosmologyError> {
        Self::new(
            h0,
            DensityParameter::ZERO,
            DensityParameter::non_negative(1.0)?,
            DensityParameter::ZERO,
            DensityParameter::ZERO,
            DEFAULT_CLOSURE_TOLERANCE,
        )
    }

    /// Flat radiation-only universe (`Ω_r = 1`, others `0`).
    pub fn radiation_only(h0: HubbleRate) -> Result<Self, CosmologyError> {
        Self::new(
            h0,
            DensityParameter::non_negative(1.0)?,
            DensityParameter::ZERO,
            DensityParameter::ZERO,
            DensityParameter::ZERO,
            DEFAULT_CLOSURE_TOLERANCE,
        )
    }

    /// Flat pure de Sitter universe (`Ω_Λ = 1`, others `0`; no finite Big Bang).
    pub fn de_sitter(h0: HubbleRate) -> Result<Self, CosmologyError> {
        Self::new(
            h0,
            DensityParameter::ZERO,
            DensityParameter::ZERO,
            DensityParameter::ZERO,
            DensityParameter::new(1.0)?,
            DEFAULT_CLOSURE_TOLERANCE,
        )
    }

    /// Empty negatively curved Milne universe (`Ω_k = 1`, others `0`).
    pub fn milne(h0: HubbleRate) -> Result<Self, CosmologyError> {
        Self::new(
            h0,
            DensityParameter::ZERO,
            DensityParameter::ZERO,
            DensityParameter::new(1.0)?,
            DensityParameter::ZERO,
            DEFAULT_CLOSURE_TOLERANCE,
        )
    }

    /// Flat matter + cosmological constant universe (`Ω_r = Ω_k = 0`,
    /// `Ω_Λ = 1 - Ω_m`).
    pub fn flat_lambda_matter(h0: HubbleRate, omega_m: f64) -> Result<Self, CosmologyError> {
        let om = DensityParameter::non_negative(omega_m)?;
        let ol = DensityParameter::new(1.0 - om.get())?;
        Self::new(
            h0,
            DensityParameter::ZERO,
            om,
            DensityParameter::ZERO,
            ol,
            DEFAULT_CLOSURE_TOLERANCE,
        )
    }

    /// Present-day Hubble constant `H_0 > 0`.
    #[inline]
    #[must_use]
    pub const fn h0(&self) -> HubbleRate {
        self.h0
    }

    /// Present-day radiation density parameter `Ω_r >= 0`.
    #[inline]
    #[must_use]
    pub const fn omega_r(&self) -> DensityParameter {
        self.omega_r
    }

    /// Present-day total matter density parameter `Ω_m >= 0`.
    #[inline]
    #[must_use]
    pub const fn omega_m(&self) -> DensityParameter {
        self.omega_m
    }

    /// Present-day spatial curvature density parameter `Ω_k`.
    #[inline]
    #[must_use]
    pub const fn omega_k(&self) -> DensityParameter {
        self.omega_k
    }

    /// Present-day dark energy density parameter `Ω_Λ`.
    #[inline]
    #[must_use]
    pub const fn omega_lambda(&self) -> DensityParameter {
        self.omega_lambda
    }

    /// Optional present-day baryon density parameter `Ω_b`.
    #[inline]
    #[must_use]
    pub const fn omega_b(&self) -> Option<DensityParameter> {
        self.omega_b
    }

    /// Optional present-day cold dark matter density parameter `Ω_c`.
    #[inline]
    #[must_use]
    pub const fn omega_c(&self) -> Option<DensityParameter> {
        self.omega_c
    }

    /// Optional present-day CMB temperature `T_CMB,0` if `Ω_r` was derived from it.
    #[inline]
    #[must_use]
    pub const fn t_cmb_0(&self) -> Option<Temperature> {
        self.t_cmb_0
    }

    /// Optional effective neutrino species `N_eff` if `Ω_r` was derived from it.
    #[inline]
    #[must_use]
    pub const fn n_eff(&self) -> Option<f64> {
        self.n_eff
    }

    /// Configured closure tolerance `|ΣΩ - 1|`.
    #[inline]
    #[must_use]
    pub const fn closure_tolerance(&self) -> f64 {
        self.closure_tolerance
    }

    /// Signed closure residual `(Ω_r + Ω_m + Ω_k + Ω_Λ) - 1`.
    #[inline]
    #[must_use]
    pub fn closure_residual(&self) -> f64 {
        (self.omega_r.get() + self.omega_m.get() + self.omega_k.get() + self.omega_lambda.get())
            - 1.0
    }

    /// Returns `true` if `|Ω_k| ≤ closure_tolerance`.
    #[inline]
    #[must_use]
    pub fn is_flat(&self) -> bool {
        self.omega_k.get().abs() <= self.closure_tolerance
    }

    /// Fidelity classification of the FLRW background model.
    #[inline]
    #[must_use]
    pub const fn model_kind(&self) -> ModelKind {
        ModelKind::Dynamical
    }
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct CosmologyParamsRepr {
    h0: HubbleRate,
    omega_r: DensityParameter,
    omega_m: DensityParameter,
    omega_k: DensityParameter,
    omega_lambda: DensityParameter,
    #[serde(default)]
    omega_b: Option<DensityParameter>,
    #[serde(default)]
    omega_c: Option<DensityParameter>,
    #[serde(default)]
    t_cmb_0: Option<Temperature>,
    #[serde(default)]
    n_eff: Option<f64>,
    closure_tolerance: f64,
}

impl TryFrom<CosmologyParamsRepr> for CosmologyParams {
    type Error = CosmologyError;

    fn try_from(repr: CosmologyParamsRepr) -> Result<Self, Self::Error> {
        let mut params = Self::new(
            repr.h0,
            repr.omega_r,
            repr.omega_m,
            repr.omega_k,
            repr.omega_lambda,
            repr.closure_tolerance,
        )?;
        if repr.omega_b.is_some() || repr.omega_c.is_some() {
            params = params.with_matter_split(repr.omega_b, repr.omega_c)?;
        }
        match (repr.t_cmb_0, repr.n_eff) {
            (None, None) => {}
            (Some(t_cmb), Some(ne)) => {
                let derived = compute_radiation_density_parameter(params.h0, t_cmb, ne)?;
                let diff = (params.omega_r.get() - derived.get()).abs();
                let scale = derived.get().max(1.0e-30);
                if !diff.is_finite() || diff > 1.0e-12 * scale {
                    return Err(CosmologyError::InconsistentRadiationMetadata {
                        omega_r: params.omega_r.get(),
                        derived_omega_r: derived.get(),
                    });
                }
                params.t_cmb_0 = Some(t_cmb);
                params.n_eff = Some(if ne == 0.0 { 0.0 } else { ne });
            }
            _ => return Err(CosmologyError::MissingRadiationSpecification),
        }
        Ok(params)
    }
}

fn validate_closure_tolerance(tolerance: f64) -> Result<(), CosmologyError> {
    if !tolerance.is_finite() || !(0.0..=MAX_CLOSURE_TOLERANCE).contains(&tolerance) {
        return Err(CosmologyError::InvalidClosureTolerance {
            value: tolerance,
            max: MAX_CLOSURE_TOLERANCE,
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planck_reference_radiation_and_closure() {
        let p = CosmologyParams::planck_2018_flat_reference().unwrap();
        assert!((p.omega_r().get() - 9.209_335_129_818_99e-5).abs() < 1e-16);
        assert!(p.closure_residual().abs() < 1e-15);

        // Verified bit-exact JSON round-trip and rejection of corrupted metadata.
        let json = serde_json::to_string(&p).unwrap();
        let decoded: CosmologyParams = serde_json::from_str(&json).unwrap();
        assert_eq!(decoded, p);
        assert_eq!(
            decoded.h0().as_inv_seconds().to_bits(),
            p.h0().as_inv_seconds().to_bits()
        );
        assert_eq!(
            decoded.omega_r().get().to_bits(),
            p.omega_r().get().to_bits()
        );

        let bad_cmb = json.replace("2.72548", "3.5");
        assert!(serde_json::from_str::<CosmologyParams>(&bad_cmb).is_err());

        let bad_closure = json.replace("0.315", "0.9");
        assert!(serde_json::from_str::<CosmologyParams>(&bad_closure).is_err());
        assert!(p.is_flat());
    }

    #[test]
    fn rejects_invalid_radiation_specs_and_closure() {
        let missing = CosmologyConfig {
            h0_km_s_mpc: 70.0,
            omega_m: 0.3,
            omega_b: None,
            omega_c: None,
            omega_r: None,
            omega_lambda: 0.7,
            omega_k: 0.0,
            t_cmb_0_k: Some(2.725_48),
            n_eff: None,
            closure_tolerance: None,
        };
        assert!(matches!(
            missing.validate(),
            Err(CosmologyError::MissingRadiationSpecification)
        ));

        let ambiguous = CosmologyConfig {
            omega_r: Some(0.0),
            ..missing.clone()
        };
        assert!(matches!(
            ambiguous.validate(),
            Err(CosmologyError::AmbiguousRadiationSpecification)
        ));

        let bad_closure = CosmologyConfig {
            h0_km_s_mpc: 70.0,
            omega_m: 0.5,
            omega_b: None,
            omega_c: None,
            omega_r: Some(0.0),
            omega_lambda: 0.7,
            omega_k: 0.0,
            t_cmb_0_k: None,
            n_eff: None,
            closure_tolerance: None,
        };
        assert!(matches!(
            bad_closure.validate(),
            Err(CosmologyError::ClosureViolation { .. })
        ));
    }

    #[test]
    fn rejects_inconsistent_matter_split() {
        let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();
        let base = CosmologyParams::flat_lambda_matter(h0, 0.3).unwrap();
        let ok = base
            .with_matter_split(
                Some(DensityParameter::non_negative(0.05).unwrap()),
                Some(DensityParameter::non_negative(0.25).unwrap()),
            )
            .unwrap();
        assert_eq!(ok.omega_b().unwrap().get(), 0.05);

        assert!(matches!(
            base.with_matter_split(
                Some(DensityParameter::non_negative(0.1).unwrap()),
                Some(DensityParameter::non_negative(0.25).unwrap()),
            ),
            Err(CosmologyError::InconsistentMatterSplit { .. })
        ));
    }
}
