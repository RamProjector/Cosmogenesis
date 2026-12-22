//! Kelvin–Helmholtz thermal evolution with radiogenic heating.

use cosmogenesis_core::CoreError;
use cosmogenesis_core::constants::{GYR_S, STEFAN_BOLTZMANN_SI};

use crate::interior::LayeredPlanet;

/// Radiogenic heating model: present-day normalization split across three
/// long-lived isotopes (textbook half-lives: K-40 1.248 Gyr, U-238 4.468 Gyr,
/// Th-232 14.05 Gyr).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RadiogenicModel {
    /// Total heating at `t = 0` per kg of silicate, W kg⁻¹.
    pub present_heating_w_per_kg: f64,
    /// K-40 share at `t = 0`.
    pub k40_frac: f64,
    /// U-238 share at `t = 0`.
    pub u238_frac: f64,
    /// Th-232 share at `t = 0`.
    pub th232_frac: f64,
}

impl Default for RadiogenicModel {
    fn default() -> Self {
        // ~20 TW bulk-silicate Earth normalization (~3.3e-11 W/kg); chondritic
        // split (documented approximation).
        Self {
            present_heating_w_per_kg: 3.3e-11,
            k40_frac: 0.25,
            u238_frac: 0.35,
            th232_frac: 0.40,
        }
    }
}

impl RadiogenicModel {
    /// Validates normalization and fraction sum.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] on invalid values.
    pub fn validate(&self) -> Result<(), CoreError> {
        if !(self.present_heating_w_per_kg.is_finite() && self.present_heating_w_per_kg >= 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "present_heating_w_per_kg",
                constraint: "finite and >= 0",
                value: self.present_heating_w_per_kg,
            });
        }
        for (name, v) in [
            ("k40_frac", self.k40_frac),
            ("u238_frac", self.u238_frac),
            ("th232_frac", self.th232_frac),
        ] {
            if !(v.is_finite() && v >= 0.0) {
                return Err(CoreError::OutOfRange {
                    quantity: name,
                    constraint: "finite and >= 0",
                    value: v,
                });
            }
        }
        let sum = self.k40_frac + self.u238_frac + self.th232_frac;
        if (sum - 1.0).abs() > 1.0e-9 {
            return Err(CoreError::OutOfRange {
                quantity: "isotope fractions",
                constraint: "sum == 1",
                value: sum,
            });
        }
        Ok(())
    }

    /// `H(t)/H(0) = Σ f_i · 2^(−t/t½_i)`.
    #[must_use]
    pub fn decay_factor(&self, age_s: f64) -> f64 {
        let t = age_s / GYR_S;
        self.k40_frac * 2.0_f64.powf(-t / 1.248)
            + self.u238_frac * 2.0_f64.powf(-t / 4.468)
            + self.th232_frac * 2.0_f64.powf(-t / 14.05)
    }
}

/// Radiogenic heating power in W at `age_s` for a silicate mass.
#[must_use]
pub fn radiogenic_heating_w(model: &RadiogenicModel, silicate_mass_kg: f64, age_s: f64) -> f64 {
    model.present_heating_w_per_kg * silicate_mass_kg * model.decay_factor(age_s)
}

/// Internal (Kelvin–Helmholtz) luminosity in W: `L = ε · 4πR²σT_int⁴`.
/// `ε` is the *effective* emissivity of the insulating envelope: for real
/// Earth-like interiors the escaping flux is ~1e-9 of the bare-σT⁴ value
/// (crust/atmosphere insulation), so callers pass `ε ≈ 1e-9` there
/// (LIMITATIONS §13).
#[must_use]
pub fn luminosity_internal_w(radius_m: f64, internal_temp_k: f64, emissivity: f64) -> f64 {
    emissivity
        * 4.0
        * std::f64::consts::PI
        * radius_m
        * radius_m
        * STEFAN_BOLTZMANN_SI
        * internal_temp_k.powi(4)
}

/// Material parameters of the thermal evolution.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalMaterial {
    /// Bulk specific heat capacity, J kg⁻¹ K⁻¹ (bulk silicate ≈ 1200).
    pub cv_j_per_kg_k: f64,
    /// Effective (insulating) emissivity in `(0, 1]` — see
    /// [`luminosity_internal_w`].
    pub emissivity: f64,
}

impl Default for ThermalMaterial {
    fn default() -> Self {
        Self {
            cv_j_per_kg_k: 1200.0,
            emissivity: 1.0e-9,
        }
    }
}

/// Thermal state (single-zone internal temperature).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalState {
    /// Mean internal temperature, K.
    pub internal_temp_k: f64,
}

/// One explicit thermal step (documented Euler discretization):
/// `C_v M ΔT = (H − L) Δt`. The surface temperature is the diagnostic
/// `max(T_eq, T_int)` — **no habitability claim**.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalStepReport {
    /// Internal-energy change `C_v M ΔT`, J.
    pub delta_u_j: f64,
    /// Radiogenic energy input over the step, J.
    pub heating_j: f64,
    /// Radiated energy over the step (at the old `T_int`), J.
    pub radiated_j: f64,
    /// New internal temperature, K.
    pub internal_temp_k: f64,
    /// Diagnostic surface temperature `max(T_eq, T_int)`, K.
    pub surface_temp_k: f64,
}

/// Evolves [`ThermalState`] by `dt_s` at stellar age `age_s` (explicit
/// Euler; the discrete ledger `ΔU = (H − L)Δt` is exact by construction).
/// Steps that would drive `T_int ≤ 0` under the explicit scheme are refused
/// (never silently integrated into nonsense).
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for invalid step/material parameters or steps
/// exceeding the explicit stability limit.
pub fn evolve_thermal_step(
    planet: &LayeredPlanet,
    state: &mut ThermalState,
    model: &RadiogenicModel,
    material: &ThermalMaterial,
    age_s: f64,
    dt_s: f64,
    t_eq_k: f64,
) -> Result<ThermalStepReport, CoreError> {
    model.validate()?;
    for (name, v, lo) in [
        ("age_s", age_s, -1.0),
        ("dt_s", dt_s, 0.0),
        ("t_eq_k", t_eq_k, 0.0),
        ("cv_j_per_kg_k", material.cv_j_per_kg_k, 0.0),
    ] {
        if !(v.is_finite() && v > lo) {
            return Err(CoreError::OutOfRange {
                quantity: name,
                constraint: "finite and > 0",
                value: v,
            });
        }
    }
    if !(material.emissivity.is_finite() && (0.0..=1.0).contains(&material.emissivity)) {
        return Err(CoreError::OutOfRange {
            quantity: "emissivity",
            constraint: "in [0, 1]",
            value: material.emissivity,
        });
    }
    let radius = planet.radius_m();
    let silicate = planet.core_mass_kg() + planet.mantle_mass_kg();
    let heating_w = radiogenic_heating_w(model, silicate, age_s);
    let radiated_w = luminosity_internal_w(radius, state.internal_temp_k, material.emissivity);
    let heating_j = heating_w * dt_s;
    let radiated_j = radiated_w * dt_s;
    let heat_capacity = material.cv_j_per_kg_k * planet.mass_kg;
    let delta_u_j = heating_j - radiated_j;
    // Explicit stability guard: refuse rather than integrate past T ≤ 0.
    if delta_u_j <= -heat_capacity * state.internal_temp_k {
        return Err(CoreError::OutOfRange {
            quantity: "dt_s",
            constraint: "within explicit thermal stability limit (ΔU > −C_v M T)",
            value: dt_s,
        });
    }
    let delta_t = delta_u_j / heat_capacity;
    state.internal_temp_k += delta_t;
    Ok(ThermalStepReport {
        delta_u_j,
        heating_j,
        radiated_j,
        internal_temp_k: state.internal_temp_k,
        surface_temp_k: state.internal_temp_k.max(t_eq_k),
    })
}
