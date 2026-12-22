//! Equilibrium/greenhouse temperatures and simplified atmospheric escape.

use cosmogenesis_core::CoreError;
use cosmogenesis_core::constants::{
    ASTRONOMICAL_UNIT_M, BOLTZMANN_CONSTANT_J_K, GRAVITATIONAL_CONSTANT_SI, NOMINAL_SOLAR_MASS_KG,
    STEFAN_BOLTZMANN_SI,
};

/// Equilibrium temperature in kelvin (Méndez & Rivera-Valentín 2017):
/// `T_eq = [L(1−A_B)/(16πσβa²)]^(1/4)` with `β` the redistribution factor
/// (`β = 1` fast rotator, `≈ 0.5` tidally locked without redistribution).
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for invalid luminosity/albedo/β/axis.
pub fn equilibrium_temperature_k(
    luminosity_lsun: f64,
    a_au: f64,
    bond_albedo: f64,
    redistribution_beta: f64,
) -> Result<f64, CoreError> {
    if !(luminosity_lsun.is_finite() && luminosity_lsun > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "luminosity_lsun",
            constraint: "finite and > 0",
            value: luminosity_lsun,
        });
    }
    if !(a_au.is_finite() && a_au > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "a_au",
            constraint: "finite and > 0",
            value: a_au,
        });
    }
    if !(bond_albedo.is_finite() && (0.0..1.0).contains(&bond_albedo)) {
        return Err(CoreError::OutOfRange {
            quantity: "bond_albedo",
            constraint: "in [0, 1)",
            value: bond_albedo,
        });
    }
    if !(redistribution_beta.is_finite() && redistribution_beta > 0.0 && redistribution_beta <= 1.0)
    {
        return Err(CoreError::OutOfRange {
            quantity: "redistribution_beta",
            constraint: "finite, in (0, 1]",
            value: redistribution_beta,
        });
    }
    let l_w = luminosity_lsun * nominal_solar_luminosity_w();
    let a_m = a_au * ASTRONOMICAL_UNIT_M;
    let t4 = l_w * (1.0 - bond_albedo)
        / (16.0 * std::f64::consts::PI * STEFAN_BOLTZMANN_SI * redistribution_beta * a_m * a_m);
    Ok(t4.powf(0.25))
}

/// Greenhouse surface temperature (Raval & Ramanathan 1989):
/// `T_s = T_eq/(1−g)^(1/4)` with normalized greenhouse forcing `g ∈ [0, 1)`.
/// Diagnostic only — **no habitability claim is made or implied**.
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for `g ∉ [0, 1)` or non-positive `T_eq`.
pub fn surface_temperature_k(t_eq_k: f64, greenhouse_g: f64) -> Result<f64, CoreError> {
    if !(t_eq_k.is_finite() && t_eq_k > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "t_eq_k",
            constraint: "finite and > 0",
            value: t_eq_k,
        });
    }
    if !(greenhouse_g.is_finite() && (0.0..1.0).contains(&greenhouse_g)) {
        return Err(CoreError::OutOfRange {
            quantity: "greenhouse_g",
            constraint: "in [0, 1)",
            value: greenhouse_g,
        });
    }
    Ok(t_eq_k / (1.0 - greenhouse_g).powf(0.25))
}

/// Jeans escape parameter `λ = G M m/(k_B T R)` (Jeans 1925; dimensionless).
#[must_use]
pub fn jeans_parameter(
    mass_kg: f64,
    radius_m: f64,
    exobase_temperature_k: f64,
    particle_mass_kg: f64,
) -> f64 {
    GRAVITATIONAL_CONSTANT_SI * mass_kg * particle_mass_kg
        / (BOLTZMANN_CONSTANT_J_K * exobase_temperature_k * radius_m)
}

/// Escape regime from the Jeans parameter (thresholds as summarized in
/// Fossati et al. 2017): `λ ≳ 30` bound, `λ < 15` active, `λ ≲ 1.5`
/// hydrodynamic blow-off.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EscapeRegime {
    /// Hydrostatic, essentially bound (`λ ≥ 15`).
    Bound,
    /// Thermally active escape (`1.5 ≤ λ < 15`).
    Active,
    /// Hydrodynamic blow-off (`λ < 1.5`).
    BlowOff,
}

/// Classifies a Jeans parameter into [`EscapeRegime`].
#[must_use]
pub fn regime_for_lambda(lambda: f64) -> EscapeRegime {
    if lambda < 1.5 {
        EscapeRegime::BlowOff
    } else if lambda < 15.0 {
        EscapeRegime::Active
    } else {
        EscapeRegime::Bound
    }
}

/// Classical Jeans flux at the exobase in kg m⁻² s⁻¹:
/// `Φ = n_exo · sqrt(k_B T/(2π m)) · (1+λ) e^(−λ)`.
#[must_use]
pub fn jeans_escape_flux_kg_m2_s(
    exobase_number_density_m3: f64,
    exobase_temperature_k: f64,
    particle_mass_kg: f64,
    lambda: f64,
) -> f64 {
    exobase_number_density_m3
        * (BOLTZMANN_CONSTANT_J_K * exobase_temperature_k
            / (2.0 * std::f64::consts::PI * particle_mass_kg))
            .sqrt()
        * (1.0 + lambda)
        * (-lambda).exp()
}

/// Jeans escape rate in kg s⁻¹ (flux × `4πR²` at the exobase radius).
#[must_use]
pub fn jeans_escape_rate_kg_s(
    exobase_number_density_m3: f64,
    exobase_temperature_k: f64,
    particle_mass_kg: f64,
    mass_kg: f64,
    exobase_radius_m: f64,
) -> f64 {
    let lambda = jeans_parameter(
        mass_kg,
        exobase_radius_m,
        exobase_temperature_k,
        particle_mass_kg,
    );
    4.0 * std::f64::consts::PI
        * exobase_radius_m
        * exobase_radius_m
        * jeans_escape_flux_kg_m2_s(
            exobase_number_density_m3,
            exobase_temperature_k,
            particle_mass_kg,
            lambda,
        )
}

/// Energy-limited escape rate (Watson et al. 1981; Erkaev et al. 2007):
/// `Ṁ = ε π F_XUV R_XUV³/(G M)` with `R_XUV = xuv_radius_frac · R`
/// (tidal correction `K(ξ) = 1` documented — no Roche-lobe model).
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for invalid inputs.
pub fn energy_limited_escape_rate_kg_s(
    xuv_flux_w_m2: f64,
    mass_kg: f64,
    radius_m: f64,
    efficiency: f64,
    xuv_radius_frac: f64,
) -> Result<f64, CoreError> {
    if !(xuv_flux_w_m2.is_finite() && xuv_flux_w_m2 >= 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "xuv_flux_w_m2",
            constraint: "finite and >= 0",
            value: xuv_flux_w_m2,
        });
    }
    if !(mass_kg.is_finite() && mass_kg > 0.0 && radius_m.is_finite() && radius_m > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "mass_kg/radius_m",
            constraint: "finite and > 0",
            value: mass_kg,
        });
    }
    if !(efficiency.is_finite() && (0.0..=1.0).contains(&efficiency)) {
        return Err(CoreError::OutOfRange {
            quantity: "efficiency",
            constraint: "in [0, 1]",
            value: efficiency,
        });
    }
    if !(xuv_radius_frac.is_finite() && xuv_radius_frac > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "xuv_radius_frac",
            constraint: "finite and > 0",
            value: xuv_radius_frac,
        });
    }
    let r_xuv = xuv_radius_frac * radius_m;
    Ok(
        efficiency * std::f64::consts::PI * xuv_flux_w_m2 * r_xuv.powi(3)
            / (GRAVITATIONAL_CONSTANT_SI * mass_kg),
    )
}

/// Nominal solar luminosity used by [`equilibrium_temperature_k`] (W;
/// IAU-consistent `3.828e26`).
#[must_use]
pub fn nominal_solar_luminosity_w() -> f64 {
    3.828e26
}

/// Nominal solar mass (kg).
#[must_use]
pub fn nominal_solar_mass_kg() -> f64 {
    NOMINAL_SOLAR_MASS_KG
}
