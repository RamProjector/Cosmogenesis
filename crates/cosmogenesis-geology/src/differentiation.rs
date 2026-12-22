//! Differentiation energy from numerical equal-mass shells.

use cosmogenesis_core::CoreError;
use cosmogenesis_core::constants::GRAVITATIONAL_CONSTANT_SI;

use crate::interior::{
    DENSITY_CORE_KG_M3, DENSITY_MANTLE_KG_M3, DENSITY_WATER_KG_M3, InteriorConfig,
};

/// Gravitational binding energy of equal-mass shells with the given densities
/// (innermost first): `U = −Σ_i G m_i Δm / r_i` with shell-center radii from
/// cumulative volumes. Deterministic quadrature (documented).
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for empty profiles or invalid inputs.
pub fn shell_binding_energy_j(
    densities_kg_m3: &[f64],
    total_mass_kg: f64,
    radius_m: f64,
) -> Result<f64, CoreError> {
    if densities_kg_m3.is_empty() {
        return Err(CoreError::OutOfRange {
            quantity: "densities",
            constraint: "non-empty",
            value: 0.0,
        });
    }
    if !(total_mass_kg.is_finite() && total_mass_kg > 0.0 && radius_m.is_finite() && radius_m > 0.0)
    {
        return Err(CoreError::OutOfRange {
            quantity: "mass/radius",
            constraint: "finite and > 0",
            value: total_mass_kg,
        });
    }
    for (i, d) in densities_kg_m3.iter().enumerate() {
        if !(d.is_finite() && *d > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "shell density",
                constraint: "finite and > 0",
                value: i as f64,
            });
        }
    }
    let n = densities_kg_m3.len() as f64;
    let dm = total_mass_kg / n;
    let mut u = 0.0_f64;
    let mut v_prev = 0.0_f64;
    let mut m_enc = 0.0_f64;
    for d in densities_kg_m3 {
        let v_shell = dm / d;
        let v_mid = v_prev + 0.5 * v_shell;
        let r = (3.0 * v_mid / (4.0 * std::f64::consts::PI)).cbrt();
        m_enc += dm;
        u -= GRAVITATIONAL_CONSTANT_SI * m_enc * dm / r;
        v_prev += v_shell;
    }
    // `radius_m` validates the request; the profile's own volume defines the
    // radii actually used (documented).
    let _ = radius_m;
    Ok(u)
}

/// Differentiation energy `E = U_mixed − U_separated` (≥ 0) for a layered
/// planet: `U_mixed` from uniform-density shells (mass-weighted mean
/// density), `U_separated` from densest-innermost shells (core → mantle →
/// water). Deterministic in `n_shells`.
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for invalid inputs or fractions.
pub fn differentiation_energy_j(
    mass_kg: f64,
    config: &InteriorConfig,
    n_shells: usize,
) -> Result<f64, CoreError> {
    config.validate()?;
    if n_shells < 4 {
        return Err(CoreError::OutOfRange {
            quantity: "n_shells",
            constraint: ">= 4",
            value: n_shells as f64,
        });
    }
    if !(mass_kg.is_finite() && mass_kg > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "mass_kg",
            constraint: "finite and > 0",
            value: mass_kg,
        });
    }
    // Mixed: one density everywhere (mass-weighted mean of layer densities).
    let mean_density = {
        let v = config.core_mass_frac / DENSITY_CORE_KG_M3
            + config.mantle_mass_frac / DENSITY_MANTLE_KG_M3
            + config.water_mass_frac / DENSITY_WATER_KG_M3;
        1.0 / v
    };
    let mixed = vec![mean_density; n_shells];

    // Separated: shells ordered core → mantle → water by mass fraction.
    let n = n_shells as f64;
    let n_core = (config.core_mass_frac * n).round() as usize;
    let n_mantle = (config.mantle_mass_frac * n).round() as usize;
    let mut separated = Vec::with_capacity(n_shells);
    for i in 0..n_shells {
        let d = if i < n_core {
            DENSITY_CORE_KG_M3
        } else if i < n_core + n_mantle {
            DENSITY_MANTLE_KG_M3
        } else if config.water_mass_frac > 0.0 {
            DENSITY_WATER_KG_M3
        } else {
            DENSITY_MANTLE_KG_M3
        };
        separated.push(d);
    }

    let u_mixed = shell_binding_energy_j(&mixed, mass_kg, 1.0)?;
    let u_separated = shell_binding_energy_j(&separated, mass_kg, 1.0)?;
    Ok(u_mixed - u_separated)
}
