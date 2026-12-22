//! Host dark-matter halo descriptor and virial relations.

use cosmogenesis_core::constants::{GRAVITATIONAL_CONSTANT_SI, NOMINAL_SOLAR_MASS_KG, PARSEC_M};
use cosmogenesis_core::{CoreError, HaloId};

/// Host dark-matter halo for semi-analytic galaxy evolution.
#[derive(Debug, Clone, PartialEq)]
pub struct HostHalo {
    /// Phase-4 FoF (or catalog) halo identifier this galaxy lives in.
    pub halo_id: HaloId,
    /// Virial mass in solar masses.
    pub mass_msun: f64,
    /// Redshift of the current halo state.
    pub redshift: f64,
    /// Virial radius `R_vir` in kpc (from the Phase-4 halo catalog or a
    /// mean-density definition upstream of this crate).
    pub virial_radius_kpc: f64,
}

/// `T_vir = 35.9 (v_vir / km s⁻¹)² K` (mean molecular weight ≈ 0.6 form used
/// by Croton et al. 2006 and successors).
pub const VIRIAL_TEMPERATURE_COEFFICIENT_K: f64 = 35.9;

impl HostHalo {
    /// Builds a host halo; masses and radii must be positive and finite.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] when `mass_msun` or `virial_radius_kpc` is not
    /// positive and finite, or `redshift` is not finite.
    pub fn new(
        halo_id: HaloId,
        mass_msun: f64,
        redshift: f64,
        virial_radius_kpc: f64,
    ) -> Result<Self, CoreError> {
        if !(mass_msun.is_finite() && mass_msun > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "halo mass_msun",
                constraint: "finite and > 0",
                value: mass_msun,
            });
        }
        if !(virial_radius_kpc.is_finite() && virial_radius_kpc > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "halo virial_radius_kpc",
                constraint: "finite and > 0",
                value: virial_radius_kpc,
            });
        }
        if !redshift.is_finite() {
            return Err(CoreError::NonFinite {
                quantity: "halo redshift",
                value: redshift,
            });
        }
        Ok(Self {
            halo_id,
            mass_msun,
            redshift,
            virial_radius_kpc,
        })
    }

    /// Virial circular velocity `v_vir = sqrt(G M / R_vir)` in km s⁻¹.
    #[must_use]
    pub fn virial_velocity_kms(&self) -> f64 {
        let m_kg = self.mass_msun * NOMINAL_SOLAR_MASS_KG;
        let r_m = self.virial_radius_kpc * 1.0e3 * PARSEC_M;
        (GRAVITATIONAL_CONSTANT_SI * m_kg / r_m).sqrt() / 1.0e3
    }

    /// Virial temperature in kelvin ([`VIRIAL_TEMPERATURE_COEFFICIENT_K`]).
    #[must_use]
    pub fn virial_temperature_k(&self) -> f64 {
        let v = self.virial_velocity_kms();
        VIRIAL_TEMPERATURE_COEFFICIENT_K * v * v
    }
}
