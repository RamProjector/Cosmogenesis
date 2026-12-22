//! Single-zone semi-analytic evolution step (NUMERICAL_METHODS §17).

use cosmogenesis_core::CoreError;
use cosmogenesis_core::constants::{
    BOLTZMANN_CONSTANT_J_K, GRAVITATIONAL_CONSTANT_SI, JULIAN_YEAR_S, NOMINAL_SOLAR_MASS_KG,
    PARSEC_M, PROTON_MASS_KG,
};

use crate::enrichment::EnrichmentModel;
use crate::galaxy::Galaxy;
use crate::halo::HostHalo;
use crate::params::GalaxyParams;

/// Mean molecular weight of the hot ionized plasma (`μ ≈ 0.6`).
const MEAN_MOLECULAR_WEIGHT: f64 = 0.6;

/// Energy-impact trigger flags for event emission (CORE_REQUIREMENTS R1:
/// events fire only from real outcome values).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct StepTriggers {
    /// Stars actually formed this step (`formed_mass_msun > 0`).
    pub stars_formed: bool,
    /// Enrichment actually applied this step (`new_metal_mass_msun > 0`).
    pub enrichment_applied: bool,
}

/// Result of one [`evolve_galaxy`] step.
#[derive(Debug, Clone, PartialEq)]
pub struct GalaxyStepOutcome {
    /// Baryonic mass accreted this step (solar masses).
    pub accreted_msun: f64,
    /// `true` when accretion was a cold flow (no shock heating).
    pub cold_flow: bool,
    /// Hot gas cooled onto the cold reservoir (solar masses).
    pub cooled_msun: f64,
    /// AGN maintenance-mode heating applied against cooling (solar masses).
    pub agn_heating_msun: f64,
    /// Star formation rate this step (`M⊙ yr⁻¹`).
    pub sfr_msun_yr: f64,
    /// Total stellar mass formed before recycling (solar masses).
    pub formed_msun: f64,
    /// Promptly recycled stellar mass returned to the cold phase.
    pub returned_msun: f64,
    /// Newly produced metal mass added this step.
    pub new_metal_mass_msun: f64,
    /// Cold gas reheated into the hot phase by supernovae.
    pub reheated_msun: f64,
    /// Hot gas ejected beyond the halo by supernovae.
    pub ejected_msun: f64,
    /// SMBH mass growth this step.
    pub smbh_growth_msun: f64,
    /// Disk-instability mass transferred from disk to bulge.
    pub bulge_instability_msun: f64,
    /// Event trigger flags (condition-triggered emission).
    pub triggers: StepTriggers,
}

/// Evolves `galaxy` by `dt_yr` years on `halo`, accreting
/// `dm_accreted_msun` fresh baryons this step.
///
/// Ordering (documented, non-circular): accretion split (cold flow vs shock
/// heating) → cooling with AGN offset → Kennicutt–Schmidt star formation →
/// instantaneous-recycling enrichment → SN reheating and ejection → SMBH
/// growth → disk instability. All bookkeeping is exact transfers between
/// components; the baryon and metal budgets close to f64 rounding.
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for non-positive/non-finite `dt_yr` or negative
/// `dm_accreted_msun`.
pub fn evolve_galaxy(
    galaxy: &mut Galaxy,
    halo: &HostHalo,
    dt_yr: f64,
    dm_accreted_msun: f64,
    enrichment: &EnrichmentModel,
    params: &GalaxyParams,
) -> Result<GalaxyStepOutcome, CoreError> {
    if !(dt_yr.is_finite() && dt_yr > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "dt_yr",
            constraint: "finite and > 0",
            value: dt_yr,
        });
    }
    if !(dm_accreted_msun.is_finite() && dm_accreted_msun >= 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "dm_accreted_msun",
            constraint: "finite and >= 0",
            value: dm_accreted_msun,
        });
    }
    if !(params.accretion_metallicity_z.is_finite() && params.accretion_metallicity_z >= 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "accretion_metallicity_z",
            constraint: "finite and >= 0",
            value: params.accretion_metallicity_z,
        });
    }
    let dt_s = dt_yr * JULIAN_YEAR_S;
    let v_vir = halo.virial_velocity_kms();
    let t_vir = halo.virial_temperature_k();

    // ---- 1. Accretion: cold flow vs shock heating --------------------------
    // Accreted gas carries metal fraction `accretion_metallicity_z`
    // (default 0 = pristine). The metals enter through `accreted_metals_msun`
    // — the same budget returned at death — so the metal ledger closes
    // exactly for any `Z_acc` (p7k/p7l).
    let cold_flow = t_vir < params.cold_mode_t_vir_max_k;
    galaxy.accreted_msun += dm_accreted_msun;
    let dm_acc_metals = params.accretion_metallicity_z * dm_accreted_msun;
    galaxy.accreted_metals_msun += dm_acc_metals;
    if cold_flow {
        galaxy.cold_gas_msun += dm_accreted_msun;
        galaxy.cold_metals_msun += dm_acc_metals;
    } else {
        galaxy.hot_gas_msun += dm_accreted_msun;
        galaxy.hot_metals_msun += dm_acc_metals;
    }

    // ---- 2. Cooling with AGN offset ---------------------------------------
    let t_cool_s = cooling_time_s(
        galaxy.hot_gas_msun,
        galaxy.hot_metallicity_z(),
        t_vir,
        halo.virial_radius_kpc,
        params,
    );
    let dm_cool_raw_msun = galaxy.hot_gas_msun * (1.0 - (-dt_s / t_cool_s).exp());

    // Predicted star formation this step (from cold + predicted cooling) is
    // used to power the AGN offset before the cooled gas joins the cold
    // reservoir (documented non-circular ordering).
    let predicted_cold = galaxy.cold_gas_msun + dm_cool_raw_msun;
    let sfr_predicted = kennicutt_schmidt_sfr(predicted_cold, halo, params);
    let dm_smbh = params.smbh_growth_per_star * sfr_predicted * dt_yr;
    let quasar_maintenance = t_cool_s > free_fall_time_s(galaxy.hot_gas_msun, halo);
    let agn_heating_msun = if params.agn_enabled && quasar_maintenance {
        (params.agn_heat_per_smbh_growth * dm_smbh).min(dm_cool_raw_msun)
    } else {
        0.0
    };
    let cooled_msun = dm_cool_raw_msun - agn_heating_msun;
    galaxy.hot_gas_msun -= cooled_msun;
    // Cool gas carries its metals with it.
    let z_hot = galaxy.hot_metallicity_z();
    let cooled_metals = z_hot * cooled_msun;
    galaxy.hot_metals_msun -= cooled_metals;
    galaxy.cold_gas_msun += cooled_msun;
    galaxy.cold_metals_msun += cooled_metals;

    // ---- 3. Kennicutt–Schmidt star formation ------------------------------
    let sfr_msun_yr = kennicutt_schmidt_sfr(galaxy.cold_gas_msun, halo, params);
    let formed_msun =
        (sfr_msun_yr * dt_yr).min(params.max_cold_consumed_frac * galaxy.cold_gas_msun);
    let z_cold = galaxy.cold_metallicity_z();

    // ---- 4. Instantaneous recycling + enrichment --------------------------
    let returned_msun = enrichment.return_fraction * formed_msun;
    let locked_msun = formed_msun - returned_msun;
    let new_metals = enrichment.net_metal_yield * formed_msun;
    // Cold gas loses the formed mass with its birth metals; the returned gas
    // brings birth metals back plus all newly produced metals; locked stars
    // keep their birth metals.
    let taken_metals = z_cold * formed_msun;
    galaxy.cold_metals_msun -= taken_metals;
    galaxy.cold_gas_msun -= formed_msun;
    galaxy.cold_gas_msun += returned_msun;
    galaxy.cold_metals_msun += z_cold * returned_msun + new_metals;
    galaxy.stellar_mass_msun += locked_msun;
    galaxy.stellar_metals_msun += z_cold * locked_msun;
    galaxy.new_metals_msun += new_metals;

    // ---- 5. SN reheating and ejection ------------------------------------
    let reheat_loading = (params.reheat_efficiency
        * (0.5 + (params.reheat_v0_kms / v_vir.max(1.0)).powf(params.reheat_beta)))
    .min(params.sn_energy_cap_alpha * (params.sn_v_sn_kms / v_vir.max(1.0)).powi(2));
    let reheated_msun = (reheat_loading * formed_msun)
        .min(galaxy.cold_gas_msun)
        .max(0.0);
    let reheat_metals = z_cold * reheated_msun;
    galaxy.cold_gas_msun -= reheated_msun;
    galaxy.cold_metals_msun -= reheat_metals;
    galaxy.hot_gas_msun += reheated_msun;
    galaxy.hot_metals_msun += reheat_metals;

    let eject_loading =
        params.eject_norm * (params.eject_v0_kms / v_vir.max(1.0)).powf(params.eject_beta);
    let ejected_msun = (eject_loading * formed_msun)
        .min(galaxy.hot_gas_msun)
        .max(0.0);
    let eject_metals = galaxy.hot_metallicity_z() * ejected_msun;
    galaxy.hot_gas_msun -= ejected_msun;
    galaxy.hot_metals_msun -= eject_metals;
    galaxy.ejected_gas_msun += ejected_msun;
    galaxy.ejected_metals_msun += eject_metals;

    // ---- 6. SMBH growth ---------------------------------------------------
    galaxy.smbh_mass_msun += dm_smbh;

    // ---- 7. Disk instability ----------------------------------------------
    let bulge_instability_msun = if params.disk_instability {
        transfer_unstable_disk_to_bulge(galaxy, halo, params)
    } else {
        0.0
    };

    Ok(GalaxyStepOutcome {
        accreted_msun: dm_accreted_msun,
        cold_flow,
        cooled_msun,
        agn_heating_msun,
        sfr_msun_yr,
        formed_msun,
        returned_msun,
        new_metal_mass_msun: new_metals,
        reheated_msun,
        ejected_msun,
        smbh_growth_msun: dm_smbh,
        bulge_instability_msun,
        triggers: StepTriggers {
            stars_formed: formed_msun > 0.0,
            enrichment_applied: new_metals > 0.0,
        },
    })
}

/// Disk-averaged Kennicutt (1998) star-formation law on the cold reservoir:
/// `Σ_SFR = A (Σ_gas / 1 M⊙ pc⁻²)^N M⊙ yr⁻¹ kpc⁻²`, applied only when
/// `Σ_gas ≥ Σ_min` (Martin & Kennicutt 2001 threshold). Returns `M⊙ yr⁻¹`.
#[must_use]
pub fn kennicutt_schmidt_sfr(cold_gas_msun: f64, halo: &HostHalo, params: &GalaxyParams) -> f64 {
    let r_disc_kpc = params.disk_radius_frac * halo.virial_radius_kpc;
    let area_pc2 = 2.0 * std::f64::consts::PI * (r_disc_kpc * 1.0e3).powi(2);
    if area_pc2 <= 0.0 || cold_gas_msun <= 0.0 {
        return 0.0;
    }
    let sigma_gas = cold_gas_msun / area_pc2;
    if sigma_gas < params.sigma_sf_min_msun_pc2 {
        return 0.0;
    }
    let sigma_sfr = params.ks_norm * sigma_gas.powf(params.ks_index);
    sigma_sfr * 2.0 * std::f64::consts::PI * r_disc_kpc * r_disc_kpc
}

/// Cooling time of the hot phase in seconds at the mean density within
/// `R_vir` (White & Frenk 1991 single-zone form):
/// `t_cool = (3/2) k_B T / (n Λ)` with `Λ = Λ₀ (T/10⁶ K)^α (1 + b Z/Z⊙)`.
#[must_use]
pub fn cooling_time_s(
    hot_gas_msun: f64,
    hot_z: f64,
    t_vir_k: f64,
    virial_radius_kpc: f64,
    params: &GalaxyParams,
) -> f64 {
    if hot_gas_msun <= 0.0 {
        return f64::INFINITY;
    }
    let m_kg = hot_gas_msun * NOMINAL_SOLAR_MASS_KG;
    let r_m = virial_radius_kpc * 1.0e3 * PARSEC_M;
    let volume_m3 = 4.0 / 3.0 * std::f64::consts::PI * r_m.powi(3);
    let rho = m_kg / volume_m3;
    let n_m3 = rho / (MEAN_MOLECULAR_WEIGHT * PROTON_MASS_KG);
    let lambda_si = params.cooling_lambda_0
        * (t_vir_k / 1.0e6).powf(params.cooling_temp_exponent)
        * (1.0 + params.cooling_metallicity_boost * hot_z)
        * 1.0e-13; // erg cm³ s⁻¹ → J m³ s⁻¹
    let denom = n_m3 * lambda_si;
    if denom <= 0.0 {
        return f64::INFINITY;
    }
    (1.5 * BOLTZMANN_CONSTANT_J_K * t_vir_k / denom).max(1.0)
}

/// Free-fall time of the hot phase in seconds at the mean density within
/// `R_vir`: `t_ff = sqrt(3π / (32 G ρ))`.
#[must_use]
pub fn free_fall_time_s(hot_gas_msun: f64, halo: &HostHalo) -> f64 {
    if hot_gas_msun <= 0.0 {
        return f64::INFINITY;
    }
    let m_kg = hot_gas_msun * NOMINAL_SOLAR_MASS_KG;
    let r_m = halo.virial_radius_kpc * 1.0e3 * PARSEC_M;
    let rho = m_kg / (4.0 / 3.0 * std::f64::consts::PI * r_m.powi(3));
    (3.0 * std::f64::consts::PI / (32.0 * GRAVITATIONAL_CONSTANT_SI * rho)).sqrt()
}

/// Disk-instability transfer (Mo et al. 1998 / Guo et al. 2011 eq. 17):
/// when `V_c / sqrt(G m_d / r_d) <= 1`, move disk stars to the bulge until
/// stability is restored. Returns the transferred mass.
fn transfer_unstable_disk_to_bulge(
    galaxy: &mut Galaxy,
    halo: &HostHalo,
    params: &GalaxyParams,
) -> f64 {
    let disk_msun = galaxy.disk_mass_msun();
    if disk_msun <= 0.0 {
        return 0.0;
    }
    let r_disc_kpc = params.disk_radius_frac * halo.virial_radius_kpc;
    let r_d_m = r_disc_kpc * 1.0e3 * PARSEC_M;
    let v_c_m_s = halo.virial_velocity_kms() * 1.0e3;
    let m_stable_kg = v_c_m_s * v_c_m_s * r_d_m / GRAVITATIONAL_CONSTANT_SI;
    let m_stable_msun = m_stable_kg / NOMINAL_SOLAR_MASS_KG;
    let transfer = (disk_msun - m_stable_msun).clamp(0.0, disk_msun);
    if transfer > 0.0 {
        galaxy.bulge_mass_msun += transfer;
    }
    transfer
}
