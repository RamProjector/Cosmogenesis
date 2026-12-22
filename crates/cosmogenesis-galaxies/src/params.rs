//! Tunable semi-analytic parameters with literature provenance.

/// Semi-analytic galaxy-evolution parameters.
///
/// Defaults are documented, scientifically motivated values (see
/// `docs/NUMERICAL_METHODS.md` §17 for each formula and source); they are
/// tunable model knobs of a semi-analytic prescription, not measured constants
/// (which live in `cosmogenesis-core::constants` and are frozen per
/// CORE_REQUIREMENTS §2).
#[derive(Debug, Clone, PartialEq)]
pub struct GalaxyParams {
    /// Cosmic baryon fraction `Ω_b / Ω_m` (Planck 2018: 0.049/0.315 ≈ 0.156).
    pub baryon_fraction: f64,
    /// Below this virial temperature (K) accretion is treated as a cold flow
    /// (no shock heating) — Dekel & Birnboim (2006) `v_vir ≈ 175 km/s` scale.
    pub cold_mode_t_vir_max_k: f64,
    /// Metal mass fraction carried by newly accreted gas (`Z_acc`).
    /// `0.0` = pristine accretion (default); a small floor (e.g. `1e-2`)
    /// approximates pre-enriched inflow and closes the metal budget through
    /// `accreted_metals_msun`.
    pub accretion_metallicity_z: f64,
    /// Cooling-function normalization `Λ₀` in erg cm³ s⁻¹ at `10⁶ K`.
    pub cooling_lambda_0: f64,
    /// Cooling-function temperature exponent (`Λ ∝ T^α`).
    pub cooling_temp_exponent: f64,
    /// Metallicity enhancement of cooling (`Λ ∝ 1 + boost·Z/Z⊙`).
    pub cooling_metallicity_boost: f64,
    /// Observed star-formation threshold `Σ_min` in `M⊙ pc⁻²`
    /// (Martin & Kennicutt 2001).
    pub sigma_sf_min_msun_pc2: f64,
    /// Kennicutt (1998) normalization `A` in `M⊙ yr⁻¹ kpc⁻²` at
    /// `Σ_gas = 1 M⊙ pc⁻²`.
    pub ks_norm: f64,
    /// Kennicutt (1998) index `N = 1.4 ± 0.15`.
    pub ks_index: f64,
    /// Disk scale radius in units of `R_vir` (`λ = 0.05` fiducial gives
    /// `r_disc ≈ 0.035 R_vir`, Mo et al. 1998 / Guo et al. 2011).
    pub disk_radius_frac: f64,
    /// Maximum fraction of the cold reservoir a single step may convert.
    pub max_cold_consumed_frac: f64,
    /// SN reheating efficiency `ε` in `ε_disc = ε·[0.5 + (V₀/v_vir)^β]`
    /// (Martin 1999 / Guo et al. 2011 eq. 20 form).
    pub reheat_efficiency: f64,
    /// SN reheating velocity exponent `β`.
    pub reheat_beta: f64,
    /// SN reheating reference velocity `V₀` in km s⁻¹.
    pub reheat_v0_kms: f64,
    /// Energy-conservation cap coefficient `α_SN` in
    /// `f_reheat ≤ α_SN (V_SN/v_vir)²` (Kang et al. 2006).
    pub sn_energy_cap_alpha: f64,
    /// SN energy scale `V_SN` in km s⁻¹ (Kang et al. 2006: 630).
    pub sn_v_sn_kms: f64,
    /// Ejection loading normalization.
    pub eject_norm: f64,
    /// Ejection reference velocity in km s⁻¹ (low-`v_vir` halos eject more).
    pub eject_v0_kms: f64,
    /// Ejection velocity exponent.
    pub eject_beta: f64,
    /// AGN maintenance-mode heating enabled (Croton et al. 2006 radio mode).
    pub agn_enabled: bool,
    /// Hot-gas mass offset per unit SMBH growth (parameterized radio-mode
    /// efficiency `κ_AGN · Ṁ_BH c² / (½ v_vir²)` folded into one number).
    pub agn_heat_per_smbh_growth: f64,
    /// SMBH growth per unit stellar mass formed (quasar-mode proxy).
    pub smbh_growth_per_star: f64,
    /// Baryonic mass ratio at or above which a merger is *major* (1/3).
    pub major_merger_ratio: f64,
    /// Fraction of the secondary's stellar mass added to the bulge in minor
    /// mergers (Guo et al. 2011: all → 1.0).
    pub minor_bulge_fraction: f64,
    /// Disk-instability bulge growth enabled (Mo et al. 1998 criterion).
    pub disk_instability: bool,
}

impl Default for GalaxyParams {
    fn default() -> Self {
        Self {
            baryon_fraction: 0.156,
            cold_mode_t_vir_max_k: 1.0e6,
            accretion_metallicity_z: 0.0,
            cooling_lambda_0: 1.0e-23,
            cooling_temp_exponent: -0.7,
            cooling_metallicity_boost: 1.0,
            sigma_sf_min_msun_pc2: 10.0,
            ks_norm: 2.5e-4,
            ks_index: 1.4,
            disk_radius_frac: 0.035,
            max_cold_consumed_frac: 0.9,
            reheat_efficiency: 1.0,
            reheat_beta: 2.0,
            reheat_v0_kms: 70.0,
            sn_energy_cap_alpha: 0.25,
            sn_v_sn_kms: 630.0,
            eject_norm: 1.0,
            eject_v0_kms: 220.0,
            eject_beta: 2.0,
            agn_enabled: true,
            agn_heat_per_smbh_growth: 10.0,
            smbh_growth_per_star: 1.0e-3,
            major_merger_ratio: 1.0 / 3.0,
            minor_bulge_fraction: 1.0,
            disk_instability: true,
        }
    }
}
