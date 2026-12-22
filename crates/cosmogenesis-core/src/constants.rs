//! Verified fundamental physical, astronomical, and reference cosmological
//! constants in SI units.
//!
//! Every constant in this module cites its defining standard or observational
//! reference. Constants that are derived from measured quantities (such as
//! [`NOMINAL_SOLAR_MASS_KG`], which inherits the relative uncertainty of
//! [`GRAVITATIONAL_CONSTANT_SI`]) document that dependence explicitly.

use core::f64::consts::PI;

// ---------------------------------------------------------------------------
// Fundamental physical constants — CODATA 2022 (NIST SP 961 / SP 959, May 2024)
// ---------------------------------------------------------------------------

/// Speed of light in vacuum `c` in `m s⁻¹`.
///
/// Exact defining constant of the SI (CODATA 2022, NIST SP 961).
pub const SPEED_OF_LIGHT_M_S: f64 = 299_792_458.0;

/// Newtonian constant of gravitation `G` in `m³ kg⁻¹ s⁻²`.
///
/// Value: `6.674 30(15) × 10⁻¹¹ m³ kg⁻¹ s⁻²` (CODATA 2022, NIST SP 961).
/// Relative standard uncertainty: `2.2 × 10⁻⁵`.
pub const GRAVITATIONAL_CONSTANT_SI: f64 = 6.674_30e-11;

/// Planck constant `h` in `J s`.
///
/// Exact defining constant of the SI (CODATA 2022, NIST SP 961).
pub const PLANCK_CONSTANT_J_S: f64 = 6.626_070_15e-34;

/// Boltzmann constant `k_B` in `J K⁻¹`.
///
/// Exact defining constant of the SI (CODATA 2022, NIST SP 959).
pub const BOLTZMANN_CONSTANT_J_K: f64 = 1.380_649e-23;

/// Stefan–Boltzmann constant `σ = 2 π⁵ k_B⁴ / (15 h³ c²)` in `W m⁻² K⁻⁴`.
///
/// Exact in terms of SI defining constants; rounded to nearest IEEE-754 `f64`
/// (`5.670 374 419... × 10⁻⁸ W m⁻² K⁻⁴`, CODATA 2022, NIST SP 959).
pub const STEFAN_BOLTZMANN_SI: f64 = 5.670_374_419_184_429_4e-8;

/// Blackbody radiation energy-density constant `a_rad = 4 σ / c` in
/// `J m⁻³ K⁻⁴`.
///
/// Exact in terms of SI defining constants; rounded to nearest IEEE-754 `f64`.
pub const RADIATION_DENSITY_CONSTANT_SI: f64 = 7.565_733_250_280_005e-16;

// ---------------------------------------------------------------------------
// Astronomical length & time conversions — IAU 2012 B2 / IAU 2015 B2
// ---------------------------------------------------------------------------

/// Astronomical unit `1 au` in meters (`m`).
///
/// Exact by definition (IAU 2012 Resolution B2).
pub const ASTRONOMICAL_UNIT_M: f64 = 149_597_870_700.0;

/// Parsec `1 pc = 648_000 / π au` in meters (`m`).
///
/// Exact definition (IAU 2015 Resolution B2), evaluated in IEEE-754 `f64`
/// (`≈ 3.085 677 581 491 × 10¹⁶ m`).
pub const PARSEC_M: f64 = 648_000.0 * ASTRONOMICAL_UNIT_M / PI;

/// Kiloparsec `1 kpc = 10³ pc` in meters (`m`).
pub const KILOPARSEC_M: f64 = 1.0e3 * PARSEC_M;

/// Megaparsec `1 Mpc = 10⁶ pc` in meters (`m`).
pub const MEGAPARSEC_M: f64 = 1.0e6 * PARSEC_M;

/// Gigaparsec `1 Gpc = 10⁹ pc` in meters (`m`).
pub const GIGAPARSEC_M: f64 = 1.0e9 * PARSEC_M;

/// Meters per kilometer: `1 km = 1000 m` (exact).
pub const METERS_PER_KILOMETER: f64 = 1_000.0;

/// Conversion factor from `km s⁻¹ Mpc⁻¹` to `s⁻¹`.
pub const KM_S_MPC_TO_INV_S: f64 = METERS_PER_KILOMETER / MEGAPARSEC_M;

/// SI day `1 d = 86_400 s` (exact).
pub const JULIAN_DAY_S: f64 = 86_400.0;

/// Julian year `1 yr = 365.25 d = 31_557_600 s` (exact, IAU convention).
pub const JULIAN_YEAR_S: f64 = 365.25 * JULIAN_DAY_S;

/// One million Julian years (`1 Myr`) in seconds (`s`).
pub const MYR_S: f64 = 1.0e6 * JULIAN_YEAR_S;

/// One billion Julian years (`1 Gyr`) in seconds (`s`).
pub const GYR_S: f64 = 1.0e9 * JULIAN_YEAR_S;

// ---------------------------------------------------------------------------
// Nominal mass conversion constants — IAU 2015 Resolution B3
// ---------------------------------------------------------------------------

/// Nominal solar mass parameter `(GM)_☉^N` in `m³ s⁻²`.
///
/// Exact nominal conversion constant (IAU 2015 Resolution B3; Prša et al.
/// 2016, AJ 152, 41, arXiv:1605.09788). Prefer `GM` products directly where
/// high precision is required, because `M_☉ = (GM)_☉^N / G` inherits the
/// `2.2 × 10⁻⁵` uncertainty of `G`.
pub const NOMINAL_SOLAR_GM_SI: f64 = 1.327_124_4e20;

/// Derived nominal solar mass `M_☉ = (GM)_☉^N / G` in kilograms (`kg`).
///
/// Uses IAU 2015 Resolution B3 [`NOMINAL_SOLAR_GM_SI`] divided by CODATA 2022
/// [`GRAVITATIONAL_CONSTANT_SI`] (`≈ 1.988 41 × 10³⁰ kg`). Inherits the
/// `2.2 × 10⁻⁵` relative standard uncertainty of `G`.
pub const NOMINAL_SOLAR_MASS_KG: f64 = NOMINAL_SOLAR_GM_SI / GRAVITATIONAL_CONSTANT_SI;

/// Nominal terrestrial mass parameter `(GM)_E^N` in `m³ s⁻²`.
///
/// Exact nominal conversion constant (IAU 2015 Resolution B3).
pub const NOMINAL_EARTH_GM_SI: f64 = 3.986_004e14;

/// Nominal Jovian mass parameter `(GM)_J^N` in `m³ s⁻²`.
///
/// Exact nominal conversion constant (IAU 2015 Resolution B3).
pub const NOMINAL_JUPITER_GM_SI: f64 = 1.266_865_3e17;

// ---------------------------------------------------------------------------
// Reference cosmological background constants (configurable in models)
// ---------------------------------------------------------------------------

/// Reference present-day CMB monopole temperature `T_CMB,0` in kelvin (`K`).
///
/// Value: `2.72548 ± 0.00057 K` (Fixsen 2009, ApJ 707, 916).
pub const REFERENCE_CMB_TEMP_K: f64 = 2.725_48;

/// Standard Model reference effective number of relativistic neutrino species
/// `N_eff = 3.046` as adopted in Planck 2018 (Planck Collaboration VI, A&A
/// 641, A6, 2020).
///
/// Models must accept `N_eff` as a configurable parameter rather than silently
/// hardcoding this value for every universe.
pub const PLANCK_2018_N_EFF: f64 = 3.046;

/// Energy-density ratio per massless fermionic neutrino degree of freedom
/// relative to photons after `e⁺e⁻` annihilation in the instantaneous
/// decoupling approximation: `(7 / 8) × (4 / 11)^(4 / 3)`.
///
/// Rounded to nearest IEEE-754 `f64` from 50-digit decimal arithmetic.
pub const NEUTRINO_TO_PHOTON_ENERGY_FACTOR: f64 = 0.227_107_317_660_238_95;

// ---------------------------------------------------------------------------
// Particle physics constants — CODATA 2022 (Thomson cross-section derived)
// ---------------------------------------------------------------------------

/// Elementary charge `e` in coulombs (`C`).
///
/// Exact SI defining constant since 2019 (`1.602 176 634 × 10⁻¹⁹ C`); also the
/// conversion factor from electronvolts to joules (`1 eV = e` joules).
pub const ELEMENTARY_CHARGE_C: f64 = 1.602_176_634e-19;

/// Electron rest mass `m_e` in kilograms (`kg`).
///
/// CODATA 2022: `9.109 383 713 9(28) × 10⁻³¹ kg`.
pub const ELECTRON_MASS_KG: f64 = 9.109_383_713_9e-31;

/// Proton rest mass `m_p` in kilograms (`kg`).
///
/// CODATA 2022: `1.672 621 925 95(52) × 10⁻²⁷ kg`. Used as the hydrogen-nucleus
/// mass `m_H ≈ m_p` in primordial-composition number densities (the bound-electron
/// mass correction `m_e / m_p ≈ 0.05 %` is neglected, as in the Peebles
/// recombination treatment).
pub const PROTON_MASS_KG: f64 = 1.672_621_925_95e-27;

/// Thomson (free-electron) scattering cross-section `σ_T` in square meters
/// (`m²`).
///
/// Derived from CODATA 2022 inputs: `σ_T = (8π / 3) (α ħ / (m_e c))²` with
/// `α = 1 / 137.035 999 177`, `ħ = h / 2π` (exact SI `h`), CODATA 2022 `m_e`,
/// and exact SI `c` — `6.652 458 705 0(62) × 10⁻²⁹ m²`.
pub const THOMSON_CROSS_SECTION_M2: f64 = 6.652_458_705_0e-29;

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_rel_close(actual: f64, expected: f64, rel_tol: f64) {
        let diff = (actual - expected).abs();
        let scale = expected.abs().max(f64::MIN_POSITIVE);
        assert!(
            diff <= rel_tol * scale,
            "actual={actual:.17e}, expected={expected:.17e}, rel_err={:.3e} > {rel_tol:.3e}",
            diff / scale
        );
    }

    #[test]
    fn stefan_boltzmann_matches_defining_formula() {
        let computed = 2.0 * PI.powi(5) * BOLTZMANN_CONSTANT_J_K.powi(4)
            / (15.0 * PLANCK_CONSTANT_J_S.powi(3) * SPEED_OF_LIGHT_M_S.powi(2));
        assert_rel_close(STEFAN_BOLTZMANN_SI, computed, 1e-14);
        assert_rel_close(STEFAN_BOLTZMANN_SI, 5.670_374_419e-8, 1e-10);
    }

    #[test]
    fn radiation_constant_matches_four_sigma_over_c() {
        let computed = 4.0 * STEFAN_BOLTZMANN_SI / SPEED_OF_LIGHT_M_S;
        assert_rel_close(RADIATION_DENSITY_CONSTANT_SI, computed, 1e-15);
    }

    #[test]
    fn parsec_and_julian_year_match_iau() {
        assert_rel_close(PARSEC_M, 3.085_677_581_491_367e16, 1e-14);
        assert_eq!(JULIAN_YEAR_S, 31_557_600.0);
        assert_rel_close(KM_S_MPC_TO_INV_S, 3.240_779_289_444_365e-20, 1e-14);
    }

    #[test]
    fn nominal_solar_mass_is_consistent_with_gm_and_g() {
        assert_rel_close(
            NOMINAL_SOLAR_MASS_KG * GRAVITATIONAL_CONSTANT_SI,
            NOMINAL_SOLAR_GM_SI,
            1e-15,
        );
        assert_rel_close(NOMINAL_SOLAR_MASS_KG, 1.988_409_870_698_050_7e30, 1e-14);
    }

    #[test]
    fn neutrino_factor_matches_analytic_expression() {
        let computed = (7.0 / 8.0) * (4.0_f64 / 11.0).powf(4.0 / 3.0);
        assert_rel_close(NEUTRINO_TO_PHOTON_ENERGY_FACTOR, computed, 1e-15);
    }
}
