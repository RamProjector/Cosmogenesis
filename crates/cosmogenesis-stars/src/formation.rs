//! Criteria-based star formation from collapsed gas reservoirs.
//!
//! A [`GasReservoir`] qualifies for star formation when (a) its mass density
//! exceeds a configurable threshold and (b) its mass exceeds the Jeans mass
//! (or a floor mass). Qualifying reservoirs are sampled with the
//! deterministic IMF machinery ([`crate::imf`]) until the requested budget is
//! spent. Mean molecular weight `μ = 0.62` (fully ionized, primordial-ish).

use cosmogenesis_core::constants::{
    GRAVITATIONAL_CONSTANT_SI, NOMINAL_SOLAR_MASS_KG, PROTON_MASS_KG,
};
use rand_chacha::rand_core::Rng;

use crate::imf::Imf;
use crate::population::{Star, StellarPopulation};

/// Mean molecular weight used by the Jeans/free-fall estimates.
pub const MEAN_MOLECULAR_WEIGHT: f64 = 0.62;

/// A monolithic gas reservoir (one-zone, isothermal bookkeeping cell).
#[derive(Clone, Copy, Debug)]
pub struct GasReservoir {
    /// Total gas mass in kg.
    pub mass_kg: f64,
    /// Heavy-element mass fraction `Z` (dimensionless, `0 ≤ Z < 1`).
    pub metallicity_z: f64,
    /// Gas temperature in kelvin.
    pub temperature_k: f64,
    /// Reservoir volume in m³ (sets the density for the Jeans/threshold checks).
    pub volume_m3: f64,
}

/// Star-formation criteria and sampling configuration.
#[derive(Clone, Debug)]
pub struct StarFormationParams {
    /// Minimum mass density in kg m⁻³ for star formation.
    pub density_threshold_kg_m3: f64,
    /// Minimum total formed mass in kg per event (sampling floor).
    pub min_formed_mass_kg: f64,
    /// IMF used for sampling.
    pub imf: Imf,
    /// Hard cap on stars drawn per event (guards pathological budgets).
    pub max_stars_per_event: usize,
}

impl Default for StarFormationParams {
    fn default() -> Self {
        Self {
            // ~10 hydrogen atoms per cm³ — classic density-threshold scale.
            density_threshold_kg_m3: 1.0e-20,
            min_formed_mass_kg: 1.0e25, // ~5 × 10⁻⁶ M⊙ sampling floor
            imf: Imf::kroupa_2001(),
            max_stars_per_event: 100_000,
        }
    }
}

/// Jeans mass in kg: `M_J = (π/6) · (π k T / (G μ m_H))^(3/2) · ρ^(−1/2)`.
#[must_use]
pub fn jeans_mass_kg(temperature_k: f64, density_kg_m3: f64) -> f64 {
    let t = temperature_k.max(1.0e-6);
    let rho = density_kg_m3.max(1.0e-30);
    let core = std::f64::consts::PI * 1.380_649e-23 * t
        / (GRAVITATIONAL_CONSTANT_SI * MEAN_MOLECULAR_WEIGHT * PROTON_MASS_KG);
    (std::f64::consts::PI / 6.0) * libm::pow(core, 1.5) * libm::pow(rho, -0.5)
}

/// Free-fall time in seconds: `t_ff = sqrt(3π / (32 G ρ))`.
#[must_use]
pub fn free_fall_time_s(density_kg_m3: f64) -> f64 {
    let rho = density_kg_m3.max(1.0e-30);
    libm::sqrt(3.0 * std::f64::consts::PI / (32.0 * GRAVITATIONAL_CONSTANT_SI * rho))
}

/// Why a reservoir did or did not qualify.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FormationReadiness {
    /// Both criteria pass: density ≥ threshold and mass ≥ Jeans/floor.
    Ready,
    /// Density below `density_threshold_kg_m3`.
    BelowDensityThreshold,
    /// Mass below the Jeans mass and the configured floor.
    BelowJeansMass,
}

/// Evaluate the formation criteria for `reservoir` under `params`.
#[must_use]
pub fn criteria_met(reservoir: &GasReservoir, params: &StarFormationParams) -> FormationReadiness {
    let density = reservoir.mass_kg / reservoir.volume_m3.max(1.0e-30);
    if density < params.density_threshold_kg_m3 {
        return FormationReadiness::BelowDensityThreshold;
    }
    let m_jeans = jeans_mass_kg(reservoir.temperature_k, density);
    if reservoir.mass_kg < m_jeans || reservoir.mass_kg < params.min_formed_mass_kg {
        return FormationReadiness::BelowJeansMass;
    }
    FormationReadiness::Ready
}

/// Result of one formation event.
#[derive(Debug)]
pub struct FormationOutcome {
    /// Newly formed stars (deterministic given the RNG stream).
    pub population: StellarPopulation,
    /// Reservoir mass consumed in kg (exactly `Σ m_i` of `population`).
    pub consumed_mass_kg: f64,
}

/// Draw a stellar population from `reservoir` if the criteria pass.
/// Consumes up to `min(mass, jeans-allowed)` — the full reservoir mass minus
/// one Jeans mass is fair game (the reservoir must stay Jeans-stable), floored
/// by `min_formed_mass_kg`.
///
/// # Errors
///
/// `CoreError::OutOfRange` for non-physical reservoir values (negative mass,
/// volume ≤ 0, `Z` outside `[0, 1)`).
pub fn form_stars<R: Rng>(
    rng: &mut R,
    reservoir: &GasReservoir,
    params: &StarFormationParams,
    birth_time_s: f64,
    first_id: u64,
) -> Result<FormationOutcome, cosmogenesis_core::CoreError> {
    if reservoir.mass_kg < 0.0 || reservoir.volume_m3 <= 0.0 {
        return Err(cosmogenesis_core::CoreError::OutOfRange {
            quantity: "gas reservoir mass_kg / volume_m3",
            constraint: "mass_kg >= 0 and volume_m3 > 0",
            value: reservoir.mass_kg,
        });
    }
    if !(0.0..1.0).contains(&reservoir.metallicity_z) {
        return Err(cosmogenesis_core::CoreError::OutOfRange {
            quantity: "gas reservoir metallicity_z",
            constraint: "0 <= Z < 1",
            value: reservoir.metallicity_z,
        });
    }
    if criteria_met(reservoir, params) != FormationReadiness::Ready {
        return Ok(FormationOutcome {
            population: StellarPopulation::default(),
            consumed_mass_kg: 0.0,
        });
    }
    let density = reservoir.mass_kg / reservoir.volume_m3;
    let m_jeans = jeans_mass_kg(reservoir.temperature_k, density);
    // Leave one Jeans mass behind (the reservoir stays Jeans-stable).
    let budget_kg = reservoir.mass_kg - m_jeans;
    let budget_msun = budget_kg / NOMINAL_SOLAR_MASS_KG;

    let mut stars = Vec::new();
    let mut consumed_msun = 0.0;
    let mut next_id = first_id;
    while consumed_msun < budget_msun && stars.len() < params.max_stars_per_event {
        let m = params.imf.sample_mass_msun(rng);
        // Hard cap: never consume into the Jeans-leave-behind reserve — the
        // residual reservoir mass stays ≥ one Jeans mass (and, a fortiori,
        // consumption never exceeds the reservoir).
        if consumed_msun + m > budget_msun {
            break;
        }
        consumed_msun += m;
        stars.push(Star::new(next_id, m, reservoir.metallicity_z, birth_time_s));
        next_id += 1;
    }
    let consumed_mass_kg = consumed_msun * NOMINAL_SOLAR_MASS_KG;
    Ok(FormationOutcome {
        population: StellarPopulation { stars },
        consumed_mass_kg,
    })
}
