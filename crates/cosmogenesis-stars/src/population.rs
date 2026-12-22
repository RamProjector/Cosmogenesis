//! Stellar populations, deaths, and metal enrichment bookkeeping.

use cosmogenesis_core::constants::NOMINAL_SOLAR_MASS_KG;

use crate::formation::GasReservoir;
use crate::tracks::{RemnantKind, lifetime_total_s, remnant_kind, remnant_mass_msun};
use crate::yields::{Element, ejecta_composition_msun};

/// One star of a [`StellarPopulation`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Star {
    /// Deterministic 0-based-within-run identifier.
    pub id: u64,
    /// Zero-age main-sequence mass in solar units.
    pub initial_mass_msun: f64,
    /// Birth metallicity (heavy-element mass fraction).
    pub metallicity_z: f64,
    /// Birth time in seconds (simulation clock).
    pub birth_time_s: f64,
    /// `true` once its ejecta has been returned to a reservoir.
    pub returned: bool,
}

impl Star {
    /// A newly formed star (not yet returned).
    #[must_use]
    pub fn new(id: u64, initial_mass_msun: f64, metallicity_z: f64, birth_time_s: f64) -> Self {
        Self {
            id,
            initial_mass_msun,
            metallicity_z,
            birth_time_s,
            returned: false,
        }
    }

    /// Death time in seconds (birth + MS + post-MS).
    #[must_use]
    pub fn death_time_s(&self) -> f64 {
        self.birth_time_s + lifetime_total_s(self.initial_mass_msun, self.metallicity_z)
    }

    /// Remnant kind.
    #[must_use]
    pub fn remnant_kind(&self) -> RemnantKind {
        remnant_kind(self.initial_mass_msun, self.metallicity_z)
    }

    /// Remnant mass in solar units.
    #[must_use]
    pub fn remnant_mass_msun(&self) -> f64 {
        remnant_mass_msun(self.initial_mass_msun, self.metallicity_z)
    }

    /// Per-element ejecta masses in solar units.
    #[must_use]
    pub fn ejecta_msun(&self) -> [(Element, f64); 8] {
        ejecta_composition_msun(self.initial_mass_msun, self.metallicity_z)
    }
}

/// A coeval-ish batch of stars sharing one formation event's RNG stream.
#[derive(Debug, Default)]
pub struct StellarPopulation {
    /// Member stars in draw order.
    pub stars: Vec<Star>,
}

/// Summary of one enrichment step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EnrichmentReport {
    /// Number of stars that died and returned their ejecta.
    pub deaths: usize,
    /// Total returned mass in kg.
    pub returned_mass_kg: f64,
    /// Reservoir metallicity after mixing the ejecta.
    pub metallicity_after_z: f64,
}

impl StellarPopulation {
    /// An empty population.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Total formed mass in kg.
    #[must_use]
    pub fn formed_mass_kg(&self) -> f64 {
        self.stars
            .iter()
            .map(|s| s.initial_mass_msun * NOMINAL_SOLAR_MASS_KG)
            .sum()
    }

    /// Stars that have died by `time_s` and have not yet returned their mass.
    pub fn pending_deaths_mut(&mut self, time_s: f64) -> Vec<&mut Star> {
        self.stars
            .iter_mut()
            .filter(|s| !s.returned && s.death_time_s() <= time_s)
            .collect()
    }

    /// Return the ejecta of every star dead by `time_now_s` to `reservoir`,
    /// updating its mass and metallicity. Idempotent per star (`returned`
    /// flag). Mass conservation: the reservoir gains exactly
    /// `Σ (m_i − m_rem,i)` in kg; locked-up remnant mass stays out of the gas
    /// (track it via [`StellarPopulation::remnant_mass_kg`]).
    #[must_use]
    pub fn return_deaths_to(
        &mut self,
        reservoir: &mut GasReservoir,
        time_now_s: f64,
    ) -> EnrichmentReport {
        let mut deaths = 0usize;
        let mut returned_mass_kg = 0.0f64;
        let mut returned_metal_mass_kg = 0.0f64;
        for star in self.pending_deaths_mut(time_now_s) {
            let ejecta = star.ejecta_msun();
            let total_msun: f64 = ejecta.iter().map(|(_, m)| m).sum();
            let metals_msun: f64 = ejecta
                .iter()
                .filter(|(el, _)| !matches!(el, Element::H | Element::He))
                .map(|(_, m)| m)
                .sum();
            returned_mass_kg += total_msun * NOMINAL_SOLAR_MASS_KG;
            returned_metal_mass_kg += metals_msun * NOMINAL_SOLAR_MASS_KG;
            star.returned = true;
            deaths += 1;
        }
        if deaths > 0 {
            let old_metal_kg = reservoir.mass_kg * reservoir.metallicity_z;
            reservoir.mass_kg += returned_mass_kg;
            reservoir.metallicity_z = ((old_metal_kg + returned_metal_mass_kg)
                / reservoir.mass_kg.max(1.0e-30))
            .clamp(0.0, 1.0);
        }
        EnrichmentReport {
            deaths,
            returned_mass_kg,
            metallicity_after_z: reservoir.metallicity_z,
        }
    }

    /// Total remnant mass locked up in kg (all stars, returned or not).
    #[must_use]
    pub fn remnant_mass_kg(&self) -> f64 {
        self.stars
            .iter()
            .map(|s| s.remnant_mass_msun() * NOMINAL_SOLAR_MASS_KG)
            .sum()
    }
}
