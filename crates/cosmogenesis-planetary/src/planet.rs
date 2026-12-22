//! Planet records.

use crate::disk::mearth_kg;

/// Formation pathway category.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PlanetKind {
    /// Rocky body inside the snow line (`M = M_iso`, no envelope).
    Rocky,
    /// Icy/rock-ice body beyond the snow line (`M = M_iso`).
    Icy,
    /// Gas giant: critical core exceeded with time to accrete envelope.
    GasGiant,
}

impl PlanetKind {
    /// Machine-readable pathway label for `EventKind::PlanetFormed`.
    #[must_use]
    pub fn pathway_label(&self) -> &'static str {
        match self {
            Self::Rocky => "isolation_terrestrial",
            Self::Icy => "isolation_icy",
            Self::GasGiant => "critical_core_gas_accretion",
        }
    }
}

/// A formed planet (deterministic prescription output).
#[derive(Debug, Clone, PartialEq)]
pub struct Planet {
    /// Identifier, sequential per system (deterministic).
    pub id: u64,
    /// Semimajor axis, AU.
    pub a_au: f64,
    /// Total mass, Earth masses (solid + envelope).
    pub mass_mearth: f64,
    /// Solid (core) mass, Earth masses.
    pub solid_mearth: f64,
    /// Gas-envelope mass, Earth masses (0 for terrestrial/icy).
    pub gas_mearth: f64,
    /// Isolation mass that triggered formation, Earth masses.
    pub isolation_mearth: f64,
    /// Formation pathway.
    pub kind: PlanetKind,
}

impl Planet {
    /// Total mass in kg.
    #[must_use]
    pub fn mass_kg(&self) -> f64 {
        self.mass_mearth * mearth_kg()
    }
}
