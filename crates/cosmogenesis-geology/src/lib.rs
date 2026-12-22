//! Parameterized 1D planetary interiors (Phase 8 — ROADMAP M13).
//!
//! Layered (iron core / silicate mantle / water layer) structure with
//! uncompressed-volume mass-radius and polytropic central-pressure estimates,
//! Kelvin–Helmholtz thermal evolution with radiogenic heating, and a
//! numerical-shell differentiation-energy model. All energy/mass ledgers are
//! exact by construction and pinned (`tests/geology/interior_thermal.rs`).
//!
//! **Never claims confirmed habitability** — physical diagnostics only.

#![forbid(unsafe_code)]

pub mod differentiation;
pub mod interior;
pub mod thermal;

pub use differentiation::{differentiation_energy_j, shell_binding_energy_j};
pub use interior::{
    DENSITY_CORE_KG_M3, DENSITY_MANTLE_KG_M3, DENSITY_WATER_KG_M3, InteriorConfig, LayeredPlanet,
};
pub use thermal::{
    RadiogenicModel, ThermalMaterial, ThermalState, evolve_thermal_step, luminosity_internal_w,
    radiogenic_heating_w,
};
