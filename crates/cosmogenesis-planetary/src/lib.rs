//! Planetary formation & climate primitives (Phase 8 — ROADMAP M12).
//!
//! Deterministic semi-analytic prescriptions, each a documented model with a
//! named pin (CORE_REQUIREMENTS §2 completion standard):
//! - [`disk`]: MMSN-class protoplanetary disk with Hayashi passive-temperature
//!   profile and a luminosity-driven snow line (the host star's Phase 6
//!   luminosity evolution feeds both the snow line and equilibrium
//!   temperatures — acceptance criterion).
//! - [`formation`]: Kokubo & Ida (2000) isolation-mass core accretion with
//!   the Hayashi et al. (1985) gas-giant condition and a solid-mass ledger.
//! - [`planet`]: planet records and formation pathways.
//! - [`stability`]: Gladman/Chambers mutual-Hill stability screening.
//! - [`atmosphere`]: equilibrium (Bond-albedo/β) and greenhouse surface
//!   temperatures, Jeans and energy-limited escape.
//!
//! **This crate never claims confirmed habitability** — it emits physical
//! diagnostics only (CORE_REQUIREMENTS/ROADMAP Phase 8 constraint).

#![forbid(unsafe_code)]

pub mod atmosphere;
pub mod disk;
pub mod formation;
pub mod planet;
pub mod stability;

pub use atmosphere::{
    EscapeRegime, energy_limited_escape_rate_kg_s, equilibrium_temperature_k,
    jeans_escape_flux_kg_m2_s, jeans_escape_rate_kg_s, jeans_parameter, regime_for_lambda,
    surface_temperature_k,
};
pub use disk::{
    DiskConfig, F_ICE, MMSN_SIGMA_GAS_1AU_CGS, MMSN_SIGMA_SOLID_1AU_CGS, ProtoplanetaryDisk,
    SOLAR_T_1AU_K, T_ICE_K, mearth_kg,
};
pub use formation::{
    FormationConfig, FormationOutcome, FormationTrigger, critical_core_mass_check,
    form_planetary_system, isolation_mass_mearth,
};
pub use planet::{Planet, PlanetKind};
pub use stability::{HillPair, StabilityReport, check_hill_stability, mutual_hill_radius_au};
