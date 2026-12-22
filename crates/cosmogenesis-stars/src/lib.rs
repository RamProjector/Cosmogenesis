//! Phase 6 — Stellar Formation & Evolution (simplified sub-grid fidelity).
//!
//! Criteria-based star formation from collapsed gas reservoirs (density
//! threshold + Jeans-mass check) with **deterministic** IMF sampling
//! ([`imf`]: Kroupa 2001 / Salpeter 1955), **parametric** evolutionary
//! tracks ([`tracks`]: mass- and metallicity-dependent lifetimes, ZAMS
//! `L`, `T_eff`, `R`, main-sequence → post-MS → WD/NS/BH remnants), and
//! tabulated metal yield return ([`yields`]: core-collapse / Type Ia / AGB).
//!
//! **Fidelity scope (honest):** this is *not* a 1D Henyey stellar-structure
//! solver. The tracks are fitted scaling relations with documented validity
//! domains (see [`tracks`]); the yield tables are order-of-magnitude
//! literature-inspired values ([`yields`]), suitable for enrichment causality
//! and mass-budget bookkeeping, not precision nucleosynthesis. Model kinds:
//! star formation is [`cosmogenesis_core::ModelKind::SemiAnalytic`], tracks
//! are [`cosmogenesis_core::ModelKind::EmpiricalFit`].
//!
//! All physics functions use plain `f64` values with explicit SI-or-solar
//! unit suffixes in their names (`_kg`, `_s`, `_msun`, `_lsun`, `_k`).

#![forbid(unsafe_code)]

pub mod formation;
pub mod imf;
pub mod population;
pub mod tracks;
pub mod yields;

/// Solar heavy-element mass fraction used throughout (Hurley et al. 2000
/// convention: `Z_⊙ = 0.02`).
pub const SOLAR_METALLICITY_Z: f64 = 0.02;

/// Model kind of the star-formation prescriptions ([`formation`]).
pub const FORMATION_MODEL_KIND: cosmogenesis_core::ModelKind =
    cosmogenesis_core::ModelKind::SemiAnalytic;

/// Model kind of the evolutionary tracks ([`tracks`]) and yield tables
/// ([`yields`]).
pub const TRACKS_MODEL_KIND: cosmogenesis_core::ModelKind =
    cosmogenesis_core::ModelKind::EmpiricalFit;
