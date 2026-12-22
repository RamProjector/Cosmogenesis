//! Distinct cosmic matter-component accounting for COSMOGENESIS.
//!
//! # Scope (Phase 5 — Slice 5A)
//!
//! - Primordial baryonic mass fractions `(X, Y, Z)` with exact closure
//!   `X + Y + Z = 1` as **reference BBN input values**
//!   ([`PrimordialComposition`], tagged [`ModelKind::EmpiricalFit`]; no BBN
//!   solver lives here).
//! - Derived species mass densities (`X ρ_b`, `Y ρ_b`, `Z ρ_b`) and number
//!   densities (`n_H = X ρ_b / m_H`, `n_He = Y ρ_b / 4 m_H`) under the
//!   Peebles-era `m_He = 4 m_H` convention.
//! - A four-component mass-equivalent energy-density ledger for baryons, cold
//!   dark matter, radiation, and dark energy ([`MatterComponents`],
//!   [`ComponentBudget`]) with conservation residuals bounded to ULP in `f64`
//!   and bitwise-exact canonical summation.
//!
//! # Out of Scope Here
//!
//! - Big-Bang nucleosynthesis yields (`X`, `Y` are inputs, not outputs).
//! - Time-dependent species evolution (recombination ionization `x_e(z)` lives
//!   in `cosmogenesis-cosmology`'s `thermal_history`).
//! - Massive neutrinos as a distinct component (folded into `Ω_r` today).

pub mod components;
pub mod composition;
pub mod errors;

pub use components::{ComponentBudget, ComponentKind, MatterComponents};
pub use composition::{NumberDensity, PrimordialComposition};
pub use errors::MatterError;

// Re-export for doc links in module docs.
#[allow(unused_imports)]
use cosmogenesis_core::ModelKind;
