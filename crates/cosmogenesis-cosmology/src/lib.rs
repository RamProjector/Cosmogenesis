//! Homogeneous, isotropic Friedmann–Lemaître–Robertson–Walker (FLRW) background
//! cosmology for COSMOGENESIS.
//!
//! # Scope (Phase 1 — Slice 1B & Phase 4 — Slice 4B)
//!
//! - Validated cosmological parameter sets ([`CosmologyParams`], [`CosmologyConfig`]),
//!   with explicit closure checks and optional CMB-derived massless radiation
//!   density.
//! - Scale factor and redshift conversions (`1 + z = 1 / a`, normalized to
//!   `a_0 = 1`) in [`scale_factor`] and [`redshift`].
//! - Friedmann expansion equation, critical density, evolving `Ω_i(a)`,
//!   deceleration parameter `q(a)`, equality epochs, and exact polynomial
//!   detection of turnaround/bounce regimes in [`friedmann`].
//! - Adaptive Gauss–Kronrod (G7–K15) cosmic time, elapsed time, lookback time,
//!   line-of-sight comoving distance, and Brent-bracketed inverse `a(t)` in
//!   [`expansion`].
//! - Thermal history in [`thermal_history`] (Phase 5 — Slice 5A): radiation
//!   temperature `T_r(a)`, Saha ionization equilibrium, Peebles (1968)
//!   effective three-level-atom hydrogen recombination, and Compton-coupled
//!   baryon temperature `T_b(a)`.
//!
//! # Out of Scope Here
//!
//! - Helium ionization and full-precision (`RECFAST`/`HyRec`-level)
//!   recombination — the Peebles-era hydrogen-only model is deliberately
//!   documented at `~10 %` fidelity (see `docs/LIMITATIONS.md`).
//! - Massive neutrinos beyond the massless relativistic approximation
//!   (`Ω_r ∝ a⁻⁴`).
//! - Time-varying dark energy equations of state (`w ≠ -1`).
//! - Local inhomogeneous gravitational dynamics (deferred to Phase 3).
//! - Recollapsing or bouncing trajectory continuation past `E(a)² = 0`
//!   (explicitly rejected with structured errors).

pub mod errors;
pub mod expansion;
pub mod friedmann;
pub mod growth;
pub mod parameters;
pub mod redshift;
pub mod scale_factor;
pub mod thermal_history;

pub use errors::CosmologyError;
pub use expansion::{
    comoving_distance, comoving_distance_between, comoving_drift_factor, comoving_kick_factor,
    cosmic_age, elapsed_time, lookback_time, scale_factor_after_elapsed, scale_factor_at_time,
};
pub use friedmann::{
    DensityParametersAtEpoch, DominantComponent, critical_density, deceleration_parameter,
    density_parameters_at, dimensionless_hubble, e_squared, hubble_rate, matter_lambda_equality,
    matter_radiation_equality, validate_expansion_interval,
};
pub use growth::{
    LinearGrowth, linear_growth, linear_growth_factor, linear_growth_rate, linear_growth_ratio,
};
pub use parameters::{
    CosmologyConfig, CosmologyParams, DEFAULT_CLOSURE_TOLERANCE, MAX_CLOSURE_TOLERANCE,
    compute_radiation_density_parameter,
};
pub use thermal_history::{
    HYDROGEN_EXCITED_BINDING_ENERGY_J, HYDROGEN_IONIZATION_ENERGY_J,
    LYMAN_ALPHA_TRANSITION_ENERGY_J, LYMAN_ALPHA_WAVELENGTH_M, PEEBLES_DEFAULT_STEPS,
    PEEBLES_DEFAULT_Z_FINAL, PEEBLES_DEFAULT_Z_INITIAL, PEEBLES_MAX_STEPS, PEEBLES_MIN_STEPS,
    PeeblesRecombinationOptions, RecombinationHistory, RecombinationSample,
    TWO_PHOTON_2S_DECAY_RATE_S, case_b_recombination_m3_s, peebles_c_factor, radiation_temperature,
    saha_electron_fraction, saha_equilibrium_fraction, saha_rhs, solve_recombination,
    thermal_quantum_density_m3,
};
