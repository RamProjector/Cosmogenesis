//! Provenance and model-fidelity classification tags.
//!
//! These enums ensure that simulation outputs, configurations, and snapshots
//! explicitly distinguish resolved dynamical calculations from semi-analytic,
//! empirical, or demonstration approximations, and never present arbitrary
//! perturbations as validated ΛCDM initial conditions.

use serde::{Deserialize, Serialize};

/// Classification of the physical fidelity of a model or sub-model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ModelKind {
    /// Solved directly from governing differential/integral equations at the
    /// declared numerical resolution (e.g., FLRW ODE, direct N-body).
    Dynamical,
    /// Parameterized coupled sub-grid or semi-analytic prescription driven by
    /// outputs of a parent layer (e.g., galaxy formation inside halos).
    SemiAnalytic,
    /// Fitted scaling relation or empirical approximation with a documented
    /// validity domain.
    EmpiricalFit,
    /// Controlled simplified model intended strictly for verification or
    /// demonstration, not quantitative astrophysical prediction.
    Demonstration,
}

/// Classification of how an initial-condition realization was generated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InitialConditionClass {
    /// Reproducible controlled perturbation field (e.g., seeded lattice
    /// displacements) that is **not** a calibrated ΛCDM power-spectrum draw.
    Demonstration,
    /// Exact or controlled analytic test setup (e.g., two-body Kepler orbit or
    /// 1D Zel'dovich pancake plane wave) used for numerical validation.
    AnalyticBenchmark,
    /// Realization derived from a physically motivated cosmological transfer
    /// function and perturbation theory (e.g., Eisenstein–Hu + Zel'dovich).
    PhysicallyMotivated,
    /// Realization matching a published, externally validated reference
    /// initial-condition pipeline and test suite.
    ValidatedReference,
}

/// Spatial coordinate convention for a gravitational or state container.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CoordinateFrame {
    /// Non-expanding, isolated Cartesian coordinates with proper position `r`
    /// and vacuum boundary conditions.
    IsolatedCartesian,
    /// Expanding FLRW comoving coordinates `x = r / a(t)` inside a periodic
    /// cubic domain `[0, L)³`.
    ComovingPeriodic,
}

/// Physical component classification for a simulation particle or tracer.
///
/// Homogeneous dark energy (`Ω_Λ`) and the relativistic radiation background
/// (`Ω_r`) are **never** represented as particles and therefore have no variant
/// here.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MatterKind {
    /// Collisionless cold dark matter macro-particle.
    DarkMatter,
    /// Baryonic matter macro-particle (gas, stars, or unresolved baryons).
    Baryonic,
    /// Unsplit total non-relativistic matter (`Ω_m`) macro-particle used in
    /// pure-gravity N-body runs where dark matter and baryons are not tracked
    /// separately.
    CombinedMatter,
    /// Massless gravitational tracer (`m = 0`) that responds to the potential
    /// without sourcing gravity.
    TestParticle,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn metadata_serializes_as_snake_case() {
        assert_eq!(
            serde_json::to_string(&ModelKind::SemiAnalytic).unwrap(),
            "\"semi_analytic\""
        );
        assert_eq!(
            serde_json::to_string(&InitialConditionClass::AnalyticBenchmark).unwrap(),
            "\"analytic_benchmark\""
        );
        assert_eq!(
            serde_json::to_string(&CoordinateFrame::ComovingPeriodic).unwrap(),
            "\"comoving_periodic\""
        );
        assert_eq!(
            serde_json::to_string(&MatterKind::CombinedMatter).unwrap(),
            "\"combined_matter\""
        );
    }
}
