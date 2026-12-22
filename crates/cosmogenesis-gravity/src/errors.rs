//! Structured error types returned by `cosmogenesis-gravity`.

use cosmogenesis_core::{CoreError, ParticleId};
use cosmogenesis_cosmology::CosmologyError;
use thiserror::Error;

/// Errors produced when configuring code units, validating gravitational state,
/// evaluating pairwise forces, or advancing an integrator step.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum GravityError {
    /// Invalid or degenerate code-unit conversion scales.
    #[error("invalid code units: {0}")]
    InvalidUnits(String),

    /// Softening length `ε` was negative, non-finite, or exceeded `0.5 L` in
    /// periodic mode.
    #[error("invalid Plummer softening length: {0}")]
    InvalidSoftening(String),

    /// Ewald splitting or cutoff parameter was outside its supported domain.
    #[error("invalid Ewald parameters: {0}")]
    InvalidEwaldParams(String),

    /// Particle-Mesh or P³M grid/splitting parameter was outside its supported
    /// domain.
    #[error("invalid PM/P3M mesh parameters: {0}")]
    InvalidMeshParams(String),

    /// Periodic cubic box length was non-positive or non-finite.
    #[error("invalid periodic box size: {0}")]
    InvalidBoxSize(String),

    /// Timestep was non-positive, non-finite, or overflowed SI/time accumulation.
    #[error("invalid timestep: {0}")]
    InvalidTimeStep(String),

    /// Particle state violated a structural or physical invariant (mismatched
    /// array lengths, unsorted/duplicate IDs, non-finite values, or mass/kind
    /// mismatch).
    #[error("invalid gravitational state: {0}")]
    InvalidState(String),

    /// Two particles coincided (`r² + ε² == 0`) with unsoftened (`ε = 0`)
    /// Newtonian gravity, where the force diverges.
    #[error(
        "zero separation singularity between particles {first} and {second} (r^2 + eps^2 == 0)"
    )]
    ZeroSeparation {
        /// First particle identifier.
        first: ParticleId,
        /// Second particle identifier.
        second: ParticleId,
    },

    /// Potential/acceleration-dependent diagnostics were requested before forces
    /// had been evaluated for the current particle positions.
    #[error("accelerations and potentials have not been evaluated for the current positions")]
    AccelerationsNotEvaluated,

    /// Intermediate arithmetic overflowed or produced a non-finite value.
    #[error("numerical overflow/non-finite result in {context}")]
    Overflow {
        /// Short description of the overflowing calculation.
        context: &'static str,
    },

    /// Error propagated from `cosmogenesis-core` (e.g., SI unit validation or
    /// `StepCount` overflow).
    #[error(transparent)]
    Core(#[from] CoreError),

    /// Error propagated from `cosmogenesis-cosmology` (e.g., drift/kick factor
    /// quadrature or expansion-regime validation).
    #[error(transparent)]
    Cosmology(#[from] CosmologyError),
}
