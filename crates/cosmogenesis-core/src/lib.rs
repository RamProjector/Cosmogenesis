//! Foundational types, constants, errors, identifiers, and provenance metadata
//! shared across all COSMOGENESIS crates.
//!
//! # Design Principles
//!
//! - **Compile-time separation of same-dimension quantities:** Proper lengths,
//!   comoving lengths, cosmic time, simulation step counts, scale factor, and
//!   redshift are distinct newtypes so coordinate conventions cannot be mixed
//!   silently.
//! - **Finite, domain-checked values:** Every scalar quantity and [`Vec3`]
//!   rejects `NaN`, `±∞`, and out-of-domain values both in constructors and
//!   during `serde` deserialization. Signed negative zero (`-0.0`) is
//!   normalized to `+0.0` for deterministic serialization and hashing.
//! - **SI base storage:** Physical quantities store values internally in SI
//!   base units (seconds, meters, kilograms, kelvin, joules) and expose
//!   explicit conversions for astronomical units.

pub mod constants;
pub mod errors;
pub mod identifiers;
pub mod metadata;
pub mod units;
pub mod vec3;

pub use errors::CoreError;
pub use identifiers::{EventId, HaloId, ParticleId, StepCount};
pub use metadata::{CoordinateFrame, InitialConditionClass, MatterKind, ModelKind};
pub use units::{
    ComovingLength, CosmicTime, DensityParameter, Energy, HubbleRate, Mass, MassDensity,
    ProperLength, Redshift, ScaleFactor, Temperature, TimeDelta, TimeStep, Velocity,
};
pub use vec3::Vec3;
