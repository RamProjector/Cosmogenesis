//! Strongly typed deterministic identifiers and discrete counters.
//!
//! Identifiers and step counters are distinct integer newtypes so particle IDs,
//! event IDs, simulation step counts, and physical [`crate::CosmicTime`] cannot
//! be interchanged accidentally.

use core::fmt;

use serde::{Deserialize, Serialize};

use crate::CoreError;

macro_rules! define_u64_id {
    ($(#[$meta:meta])* $name:ident, $label:literal) => {
        $(#[$meta])*
        #[derive(
            Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default, Serialize, Deserialize,
        )]
        #[serde(transparent)]
        #[repr(transparent)]
        pub struct $name(u64);

        impl $name {
            /// Wraps a raw `u64` value.
            #[inline]
            #[must_use]
            pub const fn new(raw: u64) -> Self {
                Self(raw)
            }

            /// Returns the underlying `u64` value.
            #[inline]
            #[must_use]
            pub const fn get(self) -> u64 {
                self.0
            }

            /// Returns `self + 1`, or [`CoreError::Overflow`] on `u64::MAX`.
            #[inline]
            pub const fn checked_next(self) -> Result<Self, CoreError> {
                match self.0.checked_add(1) {
                    Some(next) => Ok(Self(next)),
                    None => Err(CoreError::Overflow { quantity: $label }),
                }
            }

            /// Returns `self + delta`, or [`CoreError::Overflow`] on overflow.
            #[inline]
            pub const fn checked_add(self, delta: u64) -> Result<Self, CoreError> {
                match self.0.checked_add(delta) {
                    Some(sum) => Ok(Self(sum)),
                    None => Err(CoreError::Overflow { quantity: $label }),
                }
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                write!(f, "{}", self.0)
            }
        }

        impl From<u64> for $name {
            #[inline]
            fn from(raw: u64) -> Self {
                Self(raw)
            }
        }

        impl From<$name> for u64 {
            #[inline]
            fn from(id: $name) -> Self {
                id.0
            }
        }
    };
}

define_u64_id!(
    /// Stable, deterministic identifier for a simulation macro-particle or body.
    ParticleId,
    "ParticleId"
);

define_u64_id!(
    /// Monotonic identifier for a recorded chronological simulation event.
    EventId,
    "EventId"
);

define_u64_id!(
    /// Deterministic identifier for a detected collapsed structure / FoF halo
    /// within a single catalog (assigned after strict mass/count/ID sorting).
    HaloId,
    "HaloId"
);

define_u64_id!(
    /// Discrete number of simulation integration steps executed.
    ///
    /// Distinct from [`crate::CosmicTime`]: never infer physical time by
    /// multiplying step count without using the integrator's recorded timeline.
    StepCount,
    "StepCount"
);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checked_next_and_overflow() {
        let p = ParticleId::new(0);
        assert_eq!(p.checked_next().unwrap(), ParticleId::new(1));
        assert_eq!(p.checked_add(41).unwrap().get(), 41);

        let max = StepCount::new(u64::MAX);
        assert_eq!(
            max.checked_next(),
            Err(CoreError::Overflow {
                quantity: "StepCount"
            })
        );
    }

    #[test]
    fn event_id_round_trips_json() {
        let id = EventId::new(12345);
        let json = serde_json::to_string(&id).unwrap();
        assert_eq!(json, "12345");
        let parsed: EventId = serde_json::from_str(&json).unwrap();
        assert_eq!(parsed, id);
    }
}
