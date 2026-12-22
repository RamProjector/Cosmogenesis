//! Unit-aware, domain-checked scalar physical quantities backed by `f64`.
//!
//! All quantities store their canonical value in SI base units (or as
//! dimensionless ratios where applicable). Every constructor and `serde`
//! deserializer rejects `NaN`, `±∞`, and out-of-domain values, and normalizes
//! `-0.0` to `+0.0` for deterministic serialization.
//!
//! Conversions between `ScaleFactor` and `Redshift` (`1 + z = 1 / a`) are
//! intentionally placed in `cosmogenesis-cosmology` alongside the rest of the
//! FLRW equations.

use core::fmt;

use serde::{Deserialize, Serialize};

use crate::{
    CoreError,
    constants::{
        ASTRONOMICAL_UNIT_M, GYR_S, JULIAN_YEAR_S, KILOPARSEC_M, KM_S_MPC_TO_INV_S, MEGAPARSEC_M,
        METERS_PER_KILOMETER, MYR_S, NOMINAL_SOLAR_MASS_KG, PARSEC_M,
    },
};

/// Normalizes IEEE-754 negative zero (`-0.0`) to `+0.0` so equivalent zero
/// quantities share identical bit patterns during serialization and hashing.
#[inline]
pub(crate) fn normalize_zero(value: f64) -> f64 {
    if value == 0.0 { 0.0 } else { value }
}

/// Validates that `value` is finite and normalizes `-0.0` to `+0.0`.
#[inline]
fn checked_finite(quantity: &'static str, value: f64) -> Result<f64, CoreError> {
    if !value.is_finite() {
        return Err(CoreError::NonFinite { quantity, value });
    }
    Ok(normalize_zero(value))
}

/// Validates that `value` is finite and strictly positive (`> 0`).
#[inline]
fn checked_positive(quantity: &'static str, value: f64) -> Result<f64, CoreError> {
    if !value.is_finite() {
        return Err(CoreError::NonFinite { quantity, value });
    }
    if value <= 0.0 {
        return Err(CoreError::MustBePositive { quantity, value });
    }
    Ok(value)
}

/// Validates that `value` is finite and non-negative (`>= 0`), normalizing
/// `-0.0` to `+0.0`.
#[inline]
fn checked_non_negative(quantity: &'static str, value: f64) -> Result<f64, CoreError> {
    if !value.is_finite() {
        return Err(CoreError::NonFinite { quantity, value });
    }
    if value < 0.0 {
        return Err(CoreError::MustBeNonNegative { quantity, value });
    }
    Ok(normalize_zero(value))
}

/// Scales `value` by a positive finite `factor`, checking that both input and
/// result are finite before applying `ctor`.
#[inline]
fn scaled_construct<T>(
    quantity: &'static str,
    value: f64,
    factor: f64,
    ctor: fn(f64) -> Result<T, CoreError>,
) -> Result<T, CoreError> {
    if !value.is_finite() {
        return Err(CoreError::NonFinite { quantity, value });
    }
    let scaled = value * factor;
    if !scaled.is_finite() {
        return Err(CoreError::Overflow { quantity });
    }
    ctor(scaled)
}

macro_rules! impl_scalar_boilerplate {
    ($name:ident, $unit_suffix:literal, $ctor:path) => {
        impl TryFrom<f64> for $name {
            type Error = CoreError;

            #[inline]
            fn try_from(value: f64) -> Result<Self, Self::Error> {
                $ctor(value)
            }
        }

        impl From<$name> for f64 {
            #[inline]
            fn from(value: $name) -> Self {
                value.0
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                if $unit_suffix.is_empty() {
                    write!(f, "{}", self.0)
                } else {
                    write!(f, "{} {}", self.0, $unit_suffix)
                }
            }
        }
    };
}

// ---------------------------------------------------------------------------
// Time
// ---------------------------------------------------------------------------

/// Physical cosmic time `t` stored in seconds (`s`).
///
/// May be negative relative to a chosen epoch (e.g., pure de Sitter models
/// have no finite Big Bang `t = 0`). Use [`CosmicTime::non_negative`] when an
/// elapsed age `t >= 0` is required. Distinct from [`crate::StepCount`].
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct CosmicTime(f64);

impl CosmicTime {
    /// Zero cosmic time (`0 s`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a cosmic time from seconds (must be finite).
    #[inline]
    pub fn from_seconds(seconds: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_finite("CosmicTime", seconds)?))
    }

    /// Constructs a non-negative cosmic time (age) from seconds (`>= 0`).
    #[inline]
    pub fn non_negative(seconds: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_non_negative("CosmicTime", seconds)?))
    }

    /// Constructs a cosmic time from Julian years (`yr`).
    #[inline]
    pub fn from_yr(years: f64) -> Result<Self, CoreError> {
        scaled_construct("CosmicTime", years, JULIAN_YEAR_S, Self::from_seconds)
    }

    /// Constructs a cosmic time from millions of Julian years (`Myr`).
    #[inline]
    pub fn from_myr(myr: f64) -> Result<Self, CoreError> {
        scaled_construct("CosmicTime", myr, MYR_S, Self::from_seconds)
    }

    /// Constructs a cosmic time from billions of Julian years (`Gyr`).
    #[inline]
    pub fn from_gyr(gyr: f64) -> Result<Self, CoreError> {
        scaled_construct("CosmicTime", gyr, GYR_S, Self::from_seconds)
    }

    /// Returns the value in seconds (`s`).
    #[inline]
    #[must_use]
    pub const fn as_seconds(self) -> f64 {
        self.0
    }

    /// Returns the value in Julian years (`yr`).
    #[inline]
    #[must_use]
    pub fn as_yr(self) -> f64 {
        self.0 / JULIAN_YEAR_S
    }

    /// Returns the value in `Myr`.
    #[inline]
    #[must_use]
    pub fn as_myr(self) -> f64 {
        self.0 / MYR_S
    }

    /// Returns the value in `Gyr`.
    #[inline]
    #[must_use]
    pub fn as_gyr(self) -> f64 {
        self.0 / GYR_S
    }

    /// Advances cosmic time by `dt`, returning [`CoreError::Overflow`] if the
    /// sum is not finite.
    #[inline]
    pub fn checked_add_step(self, dt: TimeStep) -> Result<Self, CoreError> {
        let sum = self.0 + dt.0;
        if !sum.is_finite() {
            return Err(CoreError::Overflow {
                quantity: "CosmicTime",
            });
        }
        Ok(Self(normalize_zero(sum)))
    }

    /// Computes `self - other` in seconds, returning [`CoreError::Overflow`] if
    /// the difference is not finite.
    #[inline]
    pub fn checked_elapsed_since(self, earlier: Self) -> Result<f64, CoreError> {
        let diff = self.0 - earlier.0;
        if !diff.is_finite() {
            return Err(CoreError::Overflow {
                quantity: "CosmicTime",
            });
        }
        Ok(normalize_zero(diff))
    }
}

impl_scalar_boilerplate!(CosmicTime, "s", CosmicTime::from_seconds);

/// Strictly positive integration time interval `Δt > 0` stored in seconds (`s`).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct TimeStep(f64);

impl TimeStep {
    /// Constructs a strictly positive time step in seconds.
    #[inline]
    pub fn from_seconds(seconds: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_positive("TimeStep", seconds)?))
    }

    /// Constructs a strictly positive time step in Julian years.
    #[inline]
    pub fn from_yr(years: f64) -> Result<Self, CoreError> {
        scaled_construct("TimeStep", years, JULIAN_YEAR_S, Self::from_seconds)
    }

    /// Constructs a strictly positive time step in `Myr`.
    #[inline]
    pub fn from_myr(myr: f64) -> Result<Self, CoreError> {
        scaled_construct("TimeStep", myr, MYR_S, Self::from_seconds)
    }

    /// Constructs a strictly positive time step in `Gyr`.
    #[inline]
    pub fn from_gyr(gyr: f64) -> Result<Self, CoreError> {
        scaled_construct("TimeStep", gyr, GYR_S, Self::from_seconds)
    }

    /// Returns the interval in seconds (`s`).
    #[inline]
    #[must_use]
    pub const fn as_seconds(self) -> f64 {
        self.0
    }

    /// Returns the interval in `Gyr`.
    #[inline]
    #[must_use]
    pub fn as_gyr(self) -> f64 {
        self.0 / GYR_S
    }
}

impl_scalar_boilerplate!(TimeStep, "s", TimeStep::from_seconds);

/// Signed finite elapsed time interval `Δt` (may be positive, zero, or
/// negative) stored in seconds (`s`).
///
/// Used for lookback times, elapsed intervals between scale factors, and
/// differences between [`CosmicTime`] epochs. Unlike [`TimeStep`], a
/// `TimeDelta` may be zero or negative.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct TimeDelta(f64);

impl TimeDelta {
    /// Zero duration (`0 s`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a signed finite time interval from seconds.
    #[inline]
    pub fn from_seconds(seconds: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_finite("TimeDelta", seconds)?))
    }

    /// Constructs a signed finite time interval from Julian years (`yr`).
    #[inline]
    pub fn from_yr(years: f64) -> Result<Self, CoreError> {
        scaled_construct("TimeDelta", years, JULIAN_YEAR_S, Self::from_seconds)
    }

    /// Constructs a signed finite time interval from `Myr`.
    #[inline]
    pub fn from_myr(myr: f64) -> Result<Self, CoreError> {
        scaled_construct("TimeDelta", myr, MYR_S, Self::from_seconds)
    }

    /// Constructs a signed finite time interval from `Gyr`.
    #[inline]
    pub fn from_gyr(gyr: f64) -> Result<Self, CoreError> {
        scaled_construct("TimeDelta", gyr, GYR_S, Self::from_seconds)
    }

    /// Returns the interval in seconds (`s`).
    #[inline]
    #[must_use]
    pub const fn as_seconds(self) -> f64 {
        self.0
    }

    /// Returns the interval in Julian years (`yr`).
    #[inline]
    #[must_use]
    pub fn as_yr(self) -> f64 {
        self.0 / JULIAN_YEAR_S
    }

    /// Returns the interval in `Myr`.
    #[inline]
    #[must_use]
    pub fn as_myr(self) -> f64 {
        self.0 / MYR_S
    }

    /// Returns the interval in `Gyr`.
    #[inline]
    #[must_use]
    pub fn as_gyr(self) -> f64 {
        self.0 / GYR_S
    }

    /// Returns `-self`, normalizing `-0.0` to `+0.0`.
    #[inline]
    #[must_use]
    pub fn negated(self) -> Self {
        Self(normalize_zero(-self.0))
    }
}

impl From<TimeStep> for TimeDelta {
    #[inline]
    fn from(step: TimeStep) -> Self {
        Self(step.0)
    }
}

impl_scalar_boilerplate!(TimeDelta, "s", TimeDelta::from_seconds);

// ---------------------------------------------------------------------------
// Cosmological expansion scalars
// ---------------------------------------------------------------------------

/// Dimensionless FLRW scale factor `a(t) > 0`, normalized to `a_0 = 1` today.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct ScaleFactor(f64);

impl ScaleFactor {
    /// Present-day normalized scale factor `a_0 = 1.0`.
    pub const PRESENT: Self = Self(1.0);

    /// Constructs a scale factor (`a` must be finite and strictly positive).
    #[inline]
    pub fn new(value: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_positive("ScaleFactor", value)?))
    }

    /// Returns the dimensionless value `a`.
    #[inline]
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

impl_scalar_boilerplate!(ScaleFactor, "", ScaleFactor::new);

/// Dimensionless cosmological redshift `z > -1`, with `z = 0` at `a_0 = 1`.
///
/// Negative values in `(-1, 0)` correspond to future epochs (`a > 1`).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct Redshift(f64);

impl Redshift {
    /// Present-day redshift `z = 0.0`.
    pub const PRESENT: Self = Self(0.0);

    /// Constructs a redshift (`z` must be finite and strictly greater than `-1`).
    #[inline]
    pub fn new(value: f64) -> Result<Self, CoreError> {
        if !value.is_finite() {
            return Err(CoreError::NonFinite {
                quantity: "Redshift",
                value,
            });
        }
        if value <= -1.0 {
            return Err(CoreError::OutOfRange {
                quantity: "Redshift",
                value,
                constraint: "z > -1",
            });
        }
        Ok(Self(normalize_zero(value)))
    }

    /// Returns the dimensionless value `z`.
    #[inline]
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

impl_scalar_boilerplate!(Redshift, "", Redshift::new);

/// Hubble expansion rate `H = ȧ / a` stored in inverse seconds (`s⁻¹`).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct HubbleRate(f64);

impl HubbleRate {
    /// Constructs a Hubble rate from `s⁻¹` (must be finite).
    #[inline]
    pub fn from_inv_seconds(value: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_finite("HubbleRate", value)?))
    }

    /// Constructs a strictly positive Hubble rate from `s⁻¹`.
    #[inline]
    pub fn positive_inv_seconds(value: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_positive("HubbleRate", value)?))
    }

    /// Constructs a Hubble rate from `km s⁻¹ Mpc⁻¹` (must be finite).
    #[inline]
    pub fn from_km_s_mpc(value: f64) -> Result<Self, CoreError> {
        scaled_construct(
            "HubbleRate",
            value,
            KM_S_MPC_TO_INV_S,
            Self::from_inv_seconds,
        )
    }

    /// Constructs a strictly positive Hubble rate from `km s⁻¹ Mpc⁻¹`.
    #[inline]
    pub fn positive_km_s_mpc(value: f64) -> Result<Self, CoreError> {
        let rate = Self::from_km_s_mpc(value)?;
        if rate.0 <= 0.0 {
            return Err(CoreError::MustBePositive {
                quantity: "HubbleRate",
                value,
            });
        }
        Ok(rate)
    }

    /// Returns `H` in `s⁻¹`.
    #[inline]
    #[must_use]
    pub const fn as_inv_seconds(self) -> f64 {
        self.0
    }

    /// Returns `H` in `km s⁻¹ Mpc⁻¹`.
    #[inline]
    #[must_use]
    pub fn as_km_s_mpc(self) -> f64 {
        self.0 / KM_S_MPC_TO_INV_S
    }

    /// Returns the dimensionless Hubble parameter `h = H / (100 km s⁻¹ Mpc⁻¹)`.
    #[inline]
    #[must_use]
    pub fn little_h(self) -> f64 {
        self.as_km_s_mpc() / 100.0
    }
}

impl_scalar_boilerplate!(HubbleRate, "s⁻¹", HubbleRate::from_inv_seconds);

/// Dimensionless cosmological density parameter `Ω_i = ρ_i / ρ_crit`.
///
/// May be negative for curvature `Ω_k` or anti-de Sitter `Ω_Λ`. Use
/// [`DensityParameter::non_negative`] for matter and radiation components.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct DensityParameter(f64);

impl DensityParameter {
    /// Zero density parameter (`0.0`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a finite density parameter (positive, zero, or negative).
    #[inline]
    pub fn new(value: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_finite("DensityParameter", value)?))
    }

    /// Constructs a non-negative density parameter (`>= 0`).
    #[inline]
    pub fn non_negative(value: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_non_negative("DensityParameter", value)?))
    }

    /// Returns the dimensionless value `Ω`.
    #[inline]
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

impl_scalar_boilerplate!(DensityParameter, "", DensityParameter::new);

// ---------------------------------------------------------------------------
// Lengths (comoving vs. proper)
// ---------------------------------------------------------------------------

/// Comoving length `x` stored in meters (`m`, normalized so `r = a x` equals
/// proper length at scale factor `a`).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct ComovingLength(f64);

impl ComovingLength {
    /// Zero comoving length (`0 m`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a comoving length in meters (must be finite).
    #[inline]
    pub fn from_meters(meters: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_finite("ComovingLength", meters)?))
    }

    /// Constructs a strictly positive comoving length in meters (e.g., a box
    /// side length `L > 0`).
    #[inline]
    pub fn positive_meters(meters: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_positive("ComovingLength", meters)?))
    }

    /// Constructs a comoving length in parsecs (`pc`).
    #[inline]
    pub fn from_pc(pc: f64) -> Result<Self, CoreError> {
        scaled_construct("ComovingLength", pc, PARSEC_M, Self::from_meters)
    }

    /// Constructs a comoving length in kiloparsecs (`kpc`).
    #[inline]
    pub fn from_kpc(kpc: f64) -> Result<Self, CoreError> {
        scaled_construct("ComovingLength", kpc, KILOPARSEC_M, Self::from_meters)
    }

    /// Constructs a comoving length in megaparsecs (`Mpc`).
    #[inline]
    pub fn from_mpc(mpc: f64) -> Result<Self, CoreError> {
        scaled_construct("ComovingLength", mpc, MEGAPARSEC_M, Self::from_meters)
    }

    /// Returns the comoving length in meters (`m`).
    #[inline]
    #[must_use]
    pub const fn as_meters(self) -> f64 {
        self.0
    }

    /// Returns the comoving length in parsecs (`pc`).
    #[inline]
    #[must_use]
    pub fn as_pc(self) -> f64 {
        self.0 / PARSEC_M
    }

    /// Returns the comoving length in kiloparsecs (`kpc`).
    #[inline]
    #[must_use]
    pub fn as_kpc(self) -> f64 {
        self.0 / KILOPARSEC_M
    }

    /// Returns the comoving length in megaparsecs (`Mpc`).
    #[inline]
    #[must_use]
    pub fn as_mpc(self) -> f64 {
        self.0 / MEGAPARSEC_M
    }

    /// Converts comoving length `x` to proper length `r = a · x` at scale
    /// factor `a`.
    #[inline]
    pub fn to_proper(self, scale_factor: ScaleFactor) -> Result<ProperLength, CoreError> {
        let proper = self.0 * scale_factor.0;
        if !proper.is_finite() {
            return Err(CoreError::Overflow {
                quantity: "ProperLength",
            });
        }
        ProperLength::from_meters(proper)
    }
}

impl_scalar_boilerplate!(ComovingLength, "m (comoving)", ComovingLength::from_meters);

/// Physical (proper) length `r` stored in meters (`m`).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct ProperLength(f64);

impl ProperLength {
    /// Zero proper length (`0 m`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a proper length in meters (must be finite).
    #[inline]
    pub fn from_meters(meters: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_finite("ProperLength", meters)?))
    }

    /// Constructs a strictly positive proper length in meters.
    #[inline]
    pub fn positive_meters(meters: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_positive("ProperLength", meters)?))
    }

    /// Constructs a proper length in astronomical units (`au`).
    #[inline]
    pub fn from_au(au: f64) -> Result<Self, CoreError> {
        scaled_construct("ProperLength", au, ASTRONOMICAL_UNIT_M, Self::from_meters)
    }

    /// Constructs a proper length in parsecs (`pc`).
    #[inline]
    pub fn from_pc(pc: f64) -> Result<Self, CoreError> {
        scaled_construct("ProperLength", pc, PARSEC_M, Self::from_meters)
    }

    /// Constructs a proper length in kiloparsecs (`kpc`).
    #[inline]
    pub fn from_kpc(kpc: f64) -> Result<Self, CoreError> {
        scaled_construct("ProperLength", kpc, KILOPARSEC_M, Self::from_meters)
    }

    /// Constructs a proper length in megaparsecs (`Mpc`).
    #[inline]
    pub fn from_mpc(mpc: f64) -> Result<Self, CoreError> {
        scaled_construct("ProperLength", mpc, MEGAPARSEC_M, Self::from_meters)
    }

    /// Returns the proper length in meters (`m`).
    #[inline]
    #[must_use]
    pub const fn as_meters(self) -> f64 {
        self.0
    }

    /// Returns the proper length in astronomical units (`au`).
    #[inline]
    #[must_use]
    pub fn as_au(self) -> f64 {
        self.0 / ASTRONOMICAL_UNIT_M
    }

    /// Returns the proper length in parsecs (`pc`).
    #[inline]
    #[must_use]
    pub fn as_pc(self) -> f64 {
        self.0 / PARSEC_M
    }

    /// Returns the proper length in kiloparsecs (`kpc`).
    #[inline]
    #[must_use]
    pub fn as_kpc(self) -> f64 {
        self.0 / KILOPARSEC_M
    }

    /// Returns the proper length in megaparsecs (`Mpc`).
    #[inline]
    #[must_use]
    pub fn as_mpc(self) -> f64 {
        self.0 / MEGAPARSEC_M
    }

    /// Converts proper length `r` to comoving length `x = r / a` at scale
    /// factor `a > 0`.
    #[inline]
    pub fn to_comoving(self, scale_factor: ScaleFactor) -> Result<ComovingLength, CoreError> {
        let comoving = self.0 / scale_factor.0;
        if !comoving.is_finite() {
            return Err(CoreError::Overflow {
                quantity: "ComovingLength",
            });
        }
        ComovingLength::from_meters(comoving)
    }
}

impl_scalar_boilerplate!(ProperLength, "m", ProperLength::from_meters);

// ---------------------------------------------------------------------------
// Mass, density, velocity, temperature, energy
// ---------------------------------------------------------------------------

/// Non-negative mass `m >= 0` stored in kilograms (`kg`).
///
/// Solar-mass conversions use [`NOMINAL_SOLAR_MASS_KG`] (`(GM)_☉^N / G`),
/// which inherits the `2.2 × 10⁻⁵` relative uncertainty of `G`.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct Mass(f64);

impl Mass {
    /// Zero mass (`0 kg`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a mass from kilograms (`>= 0`).
    #[inline]
    pub fn from_kg(kg: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_non_negative("Mass", kg)?))
    }

    /// Constructs a mass from nominal solar masses (`M_☉ >= 0`).
    #[inline]
    pub fn from_solar_masses(solar_masses: f64) -> Result<Self, CoreError> {
        scaled_construct("Mass", solar_masses, NOMINAL_SOLAR_MASS_KG, Self::from_kg)
    }

    /// Returns the mass in kilograms (`kg`).
    #[inline]
    #[must_use]
    pub const fn as_kg(self) -> f64 {
        self.0
    }

    /// Returns the mass in nominal solar masses (`M_☉`).
    #[inline]
    #[must_use]
    pub fn as_solar_masses(self) -> f64 {
        self.0 / NOMINAL_SOLAR_MASS_KG
    }
}

impl_scalar_boilerplate!(Mass, "kg", Mass::from_kg);

/// Non-negative mass density `ρ >= 0` stored in `kg m⁻³`.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct MassDensity(f64);

impl MassDensity {
    /// Zero mass density (`0 kg m⁻³`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a mass density from `kg m⁻³` (`>= 0`).
    #[inline]
    pub fn from_kg_m3(value: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_non_negative("MassDensity", value)?))
    }

    /// Returns the mass density in `kg m⁻³`.
    #[inline]
    #[must_use]
    pub const fn as_kg_m3(self) -> f64 {
        self.0
    }

    /// Returns the mass density in `M_☉ Mpc⁻³`.
    #[inline]
    #[must_use]
    pub fn as_solar_per_mpc3(self) -> f64 {
        let mpc3 = MEGAPARSEC_M * MEGAPARSEC_M * MEGAPARSEC_M;
        self.0 * (mpc3 / NOMINAL_SOLAR_MASS_KG)
    }
}

impl_scalar_boilerplate!(MassDensity, "kg m⁻³", MassDensity::from_kg_m3);

/// Scalar velocity component or speed `v` stored in `m s⁻¹`.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct Velocity(f64);

impl Velocity {
    /// Zero velocity (`0 m s⁻¹`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a velocity from `m s⁻¹` (must be finite).
    #[inline]
    pub fn from_m_s(value: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_finite("Velocity", value)?))
    }

    /// Constructs a velocity from `km s⁻¹` (must be finite).
    #[inline]
    pub fn from_km_s(value: f64) -> Result<Self, CoreError> {
        scaled_construct("Velocity", value, METERS_PER_KILOMETER, Self::from_m_s)
    }

    /// Returns the velocity in `m s⁻¹`.
    #[inline]
    #[must_use]
    pub const fn as_m_s(self) -> f64 {
        self.0
    }

    /// Returns the velocity in `km s⁻¹`.
    #[inline]
    #[must_use]
    pub fn as_km_s(self) -> f64 {
        self.0 / METERS_PER_KILOMETER
    }
}

impl_scalar_boilerplate!(Velocity, "m s⁻¹", Velocity::from_m_s);

/// Thermodynamic temperature `T >= 0` stored in kelvin (`K`).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct Temperature(f64);

impl Temperature {
    /// Absolute zero (`0 K`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a temperature from kelvin (`>= 0`).
    #[inline]
    pub fn from_kelvin(kelvin: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_non_negative("Temperature", kelvin)?))
    }

    /// Returns the temperature in kelvin (`K`).
    #[inline]
    #[must_use]
    pub const fn as_kelvin(self) -> f64 {
        self.0
    }
}

impl_scalar_boilerplate!(Temperature, "K", Temperature::from_kelvin);

/// Energy `E` stored in joules (`J`). May be negative (e.g., gravitational
/// potential energy).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
#[repr(transparent)]
pub struct Energy(f64);

impl Energy {
    /// Zero energy (`0 J`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs an energy from joules (must be finite).
    #[inline]
    pub fn from_joules(joules: f64) -> Result<Self, CoreError> {
        Ok(Self(checked_finite("Energy", joules)?))
    }

    /// Returns the energy in joules (`J`).
    #[inline]
    #[must_use]
    pub const fn as_joules(self) -> f64 {
        self.0
    }
}

impl_scalar_boilerplate!(Energy, "J", Energy::from_joules);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scale_factor_and_redshift_domain_checks() {
        assert!(ScaleFactor::new(0.0).is_err());
        assert!(ScaleFactor::new(-0.0).is_err());
        assert!(ScaleFactor::new(-1.0).is_err());
        assert!(ScaleFactor::new(f64::NAN).is_err());
        assert!(ScaleFactor::new(f64::INFINITY).is_err());
        assert_eq!(ScaleFactor::new(1.0).unwrap(), ScaleFactor::PRESENT);

        assert!(Redshift::new(-1.0).is_err());
        assert!(Redshift::new(-2.0).is_err());
        assert!(Redshift::new(f64::NAN).is_err());
        assert_eq!(Redshift::new(-0.5).unwrap().get(), -0.5);
        assert_eq!(Redshift::new(0.0).unwrap(), Redshift::PRESENT);
    }

    #[test]
    fn negative_zero_is_normalized() {
        let t = CosmicTime::from_seconds(-0.0).unwrap();
        assert_eq!(t.as_seconds().to_bits(), 0.0_f64.to_bits());

        let m = Mass::from_kg(-0.0).unwrap();
        assert_eq!(m.as_kg().to_bits(), 0.0_f64.to_bits());

        let z = Redshift::new(-0.0).unwrap();
        assert_eq!(z.get().to_bits(), 0.0_f64.to_bits());
    }

    #[test]
    fn comoving_and_proper_length_conversion() {
        let a = ScaleFactor::new(0.25).unwrap();
        let x = ComovingLength::from_mpc(100.0).unwrap();
        let r = x.to_proper(a).unwrap();
        assert!((r.as_mpc() - 25.0).abs() < 1e-13);
        let back = r.to_comoving(a).unwrap();
        assert!((back.as_mpc() - 100.0).abs() < 1e-13);

        let huge = ComovingLength::from_meters(1.0e300).unwrap();
        let huge_a = ScaleFactor::new(1.0e20).unwrap();
        assert!(matches!(
            huge.to_proper(huge_a),
            Err(CoreError::Overflow { .. })
        ));
    }

    #[test]
    fn hubble_rate_conversions() {
        let h0 = HubbleRate::positive_km_s_mpc(67.4).unwrap();
        assert!((h0.as_km_s_mpc() - 67.4).abs() < 1e-12);
        assert!((h0.little_h() - 0.674).abs() < 1e-14);
        assert!(HubbleRate::positive_km_s_mpc(0.0).is_err());
        assert!(HubbleRate::positive_km_s_mpc(-10.0).is_err());
    }

    #[test]
    fn cosmic_time_overflow_and_conversions() {
        let age = CosmicTime::from_gyr(13.8).unwrap();
        assert!((age.as_gyr() - 13.8).abs() < 1e-14);
        assert!((age.as_myr() - 13_800.0).abs() < 1e-10);
        assert!(matches!(
            CosmicTime::from_gyr(1.0e300),
            Err(CoreError::Overflow { .. })
        ));
        assert!(TimeStep::from_seconds(0.0).is_err());
        let dt = TimeStep::from_myr(10.0).unwrap();
        let next = age.checked_add_step(dt).unwrap();
        assert!((next.as_myr() - 13_810.0).abs() < 1e-10);
    }

    #[test]
    fn mass_density_solar_per_mpc3_round_consistency() {
        // 1 M_sun / Mpc^3
        let rho = MassDensity::from_kg_m3(NOMINAL_SOLAR_MASS_KG / MEGAPARSEC_M.powi(3)).unwrap();
        assert!((rho.as_solar_per_mpc3() - 1.0).abs() < 1e-14);
    }

    #[test]
    fn serde_enforces_domain_invariants() {
        let ok: ScaleFactor = serde_json::from_str("0.5").unwrap();
        assert_eq!(ok.get(), 0.5);
        assert_eq!(serde_json::to_string(&ok).unwrap(), "0.5");

        assert!(serde_json::from_str::<ScaleFactor>("0.0").is_err());
        assert!(serde_json::from_str::<ScaleFactor>("-0.1").is_err());
        assert!(serde_json::from_str::<Redshift>("-1.0").is_err());
        assert!(serde_json::from_str::<Mass>("-5.0").is_err());
        assert!(serde_json::from_str::<Temperature>("-0.01").is_err());
        assert!(serde_json::from_str::<TimeStep>("0.0").is_err());
    }

    #[test]
    fn remaining_scalar_domains_and_conversions() {
        assert!(CosmicTime::non_negative(-1.0).is_err());
        assert_eq!(CosmicTime::non_negative(-0.0).unwrap(), CosmicTime::ZERO);

        let t0 = CosmicTime::from_seconds(10.0).unwrap();
        let t1 = CosmicTime::from_seconds(25.5).unwrap();
        assert_eq!(t1.checked_elapsed_since(t0).unwrap(), 15.5);

        assert!(DensityParameter::non_negative(-0.01).is_err());
        assert_eq!(DensityParameter::new(-0.05).unwrap().get(), -0.05);

        let d_au = ProperLength::from_au(1.0).unwrap();
        assert_eq!(d_au.as_meters(), ASTRONOMICAL_UNIT_M);
        assert_eq!(d_au.as_au(), 1.0);

        let m = Mass::from_solar_masses(2.0).unwrap();
        assert!((m.as_solar_masses() - 2.0).abs() < 1e-15);

        let v = Velocity::from_km_s(-250.0).unwrap();
        assert_eq!(v.as_m_s(), -250_000.0);
        assert_eq!(v.as_km_s(), -250.0);

        let e = Energy::from_joules(-1.5e40).unwrap();
        assert_eq!(e.as_joules(), -1.5e40);

        assert!(ComovingLength::positive_meters(0.0).is_err());
        assert!(ProperLength::positive_meters(-1.0).is_err());

        let td = TimeDelta::from_gyr(-2.5).unwrap();
        assert!((td.as_gyr() + 2.5).abs() < 1e-15);
        assert!((td.negated().as_myr() - 2_500.0).abs() < 1e-11);
        assert_eq!(
            TimeDelta::from_seconds(-0.0)
                .unwrap()
                .as_seconds()
                .to_bits(),
            0.0_f64.to_bits()
        );
        let td_from_step: TimeDelta = TimeStep::from_yr(10.0).unwrap().into();
        assert!((td_from_step.as_yr() - 10.0).abs() < 1e-15);
    }
}
