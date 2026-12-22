//! Layered interior: mass-radius, central pressure, layer masses.

use cosmogenesis_core::CoreError;
use cosmogenesis_core::constants::GRAVITATIONAL_CONSTANT_SI;

/// Uncompressed iron-core density (kg m⁻³) — documented constant.
pub const DENSITY_CORE_KG_M3: f64 = 8000.0;
/// Uncompressed silicate-mantle density (kg m⁻³).
pub const DENSITY_MANTLE_KG_M3: f64 = 4500.0;
/// Water/ice layer density (kg m⁻³).
pub const DENSITY_WATER_KG_M3: f64 = 1000.0;

/// Layer mass fractions (must sum to 1 within tolerance).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InteriorConfig {
    /// Iron-core mass fraction.
    pub core_mass_frac: f64,
    /// Silicate-mantle mass fraction.
    pub mantle_mass_frac: f64,
    /// Water/ice mass fraction.
    pub water_mass_frac: f64,
}

impl Default for InteriorConfig {
    fn default() -> Self {
        // Earth-like bulk composition (documented).
        Self {
            core_mass_frac: 0.32,
            mantle_mass_frac: 0.68,
            water_mass_frac: 0.0,
        }
    }
}

impl InteriorConfig {
    /// Validates fractions (finite, non-negative, sum ≈ 1).
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] on invalid fractions.
    pub fn validate(&self) -> Result<(), CoreError> {
        for (name, v) in [
            ("core_mass_frac", self.core_mass_frac),
            ("mantle_mass_frac", self.mantle_mass_frac),
            ("water_mass_frac", self.water_mass_frac),
        ] {
            if !(v.is_finite() && v >= 0.0) {
                return Err(CoreError::OutOfRange {
                    quantity: name,
                    constraint: "finite and >= 0",
                    value: v,
                });
            }
        }
        let sum = self.core_mass_frac + self.mantle_mass_frac + self.water_mass_frac;
        if (sum - 1.0).abs() > 1.0e-9 {
            return Err(CoreError::OutOfRange {
                quantity: "layer mass fractions",
                constraint: "sum == 1",
                value: sum,
            });
        }
        Ok(())
    }
}

/// A differentiated planet (parameterized 1D layered model).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayeredPlanet {
    /// Total mass, kg.
    pub mass_kg: f64,
    /// Layer fractions.
    pub config: InteriorConfig,
}

impl LayeredPlanet {
    /// Builds the layered planet.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for invalid mass or fractions.
    pub fn new(mass_kg: f64, config: InteriorConfig) -> Result<Self, CoreError> {
        if !(mass_kg.is_finite() && mass_kg > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "mass_kg",
                constraint: "finite and > 0",
                value: mass_kg,
            });
        }
        config.validate()?;
        Ok(Self { mass_kg, config })
    }

    /// Iron-core mass, kg.
    #[must_use]
    pub fn core_mass_kg(&self) -> f64 {
        self.mass_kg * self.config.core_mass_frac
    }

    /// Silicate-mantle mass, kg.
    #[must_use]
    pub fn mantle_mass_kg(&self) -> f64 {
        self.mass_kg * self.config.mantle_mass_frac
    }

    /// Water/ice mass, kg.
    #[must_use]
    pub fn water_mass_kg(&self) -> f64 {
        self.mass_kg * self.config.water_mass_frac
    }

    /// Radius from uncompressed additive layer volumes:
    /// `R = (3/4π · Σ M_i/ρ_i)^(1/3)`. Parameterized (no compression
    /// correction — LIMITATIONS §13).
    #[must_use]
    pub fn radius_m(&self) -> f64 {
        let v = self.core_mass_kg() / DENSITY_CORE_KG_M3
            + self.mantle_mass_kg() / DENSITY_MANTLE_KG_M3
            + self.water_mass_kg() / DENSITY_WATER_KG_M3;
        (3.0 * v / (4.0 * std::f64::consts::PI)).cbrt()
    }

    /// Polytropic order-of-magnitude central pressure:
    /// `P_c ≈ 3GM²/(8πR⁴)` (documented estimate, not a structure solve).
    #[must_use]
    pub fn central_pressure_pa(&self) -> f64 {
        let r = self.radius_m();
        3.0 * GRAVITATIONAL_CONSTANT_SI * self.mass_kg * self.mass_kg
            / (8.0 * std::f64::consts::PI * r.powi(4))
    }

    /// Bulk density, kg m⁻³.
    #[must_use]
    pub fn bulk_density_kg_m3(&self) -> f64 {
        let r = self.radius_m();
        self.mass_kg / (4.0 / 3.0 * std::f64::consts::PI * r.powi(3))
    }
}
