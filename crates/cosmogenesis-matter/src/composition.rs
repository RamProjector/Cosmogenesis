//! Primordial mass-fraction composition `(X, Y, Z)` and derived number/mass
//! densities per unit baryon mass density.
//!
//! The primordial mass fractions are **reference BBN input values**, not the
//! output of a Big-Bang-nucleosynthesis solver: hydrogen `X`, helium `Y`, and
//! metals `Z` are supplied/validated here and always close exactly as
//! `X + Y + Z = 1`. Number densities follow the Peebles-era convention with
//! `m_He = 4 m_H` and `m_H ≈ m_p`, so the species mass ledger
//! `m_H n_H + m_He n_He + ρ_Z = ρ_baryon` closes exactly in real arithmetic
//! (to a few ULP in `f64`).

use cosmogenesis_core::constants::PROTON_MASS_KG;
use cosmogenesis_core::{MassDensity, ModelKind};

use crate::errors::MatterError;

/// Number density `n` in `m⁻³` (`>= 0`).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default)]
pub struct NumberDensity(f64);

impl NumberDensity {
    /// Zero number density (`0 m⁻³`).
    pub const ZERO: Self = Self(0.0);

    /// Constructs a number density from `m⁻³` (`>= 0`, finite).
    pub fn from_m3(value: f64) -> Result<Self, MatterError> {
        if !value.is_finite() {
            return Err(MatterError::NonFiniteValue {
                what: "number density (m⁻³)",
                value,
            });
        }
        if value < 0.0 {
            return Err(MatterError::NegativeValue {
                what: "number density (m⁻³)",
                value,
            });
        }
        Ok(Self(value))
    }

    /// Returns the number density in `m⁻³`.
    #[must_use]
    pub const fn as_m3(self) -> f64 {
        self.0
    }
}

/// Primordial baryonic mass fractions `(X, Y, Z)` with exact closure
/// `X + Y + Z = 1`.
///
/// - `X` — hydrogen mass fraction.
/// - `Y` — helium-4 mass fraction.
/// - `Z` — metals (everything heavier than helium) mass fraction.
///
/// Provenance: **reference BBN input values** ([`ModelKind::EmpiricalFit`]),
/// explicitly *not* computed by a BBN solver. See
/// [`PrimordialComposition::reference_bbn`] for the default reference values
/// used by the CLI and thermal-history calculations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PrimordialComposition {
    hydrogen_mass_fraction: f64,
    helium_mass_fraction: f64,
    metals_mass_fraction: f64,
}

impl PrimordialComposition {
    /// Constructs a composition from explicit `(X, Y, Z)`, requiring the
    /// closure `X + Y + Z = 1` to hold **exactly** in `f64`.
    ///
    /// Prefer [`PrimordialComposition::from_mass_fractions`], which derives
    /// `Z = 1 - X - Y` and therefore closes exactly for `X + Y >= 0.5`.
    pub fn new(x: f64, y: f64, z: f64) -> Result<Self, MatterError> {
        for (what, value) in [("X", x), ("Y", y), ("Z", z)] {
            if !value.is_finite() {
                return Err(MatterError::NonFiniteValue { what, value });
            }
            if value < 0.0 {
                return Err(MatterError::NegativeValue { what, value });
            }
        }
        if x <= 0.0 {
            return Err(MatterError::NonPositiveHydrogenFraction { value: x });
        }
        let sum = (x + y) + z;
        if sum != 1.0 {
            return Err(MatterError::FractionClosureViolation {
                sum,
                residual: sum - 1.0,
            });
        }
        Ok(Self {
            hydrogen_mass_fraction: x,
            helium_mass_fraction: y,
            metals_mass_fraction: z,
        })
    }

    /// Constructs a composition from `(X, Y)`, deriving `Z = 1 - X - Y`.
    ///
    /// The derived triple closes exactly (`(X + Y) + Z == 1.0`) whenever
    /// `X + Y >= 0.5` (IEEE-754 Sterbenz exactness of `1 - s`); for the
    /// primordial regime `X + Y ≈ 1 - Z ≥ 0.98` this always holds.
    pub fn from_mass_fractions(x: f64, y: f64) -> Result<Self, MatterError> {
        if !x.is_finite() {
            return Err(MatterError::NonFiniteValue {
                what: "X (hydrogen mass fraction)",
                value: x,
            });
        }
        if !y.is_finite() {
            return Err(MatterError::NonFiniteValue {
                what: "Y (helium mass fraction)",
                value: y,
            });
        }
        if y < 0.0 {
            return Err(MatterError::NegativeValue {
                what: "Y (helium mass fraction)",
                value: y,
            });
        }
        if x <= 0.0 {
            return Err(MatterError::NonPositiveHydrogenFraction { value: x });
        }
        let s = x + y;
        if s > 1.0 {
            return Err(MatterError::MetalsFractionExceeded { xy: s });
        }
        Self::new(x, y, 1.0 - s)
    }

    /// Reference BBN input values `X = 0.7536`, `Y = 0.2464`, `Z = 0`.
    ///
    /// Bracketing the `Y_p ≈ 0.245 – 0.247` primordial-helium range implied by
    /// CMB + BBN consistency (Planck 2018), with primordial `Z = 0` (metals
    /// are produced by later stellar evolution). These are **reference input
    /// values**, not BBN-solver output ([`ModelKind::EmpiricalFit`]).
    ///
    /// Exact closure is asserted by construction: `fl(0.7536) + fl(0.2464)` is
    /// exactly `1.0`, so `Z = 0` and `(X + Y) + Z == 1.0` bitwise.
    #[must_use]
    pub fn reference_bbn() -> Self {
        Self {
            hydrogen_mass_fraction: 0.7536,
            helium_mass_fraction: 0.2464,
            metals_mass_fraction: 0.0,
        }
    }

    /// Hydrogen mass fraction `X`.
    #[must_use]
    pub const fn hydrogen_mass_fraction(self) -> f64 {
        self.hydrogen_mass_fraction
    }

    /// Helium-4 mass fraction `Y`.
    #[must_use]
    pub const fn helium_mass_fraction(self) -> f64 {
        self.helium_mass_fraction
    }

    /// Metals mass fraction `Z`.
    #[must_use]
    pub const fn metals_mass_fraction(self) -> f64 {
        self.metals_mass_fraction
    }

    /// Fraction-closure residual `(X + Y) + Z - 1` (exactly `0.0` for
    /// compositions built through [`Self::new`] / [`Self::from_mass_fractions`]).
    #[must_use]
    pub fn closure_residual(self) -> f64 {
        (self.hydrogen_mass_fraction + self.helium_mass_fraction) + self.metals_mass_fraction - 1.0
    }

    /// Helium-to-hydrogen **number** ratio `f_He = n_He / n_H = Y / (4 X)`
    /// under the Peebles-era `m_He = 4 m_H` convention.
    #[must_use]
    pub fn helium_to_hydrogen_number_ratio(self) -> f64 {
        self.helium_mass_fraction / (4.0 * self.hydrogen_mass_fraction)
    }

    /// Hydrogen mass density `X ρ_b` (`kg m⁻³`).
    pub fn hydrogen_mass_density(self, baryons: MassDensity) -> Result<MassDensity, MatterError> {
        Ok(MassDensity::from_kg_m3(
            self.hydrogen_mass_fraction * baryons.as_kg_m3(),
        )?)
    }

    /// Helium mass density `Y ρ_b` (`kg m⁻³`).
    pub fn helium_mass_density(self, baryons: MassDensity) -> Result<MassDensity, MatterError> {
        Ok(MassDensity::from_kg_m3(
            self.helium_mass_fraction * baryons.as_kg_m3(),
        )?)
    }

    /// Metals mass density `Z ρ_b` (`kg m⁻³`).
    pub fn metals_mass_density(self, baryons: MassDensity) -> Result<MassDensity, MatterError> {
        Ok(MassDensity::from_kg_m3(
            self.metals_mass_fraction * baryons.as_kg_m3(),
        )?)
    }

    /// Species mass ledger `[X ρ_b, Y ρ_b, Z ρ_b]` and its closure residual
    /// `ρ_b - (X ρ_b + Y ρ_b + Z ρ_b)` (exactly `0.0` in real arithmetic;
    /// bounded by a few ULP of `ρ_b` in `f64`).
    pub fn species_mass_densities(
        self,
        baryons: MassDensity,
    ) -> Result<([MassDensity; 3], f64), MatterError> {
        let rho = baryons.as_kg_m3();
        let species = [
            self.hydrogen_mass_density(baryons)?,
            self.helium_mass_density(baryons)?,
            self.metals_mass_density(baryons)?,
        ];
        let re_sum = (species[0].as_kg_m3() + species[1].as_kg_m3()) + species[2].as_kg_m3();
        Ok((species, rho - re_sum))
    }

    /// Total hydrogen-nuclei number density `n_H = X ρ_b / m_H` (`m⁻³`) with
    /// `m_H ≈ m_p` (CODATA 2022 [`PROTON_MASS_KG`]).
    pub fn hydrogen_number_density(
        self,
        baryons: MassDensity,
    ) -> Result<NumberDensity, MatterError> {
        NumberDensity::from_m3(self.hydrogen_mass_fraction * baryons.as_kg_m3() / PROTON_MASS_KG)
    }

    /// Total helium-nuclei number density `n_He = Y ρ_b / (4 m_H)` (`m⁻³`)
    /// under the `m_He = 4 m_H` convention.
    pub fn helium_number_density(self, baryons: MassDensity) -> Result<NumberDensity, MatterError> {
        NumberDensity::from_m3(
            self.helium_mass_fraction * baryons.as_kg_m3() / (4.0 * PROTON_MASS_KG),
        )
    }

    /// Model-fidelity classification: [`ModelKind::EmpiricalFit`] — reference
    /// BBN input values with a documented validity domain, not a computed
    /// nucleosynthesis yield.
    #[must_use]
    pub const fn model_kind(self) -> ModelKind {
        ModelKind::EmpiricalFit
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rho_b(value: f64) -> MassDensity {
        MassDensity::from_kg_m3(value).unwrap()
    }

    #[test]
    fn reference_bbn_composition_conserves_exactly() {
        let c = PrimordialComposition::reference_bbn();
        assert_eq!(c.hydrogen_mass_fraction(), 0.7536);
        assert_eq!(c.helium_mass_fraction(), 0.2464);
        assert_eq!(c.metals_mass_fraction(), 0.0);
        // Bitwise-exact fraction conservation X + Y + Z = 1.
        assert_eq!(c.closure_residual(), 0.0);
        assert_eq!(
            (c.hydrogen_mass_fraction() + c.helium_mass_fraction()) + c.metals_mass_fraction(),
            1.0
        );
        assert_eq!(c.model_kind(), ModelKind::EmpiricalFit);
        let f_he = c.helium_to_hydrogen_number_ratio();
        assert!((f_he - 0.2464 / (4.0 * 0.7536)).abs() <= 4.0 * f64::EPSILON * f_he);
    }

    #[test]
    fn from_mass_fractions_derives_metals_with_exact_closure() {
        for (x, y, z_exp) in [
            (0.7536, 0.2464, 0.0),
            (0.75, 0.25, 0.0),
            (0.7, 0.29, 0.01),
            (0.7536, 0.24, 0.0064),
        ] {
            let c = PrimordialComposition::from_mass_fractions(x, y).unwrap();
            assert!((c.metals_mass_fraction() - z_exp).abs() <= 1e-15);
            assert_eq!(c.closure_residual(), 0.0);
        }
    }

    #[test]
    fn composition_validation_rejects_bad_input() {
        assert!(matches!(
            PrimordialComposition::new(0.7, 0.2, 0.05),
            Err(MatterError::FractionClosureViolation { .. })
        ));
        assert!(matches!(
            PrimordialComposition::from_mass_fractions(0.8, 0.3),
            Err(MatterError::MetalsFractionExceeded { .. })
        ));
        assert!(matches!(
            PrimordialComposition::from_mass_fractions(0.0, 0.25),
            Err(MatterError::NonPositiveHydrogenFraction { .. })
        ));
        assert!(matches!(
            PrimordialComposition::from_mass_fractions(0.75, -0.1),
            Err(MatterError::NegativeValue { .. })
        ));
        assert!(matches!(
            PrimordialComposition::new(f64::NAN, 0.25, 0.0),
            Err(MatterError::NonFiniteValue { .. })
        ));
    }

    #[test]
    fn species_mass_and_number_densities_conserve() {
        let c = PrimordialComposition::reference_bbn();
        let baryons = rho_b(8.53e-28);
        let (species, residual) = c.species_mass_densities(baryons).unwrap();
        let rho = baryons.as_kg_m3();
        // Exact in real arithmetic (X + Y + Z = 1); ULP-bounded in f64.
        assert!(residual.abs() <= 4.0 * f64::EPSILON * rho);
        assert_eq!(species[0], c.hydrogen_mass_density(baryons).unwrap());
        assert_eq!(species[1], c.helium_mass_density(baryons).unwrap());
        assert_eq!(species[2].as_kg_m3(), 0.0);

        let n_h = c.hydrogen_number_density(baryons).unwrap().as_m3();
        let n_he = c.helium_number_density(baryons).unwrap().as_m3();
        assert!(n_h > 0.0 && n_he > 0.0);
        // n_H = X rho / m_H; n_He = Y rho / (4 m_H).
        let f_he = c.helium_to_hydrogen_number_ratio();
        assert!((n_he - f_he * n_h).abs() <= 8.0 * f64::EPSILON * n_h);
        // Mass ledger rebuilt from number densities closes to rho_b.
        let m_h = cosmogenesis_core::constants::PROTON_MASS_KG;
        let rebuilt = (n_h * m_h + n_he * 4.0 * m_h) / rho;
        assert!((rebuilt - 1.0).abs() <= 8.0 * f64::EPSILON);
    }
}
