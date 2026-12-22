//! Distinct ledger accounting for baryons, cold dark matter, radiation, and
//! dark energy as mass-equivalent energy densities.
//!
//! All four components are stored as [`MassDensity`] (`kg m⁻³`) using the
//! mass-equivalent convention `ρ ≡ u / c²` for radiation and dark energy, so
//! the fractions `ρ_i / ρ_total` reproduce the cosmological density
//! parameters `Ω_i` whenever the budget is built from them.

use cosmogenesis_core::MassDensity;

use crate::errors::MatterError;

/// The four tracked cosmic energy-density components.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ComponentKind {
    /// Baryonic matter (protons, helium nuclei, metals — everything
    /// electromagnetically coupled).
    Baryon,
    /// Cold dark matter (`Ω_c`).
    ColdDarkMatter,
    /// Radiation (photons + massless neutrinos, `Ω_r`; mass-equivalent
    /// `ρ = u / c²`).
    Radiation,
    /// Cosmological-constant dark energy (`Ω_Λ`; mass-equivalent
    /// `ρ = u / c²`).
    DarkEnergy,
}

/// Mass-equivalent energy-density ledger for baryons, cold dark matter,
/// radiation, and dark energy.
///
/// Conservation statement: [`MatterComponents::total`] is *definitionally* the
/// four-component sum `((baryon + cdm) + radiation) + dark_energy` in a fixed
/// canonical order — the budget has no untracked channels — and
/// [`MatterComponents::matter`] is exactly `baryon + cdm`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MatterComponents {
    baryon: MassDensity,
    cdm: MassDensity,
    radiation: MassDensity,
    dark_energy: MassDensity,
}

impl MatterComponents {
    /// Builds a component ledger from explicit mass-equivalent densities
    /// (`>= 0`, finite, at least one strictly positive).
    pub fn new(
        baryon: MassDensity,
        cdm: MassDensity,
        radiation: MassDensity,
        dark_energy: MassDensity,
    ) -> Result<Self, MatterError> {
        let ledger = Self {
            baryon,
            cdm,
            radiation,
            dark_energy,
        };
        if ledger.total()?.as_kg_m3() <= 0.0 {
            return Err(MatterError::EmptyComponentBudget);
        }
        Ok(ledger)
    }

    /// Builds a component ledger from density parameters `Ω_i` scaled by a
    /// strictly positive critical density `ρ_crit`: `ρ_i = Ω_i ρ_crit`.
    ///
    /// The `Ω_i` are only required to be finite and non-negative (open/closed
    /// budgets are allowed); closure to unity is the caller's cosmology's job.
    pub fn from_density_parameters(
        rho_crit: MassDensity,
        omega_b: f64,
        omega_c: f64,
        omega_r: f64,
        omega_lambda: f64,
    ) -> Result<Self, MatterError> {
        let rc = rho_crit.as_kg_m3();
        if rc <= 0.0 || !rc.is_finite() {
            return Err(MatterError::NonPositiveCriticalDensity { value: rc });
        }
        for (what, value) in [
            ("omega_b", omega_b),
            ("omega_c", omega_c),
            ("omega_r", omega_r),
            ("omega_lambda", omega_lambda),
        ] {
            if !value.is_finite() {
                return Err(MatterError::InvalidDensityParameter { what, value });
            }
            if value < 0.0 {
                return Err(MatterError::InvalidDensityParameter { what, value });
            }
        }
        Self::new(
            MassDensity::from_kg_m3(omega_b * rc)?,
            MassDensity::from_kg_m3(omega_c * rc)?,
            MassDensity::from_kg_m3(omega_r * rc)?,
            MassDensity::from_kg_m3(omega_lambda * rc)?,
        )
    }

    /// Returns the density of one component.
    #[must_use]
    pub fn get(self, kind: ComponentKind) -> MassDensity {
        match kind {
            ComponentKind::Baryon => self.baryon,
            ComponentKind::ColdDarkMatter => self.cdm,
            ComponentKind::Radiation => self.radiation,
            ComponentKind::DarkEnergy => self.dark_energy,
        }
    }

    /// Total budget `((baryon + cdm) + radiation) + dark_energy` in the
    /// canonical summation order.
    pub fn total(self) -> Result<MassDensity, MatterError> {
        let sum = ((self.baryon.as_kg_m3() + self.cdm.as_kg_m3()) + self.radiation.as_kg_m3())
            + self.dark_energy.as_kg_m3();
        Ok(MassDensity::from_kg_m3(sum)?)
    }

    /// Non-relativistic matter `baryon + cdm`.
    pub fn matter(self) -> Result<MassDensity, MatterError> {
        let sum = self.baryon.as_kg_m3() + self.cdm.as_kg_m3();
        Ok(MassDensity::from_kg_m3(sum)?)
    }

    /// Mass fraction `ρ_i / ρ_total` of one component.
    pub fn mass_fraction(self, kind: ComponentKind) -> Result<f64, MatterError> {
        Ok(self.get(kind).as_kg_m3() / self.total()?.as_kg_m3())
    }

    /// Component budget: the four mass fractions plus their closure residual
    /// `Σ f_i - 1` (exactly `0.0` in real arithmetic; ULP-bounded in `f64`).
    pub fn budget(self) -> Result<ComponentBudget, MatterError> {
        let total = self.total()?.as_kg_m3();
        let f_b = self.baryon.as_kg_m3() / total;
        let f_c = self.cdm.as_kg_m3() / total;
        let f_r = self.radiation.as_kg_m3() / total;
        let f_d = self.dark_energy.as_kg_m3() / total;
        Ok(ComponentBudget {
            baryon: f_b,
            cdm: f_c,
            radiation: f_r,
            dark_energy: f_d,
        })
    }
}

/// Mass-fraction budget of a [`MatterComponents`] ledger.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ComponentBudget {
    baryon: f64,
    cdm: f64,
    radiation: f64,
    dark_energy: f64,
}

impl ComponentBudget {
    /// Baryon mass fraction `f_b`.
    #[must_use]
    pub const fn baryon(self) -> f64 {
        self.baryon
    }

    /// Cold-dark-matter mass fraction `f_c`.
    #[must_use]
    pub const fn cdm(self) -> f64 {
        self.cdm
    }

    /// Radiation mass fraction `f_r`.
    #[must_use]
    pub const fn radiation(self) -> f64 {
        self.radiation
    }

    /// Dark-energy mass fraction `f_Λ`.
    #[must_use]
    pub const fn dark_energy(self) -> f64 {
        self.dark_energy
    }

    /// Sum of the four mass fractions.
    #[must_use]
    pub fn total(self) -> f64 {
        (self.baryon + self.cdm) + (self.radiation + self.dark_energy)
    }

    /// Fraction-closure residual `Σ f_i - 1` (exactly `0.0` in real
    /// arithmetic; bounded by a few ULP in `f64`).
    #[must_use]
    pub fn closure_residual(self) -> f64 {
        self.total() - 1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rho(value: f64) -> MassDensity {
        MassDensity::from_kg_m3(value).unwrap()
    }

    #[test]
    fn component_ledger_sums_exactly_and_matter_is_baryon_plus_cdm() {
        let c =
            MatterComponents::new(rho(4.0e-28), rho(2.2e-27), rho(1.0e-28), rho(6.0e-27)).unwrap();
        // Canonical-order total is the exact same expression recomputed.
        assert_eq!(
            c.total().unwrap(),
            rho(((4.0e-28 + 2.2e-27) + 1.0e-28) + 6.0e-27)
        );
        assert_eq!(c.matter().unwrap(), rho(4.0e-28 + 2.2e-27));
        assert_eq!(c.get(ComponentKind::Baryon), rho(4.0e-28));
        assert_eq!(c.get(ComponentKind::ColdDarkMatter), rho(2.2e-27));
        assert_eq!(c.get(ComponentKind::Radiation), rho(1.0e-28));
        assert_eq!(c.get(ComponentKind::DarkEnergy), rho(6.0e-27));
    }

    #[test]
    fn budget_fractions_close_to_unity() {
        let c =
            MatterComponents::new(rho(3.0e-28), rho(1.5e-27), rho(5.0e-29), rho(5.0e-27)).unwrap();
        let b = c.budget().unwrap();
        // Exact in real arithmetic; a few ULP in f64.
        assert!(b.closure_residual().abs() <= 4.0 * f64::EPSILON);
        assert!(b.baryon() > 0.0 && b.cdm() > 0.0 && b.radiation() > 0.0 && b.dark_energy() > 0.0);
        assert!(
            (b.baryon() - c.mass_fraction(ComponentKind::Baryon).unwrap()).abs() <= f64::EPSILON
        );
    }

    #[test]
    fn from_density_parameters_reproduces_omegas() {
        let rho_c = rho(8.53e-27);
        let c = MatterComponents::from_density_parameters(rho_c, 0.0493, 0.2657, 0.00009, 0.6849)
            .unwrap();
        let total = c.total().unwrap().as_kg_m3();
        let sum_omega = 0.0493 + 0.2657 + 0.00009 + 0.6849;
        assert!((total / rho_c.as_kg_m3() - sum_omega).abs() <= 8.0 * f64::EPSILON);
        let b = c.budget().unwrap();
        // Fractions reproduce Omega_i / sum(Omega_i) to a few ULP.
        for (f, w) in [
            (b.baryon(), 0.0493),
            (b.cdm(), 0.2657),
            (b.radiation(), 0.00009),
            (b.dark_energy(), 0.6849),
        ] {
            assert!((f - w / sum_omega).abs() <= 8.0 * f64::EPSILON);
        }
    }

    #[test]
    fn component_validation_rejects_bad_input() {
        assert!(matches!(
            MatterComponents::new(rho(0.0), rho(0.0), rho(0.0), rho(0.0)),
            Err(MatterError::EmptyComponentBudget)
        ));
        assert!(matches!(
            MatterComponents::from_density_parameters(rho(0.0), 0.05, 0.25, 0.0, 0.7),
            Err(MatterError::NonPositiveCriticalDensity { .. })
        ));
        assert!(matches!(
            MatterComponents::from_density_parameters(rho(1.0e-26), -0.05, 0.25, 0.0, 0.7),
            Err(MatterError::InvalidDensityParameter { .. })
        ));
        assert!(matches!(
            MatterComponents::from_density_parameters(rho(1.0e-26), f64::NAN, 0.25, 0.0, 0.7),
            Err(MatterError::InvalidDensityParameter { .. })
        ));
    }
}
