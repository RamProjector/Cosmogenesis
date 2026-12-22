//! Galaxy state: baryonic components, metal accounting, and lineage.

use cosmogenesis_core::HaloId;

/// One central galaxy attached to a host halo (single-zone semi-analytic).
///
/// Masses are in solar masses; metals are tracked as metal mass per component
/// so both the baryon budget (`hot + cold + stars + ejected = accreted`) and
/// the metal budget (`hot_z + cold_z + stars_z + ejected_z =
/// accreted_metals + new_metals`) close exactly.
#[derive(Debug, Clone, PartialEq)]
pub struct Galaxy {
    /// Unique galaxy identifier (caller-assigned, deterministic).
    pub galaxy_id: u64,
    /// Host halo identifier.
    pub host_halo_id: HaloId,
    /// Cold interstellar gas (the star-forming reservoir).
    pub cold_gas_msun: f64,
    /// Shock-heated hot halo gas.
    pub hot_gas_msun: f64,
    /// Cumulative gas ejected beyond the halo by feedback.
    pub ejected_gas_msun: f64,
    /// Total long-lived stellar mass (`bulge + disk`).
    pub stellar_mass_msun: f64,
    /// Bulge stellar mass (`<= stellar_mass_msun`).
    pub bulge_mass_msun: f64,
    /// Central supermassive black-hole mass.
    pub smbh_mass_msun: f64,
    /// Metal mass in the cold phase.
    pub cold_metals_msun: f64,
    /// Metal mass in the hot phase.
    pub hot_metals_msun: f64,
    /// Metal mass locked in long-lived stars.
    pub stellar_metals_msun: f64,
    /// Metal mass in the ejected reservoir.
    pub ejected_metals_msun: f64,
    /// Baryonic mass present at construction (initial conditions). Zero for
    /// a galaxy born from the void; mergers add the progenitors' baselines so
    /// budgets compose exactly across hierarchies.
    pub initial_baryon_msun: f64,
    /// Metal mass present at construction (initial conditions).
    pub initial_metals_msun: f64,
    /// Cumulative baryonic mass accreted over the galaxy's lifetime.
    pub accreted_msun: f64,
    /// Cumulative metal mass accreted with the baryons.
    pub accreted_metals_msun: f64,
    /// Cumulative *new* metal mass synthesized by stellar nucleosynthesis.
    pub new_metals_msun: f64,
    /// Lineage: identifiers of all progenitors merged into this galaxy.
    pub parents: Vec<u64>,
    /// Number of merger events this galaxy has experienced.
    pub merger_count: u64,
}

impl Galaxy {
    /// Creates a galaxy with empty components attached to `host_halo_id`.
    #[must_use]
    pub fn new(galaxy_id: u64, host_halo_id: HaloId) -> Self {
        Self {
            galaxy_id,
            host_halo_id,
            initial_baryon_msun: 0.0,
            initial_metals_msun: 0.0,
            cold_gas_msun: 0.0,
            hot_gas_msun: 0.0,
            ejected_gas_msun: 0.0,
            stellar_mass_msun: 0.0,
            bulge_mass_msun: 0.0,
            smbh_mass_msun: 0.0,
            cold_metals_msun: 0.0,
            hot_metals_msun: 0.0,
            stellar_metals_msun: 0.0,
            ejected_metals_msun: 0.0,
            accreted_msun: 0.0,
            accreted_metals_msun: 0.0,
            new_metals_msun: 0.0,
            parents: Vec::new(),
            merger_count: 0,
        }
    }

    /// Disk (non-bulge) stellar mass in solar masses.
    #[must_use]
    pub fn disk_mass_msun(&self) -> f64 {
        self.stellar_mass_msun - self.bulge_mass_msun
    }

    /// Total baryonic mass currently accounted (`hot + cold + stars + ejected`).
    #[must_use]
    pub fn baryon_mass_msun(&self) -> f64 {
        self.hot_gas_msun + self.cold_gas_msun + self.stellar_mass_msun + self.ejected_gas_msun
    }

    /// Signed baryon-budget residual `accreted − (hot + cold + stars + ejected)`;
    /// the conservation gate asserts `|residual| ≤ 1e-9 · accreted`.
    #[must_use]
    pub fn budget_residual_msun(&self) -> f64 {
        self.initial_baryon_msun + self.accreted_msun - self.baryon_mass_msun()
    }

    /// Total metal mass currently accounted across all components.
    #[must_use]
    pub fn metal_mass_msun(&self) -> f64 {
        self.cold_metals_msun
            + self.hot_metals_msun
            + self.stellar_metals_msun
            + self.ejected_metals_msun
    }

    /// Signed metal-budget residual
    /// `accreted_metals + new_metals − Σ component metals`.
    #[must_use]
    pub fn metal_budget_residual_msun(&self) -> f64 {
        self.initial_metals_msun + self.accreted_metals_msun + self.new_metals_msun
            - self.metal_mass_msun()
    }

    /// Metallicity of the cold phase (`Z = metals / gas mass`, 0 when empty).
    #[must_use]
    pub fn cold_metallicity_z(&self) -> f64 {
        if self.cold_gas_msun > 0.0 {
            self.cold_metals_msun / self.cold_gas_msun
        } else {
            0.0
        }
    }

    /// Metallicity of the hot phase (0 when empty).
    #[must_use]
    pub fn hot_metallicity_z(&self) -> f64 {
        if self.hot_gas_msun > 0.0 {
            self.hot_metals_msun / self.hot_gas_msun
        } else {
            0.0
        }
    }
}
