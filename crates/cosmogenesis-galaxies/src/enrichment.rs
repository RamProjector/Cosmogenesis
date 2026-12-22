//! Instantaneous-recycling enrichment model, IMF-averaged from the
//! `cosmogenesis-stars` yield tables (Kobayashi 2006/CK+11, Karakas 2010,
//! Iwamoto 1999 W7).

use cosmogenesis_core::CoreError;
use cosmogenesis_stars::imf::{Imf, ImfKind};
use cosmogenesis_stars::yields::{Element, ejecta_composition_msun, returned_mass_msun};

/// Instantaneous-recycling scalars derived from a full IMF + yield-table
/// average (Kroupa 2001 IMF by default).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnrichmentModel {
    /// Returned mass fraction `R` (stellar mass loss recycled promptly).
    pub return_fraction: f64,
    /// Net metal yield `y`: newly produced metal mass per solar mass of stars
    /// formed (metallicity-free table evaluation, `z_birth = 0`).
    pub net_metal_yield: f64,
}

impl EnrichmentModel {
    /// Computes `R` and `y` by deterministic optimal-sampling quadrature of
    /// `cosmogenesis-stars` IMF + yield tables over `sample_mass_msun` of
    /// star formation (no RNG; the same mass always yields the same scalars).
    ///
    /// # Errors
    ///
    /// Propagates [`CoreError`] for invalid sampling mass or IMF bounds.
    pub fn from_imf_yields(sample_mass_msun: f64) -> Result<Self, CoreError> {
        if !(sample_mass_msun.is_finite() && sample_mass_msun > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "sample_mass_msun",
                constraint: "finite and > 0",
                value: sample_mass_msun,
            });
        }
        let imf = Imf::with_bounds(ImfKind::Kroupa2001, 0.08, 100.0)?;
        let masses = imf.sample_optimal_msun(sample_mass_msun);
        let mut total = 0.0;
        let mut returned = 0.0;
        let mut metals = 0.0;
        for &m in &masses {
            total += m;
            returned += returned_mass_msun(m, 0.0);
            for (element, mass) in ejecta_composition_msun(m, 0.0) {
                if !matches!(element, Element::H | Element::He) {
                    metals += mass;
                }
            }
        }
        if total <= 0.0 {
            return Err(CoreError::OutOfRange {
                quantity: "IMF sample total mass",
                constraint: "> 0",
                value: total,
            });
        }
        Ok(Self {
            return_fraction: returned / total,
            net_metal_yield: metals / total,
        })
    }
}
