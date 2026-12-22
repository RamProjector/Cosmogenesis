//! Galaxy mergers: mass-conserving combination, bulge growth, and lineage.

use cosmogenesis_core::CoreError;

use crate::galaxy::Galaxy;
use crate::params::GalaxyParams;

/// Result of a [`merge_galaxies`] event.
#[derive(Debug, Clone, PartialEq)]
pub struct MergerOutcome {
    /// The merged galaxy (the primary's identity, extended lineage).
    pub merged: Galaxy,
    /// Baryonic mass ratio `M_secondary / M_primary` at the merger.
    pub mass_ratio: f64,
    /// `true` when `mass_ratio >= GalaxyParams::major_merger_ratio`.
    pub is_major: bool,
    /// Stellar mass added to the bulge by this merger.
    pub bulge_added_msun: f64,
    /// Identifier of the secondary progenitor (consumed).
    pub secondary_id: u64,
}

/// Merges `secondary` into `primary` (Guo et al. 2011 prescriptions):
///
/// - major mergers (`q ≥ 1/3`): all combined stars end up in the bulge
///   (disks destroyed into a spheroid);
/// - minor mergers: `minor_bulge_fraction` of the secondary's stars join the
///   bulge, the primary's disk stays intact; the secondary's cold gas joins
///   the primary's cold reservoir;
/// - hot and ejected reservoirs and all metal budgets sum; SMBHs add;
/// - lineage: the merged galaxy lists both progenitors (and their ancestors)
///   as parents and increments its merger count.
///
/// # Errors
///
/// [`CoreError::OutOfRange`] when the primary has zero total baryonic mass
/// (mass ratio undefined).
pub fn merge_galaxies(
    primary: &Galaxy,
    secondary: &Galaxy,
    params: &GalaxyParams,
) -> Result<MergerOutcome, CoreError> {
    let m_p = primary.baryon_mass_msun();
    let m_s = secondary.baryon_mass_msun();
    if m_p.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Err(CoreError::OutOfRange {
            quantity: "primary baryon mass",
            constraint: "> 0 for a mass ratio to exist",
            value: m_p,
        });
    }
    let mass_ratio = m_s / m_p;
    let is_major = mass_ratio >= params.major_merger_ratio;

    let mut merged = primary.clone();
    merged.cold_gas_msun += secondary.cold_gas_msun;
    merged.hot_gas_msun += secondary.hot_gas_msun;
    merged.ejected_gas_msun += secondary.ejected_gas_msun;
    merged.cold_metals_msun += secondary.cold_metals_msun;
    merged.hot_metals_msun += secondary.hot_metals_msun;
    merged.ejected_metals_msun += secondary.ejected_metals_msun;
    merged.smbh_mass_msun += secondary.smbh_mass_msun;
    merged.initial_baryon_msun += secondary.initial_baryon_msun;
    merged.initial_metals_msun += secondary.initial_metals_msun;
    merged.accreted_msun += secondary.accreted_msun;
    merged.accreted_metals_msun += secondary.accreted_metals_msun;
    merged.new_metals_msun += secondary.new_metals_msun;

    // Stars and bulge.
    let combined_stars = primary.stellar_mass_msun + secondary.stellar_mass_msun;
    let bulge_added_msun = if is_major {
        combined_stars - primary.bulge_mass_msun
    } else {
        (params.minor_bulge_fraction * secondary.stellar_mass_msun)
            .clamp(0.0, combined_stars - primary.bulge_mass_msun)
    };
    merged.stellar_mass_msun = combined_stars;
    merged.stellar_metals_msun = primary.stellar_metals_msun + secondary.stellar_metals_msun;
    merged.bulge_mass_msun =
        (primary.bulge_mass_msun + bulge_added_msun).clamp(0.0, combined_stars);

    // Lineage.
    merged.merger_count = primary.merger_count + secondary.merger_count + 1;
    let mut parents = Vec::with_capacity(primary.parents.len() + secondary.parents.len() + 2);
    parents.push(primary.galaxy_id);
    parents.push(secondary.galaxy_id);
    for id in primary.parents.iter().chain(secondary.parents.iter()) {
        if !parents.contains(id) {
            parents.push(*id);
        }
    }
    merged.parents = parents;

    Ok(MergerOutcome {
        merged,
        mass_ratio,
        is_major,
        bulge_added_msun,
        secondary_id: secondary.galaxy_id,
    })
}
