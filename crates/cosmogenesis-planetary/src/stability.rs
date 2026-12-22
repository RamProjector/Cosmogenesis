//! Mutual-Hill orbital stability screening (Gladman 1993; Chambers et al. 1996).

use cosmogenesis_core::CoreError;

use crate::planet::Planet;

/// `2√3` — the Gladman (1993) analytic Hill criterion on the semimajor-axis
/// separation measured in mutual Hill radii.
pub const HILL_CRITICAL_SEPARATION: f64 = 3.4641016151377544; // 2√3

/// A screened adjacent pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HillPair {
    /// Index of the inner planet.
    pub i: usize,
    /// Index of the outer planet.
    pub j: usize,
    /// `|a_j − a_i| / R_H,mutual`.
    pub separation_in_mutual_hill: f64,
    /// `true` when `separation_in_mutual_hill > 2√3`.
    pub stable: bool,
}

/// Stability report over the whole system.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StabilityReport {
    /// Adjacent-pair screens (ordered by semimajor axis).
    pub pairs: Vec<HillPair>,
    /// `true` when every screened pair passes.
    pub all_stable: bool,
}

/// Mutual Hill radius of planets `a`, `b` in AU:
/// `R_H = ((m_a + m_b)/(3 M_*))^(1/3) · (a_a + a_b)/2`.
#[must_use]
pub fn mutual_hill_radius_au(
    a1_au: f64,
    m1_mearth: f64,
    a2_au: f64,
    m2_mearth: f64,
    star_mass_msun: f64,
) -> f64 {
    // M⊕/M⊙ = 3.32946e5; the factor 3 is the Hill definition (3 M_*).
    let m_tot = (m1_mearth + m2_mearth) / (3.0 * 3.32946e5 * star_mass_msun);
    m_tot.cbrt() * (a1_au + a2_au) * 0.5
}

/// Screens adjacent pairs (sorted by `a`) against the `2√3` criterion.
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for empty systems or invalid masses/orbits.
pub fn check_hill_stability(
    planets: &[Planet],
    star_mass_msun: f64,
) -> Result<StabilityReport, CoreError> {
    if planets.is_empty() {
        return Err(CoreError::OutOfRange {
            quantity: "planets",
            constraint: "non-empty",
            value: 0.0,
        });
    }
    if !(star_mass_msun.is_finite() && star_mass_msun > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "star_mass_msun",
            constraint: "finite and > 0",
            value: star_mass_msun,
        });
    }
    let mut sorted: Vec<&Planet> = planets.iter().collect();
    sorted.sort_by(|a, b| {
        a.a_au
            .partial_cmp(&b.a_au)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    for p in &sorted {
        if !(p.a_au.is_finite() && p.a_au > 0.0 && p.mass_mearth.is_finite() && p.mass_mearth > 0.0)
        {
            return Err(CoreError::OutOfRange {
                quantity: "planet orbit/mass",
                constraint: "finite and > 0",
                value: p.a_au,
            });
        }
    }
    let mut pairs = Vec::new();
    let mut all_stable = true;
    for w in sorted.windows(2) {
        let (p1, p2) = (w[0], w[1]);
        let r_h = mutual_hill_radius_au(
            p1.a_au,
            p1.mass_mearth,
            p2.a_au,
            p2.mass_mearth,
            star_mass_msun,
        );
        let sep = (p2.a_au - p1.a_au) / r_h;
        let stable = sep > HILL_CRITICAL_SEPARATION;
        all_stable = all_stable && stable;
        pairs.push(HillPair {
            i: p1.id as usize,
            j: p2.id as usize,
            separation_in_mutual_hill: sep,
            stable,
        });
    }
    Ok(StabilityReport { pairs, all_stable })
}
