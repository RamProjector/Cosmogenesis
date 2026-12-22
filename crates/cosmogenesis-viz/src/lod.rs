//! Observation levels (CORE_REQUIREMENTS §4) and screen-error LOD helpers.
//!
//! The eight contract levels are selected from the physical span the viewport
//! covers at the focus distance (`2·d·tan(fov/2)`), with hard monotone bands so
//! level selection is deterministic and never oscillates with distance (`v6`).
//! Object binding (SpaceEngine-style) may refine the choice in Phase 10.

/// The eight inspection levels of CORE_REQUIREMENTS §4, coarsest to finest
/// scale band. Variants match the contract wording.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ObservationLevel {
    /// The universe as a whole.
    Universe,
    /// Large-scale cosmic structures (filaments, voids).
    CosmicWeb,
    /// Galaxy clusters.
    GalaxyCluster,
    /// Individual galaxies.
    Galaxy,
    /// Stellar systems (multiple stars, stellar neighbourhoods).
    StellarSystem,
    /// Planetary systems (orbits, belts).
    PlanetarySystem,
    /// Individual stars.
    Star,
    /// Individual planets.
    Planet,
}

/// Upper viewport-span bound (metres) for the finest level (`Planet`).
pub const PLANET_SPAN_MAX_M: f64 = 1.0e8;
/// Bound between [`ObservationLevel::Planet`] and [`ObservationLevel::Star`].
pub const STAR_SPAN_MAX_M: f64 = 1.0e11;
/// Bound between [`ObservationLevel::Star`] and [`ObservationLevel::PlanetarySystem`].
pub const PLANETARY_SYSTEM_SPAN_MAX_M: f64 = 1.0e14;
/// Bound between [`ObservationLevel::PlanetarySystem`] and [`ObservationLevel::StellarSystem`].
pub const STELLAR_SYSTEM_SPAN_MAX_M: f64 = 1.0e18;
/// Bound between [`ObservationLevel::StellarSystem`] and [`ObservationLevel::Galaxy`].
pub const GALAXY_SPAN_MAX_M: f64 = 1.0e22;
/// Bound between [`ObservationLevel::Galaxy`] and [`ObservationLevel::GalaxyCluster`].
pub const GALAXY_CLUSTER_SPAN_MAX_M: f64 = 1.0e24;
/// Bound between [`ObservationLevel::GalaxyCluster`] and [`ObservationLevel::CosmicWeb`].
pub const COSMIC_WEB_SPAN_MAX_M: f64 = 1.0e26;

/// Level for a physical viewport span in metres (monotone in `span_m`).
#[must_use]
pub fn level_for_span(span_m: f64) -> ObservationLevel {
    if span_m < PLANET_SPAN_MAX_M {
        ObservationLevel::Planet
    } else if span_m < STAR_SPAN_MAX_M {
        ObservationLevel::Star
    } else if span_m < PLANETARY_SYSTEM_SPAN_MAX_M {
        ObservationLevel::PlanetarySystem
    } else if span_m < STELLAR_SYSTEM_SPAN_MAX_M {
        ObservationLevel::StellarSystem
    } else if span_m < GALAXY_SPAN_MAX_M {
        ObservationLevel::Galaxy
    } else if span_m < GALAXY_CLUSTER_SPAN_MAX_M {
        ObservationLevel::GalaxyCluster
    } else if span_m < COSMIC_WEB_SPAN_MAX_M {
        ObservationLevel::CosmicWeb
    } else {
        ObservationLevel::Universe
    }
}

/// Level for a camera at `distance_m` from the focus with vertical FOV
/// `fov_y_rad` (viewport span `2·d·tan(fov/2)`).
#[must_use]
pub fn level_for_view(distance_m: f64, fov_y_rad: f64) -> ObservationLevel {
    let span = 2.0 * distance_m * (0.5 * fov_y_rad).tan();
    level_for_span(span)
}

/// Projected screen-space error of a node of `node_size_m` seen from
/// `distance_m`, in pixels (Phase 10 LOD traversal consumes this; monotone in
/// `node_size_m` and antitone in `distance_m`).
#[must_use]
pub fn screen_error_px(
    node_size_m: f64,
    distance_m: f64,
    fov_y_rad: f64,
    viewport_height_px: f64,
) -> f64 {
    if distance_m <= 0.0 || node_size_m <= 0.0 {
        return 0.0;
    }
    let pixels_per_radian = 0.5 * viewport_height_px / (0.5 * fov_y_rad).tan();
    node_size_m / distance_m * pixels_per_radian
}
