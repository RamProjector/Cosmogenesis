//! Semi-analytic galaxy evolution (`cosmogenesis-galaxies`, Phase 7).
//!
//! A deterministic, single-zone semi-analytic model (`ModelKind::SemiAnalytic`)
//! attached to dark-matter halos: baryonic accretion, shock heating / cold
//! flows, radiative cooling, Kennicutt–Schmidt star formation, supernova
//! reheating/ejection, AGN offset of cooling, instantaneous-recycling chemical
//! enrichment (IMF-averaged from `cosmogenesis-stars` yield tables), galaxy
//! mergers with bulge growth, and disk instability.
//!
//! Recipes follow the White & Frenk (1991) / Cole et al. (2000) / Croton et al.
//! (2006) / Guo et al. (2011) lineage with documented parameter defaults; see
//! `docs/NUMERICAL_METHODS.md` §17 for every equation and its provenance, and
//! `docs/LIMITATIONS.md` §10 for the fidelity envelope. Baryon and metal mass
//! budgets close exactly (`hot + cold + stars + ejected = accreted`), pinned by
//! the p7 test suite. Fully deterministic: no RNG anywhere in the evolution
//! core.

#![forbid(unsafe_code)]

pub mod enrichment;
pub mod evolve;
pub mod galaxy;
pub mod halo;
pub mod merger;
pub mod params;

pub use enrichment::EnrichmentModel;
pub use evolve::{GalaxyStepOutcome, evolve_galaxy};
pub use galaxy::Galaxy;
pub use halo::HostHalo;
pub use merger::{MergerOutcome, merge_galaxies};
pub use params::GalaxyParams;
