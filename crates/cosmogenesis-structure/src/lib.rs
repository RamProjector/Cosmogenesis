//! Deterministic cosmological structure detection and clustering analysis for
//! COSMOGENESIS (Phase 4 — Slices 4C & 4D: FoF halos & isotropic 3D `P(k)`).
//!
//! Identifies collapsed numerical structures solely from actual particle
//! snapshots — zero halos are ever invented or extrapolated:
//!
//! - **Friends-of-Friends (FoF; Davis et al. 1985):** linked-cell spatial
//!   hashing (14-cell periodic half-shell, sparse `BTreeMap` in isolated mode)
//!   combined with a deterministic smallest-ID-root disjoint-set union.
//! - **Periodic unwrapping:** anchor-relative minimum-image fast path with a
//!   deterministic BFS spanning-tree fallback along FoF links for large or
//!   boundary-straddling groups, plus `wraps_box` percolation flagging.
//! - **Group summary metrics:** total mass `M`, unwrapped COM (re-wrapped into
//!   `[0, L)³`), bulk peculiar velocity, 3D & 1D peculiar velocity dispersions,
//!   half-mass & max radii, and a spherical-overdensity virial-radius **proxy**
//!   `R_{Δc} = (3 M / (4 π Δ_c ρ_crit(a)))^{1/3}` (clearly distinct from a
//!   re-centered SO mass integration).
//! - **Gravitational binding check (`K + U < 0`):** internal kinetic energy
//!   includes the local physical Hubble flow `u_phys = (v_pec - v_cm) + H(a) r_phys`
//!   in comoving runs, paired with exact isolated Plummer-softened pairwise
//!   self-potential `U` (bounded by `FofParams::binding_exact_limit`).
//! - **Reproducible catalogs:** sorted strictly by `(mass desc, count desc,
//!   min_particle_id asc)` and sealed with canonical compact-JSON SHA-256
//!   ([`HaloCatalogV1`]).

#![forbid(unsafe_code)]

pub mod catalog;
pub mod clustering;
pub mod errors;
pub mod fof;
pub mod lineage;
pub mod merger_tree;
pub mod resolution;
pub mod variance;

pub use catalog::{
    DEFAULT_BINDING_EXACT_LIMIT, DEFAULT_FOF_LINKING_LENGTH_B, DEFAULT_FOF_MIN_PARTICLES,
    DEFAULT_VIRIAL_OVERDENSITY, FofParams, HALO_CATALOG_FORMAT_VERSION, HaloCatalogPayloadV1,
    HaloCatalogV1, HaloRecord, load_halo_catalog,
};
pub use clustering::{
    BinSpacing, CROSS_POWER_FORMAT_VERSION, CrossPowerBin, CrossPowerPayloadV1,
    CrossPowerSpectrumV1, MAX_PK_GRID_N, MIN_PK_GRID_N, POWER_SPECTRUM_FORMAT_VERSION,
    PowerSpectrumBin, PowerSpectrumParams, PowerSpectrumPayloadV1, PowerSpectrumV1,
    compute_cross_power_spectrum, compute_cross_power_spectrum_payload, compute_power_spectrum,
    compute_power_spectrum_payload, load_cross_power_spectrum, load_power_spectrum,
};
pub use errors::StructureError;
pub use fof::{find_halos_in_payload, find_halos_in_snapshot};
pub use lineage::{
    CatalogProvenance, HALO_LINEAGE_FORMAT_VERSION, HaloLineageV1, LineageEvent, LineageEventKind,
    LineageRecord, OverlapLink, SnapshotHaloRef,
};
pub use merger_tree::{
    MergerTree, MergerTreeConfig, TreeNode, generate_merger_tree, growth_factor, omega_of_z,
};
pub use variance::{BbksParams, BbksVariance, MassVariance, PowerLawVariance, TabulatedVariance};
