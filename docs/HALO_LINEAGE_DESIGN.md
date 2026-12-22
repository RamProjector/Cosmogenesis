# Halo lineage design decision (Milestone 1)

**Status:** selected and implemented in `crates/cosmogenesis-structure/src/lineage.rs` (local change `c4dfeb2`); the intended behavior and focused regression evidence are recorded below and in `MILESTONE_1_VALIDATION.md`. The full Milestone 1 acceptance gate remains open; do not read this as completion.

## Requirements grounded in current code

FoF already emits actual memberships: `HaloRecord.member_ids: Option<Vec<ParticleId>>`, sorted, enabled by default in `FofParams`. Each halo catalog is a single-snapshot product with deterministic per-catalog IDs; these IDs are not lineage identities. Particle IDs are stored in snapshots. The surveyed Stage D snapshots retain the same unique ID set across z=5, 2 and 0. Therefore no new particle-identity scheme or crate is warranted.

## Candidate comparison (three approaches)

1. **All-pairs halo comparison:** evaluate overlap for every halo pair at adjacent snapshots. Simple but costs O(H_prev × H_next) pair visits before membership work. Rejected as unnecessary.
2. **Particle-to-halo inverted index + shared-membership overlap:** build `ParticleId → previous halo` and `ParticleId → next halo` indexes (or stream each membership once), accumulate only observed shared pairs, then score candidates. Chosen: directly uses measured member IDs, sparse with respect to shared memberships, deterministic after sorting keys.
3. **Most-massive-particle / binding-ranked descendant heuristic:** potentially useful where bound-particle ranking is available, but current FoF records have no ranked binding list. Rejected as unsupported by available input.

## Matching semantics

For each actual shared-particle pair A→B, record `N_shared`, directional fractions `N_shared/N_A` and `N_shared/N_B`, and merit `N_shared²/(N_A·N_B)`. The merit is a candidate-ranking signal, not a probability or physical binding claim. Preserve all qualifying candidate edges rather than collapsing the graph to a single best match. Use deterministic tie-breaks (IDs) and expose close/conflicting candidates as uncertain. Directionality distinguishes a main continuation/descendant candidate from secondary contributions but does not erase merger or split edges.

Represent snapshot halo records, persistent lineage IDs, progenitor/descendant links, and merger/fragmentation/uncertainty events as separate concepts. A many-to-one edge set is a merger relationship; a one-to-many edge set is a split/fragmentation relationship in the detected FoF partition, not proof of physical halo destruction or galaxy merging. Below-threshold absence and later reappearance must remain gaps/uncertain associations, not silent history deletion.

## Determinism and validation requirements

- Reject duplicate particle IDs within a snapshot; represent absent membership/IDs as unavailable rather than fabricating them.
- Empty catalogs are valid and produce explicit no-detection transitions.
- Reject non-finite/non-positive halo mass from lineage physical state; do not use invalid mass to create or evolve a galaxy.
- Sort snapshots by validated time/step, member IDs, pair keys and output links; lineage allocation must not depend on hash-map iteration.
- Persist catalog identity (snapshot/checksum + catalog record identity), lineage, edges, match scores and event classification in a versioned storage record. Preserve input snapshots and old checkpoint readability.
- Required tests: stable halo, mass growth, two progenitors/one descendant, undetectable halo, split, ambiguous overlap, duplicate IDs, missing IDs, empty snapshot, invalid mass, save/reload.

## Integration boundary

Implement lineage in the existing `cosmogenesis-structure` domain and persist it through existing storage conventions; do not create a crate, database, or replacement object registry. The current observation export is the narrow viewer boundary. Path A galaxy evolution must consume only valid particle-derived halo states, remain labelled separately from the existing EPS Path B, and use explicit approximation provenance for central positions. This document does not claim these changes have yet been implemented.


## Prerequisite verification against checked-in catalogs and source

- The seven catalog files `halos_z{0,0.5,1,2,5,10,20}_b02_min10.json` all have identical `FofParams`: `b=0.2`, `min_particles=10`, `min_mass_kg=0`, `virial_overdensity=200`, `softening_m=9.642742442160523e21`, `bound_only=false`, `include_member_ids=true`, `binding_exact_limit=4096`. They share periodic comoving frame and 100 Mpc box. Their snapshot payload hashes differ, as expected for different snapshot states. These seven are compatible for matching; other `min20/32/50` and `b=0.5` catalogs are intentionally incompatible and must be analyzed separately.
- Exact retained halo counts at z=(20,10,5,2,1,0.5,0): 0,0,0,0,5,12,23. For every extant halo at z=1,0.5,0, mass, COM, bulk peculiar velocity and full member IDs are populated (5/5, 12/12, 23/23). The earlier four epochs have no halos, so halo properties there are not zero-valued measurements; they are unavailable because the detection catalog is empty.
- Identity source trace: `zeldovich3d.rs` assigns `ParticleId::new(idx)` alongside each generated position/momentum/mass/kind. Engine restore passes IDs and arrays together into `ComovingState`; snapshot generation extracts the state with `to_si()` and places its corresponding `si.ids` beside positions, canonical momenta, masses and kinds in `ParticleSetV1`; `save_snapshot` writes the versioned/hash-verified envelope and `load_snapshot` revalidates it. FoF creates `ActiveParticle { id, mass, position, peculiar_velocity }`, sorts complete records by ID, links indices, then emits `member_ids` from each group. Thus reordering cannot separate an ID from its state in this route. ParticleId's numerical value is not rewritten by integration. This proves source-level continuity for this implemented route. Snapshot/gravity state validation requires ParticleIds to be strictly increasing in persisted arrays, so arbitrary particle-array permutations are rejected by the data contract rather than accepted as alternate snapshot encodings. Internal FoF processing sorts complete particle records by ID before group linking; membership-index and lineage output ordering is deterministic. Existing engine resume tests compare bit-identical snapshots; a new explicit assertion checks ParticleId equality across checkpoint save/load/resume.
- Motion sampling: catalog records supply center-of-mass positions and bulk peculiar velocities at the three nonempty sampled states. Those are actual measured FoF aggregate states. The catalogs do not establish a physical trajectory at unsampled times. Viewer interpolation, if used, is presentation-only and must be labelled as such. `center_of_mass_m` is comoving for the periodic catalogs; `bulk_peculiar_velocity_m_s` is physical peculiar velocity, not `dx_comoving/dt` and not total Hubble-flow velocity. Radius proxy is proper and remains a proxy.
