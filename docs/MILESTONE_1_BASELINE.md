# Milestone 1 baseline — historical pre-implementation source trace

> **Historical snapshot, not current status.** This document records the source state before the M1 lineage and Path A changes and intentionally says those features were absent at that time. Current source contains `cosmogenesis-structure/src/lineage.rs` and `cosmogenesis-universe/src/path_a.rs`; see `UNIVERSE_PHYSICS_CAPABILITY_MATRIX.md`, `MILESTONE_1_REPORT.md`, and `MILESTONE_1_CONTINUATION.md` for current evidence.

**Baseline:** local workspace commit `f1f79b3`; this report is based on source inspection and the checked-in `runs/stage_d/planck16` artifacts. This is a code-path baseline, not a claim that Milestone 1 is complete.

## Execution path

```text
EH98 transfer function + σ8 normalization + deterministic mode-keyed phases
  → first-order Zel'dovich displacement (initial-conditions crate)
  → Engine Simulation / gravity solver / KDK integration
  → SnapshotPayloadV1 (particle IDs, masses, positions, velocities, state/time)
  → FoF catalog (structure; HaloRecord with optional full member_ids)
  → universe observation_export (fresh snapshot + FoF + optional serialized subgrid states)
  → ObservationExportV1 / ObjectRecord[]
  → viewer app export → Scene::sync → render, pick, inspect
```

Separately, the current universe coupling pathway is:

```text
HaloStructureOperator (Monte Carlo EPS tree) → HaloDelta
  → GalaxyOperator / existing semi-analytic evolve_galaxy
  → star-formation events → sampled planetary systems
```

The second path is model/statistical, not a particle-derived halo-history path. The current code must not conflate it with the first.

## Verified implementation details

- **Particle state and identity:** `SnapshotPayloadV1` stores particle IDs together with masses, positions, velocities and kinds (`crates/cosmogenesis-storage/src/snapshot.rs`). Atomic snapshot I/O is implemented in `storage/src/io.rs`; snapshot JSON is parsed and verified against its envelope/hash. In the surveyed Planck16 snapshots, IDs are unique `0..4095` and shared by z=5, 2 and 0. That artifact observation is not yet a general lineage/checkpoint regression test.
- **Time and coordinates:** snapshot state explicitly carries scale factor, cosmic time, coordinate frame and velocity convention. The surveyed data say `comoving_periodic`, `canonical_comoving`; box size is 100 Mpc. FoF halo COM is documented as wrapped comoving meters in periodic mode. Its bulk velocity is physical peculiar velocity, converted from canonical `p=a v_pec` when applicable.
- **FoF:** `structure::HaloRecord` contains deterministic per-catalog `HaloId`, mass-weighted COM, mass-weighted peculiar velocity, particle count, mass, radius measures/proxies, binding/energy fields and optional sorted `member_ids`. `FofParams::include_member_ids` defaults true. Catalog format is checksummed and versioned, but a per-catalog halo ID is not a cross-snapshot identity.
- **Galaxy model:** `cosmogenesis-galaxies::evolve::evolve_galaxy` accepts a model `Galaxy`, `HostHalo`, timestep, baryon accretion, enrichment model and parameters. It evolves reservoirs and derived SAM quantities. `HostHalo` carries mass, redshift and virial radius, not particle-derived spatial history. Existing `universe::operators` supplies `HaloDelta` mass and redshift from the EPS structure operator. Thus the connected galaxy model is currently the statistical Path B.
- **Observation and viewer:** `universe::observation::observation_export` computes FoF afresh from a snapshot and emits `ObjectRecord`s. FoF objects are directly calculated/derived aggregates; EPS hosts and SAM galaxies are model-derived and currently unplaced, with labels explicitly noting the lack of a spatial anchor. The viewer consumes the export and `Scene::sync` replaces current records; missing halos disappear from the current scene. Existing records use category plus ID for selection, but no historical trajectory store is connected.
- **Event history:** universe emissions are drained into the engine event log with timestamps, model/trigger context and resolved causal citations. This is causal event history, not a particle-overlap halo lineage or full spatial-state history.
- **Hydrodynamics:** the documented operator is a no-op; baryonic galaxy outputs remain semi-analytic/approximate. No resolved gas input is available here.

## Missing integrations for this milestone

1. No cross-snapshot particle-overlap lineage is connected to FoF catalogs; current per-snapshot IDs are not persistent lineage IDs.
2. The current SAM receives EPS-derived host growth, not a validated particle-derived halo-delta stream.
3. Current SAM galaxy records are unplaced. No central-galaxy halo-tracking position/velocity history is persisted.
4. Observation exports and viewer scenes are per-current-snapshot; there is no stored trajectory/lineage inspection flow.
5. Snapshot persistence exists, but a versioned lineage/galaxy-history record and round-trip migration contract do not yet exist.

## Scientific and validation limits

- FoF COM is a mass-weighted center of mass, not a calculated potential minimum. Virial radius in the FoF record is a spherical-overdensity proxy, not a re-centered SO measurement.
- EPS merger trees are Monte Carlo statistical models; they are not recovered particle histories.
- No supported subhalo/satellite trajectory engine is established by this trace. Do not fabricate satellites or orbital paths.
- Galaxy records must remain outside the N-body force mass inventory unless a separately justified mass partition/coupling is introduced; current M1 intent is modeled records tracked from host structures.
- `docs/VALIDATION.md` and the referenced `tests/science/stage_d_s3_bands.rs` are not present in this checkout. `docs/VALIDATION_GAP_AUDIT.md` and `docs/SCIENCE_ARCHITECTURE_AUDIT.md` identify Stage D s3 as raw-band linear-growth evidence only, with cross-power `P_cross`/`r(k)` absent. The checked-in gap audit explicitly treats that evidence as SUPPORTING, not a completed cross-power test. The missing cross-power measurement is independent of particle membership and is not a prerequisite to matching real FoF member IDs; keep it in roadmap milestone 2 rather than expanding M1.

## Relevant implementation locations

- Initial conditions: `crates/cosmogenesis-initial-conditions/`
- Evolution and snapshots: `crates/cosmogenesis-engine/`, `crates/cosmogenesis-storage/src/{snapshot.rs,io.rs}`
- FoF/catalog: `crates/cosmogenesis-structure/src/{fof.rs,catalog.rs}`
- EPS/SAM coupling: `crates/cosmogenesis-universe/src/operators.rs`, `crates/cosmogenesis-galaxies/src/{evolve.rs,halo.rs}`
- Observation export and viewer: `crates/cosmogenesis-universe/src/observation.rs`, `crates/cosmogenesis-viewer/src/{app.rs,scene.rs}`
- Data survey: `runs/stage_d/planck16/`
