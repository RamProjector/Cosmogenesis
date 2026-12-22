# Milestone 1 local change history

**Parent verified commit:** `f1f79b3` (clean before M1 documentation/implementation).
**Implementation commit:** `c4dfeb2` (local incremental implementation; milestone remains in progress).
**Current work:** this log remains scoped to the local workspace, with no remote Git operations. The implementation is not a declaration that the milestone is complete.

## Meaningful changes

- `crates/cosmogenesis-structure/src/lineage.rs`, `lib.rs`: versioned, deterministic, overlap-linked multi-edge halo lineage; strict compatibility checks; snapshot/catalog source provenance; gap/split/merger/uncertain annotations; content digest and atomic save/reload; synthetic and real-catalog regression tests.
- `crates/cosmogenesis-universe/src/path_a.rs`, `observation.rs`, `lib.rs`: particle-derived Path A SAM adapter, sampled central galaxy states, explicit coordinate conversion, source lineage/content digests, persistence, valid host association, current observation export attachment.
- `crates/cosmogenesis-viewer/src/{app.rs,main.rs,server.rs,scene.rs,www/app.html}`: optional persisted Path A input flags, current-snapshot attachment, inspector trajectory sample request and read-only API, safe exact integer galaxy IDs, viewer regressions.
- `crates/cosmogenesis-universe/examples/{milestone1_benchmark.rs,build_particle_history.rs}`: repeatable local benchmark and persisted history builder.
- `crates/cosmogenesis-storage/src/observation.rs`: explicit host-halo-tracking spatial source.
- `crates/cosmogenesis-structure/src/lineage.rs` tests: stable identity, mass growth, merger, split, ambiguous graph, disappearance, invalid/missing data, deterministic results and round trip.
- `crates/cosmogenesis-universe/src/path_a.rs` tests: actual catalog-driven evolution, host/position/velocity semantics, unavailable properties, coordinate handling, output persistence/export.
- `crates/cosmogenesis-viewer/src/app.rs`, `scene.rs`: persisted viewer load, placement/identity, and sampled trajectory data tests.
- `scripts/package_arena.sh`: includes the seven compatible catalog files required by the new unit tests and example.
- `docs/MILESTONE_1_*.md`, `docs/HALO_LINEAGE_DESIGN.md`, `docs/GALAXY_*.md`: verified evidence, implementation decisions, performance and remaining gates.

For the exact current diff, run `git diff f1f79b3 --stat` and `git diff f1f79b3`. The final package will include this changelog; `.git` remains intentionally excluded by the existing package policy.
