# Phase 0 Ground-Truth Audit Report — COSMOGENESIS

**Date:** 2026-12-19 · **Repo state at audit:** `55a776b` (main, clean) · **Scope:** Phase 0 only (§21) — no simulation behavior modified.

Companion documents: `SCIENCE_ARCHITECTURE_AUDIT.md`, `SCIENCE_DEPENDENCY_GRAPH.md`, `DOMAIN_AND_RESOLUTION_AUDIT.md`, `PRESET_AND_INITIALIZATION_AUDIT.md`, `PERFORMANCE_AUDIT.md`, `VALIDATION_GAP_AUDIT.md`. Evidence hierarchy: executed/source (L1–L2) only; prior conversation claims re-verified and several corrected (§ Achievements C6).

## Achievements
- Full workspace mapped: 16 crates / ≈43.7k LOC, entry points, CLI 14-command surface, all 13 configs, 27 integration test files — with file/line citations in the six audit docs.
- Physics data flow traced end-to-end (init → IC → KDK run → solvers → structure → universe coupler → observation/viewer) including units, conventions, and provenance classes.
- Test suite executed twice: **319 passed / 0 failed / 1 ignored**.
- Fresh performance baseline executed (bench + CLI probes + archived logs cross-checked).
- Six audit documents + this report written to `docs/`.

## Validation Summary
- **L1 executed:** `cargo test --workspace` 319/0 (2 runs); `cargo bench --bench throughput` (kepler 1,566,525 steps/s; stage_a N=512 11.2 steps/s; first_cosmology 11.4 steps/s); CLI init/run probes with solver swaps (Ewald 0.10 s/step vs PM 2.2 ms/step at N=512); mass-resolution math cross-checked against `run_resolution_batch.sh` declared masses (6 s.f. match).
- **VERIFIED:** deterministic repro (val4/s6), 0-ULP resume, Kepler 2nd order, GRF Hermitian residual 0, mode-keyed phases 2044/2044, exact periodic wrap.
- **SUPPORTING:** linear growth P∝D(a)² (single resolution), ε-sensitivity ±2%/±25%, min-particle threshold matrix.
- **NOT IMPLEMENTED:** cross-power r(k), 2LPT, w(a), A_s, subhalos, cross-snapshot halo tracking, zoom/AMR, hydrodynamics, HDF5, external-code comparison.

## Scientific Claims (with evidence status)
1. Multi-scale chain is **statistically simulated but disconnected**: galaxies/planets consume Monte-Carlo EPS trees with a power-law variance placeholder (`universe/lib.rs:228-234`), NOT particle-derived FoF histories (F9/F10). Observation export honestly marks them `unplaced()` — preserved capability, but the product claim "same simulated universe" is **not yet supportable**.
2. ICs = EH98 + σ8 + single-order Zel'dovich; A_s/w(a)/2LPT/massive-ν absent.
3. Gravity (direct/Ewald/PM/P³M) + KDK + FoF + P(k) CIC are internally consistent and unit-clean.
4. Doc numbers are stale in 8 recorded places (test counts, crate counts, bench label, engine-web location) — fixes are Phase 1 documentation work.

## Performance
Machine: Xeon 2.60 GHz, 2 vCPU, 1 GiB. Baseline (executed): planck16 init 0.037 s/10.7 MiB; 32-step pppm run 0.95 s/15.8 MiB (0.0206 s/step); planck32 32-step run 6.29 s/27.9 MiB (0.20 s/step); archived full runs 10.7 s (16³) / 83.7 s (32³). Top bottlenecks: B1 Ewald O(N²) silent default (30–45× penalty at N=512), B2 P³M at 32³+ on 2 vCPU, B3 JSON snapshot sizes (9.5 MiB @32³), B4 single-threaded engine. Prior-session throughput pins superseded.

## Known Limitations
- Audit only — no fixes applied; docs contain the gap lists.
- 64³ feasibility unprobed on this hardware (cap 262,144 = `storage/config.rs:28`).
- s3 stays SUPPORTING until cross-power exists; 16³↔32³ halo convergence stays UNRESOLVED.
- 8 empty `reports/science/planck16_*_time.txt` files remain (quarantine-listed; non-destructive rule).

## Artifact Inventory
New (this phase, `cosmogenesis/docs/`): `SCIENCE_ARCHITECTURE_AUDIT.md`, `SCIENCE_DEPENDENCY_GRAPH.md`, `DOMAIN_AND_RESOLUTION_AUDIT.md`, `PRESET_AND_INITIALIZATION_AUDIT.md`, `PERFORMANCE_AUDIT.md`, `VALIDATION_GAP_AUDIT.md`, `PHASE_0_REPORT.md`. Pre-existing evidence untouched (`runs/stage_d/`, `reports/`, tests, configs). Scratch perf snapshots written under `/home/user/engine-web/runs/live/perf_*.json` (outside repo, scratch only).

## Pending Work
Phase 1–10 per §17 (not started). Documentation-number fixes (P6–P9) fold into Phase 1. Deferred Stage D Part IV items (s3 cross-power rework, i18b+w22, embed viewports, report schema 1.3) remain deferred.

## Git Status
Local repo `cosmogenesis/`: audit docs added and committed locally as `docs: phase 0 ground-truth audit` on `main` at `55a776b` parent chain. No source/config/test file modified; no history rewritten; working tree clean after commit (verified). `/home/user/engine-web/` remains outside the repo and untracked.

## Next Recommended Phase
**Phase 1 — Canonical Simulation Configuration and Provenance** (bounded milestone M-A2 first: feed realized IC variance into `MergerTreeConfig`, replacing `PowerLawVariance slope=1.0`), followed by M-A1a cross-snapshot FoF halo histories. Sequence rationale in `SCIENCE_ARCHITECTURE_AUDIT.md` §8.

## Appendices
- Explicit lists (confirmed problems / suspected-needing-tests / capabilities to preserve / incorrect prior assumptions / required architectural changes / top bottlenecks): `SCIENCE_ARCHITECTURE_AUDIT.md` §7.
- Dependency edges and broken edges: `SCIENCE_DEPENDENCY_GRAPH.md` §3.
- Resolution math and dynamic-range verdict: `DOMAIN_AND_RESOLUTION_AUDIT.md` §2/§4.
- Baseline tables and hotspot ranking: `PERFORMANCE_AUDIT.md` §2/§4.
- §15 matrix and doc-vs-source diff table: `VALIDATION_GAP_AUDIT.md` §2/§3.
