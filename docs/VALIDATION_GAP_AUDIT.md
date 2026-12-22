# Validation Gap Audit — Phase 0 Ground Truth

**Date:** 2026-12-19 · **Repo:** `55a776b`.
**Suite executed:** `cargo test --workspace` (release env paths per workspace convention) → **319 passed / 0 failed / 1 ignored** (run twice: 387 s and 333 s; identical counts). This is the authoritative test count; every earlier figure (122, 135, 148, 290) is stale.

## 1. Test inventory (executed + read)

- Unit tests in-crate: core 20, cosmology 25, engine 14, gravity 13, initial-conditions 6, matter 8, storage 12, structure 6, viewer 2.
- Integration: 27 files under `tests/` in 14 directories, wired via `[[test]] path="../../tests/…"` entries in `crates/{cli,cosmology,engine}/Cargo.toml`.
- Release benchmark `throughput.rs` = the 1 ignored test.
- Reference suite `tests/validation/reference_suite.rs`: val1 Kepler 2nd-order envelope, val2 reference-problem class contracts, val3 long-duration bounded energy, val4 cross-run repro digest, val5 checkpoint/event integrity.
- Stage D science suite `tests/science/`: s1 mass provenance, s2 halo thresholds 10/20/32/50, s3 linear-growth raw bands, s4 diagnostics, s5 controls (zero/low-amp), s6 repro, s7 IC field diagnostics, s8 artifact hygiene, s9 cross-resolution mode-keyed phases.

## 2. Directive §15 requirement → status matrix

| §15 item | Status | Evidence / gap |
| --- | --- | --- |
| 15.1 high-res convergence | INCONCLUSIVE | 16³↔32³ halo-mass convergence UNRESOLVED (VALIDATION.md); only P(k) raw-band growth SUPPORTING |
| 15.2 cross-power P_cross + r(k) | NOT IMPLEMENTED | `clustering.rs` has no cross-power; s3 = SUPPORTING only |
| 15.3 multi-box-size comparison | NOT IMPLEMENTED | single L=100 Mpc family tested |
| 15.4 halo-mass conservation / shrink-sphere centering | PARTIAL | FoF mass sealed; no centering-convergence test |
| 15.5 cross-run deterministic | VERIFIED | val4, s6 repro_a/b |
| 15.6 halo catalog reproducibility | VERIFIED | sealed SHA-256 catalogs, deterministic FoF |
| 15.7 alternative gravity-source comparison | NOT IMPLEMENTED | single PM recipe family (CIC/TSC variants internally compared only) |
| 15.8 phase-matched convergence runs | PARTIAL | s9 mode-keyed phases exist (8³↔16³); no 16³↔32³ phase-matched convergence run |
| 15.9 timestep refinement | PARTIAL | val1 Kepler 2nd order; no cosmological Δln_a refinement sweep |
| 15.10 Python/Julia independent comparison | NOT IMPLEMENTED | |
| 15.11 HDF5 scientific artifacts | NOT USED | JSON/CSV only (documented choice) |
| 15.12 full regeneration workflow | PARTIAL | scripts (`run_resolution_batch.sh`, `scripts/generate_accuracy_report.py`) regenerate evidence; not packaged as one documented workflow |
| 15.13 multi-resolution nested zoom | NOT IMPLEMENTED | |
| 15.14 exact-solution convergence | VERIFIED | val1 (Kepler), g-series gravity tests |
| 15.15 KDK symplecticity/reversibility | VERIFIED | fixed-dt KDK symplectic; `g13` reversible adaptive ≤1e-10 |

## 3. Doc-vs-source discrepancies (executed diff)

| Doc claim | Reality | Where |
| --- | --- | --- |
| "122 active tests" / "148 passed" | 319 passed | `docs/VALIDATION.md:391`, `:411` |
| Headers "Phase 4 complete (8 crates)" | 16 crates exist | `ARCHITECTURE.md`, `EQUATIONS.md`, `NUMERICAL_METHODS.md`, `PHYSICS.md` |
| ROADMAP "Phases 8–11 planned" | stars/galaxies/planetary/geology crates exist with tests; ROADMAP status line stale | `docs/ROADMAP.md` |
| `docs/RESEARCH_IMPROVEMENTS.md` referenced | file absent | `ROADMAP.md` reference |
| README "engine-web/ at the repository root" | at workspace root, untracked | `git ls-files` |
| bench "stage_a N=64" | N=512 | `benches/throughput.rs:62` |
| 8 × `planck16_*_time.txt` named as timing evidence | 0-byte files | `reports/science/` (executed `find -size 0`) |
| §16 required docs missing | `INITIAL_CONDITIONS.md`, `MULTISCALE_SIMULATION.md`, `DOMAIN_AND_BOUNDARIES.md`, `HYDRODYNAMICS.md`, `OBJECT_PROVENANCE.md`, `PERFORMANCE_ARCHITECTURE.md`, `reports/performance/BASELINE.md`, `DEVELOPMENT_LOG.md` absent | `docs/` listing (10 files present) |

## 4. Evidence-strength labels (three-state discipline, §0.4)

- **VERIFIED (executable):** deterministic repro (val4/s6), 0-ULP resume, Kepler 2nd order, Hermitian GRF residual 0, IC realized/target variance 1.013, mode-keyed phases 2044/2044, linear-growth raw ratios within 2%/1% bands, zero-control floor <1e-8 raw.
- **SUPPORTING only:** linear P ∝ D(a)² (single resolution, discrete-lattice floor ≤0.4%/bin), ε-sensitivity (±2%/±25%), min-particle threshold matrix.
- **NOT IMPLEMENTED:** cross-power r(k), 2LPT, w(a), A_s, subhalos, cross-snapshot halo tracking, zoom, hydro, HDF5, external-code comparison.

## 5. Test-regression rules for later phases (standing)

1. Never weaken assertions to pass; if science changes, the tests change in the same commit with justification.
2. `cargo test/check/clippy` standalone runs are the gate; do not re-run redundant validation suites.
3. Each new capability lands with: unit tests + one science-test variant + committed non-empty evidence under `runs/` + README/VALIDATION number updates + DESIGN doc diff.
4. Empty evidence files may not be added; existing 0-byte files are quarantine-listed (P7) until replaced or removed in a non-destructive cleanup pass.
