# COSMOGENESIS — Validation Matrix

**Audit date:** 2026-12-16. “Pass” means regression/analytic test passed for its stated test case; it is not universal physical validation. Detailed historical evidence is in `docs/VALIDATION.md`, `docs/DOMAIN_AND_RESOLUTION_AUDIT.md`, `docs/MILESTONE_1_VALIDATION.md`, and current source.

| Layer | Current tests/evidence | Status | Missing acceptance work |
|---|---|---|---|
| FLRW and units | `cosmology` release suite: 25 unit + 11 FLRW + 6 thermal tests; exact EdS/de Sitter/matter-radiation checks and Planck reference bands | VERIFIED for bounded cases | Pinned CAMB 2.0.5 and CLASS v3.4.5 H(z), radial χ(z), and growth comparisons at 8 redshifts are archived under `reports/reference/eh98_camb/`: CAMB max |H residual| 2.92e-12, max |χ residual| 6.55e-10 (z>0), max |D residual| 0.08552%; CLASS/CAMB max |H| 1.17e-8 and |χ| 5.36e-7. One-config sampled results with no threshold; higher-precision convergence and curved transverse-distance checks remain. |
| EH98 and IC | IC release suite: 6 unit + 8 reproducibility tests; transfer limits, normalization, deterministic phases and guards; CAMB 2.0.5 comparison report at `reports/reference/eh98_camb/` | VERIFIED for declared 1LPT/EH98 software path; comparison remains INCONCLUSIVE as an acceptance decision | Nested 32/257/1,025/4,097/16,385-point EH98/CAMB grids and CLASS v3.4.5 comparisons are archived; at 16,385 points max sampled |P_CLASS/P_CAMB−1|=0.13905% and |P_EH98/P_CLASS−1|=3.8627%. Finite-grid values only, no acceptance threshold. Higher precision convergence, broader redshift coverage, curved transverse distances, and a scientifically justified residual budget remain open; 1LPT vs 2LPT and species-relative transfer also remain open.
| Gravity | Release suite: 13 gravity unit + 6 comoving/Ewald + 7 isolated + 3 scalable tests; one throughput test ignored | VERIFIED for covered reference cases | Force-error histograms vs direct/independent reference over separation/resolution; time-step, softening, box-size convergence; scale benchmarks with accuracy constraint. |
| Engine/checkpoint | Release suite: 14 unit + 11 workflow + 5 reference + 8 control tests | VERIFIED for listed deterministic contracts | Full workspace CI and longer cosmological diagnostics across resolution. |
| FoF/lineage | 19 structure unit + 11 FoF + 9 merger-tree tests | VERIFIED for supported catalogs | Catalog-cadence sensitivity, external halo-finder comparison, phase-matched cross-resolution `P_cross` and r(k) acceptance. |
| Path A | 10 universe unit + 9 multi-rate tests; checked-in 7-catalog executable run outputs 40 states | VERIFIED for sampled central SAM workflow | Complete M1 acceptance matrix, independent held-out galaxy observables, sparse-cadence/model parameter sensitivity. |
| Hydrodynamics | No gas solver; Hydro operator is a no-op extension point. Exact ideal-gas Sod reference generator added at `scripts/hydro_sod_exact.py`; analytic self-check passes; 1001-point primitive CSV and N=128 quadrature cell-average fixture (`reports/reference/hydro/`) also cross-checked with optional SciPy adaptive quadrature to 1.332e-15 absolute. | NOT IMPLEMENTED | Solver still absent. Before production: compare a numerical solver against Sod, Sedov–Taylor, Kelvin–Helmholtz, Gresho vortex, cosmological expansion, gravity collapse/Evrard; conservation and resolution convergence with reference tolerances. |
| Cooling/chemistry/radiation | No coupled gas state path identified | NOT IMPLEMENTED | Unit rates, thermochemical integration, equilibrium limits, energy/element conservation, radiation transport tests. |
| Stars/feedback/galaxies | Model components exist; no verified gas-fed causal pipeline | INCONCLUSIVE | Mass/metal/energy budgets, parameter sensitivity, calibration/held-out observables, host-traceability. |
| Planet/geology | Local model modules exist, full upstream causal chain not established | INCONCLUSIVE | Known analytic/reference cases, sensitivity/convergence, host input provenance. |
| Observations | exports exist; full survey likelihood not demonstrated | NOT IMPLEMENTED | Frozen dataset, selection/covariance/systematics, forward model, held-out statistic and uncertainty analysis. |

## Priority 1 reference experiment (2026-12-16)

Ran the released Rust `ic-diagnostics` path for `configs/experiments/stage_d/planck32.toml`, then compared the exported 32-point EH98 target `P(k,z=0)` table against linear CAMB 2.0.5. Cosmology and sigma8 were matched; CAMB was configured with zero massive neutrinos and `N_eff=3.046` massless species to mirror the project config. In physical units over k=1.0e-4..2.0 Mpc^-1, max absolute residual was 3.5228%, mean absolute residual 1.2935%, RMS 1.4852%. This is a measured one-config fit comparison with no acceptance threshold; scientific acceptance is INCONCLUSIVE. Reproduction script, pinned optional package, CSV, diagnostics JSON and metadata are under `scripts/compare_eh98_camb.py`, `scripts/reference-requirements.txt`, and `reports/reference/eh98_camb/`. Re-running produced byte-identical CSV/metadata. Nested 32/257/1,025/4,097/16,385-point EH98/CAMB/CLASS v3.4.5 log-k comparisons are measured; eight-redshift H(z), radial χ(z), and growth tables are archived. Precision convergence beyond tested settings, denser redshift coverage, curved transverse-distance checks, and tolerance rationale remain open.

## Current test run recorded for this audit

On 2026-12-16, the following release commands completed successfully:

- `cargo test --release -p cosmogenesis-cosmology -p cosmogenesis-initial-conditions -p cosmogenesis-gravity -p cosmogenesis-engine` — 123 passed, 1 ignored throughput benchmark.
- `cargo test -p cosmogenesis-structure --release` — 39 passed.
- `cargo test -p cosmogenesis-universe --release` — 19 passed.
- `cargo test -p cosmogenesis-viewer --release --test ui_consistency` — 19 passed.
- `cargo run --release -p cosmogenesis-universe --example build_particle_history -- runs/stage_d/planck16 /tmp/cosmogenesis-path-a-audit` — successful, fixture output reported 7 catalogs / 40 halo states / 17 links / 3 events / 40 Path A states.

Totals: **200 tests passed, 1 ignored**, across these selected packages/targets, plus the explicit example run. This is not a full `cargo test --workspace`, not a fresh Clippy/format run, and not a validation of every physical feature. A full `CARGO_BUILD_JOBS=2 cargo test --workspace --locked` process was later started and remains running while linking large test targets; it has not yet produced a pass/fail result. Rustfmt is not installed in this environment.

## Acceptance templates

For each new numerical method record: input/config digest, units, reference source/version, expected order/conserved quantities, absolute and relative residual metric, tolerance rationale, resolution series, seed/phase, machine/CPU threads, wall time, peak RSS, and output digest. No tolerances may be relaxed solely to make the code pass.
