# Performance Architecture — P1–P15 Directive Integration

**Date:** 2026-12-19. Maps the Performance Engineering Addendum (P1–P15) onto
the repository's measured state. Evidence sources: `docs/PERFORMANCE_AUDIT.md`
(executed Phase 0 baseline, 2026-12-19), `docs/VALIDATION_GAP_AUDIT.md`, this
file's per-module records. Nothing below is claimed measured unless a number
is cited with its source.

## Status matrix

| Req | Requirement | State | Evidence / gap |
| --- | --- | --- | --- |
| P1 | Complexity + resource documentation per algorithm | PARTIAL | Gravity/PM/P³M complexities documented (`docs/NUMERICAL_METHODS.md` §8); tree variance O(1) lookup + O(256×4096) one-time build documented (`docs/PHYSICS.md` §11); per-algorithm memory-access/parallelization sections still owed |
| P2 | Reproducible benchmark suite + `reports/performance/{BASELINE,SCALING,MEMORY,OPTIMIZATION_HISTORY}.md` | **GATE A DONE (2026-12-19)** | 8 workloads executed (`configs/perf/gate_a_*.toml`, seed 202604): 16³/32³/64³ N-series, 4-point grid study, ewald/pm/pppm solver study, P13 refusal demo; medians + min–max + per-phase tables in `reports/performance/`; machine-readable per-rep JSON in `reports/performance/machine/`. 128³ = estimated then refused (cap + budget), recorded |
| P3 | Algorithmic complexity first; no all-pairs in production | PARTIAL / HAZARD CONFIRMED | PM/P³M available; **Ewald O(N²) is the silent default** for configs without `gravity_solver` (measured 30–45× penalty at N=512) — solver-selection policy is planned M-A5. FoF uses linked cells (not all-pairs). Tree gravity/TreePM/FMM evaluated in M-A5 decision record |
| P4 | Memory architecture + prediction | PARTIAL | Hot fields already SoA (`x/y/z`, `gx/gy/gz` parallel `Vec<f64>`); snapshot JSON 5.5–9.5 MiB @32³ measured. Missing: layout benchmarks, reusable serialization buffers |
| P5 | CPU parallelism + scaling + determinism | NOT STARTED | Engine is single-threaded (no `par_iter` anywhere; Phase 0 grep). Worker pool + thread controls + 1/2/half/all-core scaling matrix are Phase 3 work; determinism policy (documented reduction order + reproducibility mode) required with it |
| P6 | SIMD / kernels after profiling | NOT STARTED | Gate D work; unsafe-SIMD rules apply; f64 stays the science default |
| P7 | Release build profiles | PARTIAL | Release profile used for all baseline numbers; LTO/codegen-units/target-cpu evaluation + benchmarked effects owed in Gate D; portable fallback required |
| P8 | I/O and checkpoint performance | PARTIAL | Atomic writes + SHA-256 + 0-ULP round-trip exist; measured checkpoint sizes known. Missing: chunked/async output, compression study, dedup of unchanged metadata |
| P9 | Multi-scale resource optimization | DEFERRED TO ZOOM PHASE | Bound to Phase 5 (zoom); rules (no uniform expensive calc, explicit refinement criteria, parent-mode preservation) are acceptance criteria there. Visualization LOD ≠ physical refinement (V4 also binds) |
| P10 | Renderer/simulator separation | PARTIAL — SEE RENDERING_ARCHITECTURE.md | Renderer already consumes snapshot/observation exports read-only; the render-state separation work is tracked in the V14 program |
| P11 | Numerical accuracy = performance constraint | ACTIVE | M-A2 set the pattern: wired model validated against an independent reference (6.3e-5) before acceptance; tolerances defined before acceptance; reference paths retained |
| P12 | Gates A–H | GATE TRACKING | Gate A pending (P2); the milestone sequence below orders the rest |
| P13 | Resource-aware scaling + pre-init estimates | **IMPLEMENTED (2026-12-19)** | `storage/src/memory_estimate.rs` (explicit formula + provenance, `MemoryEstimate` per-phase peaks, budget = env or 80 % MemAvailable); enforced in `cosmogenesis init`/`run` (clear error, executed) + Gate A driver (gate recorded). Estimator conservative 1.6–2.6× vs measured VmHWM (`reports/performance/MEMORY.md`); Gate F tightens constants |
| P14 | Continuous per-phase performance validation | ACTIVE | M-A2: tree-variance build 150 ms / lookup 64 ns. Gate A: full per-phase records below + `reports/performance/machine/`. Each later milestone appends to `OPTIMIZATION_HISTORY` |
| P15 | Final performance report | PENDING (end-state) | 18-item checklist; assembled at the optimization program's close |

## Hard gates (P12) — ordering

1. **Gate A — Baseline: DONE (2026-12-19)** — workloads 16³/32³/64³ +
   grid + solver studies executed with per-phase breakdown, medians of 2–3
   reps, VmHWM + P13 estimates, machine/toolchain header →
   `reports/performance/`. 128³ estimated then refused (recorded).
2. **Gate B — Profiling:** dominant hotspots confirmed by measurement (Phase
   0 candidates: Ewald default, P³M short-range, JSON snapshots, single
   thread).
3. **Gate C — Algorithmic:** solver-selection policy (M-A5), halo-linking
   design (M-A1a, complexity documented up front), no new all-pairs paths.
4. **Gate D — Kernels:** SIMD/allocator/build-profile work on measured hot
   functions only, each with scalar-reference comparison + tests (P6 rules).
5. **Gate E — Parallel:** 1/2/half/all-core matrix + determinism policy.
6. **Gate F — Memory:** peak + per-element measured; estimator validated
   against runs.
7. **Gate G — End-to-end:** identical physical parameters and tolerances
   re-run; before/after table.
8. **Gate H — Regression:** benchmark harness kept runnable; regressions
   investigated, never averaged away.

Target policy (P12): after Gate A, explicit per-bottleneck goals; ≥2× on
dominant bottlenecks where profiling shows avoidable inefficiency, otherwise
measured justification (compute/bandwidth/sync/algorithmic/numerical).

## Module performance records (P14, running)

| Module | Measurement | Value | Probe |
| --- | --- | --- | --- |
| Tree variance (M-A2) | table build 256 M × 4096 k | 149.7 ms one-time (release) | `tests/science/variance_model.rs::timing_tree_variance_build_and_lookup` (ignored) |
| Tree variance (M-A2) | S(M) lookup | 64 ns/lookup, O(1) | same |
| Gravity (Phase 0) | N=512 step, Ewald default | 0.0886–0.10 s/step | `docs/PERFORMANCE_AUDIT.md` §2 |
| Gravity (Phase 0) | N=512 step, PM/P³M 32³ grid | 2.2 / 3.3 ms/step | same |
| Pipeline (Phase 0) | planck16 32-step pppm run | 0.0206 s/step marginal + ~0.09 s startup | same |
| Pipeline (Phase 0) | planck32 32-step pppm run | ≈0.20 s/step | same |
| Gate A (2026-12-19) | 16³ pppm64 per-step | 0.0196 s (median of 3) | `machine/gate_a_16.json` |
| Gate A | 32³ pppm64 per-step | 0.1812 s | `machine/gate_a_32.json` |
| Gate A | 64³ pppm64 per-step | 10.358 s (short-range dominated) | `machine/gate_a_64.json` |
| Gate A | 16³ ewald per-step | 5.230 s (315× PM) | `machine/gate_a_16_ewald.json` |
| Gate A | 32³ grid crossover | G=64: 0.181 s vs G=128: 0.195 s | `machine/gate_a_32_grid*.json` |
| Gate A | snapshot IO | 0.004 / 0.032 / 0.300 s at 16³/32³/64³ | `machine/gate_a_{16,32,64}.json` |
| Gate A | init (IC gen + construct) | 0.028 / 0.208 / 10.84 s (superlinear, Finding F) | same |
