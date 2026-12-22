# Science Architecture Audit — Phase 0 Ground Truth

**Date:** 2026-12-19 · **Repo:** `55a776b` (main, clean tree at audit start)
**Method:** Every claim below is backed by an executed command or a read file at the cited path/line. Claims from prior conversation were re-verified against the source and are not used as evidence (§0.2 hierarchy: source/executed = L1–L2; conversation = L4). Simulation behavior was **not** modified in this phase.

**Capability labels used** (§0.4): `DEMONSTRATION` · `APPROXIMATE` · `UNVALIDATED` · `SUPPORTING` · `NOT IMPLEMENTED`.

---

## 1. Crates and entry points (executed: `find`, `wc -l`, `sed`, `grep`)

| Crate | files / LOC | Science role |
| --- | --- | --- |
| `cosmogenesis-core` | 7 / 1,870 | Units (`Units`, `Quantity`, `AsSubtype`), constants, identifiers (`ParticleId`, `HaloId`), `Vec3` |
| `cosmogenesis-cosmology` | 9 / 3,998 | FLRW background `H(a)`, growth `D(a)/f(a)`, Peebles recombination, comoving drift/kick quadrature |
| `cosmogenesis-storage` | 7 / 3,599 | TOML config schema v1, `SnapshotEnvelopeV1`, SHA-256, atomic I/O, `RngStateV1` |
| `cosmogenesis-initial-conditions` | 9 / 2,590 | EH98 transfer, σ8 norm, GRF, Zel'dovich 3D, phase-matched RNG |
| `cosmogenesis-gravity` | 12 / 5,128 | Direct/Ewald/PM/P³M solvers, KDK leapfrog, Layzer–Irvine |
| `cosmogenesis-engine` | 13 / 5,348 | `Simulation`, timesteppers, events, diagnostics, checkpoints, `UniverseCoupler` wiring |
| `cosmogenesis-structure` | 8 / 3,344 | FoF halo finder, P(k) CIC estimator, Monte-Carlo EPS merger trees, variance models |
| `cosmogenesis-matter` | 4 / 719 | BBN composition + component budgets |
| `cosmogenesis-stars` | 6 / 1,384 | IMF, parametric tracks, yields, winds |
| `cosmogenesis-galaxies` | 7 / 827 | Single-zone semi-analytic galaxy model |
| `cosmogenesis-geology` | 4 / 499 | Layered 1D interior model |
| `cosmogenesis-planetary` | 6 / 901 | Disk/planetesimal model, atmospheric escape |
| `cosmogenesis-universe` | 3 / 1,842 | `UniverseCoupler`, operators, observation export |
| `cosmogenesis-viewer` | 7 / 2,223 | CPU-raster live viewer + HTTP server |
| `cosmogenesis-viz` | 13 / 3,118 | CPU rasterizer, PNG, procedural assets, benchmarks |
| `cosmogenesis-cli` | 1 / 2,674 | 14-command clap surface (`main.rs:376`) |

Total ≈ 43.7k LOC. All 16 crates are workspace members (`Cargo.toml` `[workspace].members`).

Entry points (executed `grep -n "fn main"`):
- `crates/cosmogenesis-cli/src/main.rs:389` — CLI (14 subcommands: `validate, cosmology, recombination, init, ic-diagnostics, inspect, stats, halos, export, power-spectrum, observation, run, resume, step`).
- `crates/cosmogenesis-viewer/src/main.rs:211` — viewer binary.
- `crates/cosmogenesis-viz/examples/{cpu_benchmark.rs:122, render_demo.rs:136}` — raster examples.

## 2. Layered architecture (what each layer is actually responsible for)

```
L0 core        units/ids/errors                    (no science)
L1 cosmology   background + growth + recombination (no dynamics)
L2 storage     config schema + snapshot envelope   (no science)
L3 init-cond   EH98 + GRF + Zel'dovich 1LPT        (initial state only)
L4 gravity     force laws + KDK integrators        (dynamics)
L5 engine      Simulation orchestration/events     (time loop)
L6 structure   FoF, P(k), EPS trees                (analysis + subgrid input)
L7 subgrid     matter/stars/galaxies/geology/planetary (statistical models)
L8 universe    operator scheduling + observation   (coupling)
L9 viewer/viz  presentation                        (no science)
```

Confirmed: no layer below L8 imports L7/L8; `cosmogenesis-universe` is the only crate importing `galaxies`/`planetary`/`geology` (executed `grep` over `Cargo.toml` deps). Presentation crates (`viewer`, `viz`) import `universe`/`storage` read-only.

## 3. Actual physics data flow (L1 trace, `simulation.rs`, `engine/src/config.rs`)

1. `load_and_validate_config` (`storage/config.rs`) → typed `SimConfig` with physical-unit validation.
2. `generate_initial_conditions` (`initial-conditions/lib.rs:116`) dispatches on `InitialConditionsConfig`:
   - `UniformLatticePerturbed` → `lattice.rs` (class `Demonstration`),
   - `ExplicitParticles` → `explicit.rs`,
   - `GaussianZeldovich3D` → `zeldovich3d.rs` (class `PhysicallyMotivated`): `EisensteinHu98::from_cosmology` (`transfer.rs:209`), full-BAO or no-wiggle `TransferModel`, σ8 normalization, 3D FFT Hermitian Gaussian field via ChaCha20 (`phase_matched_rng` = mode-keyed phases), **first-order Zel'dovich displacement only**.
3. `Simulation::from_config` / `from_snapshot` (`simulation.rs`) → `EngineConfig` (solver = `IsolatedDirect` or `ComovingSolverConfig`).
4. `sim.run(RunTarget, ...)` → `propose_isolated_step`/`propose_comoving_step` → `step_kdk_isolated`/`step_kdk_comoving` (`simulation.rs:667-740`): drift → `solver.evaluate(state)` → kick (leapfrog KDK, symplectic when fixed-dt) → `compute_comoving_diagnostics` (Layzer–Irvine `R = T + Ω_int`).
5. Optional `[universe_evolution]` → `UniverseCoupler::new` (`universe/lib.rs:211`) registers `HaloStructureOperator` (EPS trees) + `GalaxyOperator` + `PlanetaryOperator` + `ObservationOperator`, driven per engine step through `UniverseShared` state.
6. `Simulation::detect_halos` → `find_halos_in_snapshot` (`structure/fof.rs`) → `HaloCatalogV1` (SHA-256 sealed); `export`/`observation` emit `ObservationExportV1` (`universe/observation.rs`).

**Number/units conventions (verified):** engine state in SI (m, kg, s, `h_planck_j_s`); snapshots declare `CoordinateFrame::{ComovingPeriodic, IsolatedCartesian}`, `velocity_convention::{peculiar, canonical_comoving, proper}`, `unit_scale_h` (never silently applied). Comoving lengths labelled `comoving_m`, `box_size_mpc` = box side, `h` in `Mpc/h` ≡ `Mpc/H0` convention (`units.rs`).

## 4. Science-content findings (each: evidence + classification)

| # | Finding | Evidence | Class |
| --- | --- | --- | --- |
| F1 | ICs are single-order Zel'dovich (1LPT). No 2LPT/second-order coupling anywhere. | grep `2lpt\|second.order` → comment-only; `zeldovich3d.rs` displacement loop | `NOT IMPLEMENTED` (2LPT) |
| F2 | Transfer = analytic EH98 (with/without BAO). No CAMB/CLASS Boltzmann import. | `transfer.rs:80-290` | `APPROXIMATE` (analytic transfer is documented; precision limited vs Boltzmann codes) |
| F3 | Primordial normalization via σ8 only. `A_s` absent from `CosmologyParams` (fields: `H0, omega_b, omega_cdm, omega_lambda, omega_k, T_cmb, n_s, sigma_8, N_eff`; neutrinos massless). | `cosmology/params.rs` (read) | `NOT IMPLEMENTED` (`A_s`, massive ν, `w(a)`) |
| F4 | Dark energy is constant `omega_lambda` (w = −1). No `w0/wa` in config schema or solver. | grep `w0\|wa` in `cosmology/` → none | `NOT IMPLEMENTED` |
| F5 | Gravity: isolated direct O(N²) (`IsolatedDirectSolver`), periodic Ewald O(N²)+reciprocal, PM (CIC/TSC; spectral or 4th-order FD gradient), P³M hybrid (TSC-PM + linked-cell short range). KDK leapfrog; exact periodic wrapping (`wrap_periodic_code`, minimum image). | `gravity/{isolated,ewald,pm,pppm,solvers,integrator}.rs` | `CONFIRMED WORKING` |
| F6 | FoF halo finder: linked-cell, deterministic, periodic unwrapping, Hubble-flow-corrected binding check `K+U<0`, virial-radius proxy `R_Δc`, sealed `HaloCatalogV1`. **Per-snapshot only** — no cross-snapshot particle-ID halo tracking (no subhalos). | `structure/fof.rs`; grep `subhalo` → none | `CONFIRMED WORKING` (per-snapshot) / `NOT IMPLEMENTED` (tracking, subhalos) |
| F7 | P(k): isotropic CIC estimator, optional interlacing, `sinc⁻⁴` deconvolution. **No cross-power `P_cross`/`r(k)`** in `clustering.rs`. | `structure/clustering.rs` (grep `cross` → none) | `CONFIRMED WORKING` (auto) / `NOT IMPLEMENTED` (cross) |
| F8 | Merger trees are **Monte-Carlo EPS** (Cole et al. 2000 binary-with-accretion; sharp-k `f_SC`; Carroll et al. growth). NOT particle-derived. `ParkinsonCalibration::millennium_fit()` exists (`merger_tree.rs:75`) but `calibration: None` is the default and `UniverseCoupler::new` passes `..Default::default()` → pure EPS. | `structure/merger_tree.rs:136-185, 308-370`; `universe/lib.rs:218-232` | `APPROXIMATE` |
| F9 | Mass variance for trees is `PowerLawVariance{σ8², m0=8e12 M☉, slope=1.0}` — a power law, **not** the realized IC power spectrum and not BBKS (`BbksVariance` exists but is unused by the coupler). | `universe/lib.rs:228-234` | `UNVALIDATED` input model |
| F10 | Galaxy/stellar/planetary operators consume EPS host trees with synthetic IDs `HaloId::new(i+1)` (`operators.rs:478`), **not** particle-derived FoF catalogs. | `universe/operators.rs:478-700` | `APPROXIMATE` (§9.1 violation if presented as same-universe objects) |
| F11 | Observation export honestly marks EPS-hosted objects `SpatialInfo::unplaced()` with `spatial_note`s (`monte_carlo_eps_tree_host_no_spatial_anchor`, `semi_analytic_galaxy_no_spatial_anchor`). | `universe/observation.rs` (read) | **Capability to preserve** (honest provenance) |
| F12 | Galaxies = single-zone semi-analytic (cooling-flow lineage: White & Frenk 1991 / Cole 2000 / Croton 2006 / Guo 2011 refs in module docs); stars = Kroupa 2001/Salpeter IMF + parametric tracks + yields; planets = MMSN + Kokubo–Ida isolation masses + Gladman–Chambers stability + energy-limited escape; geology = layered 1D. Deterministic, budget-closed. | `galaxies/`, `stars/`, `planetary/`, `geology/` sources (read) | `APPROXIMATE` / `SUPPORTING` |
| F13 | `OperatorKind::Hydro` is an enum name only; `advance()` for hydro is a no-op. No SPH/mesh hydrodynamics. | grep `Hydro` → enum only; `operators.rs` advance bodies | `NOT IMPLEMENTED` |
| F14 | No zoom, AMR, or nested-refinement machinery anywhere in the tree. | grep `zoom\|refinement\|amr` → doc-string/comment only | `NOT IMPLEMENTED` |
| F15 | Velocity export modes `peculiar / canonical_comoving / proper` distinct; 3-way dot-product convention enforced (coordinate vs velocity vs symmetry). | `storage/snapshot.rs` `VelocityMode`; `core/units.rs` | `CONFIRMED WORKING` |

## 5. Multi-scale chain as built (§6 requirement vs reality)

```
particle field (z=50 → z=0, KDK)
   └─ FoF per snapshot ──────────────► HaloCatalogV1, FofCenterOfMass (placed)
   └─ NO cross-snapshot linking ─────► no particle halo histories
EPS Monte-Carlo trees (statistical) ─► GalaxyOperator ─► StellarPopulation
                                    ─► PlanetaryOperator ─► ObservationExportV1
                                       (all unplaced, spatial_notes set)
```

The two chains are **disconnected**: subgrid science is not fed by the simulated particle field. This is the single largest architecture gap against the directive (§6.3, §9.1). The honest `unplaced` marking means the codebase does not *fake* the connection — the connection is missing, not forged. Preserving that honesty while adding the connection is Phase 4–7 work (see recommended sequence).

## 6. Incorrect previous assumptions (verified against source)

| Prior claim | Reality | Evidence |
| --- | --- | --- |
| "135 tests pass" (earlier session log) | **319 passed / 0 failed / 1 ignored** (executed 2×, `cargo test --workspace`, 387 s / 333 s) | executed `cargo test` |
| "13 configs = root 7 + stage_d 6" | root **6** + `configs/experiments/stage_d/` **7** | `find configs -name "*.toml"` |
| throughput "kepler 2.91M steps/s" | 1,566,525 steps/s on this machine (fresh bench) | `cargo bench --bench throughput` |
| s3 cross-power validated | No cross-power code in tree; s3 evidence is SUPPORTING raw-band-ratio only | `clustering.rs` grep; `tests/science/stage_d_s3_bands.rs` |
| README "engine-web/ at the repository root" | `engine-web/` is at **workspace** root `/home/user/engine-web/`, untracked by this repo | `git ls-files` → none; `ls /home/user/engine-web` |
| bench label "stage_a N=64" | config `n_side = 8` → **N = 512** particles (verified from generated snapshot: 512 ids) | `configs/stage_a_lattice.toml:44`; `benches/throughput.rs:62` |

## 7. Explicit findings lists (consolidated)

### 7.1 Confirmed problems (L1/L2 evidence)
1. **P1 — Subgrid disconnected from particles** (F9, F10): galaxies/planets driven by synthetic EPS hosts + power-law variance, not FoF histories. §6.3/§9.1 gap.
2. **P2 — No cross-snapshot halo identification/tracking** (F6): merger trees are Monte-Carlo EPS; no particle-ID lineage. §6.2 unmet.
3. **P3 — No 2LPT** (F1): initial conditions single-order Zel'dovich only. §4.2 unmet.
4. **P4 — No `w(a)`, no `A_s`, massless neutrinos** (F3, F4). §4.1 unmet.
5. **P5 — No cross-power P_cross + r(k)** (F7): s3 convergence claims cannot be upgraded beyond SUPPORTING. (Deferred item known; still a confirmed gap.)
6. **P6 — Stale documentation numbers** (executed diff): `docs/VALIDATION.md:391` "122", `:411` "148" vs actual 319; headers "Phase 4 complete (8 crates)" vs 16 crates present; `docs/ROADMAP.md` "Phases 8–11 planned" while `stars/galaxies/planetary/geology` exist with tests.
7. **P7 — Empty evidence files** (executed `find -size 0`): 8 × `reports/science/planck16_*_time.txt` are 0 bytes; `planck16_timing.txt` and `resolution_batch_timing.txt` carry the real timings.
8. **P8 — Bench label defect** (F-note above): `stage_a N=64` should read `N=512`.
9. **P9 — Missing §16 documents**: `RESEARCH_IMPROVEMENTS.md` referenced by `ROADMAP.md` but absent; `INITIAL_CONDITIONS.md`, `MULTISCALE_SIMULATION.md`, `DOMAIN_AND_BOUNDARIES.md`, `HYDRODYNAMICS.md`, `OBJECT_PROVENANCE.md`, `PERFORMANCE_ARCHITECTURE.md`, `reports/performance/BASELINE.md`, `DEVELOPMENT_LOG.md` absent (partially covered by `PHYSICS.md`/`LIMITATIONS.md`/`VALIDATION.md`).

### 7.2 Suspected problems requiring a test (not yet proven)
1. **S1 — EPS variance model mismatch** (F9): `PowerLawVariance slope=1.0` vs realized IC `P(k)` likely biases tree mass functions; needs a test comparing tree σ(M) against the EH98/BBKS variance of the actual config.
2. **S2 — Ewald default-cost trap**: `ComovingSolverConfig::default()` = Ewald (`gravity/solvers.rs:256`); presets without `gravity_solver` pay O(N²). Measured 45× slower than PM at N=512 (§ PERFORMANCE_AUDIT) — needs a solver-selection guard/ranking test.
3. **S3 — P³M vs Ewald force error at production `ε`**: P³M `min_separation_below_softening` enforcement is documented; no measured force-error table vs Ewald across `ε` and `n_grid` exists.
4. **S4 — Zel'dovich-1LPT error at z=50 for 100 Mpc/32³**: magnitude of transients unquantified (no 2LPT residual diagnostic).
5. **S5 — Parkinson calibration effect**: `millennium_fit()` untested end-to-end (unit-tested only); effect on tree statistics unmeasured.
6. **S6 — Static N_max = 262,144 (64³) cap** (`storage/config.rs:28`) vs memory/throughput feasibility at 64³ on target hardware (2 vCPU / 1 GiB sandbox) — needs a scaling probe before promising 64³.

### 7.3 Existing capabilities worth preserving (do not regress)
- Honest provenance system: `ProvenanceClass`, `ModelIdentity`, `PositionSource`, `SpatialInfo::unplaced()` + `spatial_notes` (F11).
- Mode-keyed `phase_matched_rng`: 2044/2044 bit-identical shared modes across 8³↔16³ (s9 evidence) — the right foundation for convergence work.
- `ic-diagnostics`: realized/target variance 1.013, Hermitian residual 0, before any evolution.
- Deterministic FoF + SHA-256-sealed catalogs + 0-ULP checkpoint/resume (`float_roundtrip`).
- KDK symplectic integrator + reversible adaptive step (`solve_reversible_step`) + Layzer–Irvine diagnostic.
- Physical-unit config schema with `AsSubtype` gating (SI snapshot ↔ ergonomic TOML; malformed `dimension = ...` rejected).
- Exact periodic wrapping + minimum image; Ewald/PM/P³M all reuse one `ewald_real_kernel` convention.
- 319-test suite incl. val1–val5 reference suite and s1–s9 science pins (evidence in `runs/stage_d/`).
- Three-way dot-product discipline + velocity-convention provenance (Stage C physical units system).

### 7.4 Required architectural changes (before the product claim can advance)
1. **A1** Particle-derived halo histories: cross-snapshot FoF linking (group-finder overlap or particle-ID lineage with membership-fraction logic) feeding `HaloStructureOperator`/`GalaxyOperator` in place of synthetic hosts (§6.2, §6.3).
2. **A2** Subgrid variance from the realized `P(k)` (use `BbksVariance` or direct variance integral over the EH98 spectrum with the config's σ8), replacing `PowerLawVariance slope=1.0`.
3. **A3** 2LPT (or validated large-N/late-start mitigation) for `PhysicallyMotivated` ICs; A_s↔σ8 dual normalization; `w(a)` background + growth support.
4. **A4** Cross-power `P_cross` + `r(k)` on identical Fourier modes (s3 rework) before any convergence label upgrade.
5. **A5** Solver selection policy in config validation (Ewald only when explicitly requested; default P³M for periodic cosmology presets), with measured error bounds per solver (S3).
6. **A6** Zoom/multiresolution (a_bound, nested grids, restricted-zoom validation) — Phase 5.
7. **A7** Hydrodynamics — Phase 6. `OperatorKind::Hydro` must not remain a silent no-op; either implement or reject at config time.

### 7.5 Highest-priority bottlenecks (measured)
1. **B1** Ewald O(N²) default at N≥512: 88 ms/step vs PM 2.2 ms/step vs P³M 3.3 ms/step (N=512, measured).
2. **B2** P³M at 32³/64³ grid: 6.29 s/32 steps ≈ 0.20 s/step wall (2 vCPU sandbox) — full z=50→0 runs cost ~80 s+ at 32³ (archived `resolution_batch_timing.txt`).
3. **B3** Snapshot JSON I/O size: 32³ init snapshot 9.5 MiB, checkpoint 5.5 MiB — serialization/deserialization is a fixed cost per checkpoint at larger N.
4. **B4** Single-threaded execution (no rayon/parallel loops in engine; grep confirms no `par_iter`) — CPU-bound steps scale with 1 core.

## 8. Smallest scientifically meaningful implementation sequence

Ordered by *science value per bounded change* (§18.1: one bounded milestone at a time; each keeps 319 tests green and re-runs the evidence suite):

1. **M-A2 (smallest):** Feed the realized IC variance (EH98 + config σ8) into `MergerTreeConfig` — replaces the power-law placeholder. Gate: tree mass-function sanity test + existing suite.
2. **M-A1a:** Cross-snapshot FoF linking + `HaloHistory` records (id, scale factors, masses, centers) for the Stage D 16³/32³ runs. Gate: reproducibility pin + zero-control (0 halos) + min-particle threshold matrix already in `runs/stage_d/`.
3. **M-A1b:** Route `GalaxyOperator` hosts from `HaloHistory` (keep statistical mode as explicit `ModelIdentity` fallback). Gate: observation export marks become `PositionSource::FofCenterOfMass` for particle-backed hosts; unplaced only for statistical mode.
4. **M-A5:** Solver-selection validation + measured Ewald/P³M force-error table (S3 test). Cheap, unblocks reliable 32³+ runs.
5. **M-A4:** Cross-power `P_cross` + `r(k)` rework (s3). Unlocks convergence labeling at identical modes.
6. **M-A3:** 2LPT + A_s/σ8 dual norm + `w(a)` (config schema + background + growth). Gate: Zel'dovich-vs-2LPT transient diagnostic (S4).
7. **M-A6:** Zoom/multiresolution (Phase 5), then **M-A7** hydro (Phase 6), then stellar feedback tightening (Phase 7) and planetary spatial anchoring (Phase 8).

Phases 9 (UX) and 10 (verification/packaging) run continuously per §17 but never gate science labels.
