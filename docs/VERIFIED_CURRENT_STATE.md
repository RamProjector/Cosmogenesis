# COSMOGENESIS — Verified Current State, Change, Performance, and Integrity Report

**Date:** 2026-12-19 · **Scope:** architecture-freeze stabilization pass
(replicated baseline, particle-to-halo-to-viewer audit, correctness repairs,
regression gates, updated workspace package).

Evidence convention (per the standing scientific-integrity rules): every
numeric claim below names its producing command/artifact. Capability classes
use the audit vocabulary: *Implemented and verified* / *Implemented, not
fully validated* / *Partially implemented* / *Placeholder or no-op* /
*Planned* / *Experimental*.

---

## Part A — Verified current state

### A.0 Workspace and baseline inspected

| Item | Value | Source |
|---|---|---|
| Project root | `/home/user/cosmogenesis` | workspace |
| Branch | `main` | `git branch` |
| Baseline commit | `fdb938c` ("perf: Gate A baseline …") | `git log --oneline -1` |
| Prior chain | `… → fc65388 → 67e1933 → d340a6c → fdb938c` | `git log` |
| Toolchain | rustc/cargo 1.85.1 (4eb161250) | `rustc -V` |
| Hardware | 2-core Xeon 2.60 GHz, MemTotal 2,030,376 kB, Linux 6.1.190+ | `/proc/cpuinfo`, `/proc/meminfo` |
| Remote access | none (local-only workspace; no push/PR claims) | environment |

Uncommitted changes present at the start of this pass were preserved and are
listed in Part B. Nothing was reset or rewritten.

### A.1 Crate inventory (16 crates, edition 2024)

Verified by `ls crates/` and `Cargo.toml [workspace] members`:

| Crate | Responsibility (verified from this session's reads) |
|---|---|
| `cosmogenesis-core` | constants, units, metadata, errors |
| `cosmogenesis-cosmology` | FLRW background, Friedmann, growth factor |
| `cosmogenesis-matter` | particle state, comoving/SI mirrors |
| `cosmogenesis-storage` | config validation, snapshots, observation records, memory preflight |
| `cosmogenesis-initial-conditions` | EH98 transfer, σ₈ normalization, mode-keyed ChaCha20 phases, 1LPT Zel'dovich |
| `cosmogenesis-gravity` | Ewald / PM / P³M solvers, phase timers |
| `cosmogenesis-structure` | FoF group finding, power spectrum, EPS statistical trees, EH98 variance |
| `cosmogenesis-engine` | KDK stepping, event log, subgrid operator trait, checkpoints |
| `cosmogenesis-stars` | stellar tracks, IMF sampling, lifetimes, yields |
| `cosmogenesis-galaxies` | semi-analytic galaxy evolution (`evolve_galaxy`, enrichment) |
| `cosmogenesis-planetary` | `ProtoplanetaryDisk`, planet formation, stability |
| `cosmogenesis-geology` | geological model scaffolding |
| `cosmogenesis-viz` | CPU rasterizer, projection, framebuffer, catalog, octree |
| `cosmogenesis-universe` | multi-rate subgrid operators (structure→galaxy→planetary coupler) |
| `cosmogenesis-viewer` | viewer binary: HTTP API, scene, camera, pick, HTML UI |
| `cosmogenesis-cli` | 14-command CLI surface |

Entry points: bin `cosmogenesis` (CLI); bins `cli_validation`, `engine_cli`,
`universe_cli_integrated`, `stage_d_science`, `variance_model`; example
`gate_a_baseline`; viewer bin `cosmogenesis-viewer`; render demo
`render_demo` (release target dir).

### A.2 Feature inventory (execution-path-verified)

**Implemented and verified** (code + executed tests/measurements):

- Cosmological background: Friedmann expansion, growth D(z), density
  parameters (validated pins in `docs/VALIDATION.md`).
- Initial conditions: EH98 transfer (full-BAO/no-wiggle), σ₈ normalization,
  deterministic Fourier phases, 1LPT Zel'dovich displacements + velocities;
  cross-resolution phase matching (`docs/IC_GENERATION.md`).
- N-body gravity: Ewald, PM, P³M (spectral gradient), KDK reversible
  integration, periodic box; phase timers (`gravity/src/timings.rs`);
  Gate A matrix (`reports/performance/`, reproduced in Part C).
- FoF halo identification on real particle groups with derived aggregates:
  center of mass, mass, particle count, virial-radius proxy, energy,
  binding diagnostics (record example in Part B.4; `structure/src/fof.rs:735`).
- Observation pipeline: records carry category, provenance
  (`DirectlyCalculated`), resolution (`DerivedAggregate`), spatial status
  (`FofCenterOfMass`); unplaced records are listed, never placed (viz tests).
- Viewer: CPU software rasterization, persistent camera, depth-tested
  picking with exact-identity resolution (this pass, Part B), object
  browser/inspector, simulation controls, embed mode, responsive 6-viewport
  behavior — the historical run reported 180/180 checks; generated summary/screenshots were removed at user request.
- Multi-rate subgrid execution: structure/galaxy/planet operators at
  independent cadences under the engine tick (checked in
  `universe/src/operators.rs` — separate `interval` fields; the engine's
  scheduled subgrid call runs each operator on its own cadence).
- Determinism/resume: mode-keyed RNG, 0-ULP checkpoint resume pins.
- Memory preflight P13 (`storage/src/memory_estimate.rs`) + CLI guards;
  refusal evidence `gate_a_64_refused.json` and CLI error string.

**Implemented, not fully validated:**

- Semi-analytic galaxy evolution (`galaxies/`) — physics pinned by unit
  tests, but its integration with *particle-derived* halo hosts is not yet
  implemented (see disconnected pathways below).
- Stellar population sampling + tracks (`stars/`) — model pins exist; the
  population-to-region linkage is statistical at this stage.
- Planetary disk/formation (`planetary/`) — strong model-level pins (p8a–p8h
  + this pass's dimensional regressions); hosts are sampled statistically.

**Partially implemented:**

- Halo lineage/histories: FoF catalogs exist per snapshot; cross-snapshot
  particle-derived progenitor tracking is **not** implemented (the Monte-Carlo
  EPS trees in `structure/` are a *statistical* model, deliberately kept
  separate from measured histories).
- Cross-power validation (s3): the required `P_cross` + `r(k)` pipeline is
  not implemented (`docs/VALIDATION.md` s3 records the pending rework).

**Placeholder or no-op:**

- Hydrodynamics operator: explicit no-op (`universe/`), never advertised as
  functional.
- `cosmogenesis-geology`: scaffolding only; no evolved geological model runs
  on simulation-derived input yet.

**Planned (not implemented):** cosmological zoom initialization, 2LPT
initial conditions, hydrodynamics, particle-derived halo→galaxy anchoring,
BH seed/growth models, local molecular/atomic experiments.

**Disconnected pathways (explicit):**

1. **Statistical hosts, not N-body hosts.** The galaxy→stars→planets chain
   is real, tested code, but its host halos come from the Monte-Carlo EPS
   generator (`operators.rs` `GalaxyOperator`/`PlanetaryOperator` with
   `n_hosts` sampling), **not** from the FoF groups of the particle
   simulation. Nothing displayed as a "galaxy"/"planet" in the coupled mode
   claims otherwise; records carry their model identity
   (`fof_kind=group_finding_not_galaxy_model` on FoF records;
   `StatisticalSample` provenance on sampled systems).
2. **FoF halos → viewer is connected** (w20 pin: 4096 real particles + real
   halos, no fabricated layers in particle-only mode) — verified live in
   this pass (Part B.4).
3. Stellar/planetary outputs are inspectable in the coupled mode only;
   they are not yet addressable as children of specific FoF halos.

### A.3 Execution flow (as built)

```
config (TOML) → validate (storage) → ICs (EH98+σ8+ChaCha20 → Zel'dovich)
  → engine KDK loop: gravity (ewald/pm/pppm) each step
  → subgrid tick: structure op (FoF-driven halo deltas) → galaxy op →
     planetary op (each on its own cadence; shared state hand-offs)
  → observation export (records: placed/unplaced)
  → viewer: scene sync → CPU raster → HTTP API (/api/state, /browser,
     /project, /record, /input, /sim/*) → HTML UI (poll + pump)
```

- Models invoked every step: gravity + integrator.
- Invoked at cadence: structure/galaxy/planetary operators, observation sync.
- Never receiving simulation-derived input: hydro (no-op), geology
  (scaffolding), stellar sampler in particle-only mode (unused).

### A.4 Validation baseline (executed this pass)

| Gate | Command | Result |
|---|---|---|
| Formatting | `cargo fmt --all --check` (HOME-isolated) | clean after applying `cargo fmt --all` (5 files carried pre-existing drift from earlier commits — corrected, see Part B.7) |
| Compilation | `cargo check/build` workspace + release example | OK |
| Clippy | `cargo clippy --workspace --all-targets` | 0 warnings / 0 errors |
| Tests | `cargo test --workspace` | **335 passed / 0 failed / 2 ignored** across 60 targets (`/tmp` log; 333 = previous suite + 2 new raster regressions) |
| UI review harness | `python3 tests/viewer/ui_review_session.py` (6 viewports) | Historical record: 180/180 was reported; generated files were removed. Harness now writes to `/tmp/cosmogenesis-ui-review` by default. |
| Perf repro | `gate_a_baseline` 16³ pppm + ewald, 3×3 | Part C |
| Package | extraction validation | Part F (below) |

Historical test-count confusion (231/290/319/326/330) is superseded by this
count; the harness count history 144 → 168 → 180 is reconciled in
`docs/VALIDATION.md`; the former generated UI summary and screenshot artifacts have been removed.

---

## Part B — Change report (this pass)

All changes are narrow repairs under the architecture freeze: no crate
restructuring, no model replacement, no interface removals.

### B.1 Correctness — planetary host-age dimensional defect

- **Files:** `crates/cosmogenesis-universe/src/operators.rs`,
  `tests/planetary/planetary_system.rs`.
- **Issue:** `PlanetaryOperator::advance` passed a *luminosity* value
  (`ms_luminosity_lsun(1.0, Z, 0.0) ≈ 1.0 L☉`) into
  `ProtoplanetaryDisk::from_star`'s third parameter, which is the stellar
  **age in seconds** (`crates/cosmogenesis-planetary/src/disk.rs:87`).
- **Change:** pass `0.0` (the documented ZAMS sampling host), delete the
  redundant luminosity pre-computation, add observable
  `SampledSystem.host_age_s` (serde-defaulted for old checkpoints).
- **Preserved:** all disk physics, event emission, checkpoint compatibility.
- **Tests:** `m0_regressions::planetary_host_age_slot_holds_seconds_not_luminosity`
  (fails against old behavior — reproduced `left: 1.0` in the age slot —
  passes against the fix); `planetary_system.rs::m0_from_star_age_seconds_nonzero_host`
  (non-zero-age verbatim + luminosity-derived-from-(M,Z,age) contract).
  Suite: 9/9 `planetary_system` target.

### B.2 Correctness — silent host-mass fabrication removed

- **File:** `crates/cosmogenesis-universe/src/operators.rs`.
- **Issue:** a `HaloDelta` with non-positive total mass silently became
  **1.0e10 M☉** and drove galaxy evolution on a fabricated host.
- **Change:** invalid masses are skipped explicitly and counted
  (`invalid_host_mass_deltas()` accessor); no fallback mass exists.
- **Preserved:** the valid-mass path unchanged (control assertion).
- **Tests:** `m0_regressions::galaxy_invalid_halo_mass_is_never_fabricated`;
  demonstrated red against the old fallback
  (`left: 10000000000.0`) and green against the fix; valid-delta control
  included.

### B.3 Correctness — exact-identity picking (pick layer only)

- **Files:** `crates/cosmogenesis-viz/src/raster.rs`,
  `tests/viz/cpu_raster.rs`, `crates/cosmogenesis-viewer/src/app.rs`,
  `crates/cosmogenesis-viewer/src/server.rs`.
- **Issue:** clicking an object's exact projected pixel could select a
  different object: a nearer particle splat covering a halo marker's center
  pixel won the depth-tested pick buffer (measured: halo 0's center pixel
  resolved `particle:3078` — particle center 0.27 px from pixel center vs
  halo 0.50 px).
- **Change:** a pick-only **center-claim layer** (`claim_center_pick`):
  marker-center pixels resolve to the enclosing (larger-radius) marker;
  equal radii resolve to nearer depth; ordinary splats cannot steal a
  claimed center. Color and depth buffers are untouched — rendered images
  are bit-identical (asserted in tests). `/api/project` now also returns
  `click_selects` (what a click at the projected pixel would select) —
  pick-layer inspectability.
- **Preserved:** visual output, void clicks clearing selection, corner
  determinism, all camera/selection APIs.
- **Tests:** `m0_center_claim_pick_identity_beats_nearer_splat` (buffer
  semantics) and `m0_render_contested_center_pixel_resolves_to_enclosing_marker`
  (end-to-end through `render_catalog_cpu`).

### B.4 Viewer — universe name label

- **Files:** `crates/cosmogenesis-viewer/src/www/app.html`.
- **Issue:** no `#universe` element existed; the simulation name shown in
  `/api/state` (`sim.name`) was never rendered (harness check i27 failed 6/6).
- **Change:** header label bound to `sim.name` (single source of truth;
  never "loading", never fabricated). Verified live:
  label `planck_lcdm_16_100mpc` = state name.

### B.5 UI harness — i18 preconditions and diagnostics

- **File:** `tests/viewer/ui_review_session.py` (moved from the report-artifact directory during cleanup).
- **Issue:** (1) i18 raced the live scene (background stepping could replace
  record ids mid-sequence → `/api/project` 404); (2) after the earlier
  approach step (i13) the camera can leave nearby records behind the near
  plane, where `/api/project` correctly reports them unprojectable —
  the old target selection treated that honest 404 as an exception; (3) API
  errors did not name the failing call.
- **Change:** pause evolution before the pick sequence (frozen catalogue);
  select a **projectable** target (skip unprojectable, INCONCLUSIVE only if
  none visible — the pick contract itself is unweakened); `api()` errors now
  carry `METHOD path`.
- **Result:** i18 passes at all 6 viewports (exact identity after live
  resize; corner determinism).

### B.6 Terminology corrections (M-A2 variance model)

- **Files:** `docs/PHYSICS.md`, `docs/VALIDATION.md`,
  `crates/cosmogenesis-universe/src/lib.rs` (doc comments).
- The tree mass-variance table is the **theoretical, IC-spectrum-consistent
  variance** of the σ₈-normalized EH98 model — not the measured sample
  variance of one finite random realization. Wording standardized.

### B.7 Housekeeping (evidence hygiene)

- `reports/science/run_resolution_batch.sh`: executable bit (644→755, shebang
  script like its siblings; `bash -n` clean).
- `cargo fmt --all` applied (pre-existing drift in
  `engine/src/simulation.rs`, `storage/src/memory_estimate.rs`,
  `structure/src/variance.rs`, `universe/examples/gate_a_baseline.rs`,
  plus this pass's edited files).
- Historical UI output files (`summary.json`, `session_run.log`, transcripts, screenshots) were removed by user request. The harness source was moved to `tests/viewer/ui_review_session.py`; a future run writes only to `/tmp` unless `SESSION_OUT` is explicitly set.
- Reproduction measurements preserved alongside originals:
  `reports/performance/machine/repro_16_{pppm,ewald}_20261219.json`
  (originals `gate_a_*.json` untouched).

---

## Part C — Performance comparison (reproduction, no optimizations)

Hardware: 2-core Xeon 2.60 GHz, 1.94 GiB RAM (shared sandbox); release
build, rustc 1.85.1. Workload: `configs/perf/gate_a_16.toml` (16³, seed
202604) and `gate_a_16_ewald.toml`; 3 steps × 3 reps; `python3 /tmp/perf.py
…/release/examples/gate_a_baseline … --out /tmp/perf_repro`.

| Case | Gate A baseline (`fdb938c`) | This pass (2026-12-19) | Delta |
|---|---|---|---|
| 16³ P³M G=64 s/step | 0.0196 | 0.0209 / 0.0212 / 0.0227 | +6% median (run noise) |
| 16³ Ewald s/step | 5.230 | 5.30 / 5.25 / 5.23 | +0.4% median |
| Ewald : P³M ratio | 315× | ≈ 250× | same order |
| P³M force_interp share | 66% | 0.0406 / 0.0621 = 65% | confirmed |

**Conclusions (measured, not assumed):** the Gate A bottleneck register
stands: (1) Ewald is 2–3 orders of magnitude slower than P³M/PM at this
scale and must never be a silent production default; (2) PM interpolation
(spectral gradient) dominates P³M per-eval cost. **No optimization is
claimed in this pass** — none was performed. A valid future optimization
report must use identical configs/hardware and cite before/after numbers.

---

## Part D — Scientific integrity report

- **Tree mass variance** (M-A2): theoretical, IC-spectrum-consistent
  (EH98 + declared σ₈). Not a realization measurement. BBKS variant
  rejected by measurement (0.2297 vs 0.25 band) — permanently.
- **FoF halos**: group-finding on real particles (`fof_kind =
  group_finding_not_galaxy_model`); aggregates (mass, virial-radius proxy,
  energies) are DirectlyCalculated; the virial radius is a *proxy*
  (property name says so); the 250 kpc marker radius class is a rendering
  proxy, not a physical photograph.
- **Galaxies / stars / planets in coupled mode**: STATISTICALLY_GENERATED
  (semi-analytic + sampled populations on Monte-Carlo EPS hosts). They are
  not N-body emergent structures and are labeled by model identity
  everywhere (records, inspector, exports).
- **Rendering**: never fabricates objects, positions, or detail; unplaced
  records stay unplaced; quality settings change rendering only; this
  pass's pick change altered no pixel (tests assert color/depth untouched).
- **Domain boundary**: the periodic box is a computational domain, not a
  physical boundary of the universe (UI label: `domain boundary — periodic
  computational box`).
- **Resolution honesty**: 16³/32³ runs resolve no individual galaxies;
  claims are limited to resolved mass scales (existing validation notes
  retain their warnings).
- Remaining approximations are enumerated in Part E and in
  `docs/VALIDATION.md` / `docs/PHYSICS.md`; nothing in this pass added a
  physical claim.

---

## Part E — Remaining limitations

**Actual defects (open):** none known from this pass. Closed here:
planetary age/luminosity dimensional mismatch; silent 1.0e10 M☉ host
fabrication; exact-identity pick mismatch; missing universe label;
i18 harness races (documented preconditions).

**Incomplete integrations (honest gaps, not defects):**

- Particle-derived halo lineage and halo→galaxy spatial anchoring
  (the sanctioned next engineering milestones).
- Stellar/planetary outputs are not yet addressable as children of specific
  FoF halos.
- Cross-power (`P_cross`, `r(k)`) validation pipeline (s3).
- Hydrodynamics (no-op) and geology (scaffolding) — placeholders only.

**Known performance limitations (measured):**

- Ewald solver cost (5.2 s/step at 16³) and its silent-default policy.
- P³M short-range quadratic growth with particle occupancy (Gate A: 10.3
  s/step at 64³) and per-eval interpolation share (~65%).
- Single-threaded integration; superlinear IC/init scaling (×52 per 8×N at
  64³ init).
- CPU rasterizer runs at interactive rates only at these object counts.

**Future capabilities (planned — not defects):** zoom initialization, 2LPT,
hydro, BH seed/growth, alternative-universe experiment profiles, multiscale
local experiments.

---

## Part F — Updated workspace package

See `scripts/package_arena.sh` / `scripts/package_source.sh` outputs
(excluded-artifact manifest + SHA-256 sums). Fresh-extraction validation
recorded in the completion message: extract to a clean directory and run
`cargo check` + focused Rust tests. The optional interactive review harness
is `python3 tests/viewer/ui_review_session.py`; its outputs default to `/tmp`.
The historical screenshot bundle was intentionally removed and is no longer
part of the source package.
