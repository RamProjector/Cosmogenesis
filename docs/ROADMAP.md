# COSMOGENESIS — Implementation Roadmap & First-Simulation Plan

**Status:** Phases 0–5 (Milestone 1), 6, 6B, and **7 complete (Run 21)**; Phases 8–11 planned. Improvement backlog surveyed in `docs/RESEARCH_IMPROVEMENTS.md` (2026-12-16).  
**Last updated:** 2026-12-16

---

## 1. Essential Scientific Models and Dependencies

Each model may only be implemented after its upstream dependencies compile, pass unit/validation tests, and are documented in `docs/PHYSICS.md` and `docs/EQUATIONS.md`.

```text
[M1] Units, Constants & Coordinate Conventions (Phase 1)
  └── [M2] FLRW Background Cosmology: H(a), z(a), t(a), a(t), ρ_crit(a) (Phase 1)
        ├── [M3] Deterministic IC Generator — Stage A: Demonstration Lattice + Perturbations (Phase 2)
        │     └── [M4] Cosmological & Isolated Direct N-Body Gravity + Leapfrog (Phase 3)
        │           ├── [M5] Periodic Gravity (Ewald) & Comoving Canonical Integrator (Phase 3)
        │           └── [M6] Scalable Gravity (Barnes-Hut Tree or FFT PM) (Phase 4)
        │                 └── [M7] Power-Spectrum ICs (Stage B: Eisenstein-Hu + Zel'dovich) (Phase 4)
        │                       └── [M8] Structure Detection (FoF Halos, Binding Check, Clustering) (Phase 4)
        └── [M9] Matter Component Accounting & Thermal History (T_r, T_b, Recombination) (Phase 5)
              └── [M10] Stellar Formation Criteria & Simplified Evolution / Yields (Phase 6)
                    ├── [M11] Semi-Analytic Galaxy Evolution (depends on M8, M9, M10) (Phase 7)
                    └── [M12] Protoplanetary Disks & Planetary Formation (depends on M9, M10) (Phase 8)
                          └── [M13] 1D Planetary Interior, Atmosphere & Thermal Evolution (Phase 8)
```

Cross-cutting infrastructure (non-physics):
- **[I1] Configuration & Validation** (Phase 1)
- **[I2] Versioned Snapshots, Hashing & Atomic I/O** (Phase 2)
- **[I3] Simulation Engine, Timeline, Timestep Control & Event Log** (Phase 3)
- **[I4] Multi-rate Scheduler & Long-Term Checkpointing** (Phase 5/9) — v2 scaffolding implemented 2026-12-16 (two-level checkpoints + `--resume-latest`, `SubgridOperator` cadence/order, `RungSchedule` + criterion trait; Run 14). Phase 9 unified scheduler + acceptance gate IMPLEMENTED 2026-12-17 (Run 26): operator state in checkpoints, `cosmogenesis-universe` causal chain, pins u9a–u9f incl. multi-epoch causal sensitivity (ACCEPT), restartability across epoch boundaries (ACCEPT), large-jump ≡ manual stepping (ACCEPT). Named physics upgrades (TreePM, self-consistent F, f_EC, BSE/SSE) remain open.
- **[I5] Read-Only Visualization Layer** (Phase 10)

---

## 2. Prioritized Phase-by-Phase Roadmap

Phases must execute sequentially. Do not advance until the current phase's **Acceptance Gate** is met and recorded in `docs/DEVELOPMENT_LOG.md` and `docs/VALIDATION.md`.

### Phase 0 — Repository & Feasibility Assessment *(Completed)*
- **Scope:** Inspect empty workspace, host toolchain, hardware, and candidate crates; establish architecture, roadmap, limitations, risk register, and planned validation suite.
- **Deliverables:** `docs/ARCHITECTURE.md`, `docs/ROADMAP.md`, `docs/LIMITATIONS.md`, `docs/VALIDATION.md`, `docs/DEVELOPMENT_LOG.md`.
- **Acceptance gate:**
  - [x] Existing state inspected and verified (no code/crates existed).
  - [x] Architecture, dependency MSRV compatibility, feasibility, and risks documented.
  - [x] First working simulation plan defined with measurable criteria.
  - [x] User review decisions confirmed (nested `/home/user/cosmogenesis/`, edition `2024`, Git status noted, `rustfmt`/`clippy` researched & provisioned).

### Phase 1 — Core Scientific Foundation *(Completed — 2026-12-16)*
- **Crates:** `cosmogenesis-core`, `cosmogenesis-cosmology` (background only), `cosmogenesis-cli` (validator + query commands).
- **Files/Docs:** `Cargo.toml`, `Cargo.lock`, `rust-toolchain.toml`, `README.md`, `configs/default_universe.toml`, `docs/PHYSICS.md`, `docs/EQUATIONS.md`, `docs/NUMERICAL_METHODS.md`, `docs/CHANGELOG.md`, `tests/cosmology/`.
- **Implementation:**
  - Typed `f64` units (`CosmicTime`, `TimeStep`, `TimeDelta`, `ScaleFactor`, `Redshift`, `HubbleRate`, `DensityParameter`, `ComovingLength`, `ProperLength`, `Mass`, `MassDensity`, `Velocity`, `Temperature`, `Energy`, `Vec3`), domain-checked constructors, `ParticleId`/`EventId`/`StepCount`, `ModelKind`/`InitialConditionClass`/`CoordinateFrame` enums. *(Note: `MassDensity` is stored rather than `EnergyDensity`; `u = ρ c²`.)*
  - CODATA 2022 + IAU 2012/2015 constants with inline citations.
  - `CosmologyParams` (`H0`, `omega_m`, `omega_r`, `omega_lambda`, `omega_k`, `t_cmb_0`, `n_eff`, optional `omega_b`/`omega_c` split) with strict closure and positivity validation (plus rejection of unsupported turnaround/loitering/bounce regimes where `E(a)² ≤ 0` along the queried interval).
  - `H(a)`, `E(a)`, `z(a) <-> a(z)`, `ρ_crit(a)`, `Ω_i(a)`, `q(a)`, equality epochs `a_eq`/`a_mΛ`, `t(a)` (deterministic adaptive 7/15-point Gauss–Kronrod with exact `a = x²` substitution on `[0, a_split]` and `u = ln a` integration with equality breakpoints), lookback time, line-of-sight comoving distance `χ(z)`, and inverse `a(t)` / `a(t_0 + Δt)` via bracketed Brent root-finding plus exact polynomial-factored turnaround transform `a = a_turn (1 - z²)`.
  - CLI: `cosmogenesis validate <config.toml>` and `cosmogenesis cosmology <config.toml> (--z <z> | --a <a>)`.
- **Acceptance gate:**
  - [x] `cargo fmt --all -- --check`, `cargo check --workspace`, `cargo test --workspace` (43/43 passing), `cargo clippy --workspace --all-targets --all-features -- -D warnings`, and `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` pass with 0 warnings (Run 2).
  - [x] All analytic FLRW benchmarks (`C1`–`C9`, including radiation-only, EdS, flat Λ+matter, de Sitter, Milne, and closed-matter turnaround) pass tolerances in `docs/VALIDATION.md`.
  - [x] Invalid configs (`a ≤ 0`, `z ≤ -1`, `H0 ≤ 0`, `NaN`/`Inf`, `|ΣΩ - 1| > tol`, negative `Ω_m`/`Ω_r`, unknown TOML fields via `deny_unknown_fields`, bounce intervals) return structured errors and non-zero CLI exit code (`C11`, `cli_validation`).
  - [x] Planck 2018 reference config yields `t_0 = 13.790686985 Gyr` vs. literature `13.797 ± 0.023 Gyr` (`-0.0063 Gyr`, `0.27 σ`, documented massless-ν + rounded 3-digit `H_0`/`Ω_m` offset; `C10`).
  - [x] `PHYSICS.md`, `EQUATIONS.md`, `NUMERICAL_METHODS.md`, `VALIDATION.md`, `LIMITATIONS.md`, `CHANGELOG.md`, and `DEVELOPMENT_LOG.md` updated.

### Phase 2 — Initial Universe & Versioned Storage *(Completed — 2026-12-16, Slices 2A & 2B)*
- **Crates:** `cosmogenesis-storage`, `cosmogenesis-initial-conditions` (+ CLI `init` / `inspect` subcommands).
- **Files/Configs:** `configs/stage_a_lattice.toml`, `tests/reproducibility/{snapshot_storage,initial_conditions}.rs`.
- **Implementation:**
  - `UniverseConfigFile` TOML schema `schema_version = 1` (`deny_unknown_fields`) covering cosmology, optional `[domain]` (coordinate frame / boundary mode, box size, velocity convention), timeline (`a_init`/`z_init`, `a_final`/`z_final`), `InitialConditionClass`, and optional `[initial_conditions]` (`uniform_lattice_perturbed`, `zeldovich_pancake_1d`, `explicit_particles` with seed, stream, resolution `n_side`, perturbation amplitudes, matter kind, and explicit unit conversion). Optional tables omit when `None`, preserving the exact Slice 2A canonical `config_sha256` of `configs/default_universe.toml`. *(Note: `[integrator]` settings are intentionally deferred to Phase 3A/3C when the integrator exists so schema v1 contains no unused configuration knobs.)*
  - Deterministic `DeterministicRng` wrapper over `rand_chacha::ChaCha20Rng` (`0.10.0`, no OS entropy, no cached Box–Muller spare draw, exact 52-bit symmetric open-`(0, 1)` mapping) converting losslessly to/from `RngStateV1::ChaCha20` (rejecting `word_pos >= 2^68`); canonical SHA-256 config hash (`sha2 0.10.9`).
  - **Demonstration initial conditions:** `uniform_lattice_perturbed` — cell-centered cubic lattice with seeded Gaussian displacements/velocities (zero-mean centered) and optional 1D sinusoidal mode; total mass `M_tot = Ω_m ρ_crit,0 L³` and strict `[0, L)³` wrapping. Explicitly labeled non-calibrated ΛCDM.
  - **`AnalyticBenchmark` & explicit ICs:** `zeldovich_pancake_1d` (exact pre-shell-crossing 1D plane wave in EdS with `D(a) = a`; rejects non-EdS cosmologies, `a_cross <= a_init`, and `n_side < 2 * mode + 1`) and `explicit_particles` (small-`N` particle lists for e.g. two-body Kepler verification, no silent wrapping in periodic boxes).
  - Versioned `SnapshotEnvelopeV1` JSON envelope (`format_version = 1`, `software_version`, `checksum_algorithm`, `payload_sha256`, config hash, model tags, cosmology, RNG state, SoA particles) with strict version/checksum mismatch rejection, `serde_json/float_roundtrip`, and **safe atomic write + backup** (`CreateNew` default, `--overwrite-with-backup`, `--overwrite`).
- **Acceptance gate:**
  - [x] Identical config + seed produces bit-identical initial particle coordinates, velocities, and SHA-256 checksum across runs (`R1`–`R2`, verified in Run 4 including seed & stream sensitivity).
  - [x] Total mass matches `Ω_m ρ_crit,0 L³` within relative tolerance `1e-12`; mean displacement zero-centered (`R3`, verified in Run 4 for `4³`, `8³`, `10³`; `stage_a_lattice.toml` `+8.528e-15`).
  - [x] Save → load round-trip preserves exact finite particle state and RNG continuation stream (`R4`, verified in Run 4: pretty & compact `f64` bits + 1,000 `u64` draws + 500 Box–Muller pairs + 1,000 mid-block `u32` draws).
  - [x] Incompatible `format_version`, corrupted checksum, or `NaN` fails cleanly without mutating valid files (`R5`, verified in Run 3 and Run 4 with atomic writes & `.bak` rotation).
  - [x] `LIMITATIONS.md` explicitly states that Stage A demonstration ICs are **not** calibrated ΛCDM initial conditions.

### Phase 3 — Gravitational Foundation & Minimal Engine *(Completed — 2026-12-16, Slices 3A–3C; **Milestone 1: First Working Simulation**)*
- **Crates:** `cosmogenesis-gravity`, `cosmogenesis-engine` (+ CLI `run`, `step`, `resume`, `stats`, `export`).
- **Implementation:**
  - `SoA` gravitational state (`GravState`) with internal code-unit scaling and explicit coordinate mode enum (`IsolatedNewtonian` vs. `ComovingPeriodic`).
  - Direct $O(N^2)$ Newtonian solver with Plummer softening `ε` (pair-symmetric `(i < j)` loop guaranteeing exact momentum conservation to floating-point roundoff).
  - Periodic comoving direct solver using **Ewald summation** (Hernquist, Bouchet & Suto 1991) with background subtraction (Jeans swindle) and documented cutoff parameters `(α, r_cut, k_cut)` + optional periodic lookup validation. *(Do not pass naive minimum-image gravity off as exact periodic cosmological gravity.)*
  - KDK leapfrog integrator:
    - Isolated mode: standard symplectic KDK (`K(dt/2) D(dt) K(dt/2)`).
    - Comoving mode: canonical comoving KDK (`p = a² ẋ`, integrating `∫ dt/a²` and `∫ dt/a` across each `Δln a` or `Δt` step; Quinn et al. 1997; Springel 2005).
  - Global timestep controller (fixed `dt` / fixed `Δln a`, plus a conservative CFL/acceleration limiter with explicit `max_dt` / `min_dt` and warnings/errors if `min_dt` is hit or close-encounter softening is breached).
  - Diagnostics: total linear momentum, angular momentum (isolated), kinetic/potential/total energy (isolated), **Layzer–Irvine** cosmic energy residual (comoving), center of mass, virial ratio, RMS overdensity, wall-clock step time.
  - `Simulation` engine: lifecycle (`init`, `step`, `run`, `pause`/stop, `checkpoint`, `resume`), structured chronological `EventLog` (triggered only by real conditions: `Initialized`, `CheckpointSaved`, `EpochTransition` e.g. radiation–matter / matter–Λ equality, `TimestepClamped`, `SimulationCompleted`).
- **Acceptance gate:**
  - [x] All Phase 3 validation tests pass (`docs/VALIDATION.md`, `G1`–`G10`, Runs 5–7): two-body force symmetry, momentum conservation, circular & eccentric Kepler orbit, `O(Δt²)` leapfrog convergence, Ewald lattice zero-force & convergence, free-fall / 1D Zel'dovich pancake pre-shell-crossing agreement, and Layzer–Irvine tracking.
  - [x] Checkpointing mid-run (`run 50 → save → resume → run 50`) reproduces uninterrupted `run 100` with **0-ULP** bit-identical state and `payload_sha256` (`G11`, Run 7: isolated Kepler, comoving fixed, periodic checkpoint, comoving adaptive CFL, and mid-run `pause_handle()`).
  - [x] CLI end-to-end run of Milestone 1 pipeline completes, prints diagnostics, saves checkpoint, resumes bit-identically, and exports CSV/JSON (`G12`, Run 7; plus `kepler_two_body.toml` and `first_cosmology.toml` reference configs).

### Phase 4 — Cosmological Structure Development & Scalable Gravity *(Priority 2 — Complete, Slices 4A–4D)*
- **Crates:** `cosmogenesis-structure` (FoF halos + isotropic 3D `P(k)`); extended `cosmogenesis-gravity` (3D FFT PM + hybrid P³M via `rustfft`; optional isolated Barnes-Hut octree deferred because isolated mode serves small-`N` benchmarks), `cosmogenesis-cosmology` (`growth.rs`), `cosmogenesis-initial-conditions` (Stage B EH98 + 3D Zel'dovich), `cosmogenesis-engine`, and `cosmogenesis-cli`.
- **Acceptance gate:**
  - [x] Fast solver agrees with direct+Ewald solver within documented force-error tolerance on matched `N ≤ 512` test cases; benchmarked on `N = 4,096` and `N = 32,768` (**Slice 4A, Run 8** — `PmPeriodicSolver` + TSC-PM/linked-cell `PppmPeriodicSolver`; details in `docs/VALIDATION.md`).
  - [x] Stage B `PhysicallyMotivated` initial conditions (`configs/planck_lcdm_box.toml`): general-FLRW linear growth `D(a)` / `f(a)` + Eisenstein & Hu (1998) transfer function (`σ_8`-normalized, BAO & no-wiggle) + 3D FFT Hermitian GRF & Zel'dovich displacements (**Slice 4B, Run 9**).
  - [x] Friends-of-Friends (FoF; Davis et al. 1985) halo finder detects halos above explicit `(b, N_min, M_min)` thresholds, computes mass/COM/velocity dispersion/virial radius proxy, and checks gravitational binding (`K + U < 0` with local Hubble flow; **Slice 4C, Run 10** — `cosmogenesis-structure` + CLI `halos`).
  - [x] Detected numerical halos emit `HaloDetected` events; results reproducible (bit-identical `catalog_sha256` & catalog bytes) across runs (**Slices 4C–4D, Runs 10–11** — `Simulation::detect_halos`, live `PeriodicHaloDetection` / `--halos-every`, `record_halo_catalog_events`, `halos --events`).
  - [x] Slice 4D cleanup & clustering gate: isotropic 3D CIC power spectrum `P(k)` (`PowerSpectrumV1`, CLI `power-spectrum`), CLI `stats`/`export` `--gravity-solver pm|pppm`, CLI `cosmology` `D(a)/D(1)` & `f(a)`, expanded 4B/4C/4D tests (`122/122` active passing, 1 ignored), and full doc/equation/reference sync (**Slice 4D, Run 11**).
  - [x] Optional binary snapshot format evaluated (**Slice 4C, 2026-12-16**): measured `N = 4,096` (`713 KB` compact / `1.24 MB` pretty, `~174 B/p`) and `N = 32,768` (`5.72 MB` compact / `9.95 MB` pretty, `~175 B/p`); comfortably fits inside the `128 MB` snapshot cap for `N ≤ 32,768` (extrapolated `~45.7 MB` compact at `64³ = 262,144`), so a custom binary `SnapshotV2` format is deferred until `N ≳ 64³` multi-checkpoint campaigns (`bincode 3.0.0` remains rejected).

### Phase 5 — Matter Components & Thermal History *(Priority 2)* — **Complete (Slice 5A, Run 12)**
- **Crates:** `cosmogenesis-matter`; add `thermal_history.rs` to `cosmogenesis-cosmology`.
- **Implementation:** Distinct accounting for baryons, CDM, radiation, dark energy, and primordial mass fractions `(X, Y, Z)` (explicitly marked as reference BBN input values unless a BBN solver is implemented). Radiation temperature `T_r(a) = T_r,0 / a`, matter–radiation equality, and hydrogen recombination via **Peebles (1968) effective three-level atom ODE** (comparing against equilibrium Saha to document the freeze-out difference and `z_*` near `1090`), plus simple Compton-coupled baryon temperature `T_b(a)` transitioning to adiabatic `∝ a⁻²` cooling.
- **Acceptance gate:** Exact mass/fraction conservation; `T_r` and `z_eq` match analytic formulas; Peebles recombination reproduces residual ionization freeze-out (`x_e ~ 10⁻⁴`) and peak decoupling redshift without claiming full `RECFAST`/`HyRec` 0.1% precision.
- [x] **Slice 5A (2026-12-16, Run 12):** `cosmogenesis-matter` composition + component accounting (24 tests; exact mass/fraction conservation); `thermal_history.rs` Saha + Peebles (1968) TLA ODE (reduces **exactly** to Saha at equilibrium) + Compton `T_b` with unconditionally stable exact frozen-coefficient integrator (RK4 abandoned as stiff); `x_e(0) = 3.39×10⁻⁴` freeze-out, `z_* = 1079.2` (Planck 2018 `1089.9 ± 0.2`), analytic `T_r`/`z_eq` pins (`≤ 1e-12`), CLI `recombination` subcommand; `147/147` active tests; docs synced (`EQ-46`–`EQ-52`); no `RECFAST`/`HyRec` claims.

### Phase 6 — Stellar Formation & Evolution *(Priority 3 — Sub-grid / Semi-Analytic)* **— IMPLEMENTED 2026-12-16 (Run 16)**
- **Crates:** `cosmogenesis-stars`.
- **Scope (honest fidelity):** Criteria-based star formation from collapsed gas reservoirs (Jeans/density threshold + deterministic IMF sampling, e.g. Kroupa/Salpeter). Simplified parametric evolutionary tracks (mass- and metallicity-dependent lifetimes, `L`, `T_eff`, `R`, main-sequence → post-MS → white dwarf / neutron star / black hole remnant, and tabulated core-collapse/Type Ia/AGB metal yield return). Explicitly **not** a 1D Henyey stellar-structure solver.
- **Acceptance gate:** Monotonic mass–lifetime scaling; mass conservation (remnant + ejecta = initial mass); solar-mass calibration check; enrichment changes subsequent stellar metallicity `Z`; deterministic under fixed seed.

### Phase 6B — Universe Control Plane *(Priority 2.5 — CORE_REQUIREMENTS §2, §5, §6, §8)* **— IMPLEMENTED 2026-12-16 (Run 20)**
- **Crates:** `cosmogenesis-core`, `cosmogenesis-engine`, `cosmogenesis-storage` (no new crates; zero new dependencies).
- **Scope:** (a) `PhysicalModelConfig` v2 — configuration split into fundamental constants / cosmological parameters / initial conditions / physical equations / numerical approximations / simulation configuration / optional hypothetical physics (disabled by default); constants frozen after initialization (mid-run mutation = error); model identity = config digest recorded in snapshot metadata. (b) Event history v2 — envelope gains `object_ref`, `trigger`, `model` (`ModelKind`) alongside timestamp/type/properties; new condition-triggered kinds for stellar birth/death, supernovae, and enrichment (galaxy-merger and planet kinds arrive with Phases 7/8); chronological range/type/object queries. (c) Time controller — user-facing play/pause/resume, advance-by-duration, advance-by-steps, observation date, simulation speed, checkpoint save/restore and historical snapshot inspection, built on the `[I4]` rung schedule; large jumps decompose into model-appropriate sub-steps and **refuse with a structured explanation** when a model's domain of validity cannot cover them (never silently skip). (d) `UniverseDiagnostics` — cosmic time, scale factor, redshift, active models, current timestep/rung, entity counts, workload counters, numerical warnings, event counts.
- **Acceptance gate:** constants immutable mid-run (named pin); every event carries timestamp/type/object/trigger/model and is condition-triggered (named pin); `advance_by(duration)` is bitwise-identical to equivalent manual stepping (named pin); a jump beyond model validity returns a structured refusal naming the blocking model (named pin); diagnostics values match engine state (named pin).

### Phase 7 — Galaxy Evolution *(Priority 3 — Semi-Analytic)* **— IMPLEMENTED 2026-12-16 (Run 21)**
- **Crates:** `cosmogenesis-galaxies`.
- **Scope:** Semi-analytic model attached to Phase 4 halos (hot/cold gas accretion, cooling timescale, Kennicutt–Schmidt-like star formation law, supernova/AGN feedback heating/ejection, chemical enrichment, major/minor halo merger tracking, bulge-to-total ratio proxy). Clearly tagged `ModelKind::SemiAnalytic`. Emits Phase-6B event kinds (star formation, enrichment, `GalaxyMerger`) as condition-triggered records (CORE_REQUIREMENTS R1).
- **Acceptance gate:** Baryon mass budget conservation (hot + cold + stars + ejected = accreted); mergers conserve mass and update parent/child lineage; changing feedback or metallicity produces measurable, causal differences. Condition-triggered event emission verified (no event without a physical trigger from a named model).
- **Implemented evidence (Run 21):** `cosmogenesis-galaxies` (`halo`, `params`, `galaxy`, `enrichment`, `evolve`, `merger`) with documented equations in NUMERICAL_METHODS §17 and PHYSICS §8; new condition-triggered event kinds `GalaxyStarFormation`/`GalaxyMerger`/`GalaxyMerged`; acceptance pins p7a–p7k (`tests/galaxies/semi_analytic_galaxies.rs`): 200-step budget conservation, merger conservation + lineage, feedback/ejection/metallicity causality, no-events-without-trigger, Kennicutt 1.4 power law, cold/hot flow regimes, bitwise determinism, bulge channels, SN reheat + dwarf ejection + energy cap, AGN maintenance offset, enrichment conservation. Stated limits: LIMITATIONS §10.

### Phase 8 — Planetary Formation & Evolution *(Priority 4 — Sub-grid / Semi-Analytic + 1D)*
- **Cleared (Run 24):** the pre-Phase-8 gaps are closed — real σ(M)
  (BBKS + tabulated), Parkinson P08 Millennium calibration, camera-purity
  pin over live simulation state (v9), accretion-metallicity ledger (p7l);
  remaining project gaps are stated in LIMITATIONS §9.2/§12 and belong to
  later phases (tree→galaxy wiring and BSE/SSE tracks, Phase 9; renderer
  criteria, Phase 10).
- **IMPLEMENTED (Run 25):** `cosmogenesis-planetary` (MMSN disk with
  luminosity-driven snow line, Kokubo–Ida isolation-mass core accretion with
  exact midpoint-tiling solid ledger, Hayashi gas-giant condition, Gladman/
  Chambers Hill screening, T_eq/greenhouse/escape diagnostics) and
  `cosmogenesis-geology` (layered interiors, P_c scale, Kelvin–Helmholtz
  thermal ledger with radiogenic K/U/Th heating and stability refusal,
  differentiation energy). Engine `EventKind::PlanetFormed` with full VOEvent
  context. Acceptance gate mapped 1:1: metallicity→budget (p8b),
  stability (p8e), Phase-6 luminosity→T_eq (p8f), energy/mass bounds
  (p8g, p8g3–p8g6), PlanetFormed events (p8d). Stated gaps: LIMITATIONS §13.
- **Crates:** `cosmogenesis-planetary`, `cosmogenesis-geology`.
- **Scope:** Disk mass/metallicity inherited from host star/environment; radial temperature profile and snow line; core-accretion / isolation-mass simplified prescription; decoupled local orbital stability check (Hill spacing, optional mini N-body reuse of `cosmogenesis-gravity` isolated solver!); 1D parameterized planetary interior cooling, differentiation, equilibrium/greenhouse surface temperature, and simplified atmospheric escape (Jeans/energy-limited). **Never** claim confirmed habitability.
- **Acceptance gate:** Disk metallicity controls solid mass budget; orbits checked for stability; host star luminosity evolution (Phase 6) feeds planet equilibrium temperature; energy/mass bounds tested. Emits condition-triggered `PlanetFormed` events (CORE_REQUIREMENTS §6).

### Phase 9 — Long-Term Integrated Universe Evolution *(Priority 4)*

> **IMPLEMENTED (2026-12-17, Run 26).** Unified multi-rate scheduler in
> `cosmogenesis-engine` (`FrameInfo` clock, per-model cadence, canonical
> Structure→…→Planets order) + `cosmogenesis-universe` causal chain
> (MC EPS trees → `evolve_galaxy` → sampled planetary systems) with
> VOEvent-style citation chains, operator-state checkpoint round-trip,
> and migration-safe checkpoints with retention. Gate pins u9a–u9f all
> green (see `tests/universe/multi_rate_chain.rs`). Residual gaps:
> LIMITATIONS §14.
- **Groundwork (Run 23):** Monte Carlo EPS merger trees implemented in `cosmogenesis-structure` (`mt1`–`mt6`: Parkinson/Cole/GALFORM binary-with-accretion on the sharp-k EPS mass function, exact mass ledgers, deterministic seeding) as the statistical halo-history driver; representation strategy adopted (CORE_REQUIREMENTS D2.8). Run 24: real σ(M) (BBKS/tabulated, `mt7`) and Parkinson P08 Millennium calibration (`mt8`/`mt9`) are in. TreePM gravity, self-consistent accretion fraction F (P08 eq. 5), the `f_EC` variant, and tree→galaxy wiring remain the named upgrades.
- **Scope:** Unified multi-rate scheduler in `cosmogenesis-engine` coordinating background cosmology, structure, halos/galaxies, stars, and sampled planetary systems with documented synchronization/interpolation rules (AMUSE-style per-model cadence under a global monotone clock; CORE_REQUIREMENTS §5/§8), full event history (Phase 6B envelope), and migration-safe long-term checkpoints (plus safe snapshot retention).
- **Acceptance gate:** Multi-epoch causal sensitivity test (varying `Ω_m` or `H_0` alters collapse epoch, halo counts, star formation rate, and enrichment); restartability across every epoch boundary; large-jump semantics (`advance_by`) remain bitwise-identical to manual stepping across every epoch boundary.

### Phase 10 — Visualization & Distant Observation *(Priority 5 — CORE_REQUIREMENTS §4, §7)*
- **Groundwork (Run 22):** `cosmogenesis-viz` camera core implemented (SpaceEngine-informed: dual-coordinate positions, speed auto-tuning, log-distance autopilot, reversed-Z/log depth mappings, the eight §4 observation levels, screen-error LOD helper; purity pins v1–v9, v9 over live `Simulation` state). The acceptance gate below (renderer, 1-to-1 mapping, camera-independence over live simulation state) remains open.
- **Crates:** `cosmogenesis-viz` (or lightweight HTML/SVG/canvas or native reader depending strictly on exported snapshots).
- **Scope:** Read-only rendering of actual particle snapshots, halo catalogs, diagnostics time series, and event history. Zero invented/decorative objects. Hierarchical spatial octree with density-weighted per-node level-of-detail caps and sub-pixel error selection (Fraedrich et al. 2009 / Szalay-Aquarius design, CORE_REQUIREMENTS D2.6), covering the eight observation levels: universe as a whole → large-scale cosmic structures → galaxy clusters → individual galaxies → stellar systems → individual stars → planetary systems → individual planets. Observation is strictly separated from simulation: camera position/zoom/LOD never affect physics or object existence.
- **Acceptance gate:** Every rendered object maps 1-to-1 to a real record in a loaded snapshot file; `cosmogenesis-engine` has zero dependency on `cosmogenesis-viz`; camera/zoom changes leave simulation state byte-identical (observation is a pure read — named pin).
- **IMPLEMENTED (2026-12-17, Run 27).** Lightweight deterministic SVG
  renderer (`render::RenderFrame` + `render_svg`) over the 1:1
  `catalog` source-truth layer (snapshot background/particles + real FoF
  halos + extended history records) and the Fraedrich 2009 octree LOD
  (`octree`, sub-pixel τ selection, density-weighted caps). Gate pins
  v10–v15 all green (`tests/viz/observation_levels.rs`): 1:1 mapping,
  engine→viz zero-dependency, camera purity over live state, 8-level
  coverage (criteria 5 + 10), LOD determinism/caps/refinement, projection
  accuracy + deterministic SVG. Residual gaps: LIMITATIONS §15 (GPU
  renderer, merge-aggregates, orbit phases = named upgrades).

### Phase 11 — Scientific Validation & Performance *(Priority 5, plus continuous checks)*
- **Scope:** Formal convergence studies, reference-problem suite, long-duration stability runs, `criterion` benchmarks, cross-run reproducibility verification, and profiling-guided optimization. Final certification pass against the ten CORE_REQUIREMENTS §9 acceptance criteria, each with a named verification.
- **Acceptance gate:** Published error tables and measured throughput in `docs/VALIDATION.md`; every claim explicitly scoped to verified models and regimes; all ten §9 criteria marked satisfied or explicitly waived with reasons.

---

## 3. Practical Plan for the First Working Simulation (Milestone 1)

**Milestone 1** is reached at the end of **Phase 3** and consists of a single executable binary (`cosmogenesis`) that runs two cleanly separated, reproducible reference scenarios:

1. **Verification scenario (`configs/kepler_two_body.toml`):** Isolated Newtonian two-body orbit (`N = 2`, circular and `e = 0.5`) using KDK leapfrog, verifying force symmetry, momentum conservation, bounded energy oscillation, and `O(Δt²)` convergence.
2. **First cosmological simulation (`configs/first_cosmology.toml`):**
   - **Background:** Flat ΛCDM (Planck 2018 reference parameters: `H_0 = 67.4 km s⁻¹ Mpc⁻¹`, `Ω_m = 0.315`, `Ω_Λ ≈ 0.6849`, `Ω_r` from `T_CMB,0 = 2.72548 K` + `N_eff = 3.046`, `Ω_k = 0.0`) or Einstein–de Sitter (`Ω_m = 1.0`) for analytic comparison.
   - **Box:** Periodic comoving cube `L = 100 Mpc`, evolved from `z_init = 50` (`a ≈ 0.0196`) to `z_final = 0` (`a = 1.0`).
   - **Particles:** `N = 64` (`4³`) for fast CI unit/integration tests and `N = 512` (`8³`) for the interactive Milestone 1 demo run (collisionless total-matter macro-particles; radiation & dark energy strictly in the background Friedmann solver).
   - **Initial conditions:** Stage A demonstration ICs (regular cubic lattice + small reproducible `ChaCha20Rng`-seeded displacements, labeled `Demonstration`) AND a 1D sinusoidal Zel'dovich pancake mode (labeled `AnalyticBenchmark`) for quantitative growth validation.
   - **Gravity & integration:** Direct $O(N^2)$ periodic comoving gravity with Ewald summation + Plummer softening `ε = 0.1 L / N_side` (configurable), canonical comoving KDK leapfrog in `Δln a` steps (~200–400 steps).
   - **Outputs:** Console diagnostics (`step`, `t [Gyr]`, `a`, `z`, `H(a)`, `|p_tot|`, Layzer–Irvine residual, wall time), versioned JSON checkpoint(s) with SHA-256 checksum & RNG state, CSV diagnostic log, and chronological event log.
   - **End-to-end CLI flow:**
     ```bash
     cosmogenesis validate configs/first_cosmology.toml
     cosmogenesis init configs/first_cosmology.toml -o runs/demo/init.json
     cosmogenesis run --from runs/demo/init.json --steps 100 --checkpoint runs/demo/mid.json
     cosmogenesis resume --from runs/demo/mid.json --to-z 0.0 --checkpoint runs/demo/final.json --diagnostics runs/demo/diag.csv
     cosmogenesis stats runs/demo/final.json
     ```

> **IMPLEMENTED (2026-12-18, Run 28).** Scientific validation &
> performance pass complete. `tests/validation/reference_suite.rs`
> (`val1`–`val5`): formal convergence study on the kepler reference problem
> (energy-envelope metric, measured observed order 1.999/2.000 pinned in
> band `[1.5, 2.5]`), long-duration stability (2000-step bounded non-secular
> energy envelope, relative L drift ≤ 1e-10), cross-run sha256
> reproducibility digest (`96402a61…753bf4`, cross-process identical),
> reference-problem class contracts, bitwise checkpoint/event integrity.
> Measured throughput published from `crates/cosmogenesis-engine/benches/`
> `throughput.rs` (release; no wall-clock asserts in tests).
> `docs/VALIDATION.md` Run 28 carries the published error tables and
> throughput; `docs/CERTIFICATION.md` (new) maps all ten §9 acceptance
> criteria to named verifications with explicit waivers (GPU renderer,
> IC-fixture scope, SSE/BSE tracks, superseded upgrades). Phase 11 is the
> final roadmap phase; all ten criteria are marked satisfied or explicitly
> waived with reasons.

### Incremental Commit/Session Slices to Reach Milestone 1

| Slice | Target | Estimated Scope |
| --- | --- | --- |
| **1A** | Workspace manifest + `cosmogenesis-core` (units, constants, errors, IDs, metadata, `Vec3`) + `docs/PHYSICS.md` / `EQUATIONS.md` / `NUMERICAL_METHODS.md` / `CHANGELOG.md` | **Done (2026-12-16)** |
| **1B** | `cosmogenesis-cosmology` (FLRW params, `H(a)`, `z`, `t(a)`, `a(t)`, `χ(z)`) + analytic tests + `cosmogenesis-cli` (`validate`, `cosmology`) + `configs/default_universe.toml` | **Done (2026-12-16)** — Phase 1 complete |
| **2A** | `cosmogenesis-storage` (versioned `SnapshotV1`, TOML config, SHA-256 hash, atomic write + backup) + CLI `inspect` | **Done (2026-12-16)** |
| **2B** | `cosmogenesis-initial-conditions` (`ChaCha20Rng`, Stage A lattice, Zel'dovich 1D EdS pancake, explicit particles, mass/density checks) + CLI `init` + `R1`–`R4` tests | **Done (2026-12-16)** — Phase 2 complete |
| **3A** | `cosmogenesis-gravity` (`SoA` state, `CodeUnits`, isolated direct solver, KDK leapfrog, isolated diagnostics, `G1`–`G5`/`G8`) | **Done (2026-12-16)** |
| **3B** | `cosmogenesis-gravity` (Ewald periodic summation, canonical comoving KDK, Zel'dovich pancake & Layzer–Irvine tests, `G6`/`G7`/`G9`/`G10`) | **Done (2026-12-16)** |
| **3C** | `cosmogenesis-engine` (`Simulation`, timestep limiter, diagnostics, events, checkpoint/resume) + CLI `run`/`step`/`resume`/`stats`/`export` + integration tests | **Done (2026-12-16)** — Phase 3 complete (Milestone 1) |
| **4A** | `cosmogenesis-gravity` scalable periodic gravity (`fft3d` via `rustfft`, 3D FFT PM with CIC/TSC, hybrid P³M with TSC-PM + linked-cell PP, `PeriodicGravitySolver`/`ComovingSolver`), optional config/engine/CLI wiring, accuracy & `N = 4,096` / `32,768` benchmarks | **Done (2026-12-16)** |
| **4B** (legacy work-package ID) | `cosmogenesis-cosmology` general-FLRW linear growth `D(a)` & `f(a)`; `cosmogenesis-initial-conditions` EH98-based `PhysicallyMotivated` ICs (transfer function, `σ_8`, 3D FFT Hermitian GRF + 3D Zel'dovich) + `configs/planck_lcdm_box.toml` | **Done (2026-12-16)** |
| **4C** | `cosmogenesis-structure` (periodic/isolated linked-cell FoF halos, BFS unwrapping, binding check, `HaloCatalogV1`), `HaloId`, `HaloDetected` events, CLI `halos`, binary snapshot evaluation | **Done (2026-12-16)** |
| **4D** | Gate closure & clustering: isotropic 3D CIC `P(k)` (`clustering.rs`, `PowerSpectrumV1`, CLI `power-spectrum`), live `PeriodicHaloDetection` (`--halos-every`/`--halos-dir`), CLI `stats`/`export` PM/P³M support, CLI `cosmology` `D(a)`/`f(a)`, 8 new tests (4B/4C/4D + CLI), and full `docs/` gate sync (`EQ-35`–`EQ-45`, `PHYSICS.md`, verified refs, headers) | **Done (2026-12-16)** — Phase 4 complete |

## Application and evidence milestones (historical summary)

- **Causal universe workflow** — the `UniverseCoupler` was integrated into the normal CLI workflow (historical commit `82fdcd3`; legacy pins `u10a`, `u10b`).
- **Observation-data pipeline and rendering correction** — the historical Run 30 record reports pins `o1`–`o7`, `u10c`–`u10e`, `v16`–`v21`; diagnostic captures were inspected then, but are not retained under `reports/`. Coupler outputs exportable; galaxy properties observable; planet outcomes preserved; identities/provenance intact; no fabricated positions; checkpoint/restore preserves observation data; the background-circle rendering defect was repaired and inspected.
- **Interactive CPU-rendered viewer** — the historical Run 31 record reports pins `v22`–`v30`, `w1`–`w8`, previously inspected captures (not retained under `reports/`), and benchmark under `reports/benchmarks/`. The deliverable is a running, persistent interactive application: CPU software rasterizer (`cosmogenesis-viz::raster`, no GPU rendering API), free-fly camera, object browser (unplaced objects inspectable but not navigable), selection/inspector with real records/provenance, live simulation sync with pause/resume, deterministic CPU frames. SVG backends remain deterministic reference/regression renderers. These application milestones are distinct from scientific validation gates.
- **Named next scientific upgrade (queued):** extract live merger trees from
  the particle data (FoF/subhalo tracking with most-bound-particle identity)
  to unlock real galaxy positions (galaxies remain unplaced until then).
  Time-Flight and GPU rendering remain explicitly out of scope until directed.

## Structure formation and resolution validation (historical record)

The historical campaign record includes particle-only separation; unified FoF;
real 16³/32³ runs with P(k), D(a), and mass/resolution accounting; 13-mode
diagnostics; controlled experiments; viewer integration on evolved data;
regression pins s1–s9 and w20–w21; opt-in mode-keyed phase matching
(`phase_matched_rng`: 2044/2044 shared modes bit-identical across resolutions
— initialization-level identity, not paired evolved experiments); and field-
level IC amplitude verification with a discrete-lattice floor correction
(σ8 rescale within 1%).

The generated UI screenshot/transcript bundle previously referenced by older
records has been removed. The optional review harness is `tests/viewer/ui_review_session.py` and defaults to ephemeral output.

Future work (named, not claimed):
- Cross-resolution halo-mass convergence experiments (unresolved: the
  16³↔32³ halo counts differ at different membership floors and the
  low-mass end is ε-sensitive; a paired evolved design is required).
- 64³ evaluation after measured resource planning (32³ measured at
  83.7 s / 22 MB).
- Subhalo/unbinding refinement for merged-host catalogs; live lightcone
  interpolation and multi-panel rendering (earlier roadmap items remain).
