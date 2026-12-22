# Preset and Initialization Audit — Phase 0 Ground Truth

**Date:** 2026-12-19 · **Repo:** `55a776b`. All 13 configs read in full; CLI behavior executed.

## 1. Inventory (13 configs)

Root `configs/` (6):
| File | Purpose | IC type | L / n_side | z_init→z_end | seed | solver | dt mode |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `default_universe.toml` | background-only Planck-2018 flat ΛCDM (H0=67.4, Ωm=0.315, ΩΛ=0.6849, Ωb=0.0493, ns=0.965, σ8=0.811, Neff=3.046) | none | — | — | — | — | — |
| `first_cosmology.toml` | small ΛCDM run + `[universe_evolution]` demo | GaussianZeldovich3D | 100 / 8³ | 50→0 | 42 | default **Ewald** (no `gravity_solver` key) | fixed_dln_a 0.02, ε=0.1Δ |
| `kepler_two_body.toml` | isolated Kepler orbit test | ExplicitParticles (2 bodies, 1 au) | isolated | fixed dt 3.5e5 s | — | IsolatedDirect | fixed_dt, ε=0 au |
| `planck_lcdm_box.toml` | production-stage ΛCDM box | GaussianZeldovich3D | 100 / 16³ | 50→0 | 202604 | **pppm** n_grid=64 | fixed_dln_a 0.02, ε=0.05Δ |
| `stage_a_lattice.toml` | deterministic lattice fixture | UniformLatticePerturbed | 10 / 8³ | 50→0 | 42 | default Ewald | IC fixture (bench injects fixed_dt 5e12 s) |
| `stage_c_viewer.toml` | viewer demo + universe_evolution | UniformLatticePerturbed | 10 / 8³ | 50→0 | 42 | default Ewald | fixed_dln_a 0.08, ε=0.1Δ |

`configs/experiments/stage_d/` (7): `planck32.toml` (32³, seed 202604, pppm n_grid=64), `control_zero.toml` (σ8→1e-6 floor), `control_lowamp.toml`, `control_repro_a.toml`, `control_repro_b.toml` (bitwise IC repro), `softening_half.toml`, `softening_double.toml` (ε-sensitivity pair). All 32³ phase-matched family on the planck16 cosmology.

**Note:** there is no top-level `experiments/` directory; the path is `configs/experiments/stage_d/` (verified `find`).

## 2. Initialization pathway (executed + read)

```
cosmogenesis init <CONFIG> -o <OUT> [--overwrite]     # NO --quiet flag (executed: "unexpected argument")
  → load_and_validate_config                          # full schema + physical-unit validation
  → generate_initial_conditions (lib.rs:116)
      UniformLatticePerturbed → lattice.rs  (class Demonstration)
      ExplicitParticles       → explicit.rs
      GaussianZeldovich3D     → zeldovich3d.rs (class PhysicallyMotivated)
          transfer: EisensteinHu98::from_cosmology (transfer.rs:209)
          TransferModel: full BAO or no-wiggle
          σ8 normalization; GRF: ChaCha20 mode-keyed (phase_matched_rng)
          displacement: FIRST-ORDER Zel'dovich only
  → IC diagnostics (optional --ic-diagnostics/`ic-diagnostics` cmd)
      realized/target variance, Hermitian residual, σ8-from-modes chain
  → SnapshotEnvelopeV1 (fmt v1, checksums, atomic write)
```

CLI flag surface (executed earlier this session): `run`/`resume` accept `--quiet`; `init` does not (positional CONFIG + `-o/--output` + `--overwrite` only). `step` uses `--count`, also no `--quiet`. `halos` uses `--linking-length-b`. `export --format` ∈ {particles-csv, summary-json, snapshot-json}. `observation` requires `--output`.

## 3. Preset integrity findings

| Check | Result | Evidence |
| --- | --- | --- |
| All physics-bearing presets validate & init | PASS (12/13; `default_universe` intentionally non-init) | executed `init` sweeps earlier |
| Phase-matched family (planck16/32/controls) | shared mode-keyed phases; s9 2044/2044 identical | `tests/science/`, `runs/stage_d/` |
| `default_universe` cannot init | by design (no domain/IC); `init` rejects | executed |
| Keper preset uses au units + ε=0 | passes `AsSubtype` SI conversion (au→m, 1.495978707e11) | `storage/units.rs` |
| Solver default when unset | **Ewald** (`ComovingSolverConfig::default()`, `gravity/solvers.rs:256`) — first_cosmology/stage_c/stage_a hit O(N²) unless overridden | read + measured (see PERFORMANCE_AUDIT) |
| README "engine-web/ at the repository root" | false for this repo — it is at workspace root `/home/user/engine-web/`, untracked here | `git ls-files` empty; `ls` |
| Bench label "stage_a N=64" | wrong: `n_side=8` → N=512 | `benches/throughput.rs:62`, `stage_a_lattice.toml:44` |

## 4. Model-class labeling (provenance, §5/§14)

- `InitialConditionClass::{Demonstration, PhysicallyMotivated}` distinguishes lattice/explicit fixtures from the EH98 GRF pipeline — implemented and enforced (`zeldovich3d.rs:238` errors if a Zel'dovich config is not `PhysicallyMotivated`).
- Subgrid records carry `ModelIdentity`, `ProvenanceClass`, `PositionSource` — preserved in `ObservationExportV1` with `spatial_note`s (see SCIENCE_ARCHITECTURE_AUDIT F11).
- Velocity convention recorded per snapshot (`peculiar`/`canonical_comoving`/`proper`) — never silently labeled.

## 5. Verdict

Preset layer is **internally consistent and honestly labeled**; the two defects are cosmetic/documentation (bench label, README engine-web location) plus one design hazard: unset `gravity_solver` silently selects the most expensive solver (Ewald). Fix belongs in Phase 1/3 (solver-selection policy), not here — Phase 0 makes no behavior changes.
