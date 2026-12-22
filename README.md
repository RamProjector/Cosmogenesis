# COSMOGENESIS

Historical reports and generated evidence are stored in `reports/archive.sqlite3`; use `python3 scripts/archive_reports.py extract` or `export` to restore an artifact. See [`docs/REPORT_ARCHIVE.md`](docs/REPORT_ARCHIVE.md) for details. Direct report paths cited below may refer to archived items rather than checked-out files.

A deterministic, modular Rust cosmological and universe-evolution simulation engine built with explicit scientific assumptions, strict phase gates, and unit-aware numerical calculations.

## Current Status

**Performance Gate A baseline complete (2026-12-19)** — reproducible 16³/32³/64³ workload matrix with per-phase wall instrumentation (deposit/FFT/Green/interp/short-range/Ewald), grid and solver studies, snapshot-IO and init timings, and the P13 pre-init memory estimator with executed budget-rejection paths. Key measured findings: the silent-default Ewald solver costs 315× PM at 16³; P³M short-range degrades quadratically when `pm_grid` under-resolves N (config guidance G ≈ 2–4× n_side); the mesh crossover at 32³ lies at G ≈ 64–128; spectral-gradient interpolation (4 inverse FFTs) dominates PM cost at G=64. Evidence: `reports/performance/{BASELINE,SCALING,MEMORY,OPTIMIZATION_HISTORY}.md` + machine-readable `reports/performance/machine/`. No optimization performed yet — the bottleneck register assigns each to a hard gate.

**Phase 1 milestone M-A2 complete (2026-12-19: realized-IC tree mass-variance)** — the Monte-Carlo EPS generator's `S(M)` is now the Eisenstein & Hu (1998) variance of the same transfer model the ICs use, σ₈-normalized and identity-sourced from the validated cosmology (mismatched declared identity is rejected; the former `PowerLawVariance{σ₈², slope 1.0}` placeholder is gone). Verified against an independent dense quadrature to 6.3e-5 max relative deviation; a BBKS shortcut was measured at 22.97 % deviation near 3e10 M☉ and rejected with the characterization pinned in `tests/science/variance_model.rs`. Demonstration (lattice) chains record an explicit reference-input fallback flag. **326 passing tests** (2 ignored manual/bench probes). Docs: `docs/PHYSICS.md` §11 tree-variance section.

**Structure formation and resolution validation** — real cosmological evolution to z = 0 with natural structure emergence (no pre-placed structures): `planck_lcdm_box.toml` runs at 16³ (10.7 s) and 32³ (83.7 s, 22 MB peak) with checkpoints, diagnostics, P(k), and particle-derived FoF catalogs at z = 50→0 (post-processing; in-run detection was off — `halos_detected=0` in every log is a configuration fact, not absence of structure). Particle mass derived from Ωm/ρ_crit/V/N in real units (9.70e12 M_⊙ at 16³; 1.21e12 at 32³) with per-threshold particle-count floors (10/20/32/50 particles) carried as candidate/empirical ranges — a minimum particle count is not a validated halo resolution (cross-resolution halo-mass convergence is unresolved; softening ε-sensitivity is ±2% on massive endpoints, ±25% low-mass). The IC Fourier field is directly validated against the input P(k) before any evolution (`cosmogenesis ic-diagnostics`: realized/target variance 1.013, Hermitian residual 0, σ₈-from-modes chain documented); Poisson V/N shot-noise subtraction is **invalid** for displaced-lattice ICs (zero-control floor ≈ 10⁻¹² Mpc³ vs V/N = 244 Mpc³ measured). Linear growth P ∝ D(a)² verified from raw band powers with a measured discrete-lattice floor correction at ≤0.4% per bin (2.114/1.612/3.408 vs theory 2.115/1.606/3.396; per-bin 2%/mean 1% bands) over k ≤ 0.12 Mpc⁻¹ — massive-halo growth is not used as linear-growth evidence; optional mode-keyed phases (`phase_matched_rng`) give 2044/2044 bit-identical shared modes across resolutions. Diagnostic controls: zero-amplitude (0 halos, mass-conserving), low-amplitude, and bitwise IC reproducibility. The live viewer displays the real evolved state (4096 particles + 23 FoF groups — statistical particle groupings, not resolved halos). The optional interactive review harness is `tests/viewer/ui_review_session.py`; prior screenshots and transcripts were removed at user request. Review outputs default to ephemeral `/tmp/cosmogenesis-ui-review`. Science report: `reports/science/structure_resolution_analysis.md`. `engine-web/` at the repository root is an isolated renderer experiment — it is not packaged or launched as the primary product (the primary products are the `cosmogenesis` CLI and `cosmogenesis-viewer`). Pins `s1`–`s9`, `w20`–`w21` added; all prior pins (o1–o7, u9–u10e, v1–v30, w1–w19) intact.

**Interactive CPU-rendered universe environment** — `cosmogenesis-viewer`: a persistent, continuously rendered interactive universe over the real simulation (SpaceEngine-like interaction on CPU software rendering — no GPU rendering API): free-fly camera (look/pan/zoom/adjustable speed/focus/approach/return/reset), compact object browser by category, selection/inspector with real observation records and provenance, live simulation synchronization with pause/resume, and a continuous frame loop presenting CPU-computed pixels. `cosmogenesis-viz::raster` (CPU rasterizer: perspective projection, f64 depth buffer, point/line/triangle, pick buffer, PNG encode; deterministic) and `cosmogenesis-viz::procedural` (`.kkrieger`-style procedural generation: deterministic parameters + cache keys, source-record provenance; assets are visual markers only, never fabricated science). CPU benchmark at 1280×720 (512–65,536 synthetic points): `reports/benchmarks/cpu_renderer_benchmark.md`. Historical renderer diagnostic captures were inspected in an earlier run but are not retained under `reports/`; persistent UI review screenshots were removed at user request. Pins `v22`–`v30`, `w1`–`w8`. **290 passing tests** (historical Run 31 record; not a current full-workspace result). The interactive application is the deliverable.

**Phase 5 complete (Slice 5A: Matter Components & Peebles Recombination Thermal History)** — `cosmogenesis-matter` (primordial `(X, Y, Z)` reference-BBN composition with bitwise closure and distinct baryon/CDM/radiation/dark-energy component budgets) and `cosmogenesis-cosmology::thermal_history` (Saha equilibrium, Peebles (1968) effective three-level-atom hydrogen recombination ODE that reduces **exactly** to Saha at equilibrium, visibility function with `z_* = 1079.2` vs Planck 2018 `1089.9 ± 0.2`, residual freeze-out `x_e ≈ 3.4 × 10⁻⁴`, Compton-coupled `T_b(a)` → adiabatic `∝ a⁻²`, integrated with an unconditionally stable exact frozen-coefficient exponential integrator), plus the `cosmogenesis recombination` CLI subcommand — **148 passing tests** (Run 12, 0 warnings, plus 1 ignored release benchmark). Peebles-era hydrogen-only fidelity: no `RECFAST`/`HyRec` 0.1 % precision is claimed (see `docs/LIMITATIONS.md`).

**Scalable periodic gravity, physically motivated initial conditions, FoF halos, and `P(k)`** — `cosmogenesis-core` (incl. `HaloId`), `cosmogenesis-cosmology` (incl. comoving drift/kick quadrature and general-FLRW linear growth `D(a)` & `f(a)`), `cosmogenesis-storage` (incl. optional `[integrator]`/`[output]`, `gravity_solver` / `pm_*` / `pppm_*`, `gaussian_zeldovich_3d`, and `code_units_si`), `cosmogenesis-initial-conditions` (lattice initialization, 1D EdS Zel'dovich pancake, explicit particles, and `PhysicallyMotivated` Eisenstein & Hu 1998 transfer function + `σ_8` + 3D FFT Hermitian GRF / 3D Zel'dovich initial conditions), `cosmogenesis-gravity` (isolated direct `O(N²)` + KDK leapfrog, and periodic comoving gravity via direct Ewald, 3D FFT Particle-Mesh `PmPeriodicSolver`, or hybrid TSC-PM + linked-cell `PppmPeriodicSolver`, plus canonical KDK leapfrog & Layzer–Irvine tracker), `cosmogenesis-structure` (deterministic linked-cell FoF halo finder, periodic BFS unwrapping, virial-radius proxy, Hubble-flow-corrected gravitational binding check `K + U < 0`, SHA-256-sealed `HaloCatalogV1`, and isotropic 3D CIC power spectrum `PowerSpectrumV1`), `cosmogenesis-engine` (`Simulation` lifecycle, fixed & adaptive CFL timestep control, diagnostics/NGP overdensity, chronological `EventLog` incl. `HaloDetected`, live `PeriodicHaloDetection`, atomic CSV/JSON export, 0-ULP checkpoint/resume), and `cosmogenesis-cli` (`validate`, `cosmology`, `init`, `inspect`, `run`, `resume`, `step`, `stats`, `halos`, `power-spectrum`, and `export` subcommands), plus **122 passing tests** (Run 11, 0 warnings, plus 1 ignored release benchmark).

| Crate / Component | Capability status |
| --- | --- |
| `docs/` (architecture, roadmap, physics, equations, validation, limitations, log) | Active |
| `cosmogenesis-core` (units, constants, errors, identifiers incl. `HaloId`, metadata, `Vec3`) | Implemented |
| `cosmogenesis-cosmology` (FLRW background: `H`, `E`, `z↔a`, `ρ_crit`, `Ω_i`, `q`, `t`, `t_L`, `χ`, `a(t)`, drift/kick factors, linear growth `D(a)`/`f(a)`) | Implemented |
| `cosmogenesis-storage` (TOML config schema v1, SHA-256 hashing, `SnapshotEnvelopeV1`, shared atomic I/O + backups) | Implemented |
| `cosmogenesis-initial-conditions` (`ChaCha20Rng`, lattice and explicit particle initialization, 1D EdS Zel'dovich, Eisenstein–Hu 1998 + 3D Zel'dovich) | Implemented |
| `cosmogenesis-gravity` (`CodeUnits`, isolated direct `O(N²)`/KDK, periodic Ewald, 3D FFT PM, hybrid TSC-PM/linked-cell P³M, canonical KDK, Layzer–Irvine) | Implemented (direct, Ewald, PM, P³M) |
| `cosmogenesis-structure` (FoF halo finder, periodic unwrapping, `R_{Δc}` proxy, `K + U < 0` binding check, `HaloCatalogV1`, isotropic 3D CIC `P(k)` `PowerSpectrumV1`) | Implemented |
| `cosmogenesis-engine` (`Simulation` lifecycle, fixed/adaptive CFL timestepper, diagnostics, `EventLog` + `HaloDetected`, `detect_halos` & `PeriodicHaloDetection`, CSV/JSON export, 0-ULP resume) | Implemented |
| `cosmogenesis-cli` (`validate`, `cosmology`, `recombination`, `init`, `inspect`, `run`, `resume`, `step`, `stats`, `halos`, `power-spectrum`, `export`) | Implemented |
| `cosmogenesis-matter` / `thermal_history` (composition, Peebles recombination) | Implemented |
| `cosmogenesis-stars` / `cosmogenesis-galaxies` / `cosmogenesis-geology` (remnants & SN, semi-analytic galaxies, planetary interiors) | Implemented components; causal integration remains incomplete |
| `cosmogenesis-universe` (multi-rate coupler, observation exports, FoF halo provider) | Implemented components |
| `cosmogenesis-viz` (SVG reference renderer + CPU rasterizer + procedural assets) | Implemented |
| `cosmogenesis-viewer` (live CPU-rendered universe environment) | Implemented |

See `docs/ROADMAP.md` for capability gates, `docs/MILESTONE_NAMING.md` for the descriptive milestone policy, `docs/LIMITATIONS.md` for feasibility boundaries, and `docs/RESEARCH.md` for consolidated research notes. Current summaries use descriptive names; alphabetic legacy identifiers remain only in compatibility paths or historical records.

## Toolchain & Building

- **Rust edition:** `2024`
- **MSRV / tested toolchain:** `1.85.1` (compatible with newer stable Rust releases)
- **Workspace root:** `cosmogenesis/`

```bash
cd cosmogenesis
cargo fmt --all -- --check
cargo check --workspace
cargo test --workspace
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo run -p cosmogenesis-cli -- validate configs/default_universe.toml
cargo run -p cosmogenesis-cli -- cosmology configs/default_universe.toml --z 0
cargo run -p cosmogenesis-cli -- init configs/first_cosmology.toml -o runs/demo/init.json
cargo run -p cosmogenesis-cli -- inspect runs/demo/init.json
cargo run --release -p cosmogenesis-cli -- run --config configs/first_cosmology.toml --from runs/demo/init.json --steps 100 --checkpoint runs/demo/mid.json
cargo run --release -p cosmogenesis-cli -- resume --config configs/first_cosmology.toml --from runs/demo/mid.json --to-z 0.0 --checkpoint runs/demo/final.json --diagnostics runs/demo/diag.csv --events runs/demo/events.json
cargo run -p cosmogenesis-cli -- stats runs/demo/final.json
cargo run -p cosmogenesis-cli -- halos runs/demo/final.json --output runs/demo/halos.json --events runs/demo/halo_events.json
cargo run -p cosmogenesis-cli -- export --format particles-csv -o runs/demo/particles.csv runs/demo/final.json

# Observation export + SVG reference renderer + live CPU environment:
cargo run --release --example render_demo -p cosmogenesis-viz -- runs/planck/z0.json runs/planck/render
cargo run --release -p cosmogenesis-cli -- observation runs/planck/z0.json -o runs/planck/export.json --overwrite
cargo run --release -p cosmogenesis-viewer -- --config configs/interactive_universe_demo.toml  # live environment at http://localhost:8801/
cargo run --release --example cpu_benchmark -p cosmogenesis-viz -- reports/benchmarks/cpu_renderer_benchmark.md

# Planck 2018 ΛCDM reference box (16^3 = 4,096, 100 Mpc, z = 50 -> 0, P^3M 64^3):
cargo run --release -p cosmogenesis-cli -- init configs/planck_lcdm_box.toml -o runs/planck/init.json
cargo run --release -p cosmogenesis-cli -- run --config configs/planck_lcdm_box.toml --from runs/planck/init.json --to-z 0.0 --checkpoint runs/planck/z0.json --diagnostics runs/planck/diag.csv --events runs/planck/events.json
cargo run -p cosmogenesis-cli -- power-spectrum runs/planck/z0.json --grid 16 --bins 8 --output runs/planck/pk_z0.json
cargo run -p cosmogenesis-cli -- recombination configs/planck_lcdm_box.toml
cargo run --release -p cosmogenesis-cli -- halos runs/planck/z0.json --softening-mpc 0.3125 --output runs/planck/halos_z0.json --events runs/planck/halo_events.json
```

> **Sandbox note:** Inside the Arena workspace sandbox, run Cargo with `CARGO_HOME=/home/user/.cache/cargo`, `CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target` (local `/dev/root` avoids slow JuiceFS FUSE linking), `XDG_CONFIG_HOME=/var/tmp/empty-config` (avoids a JuiceFS `ENOTDIR` lookup in `rustfmt`), and `/home/user/.cache/rust-tools/usr/bin` prepended to `PATH` when using the extracted GPG-verified Debian `rustfmt`/`rust-clippy` binaries. See `docs/ARCHITECTURE.md` for details.
