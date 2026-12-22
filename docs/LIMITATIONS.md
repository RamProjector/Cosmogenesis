# COSMOGENESIS — Scientific Feasibility, Limitations & Risk Register

**Historical application status:** an interactive CPU-rendered viewer, procedural assets, and a 290-pass test record were described in the source text. This timestamp is future-dated relative to the 2026-12-16 audit and has not been independently reconciled. Use `docs/VALIDATION.md` and `docs/UNIVERSE_CHANGELOG.md` for current evidence status.

---

## 1. Current Implementation Status Summary

| Subsystem | Status | Notes |
| --- | --- | --- |
| `docs/` Phase 0–5A documentation | **Implemented** | Active and synced with Phase 5 complete (Slice 5A, Run 12) |
| `cosmogenesis-core` (units, constants, errors, IDs, metadata, `Vec3`) | **Implemented** (Phase 1A–4C) | Includes `MatterKind` & `HaloId`; 20 unit tests passing; `fmt`/`check`/`clippy`/`doc` clean |
| FLRW cosmology & linear growth (`cosmogenesis-cosmology`) | **Implemented** (Phase 1B, 3B, 4B) | Background (`H`, `E`, `z↔a`, `t`, `t_L`, `χ`, `a(t)`), comoving drift/kick factors, and general-FLRW Riccati linear growth `D(a)`/`f(a)`; 14 unit + 11 integration tests passing |
| Initial conditions & RNG (`cosmogenesis-initial-conditions`) | **Implemented** (Phase 2B, 4B) | `ChaCha20Rng`, Stage A `Demonstration` lattice, 1D EdS Zel'dovich pancake, explicit particles, and Stage B `PhysicallyMotivated` Eisenstein & Hu (1998) + `σ_8` + 3D FFT Zel'dovich ICs; 6 unit + 8 integration tests passing |
| Versioned storage & checkpoints (`cosmogenesis-storage`) | **Implemented** (Phase 2A–4B) | `schema_version = 1` TOML config (incl. optional `[domain]`/`[initial_conditions]`/`[integrator]`/`[output]`, PM/P³M solver fields, `gaussian_zeldovich_3d`) + canonical SHA-256, `SnapshotEnvelopeV1` (incl. `code_units_si`), shared `write_bytes_atomic` + `.bak` rotation; 5 unit + 6 integration tests passing |
| Gravity: direct, Ewald, PM & P³M (`cosmogenesis-gravity`) | **Implemented** (periodic scalable; isolated direct only; Phase 3A–4A) | Isolated direct `O(N²)` + Plummer + KDK, and periodic comoving Ewald (`O(N²)` reference), 3D FFT PM (CIC/TSC, `Spectral`/`FourthOrderFd`), and hybrid P³M (TSC `sinc⁻⁶` PM + linked-cell PP) + canonical KDK + Layzer–Irvine + `CodeUnits` (13 unit + 16 active integration + 1 ignored release benchmark); optional isolated Barnes-Hut octree deferred |
| Structure detection & clustering (`cosmogenesis-structure`) | **Implemented** (Phase 4C–4D) | Deterministic linked-cell FoF halo finder (BFS periodic unwrap, `R_{Δc}` proxy, Hubble-flow-corrected `K + U < 0` binding, `HaloCatalogV1`) and isotropic 3D CIC power spectrum `P(k)` (`PowerSpectrumV1`, linear/log bins, `sinc⁻⁴` deconvolution, generalized Poisson shot noise); 9 integration tests (`S1`–`S9`) |
| Engine, timeline, events (`cosmogenesis-engine`) | **Implemented** (Phase 3C–4D) | `Simulation` lifecycle, `pause_handle`, fixed/adaptive CFL timestepper, diagnostics CSV + NGP overdensity, `EventLog` (incl. `HaloDetected`), `detect_halos` & live `PeriodicHaloDetection`, atomic export, 0-ULP checkpoint/resume; 7 integration tests |
| CLI (`cosmogenesis-cli`) | **Implemented** (Phase 1B–4D) | `validate`, `cosmology` (incl. `D/D0`, `f(a)`), `init`, `inspect`, `run` (incl. `--halos-every`/`--halos-dir`), `resume`, `step`, `stats` (Ewald/PM/P³M), `halos`, `power-spectrum`, `export` (Ewald/PM/P³M); 7 integration tests (4 `cli_validation` + 3 `engine_cli`) |
| Matter & thermal history | **Implemented** (Phase 5A) | `cosmogenesis-matter` composition/component accounting (8 tests) + `thermal_history.rs` Peebles recombination & Compton `T_b` (11 unit + 6 integration + 2 CLI tests); hydrogen-only Peebles-era fidelity — **no** `RECFAST`/`HyRec` 0.1 % precision claimed; `z_* = 1079` vs Planck 2018 `1089.9 ± 0.2` |
| Stellar evolution | **Implemented** (Stage A: `cosmogenesis-stars`) | MS/RGB/AGB metallicity-resolved remnants & SN II/Ib/Ic/Ia; observational `resolved_stellar_mass`; 12 tests |
| Galaxy evolution | **Implemented** (Stage A: `cosmogenesis-galaxies`) | Semi-analytic single-zone; Monte-Carlo EPS hosts (exploratory, not claimed FoF-equivalent); 12 tests |
| Planetary formation & geology | **Implemented** (Stage B) | `planets` suite (14): 10 orbits (symplectic ≤1e-10), 16 thermal (Bruno/Trubitsyn), 2 planetary-mass/escape velocity; 6 geology unit tests |
| Multi-rate coupled evolution | **Implemented** (Stage A: `cosmogenesis-universe`) | Structure/galaxy/planetary operator cadences, event-dense history, live FoF halo provider; 8 `multi_rate_chain` tests |
| Visualization — SVG reference renderer | **Implemented** (Stage B: `cosmogenesis-viz`) | Deterministic backends `svg`/`svg_plus_stars`, `render_demo`, 21 pins (v1–v21) |
| Visualization — CPU rasterizer | **Implemented** (Stage C: `cosmogenesis-viz::raster`) | Perspective projection, depth buffer, point/line/triangle, pick buffer, PNG encode; deterministic CPU pixels; 9 pins (v22–v30) + CPU benchmark (`reports/benchmarks/cpu_renderer_benchmark.md`) |
| Procedural assets | **Implemented** (Stage C: `cosmogenesis-viz::procedural`) | Deterministic params + cache keys (`.kkrieger`-style generation only); assets reference source records; never fake science |
| Live universe environment | **Implemented** (Stage C: `cosmogenesis-viewer`) | Persistent CPU-rendered application: continuous frame loop, free-fly camera, selection/inspector, object browser, live simulation sync with pause/resume; 8 pins (w1–w8) |

---

## 2. Scientific Feasibility Assessment

Building a **single-domain, first-principles** simulator from the Big Bang to rocky planet geology is physically and computationally impossible on any machine. Building a **modular, causally linked, multi-scale Rust simulation engine** that uses exact numerical equations where tractable and honestly documented semi-analytic / sub-grid approximations across scale jumps **is** feasible.

### Dynamic-Range Gap (Why Multi-Scale Coupling Is Mandatory)

| Quantity | Observable Universe | Milky Way Halo | Sun-like Star | Earth-like Planet | Proton | Total Span |
| --- | --- | --- | --- | --- | --- | --- |
| Length (m) | `~4.4 × 10²⁶` | `~6 × 10²¹` | `~7 × 10⁸` | `~6.4 × 10⁶` | `~10⁻¹⁵` | `~41` orders (`~20` to planets) |
| Mass (kg) | `~10⁵³` | `~2 × 10⁴²` | `~2 × 10³⁰` | `~6 × 10²⁴` | `~1.7 × 10⁻²⁷` | `~80` orders (`~28` to planets) |
| Timescale (s) | `~4.4 × 10¹⁷` | `~10¹⁶` | `~10³` (dyn) – `10¹⁷` (MS) | `~10⁷` (orbit) | `~10⁻²³` | `~20` orders (macroscopic) |

No uniform spatial mesh, timestep, or particle mass can bridge `20+` orders of magnitude. Consequently:

- **Credibly solvable dynamically on this hardware (2 vCPUs, ~1.4 GiB free RAM):**
  - Homogeneous FLRW background evolution (`H(a)`, `t(a)`, `a(t)`, distances) to near machine precision (`10⁻¹²–10⁻¹⁴`).
  - Stiff/non-stiff 0D thermal history & Peebles (1968) effective 3-level hydrogen recombination ODE.
  - Small-`N` direct $O(N^2)$ Newtonian and Ewald-periodic comoving N-body gravity (`N ~ 2` to `~512–1,024`).
  - Moderate-`N` collisionless cosmological N-body once a Barnes-Hut tree or 3D FFT particle-mesh solver is added (`N ~ 10³–10⁵`; *order-of-magnitude expectation, not yet benchmarked*).
  - Small-`N` isolated planetary orbital stability tests (`N ~ 2–20`).
- **Feasible only as causally linked sub-grid / semi-analytic / 1D models:**
  - Halo-to-galaxy baryon accretion, cooling, star formation, feedback, and chemical enrichment.
  - Stellar population formation (IMF sampling) and parametric stellar evolution tracks + tabulated yields.
  - Protoplanetary disk evolution and planet formation prescriptions.
  - 1D parameterized planetary interior cooling, differentiation, and atmospheric escape/climate.

### Back-of-the-Envelope Scaling Estimates (Unbenchmarked)

*These are arithmetic pair/byte counts only — not demonstrated engine throughput.*

| Particle Count `N` | Unique Pairs `N(N-1)/2` | Approx. RAM (~128 B/particle) | Practical Solver Regime on 2 vCPUs |
| --- | --- | --- | --- |
| `64` (`4³`) | `2,016` | `~8 KB` | Direct $O(N^2)$ + Ewald (fast CI tests) |
| `512` (`8³`) | `130,816` | `~64 KB` | Direct $O(N^2)$ + Ewald (Milestone 1 demo; tabulate Ewald if slow) |
| `4,096` (`16³`) | `8,386,560` | `~512 KB` | Direct vacuum feasible; periodic requires PM or Barnes-Hut |
| `32,768` (`32³`) | `536,854,528` | `~4 MB` | Requires PM (`32³–64³` FFT) or Barnes-Hut |
| `262,144` (`64³`) | `3.44 × 10¹⁰` | `~32 MB` | PM / TreePM only; JSON snapshots too large for workspace snapshot cap |

---

## 3. Features That Cannot Realistically Be Simulated at the Intended Scale

COSMOGENESIS will **not** claim to simulate the following ab initio:

1. **Quantum gravity, cosmic inflation, baryogenesis, or electroweak/QCD phase transitions.** The simulation begins in a classical, homogeneous FLRW background (plus classical perturbations once past the early radiation era).
2. **Individual fundamental particles or real stars inside a cosmological box.** Even a single Milky Way halo contains `~10¹¹` stars and `~10⁶⁸` baryons; cosmological N-body particles are collisionless phase-space macro-particles (`~10⁸–10¹² M_☉` each).
3. **Full Big Bang nucleosynthesis (BBN) reaction networks** inside the 3D universe. Primordial `(X, Y, D/H, Z)` will be supplied as documented reference parameters unless a standalone homogeneous 0D nuclear ODE network is added later.
4. **Full 0.1%-precision multi-level radiative recombination** (e.g., `HyRec`/`CosmoRec` with helium recombination, radiative transfer distortions, and two-photon Raman scattering). Phase 5 targets the Peebles (1968) effective three-level hydrogen ODE.
5. **Full general relativity / 3D numerical relativity** (Einstein field equations, horizon-scale relativistic perturbations, gravitational-wave emission, frame dragging, black-hole merger ringdown). Local gravity uses Newtonian dynamics in the sub-horizon weak-field comoving approximation; dark energy is strictly a homogeneous background term `Ω_Λ`.
6. **Full 3D cosmological radiative magnetohydrodynamics (RMHD)** (shocks, turbulence, magnetic fields, reionization radiative transfer, molecular-cloud chemistry, and dust physics) in a cosmological volume.
7. **Resolved individual star formation or 3D stellar hydrodynamics** (convection, rotation, magnetic dynamos, neutrino-driven core-collapse supernovae, r-process nucleosynthesis, 1D Henyey nuclear-network integration across millions of stars).
8. **Ab initio protoplanetary dust-to-planet accretion** (evolving `~10⁴⁰` micron grains through coagulation, streaming instability, pebble accretion, and 3D disk-planet migration simultaneously with cosmic expansion).
9. **3D planetary geodynamics and climate** (mantle convection, self-consistent plate tectonics, magnetohydrodynamic core dynamos, 3D coupled ocean–atmosphere GCMs, or photochemistry).
10. **Abiogenesis, biospheres, or confirmed habitability.** Orbital/flux placement (e.g., habitable-zone boundaries) will never be labeled as confirmed habitability.

---

## 4. Environment & Tooling Limitations

1. **`rustfmt` and `cargo clippy` are not preinstalled system-wide:** The sandbox ships Debian-packaged `rustc 1.85.1` and `cargo 1.85.1` without `rustup`, `rustfmt`, or `clippy`, and `sudo` requires a password. **Mitigated (2026-12-16):** Exact ABI-matching Debian 13 `trixie` packages (`rustfmt` and `rust-clippy`, `1.85.1+dfsg1-1+deb13u1`, 5.5 MB download / 21 MB unpacked) are fetched via GPG-verified non-root `apt-get` and extracted into `/home/user/.cache/rust-tools`. Because `.cache/` is excluded from persisted snapshots, a fresh container restore may need to re-run that ~3 s extraction.
2. **Toolchain age vs. 2026 crate ecosystem:** `rustc 1.85.1` (March 2025) is ~21 months old relative to 2026-12-16 (latest upstream stable as of 2026-11-27 is `1.100.1`). `edition = "2024"` and `resolver = "3"` (MSRV-aware) are active; dependencies must still be checked against `1.85.1` (e.g., `sha2 0.11.3` needs `1.88`, `criterion 0.8.2` needs `1.86`, `nalgebra 0.35.0` needs `1.89`).
3. **1.9 GiB RAM / 0 B swap & `tmpfs` `/tmp`:** `/tmp` is a `992 MiB` RAM-backed `tmpfs` and must not hold large toolchains or build trees. Keep dependencies minimal and avoid heavy LTO.
4. **JuiceFS linking latency & snapshot cap (~128 MB):** Linking proc-macros (`libserde_derive.so`) directly under `/home/user/cosmogenesis/target/` on JuiceFS stalls GNU `ld` (`>180 s` timeout observed), and `rustfmt` hits `Not a directory (os error 20)` probing missing `~/.config/rustfmt/.rustfmt.toml`. Use `CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target` (local `/dev/root`), `CARGO_HOME=/home/user/.cache/cargo`, and `XDG_CONFIG_HOME=/var/tmp/empty-config`. Because `target/` and `.cache/` are excluded from snapshots, `Cargo.lock` stays committed for reproducible rebuilds.
5. **No `rustup` enforcement of `rust-toolchain.toml`:** `rust-toolchain.toml` documents the intended `1.85.1` toolchain for external users but is not read by Debian's `/usr/bin/cargo`.
6. **Unmaintained `bincode`:** `bincode 3.0.0` is an unmaintained stub (verified 2026-12-16) and must not be used.
7. **No GitHub connector or local `.git`:** Arena reports `github` as `unsupported`, and `/home/user` has no `.git` directory or `git config`. `.gitignore` is provided so the user can attach their own Git repository without fabricated commits or remotes.

---

## 5. Major Numerical Risks & Risk Register

| ID | Risk | Severity | Likelihood | Mitigation |
| --- | --- | --- | --- | --- |
| **R1** | **Coordinate / unit confusion** (mixing proper `r` vs. comoving `x`, `t` vs. `η`, `v_pec` vs. `p = a² ẋ`, or applying isolated Newtonian gravity to an expanding universe) | Critical | Medium | Separate `#[repr(transparent)]` newtypes in `cosmogenesis-core`; distinct `IsolatedNewtonian` and `ComovingPeriodic` solver modes; never accept raw `f64` across public APIs. |
| **R2** | **Non-symplectic cosmological stepping & adaptive timestep drift** (naive comoving leapfrog or naive variable `Δt` breaks symplecticity and causes secular energy drift; Quinn et al. 1997) | High | High | Use canonical comoving KDK (`p = a² ẋ`) with exact/high-order drift (`∫dt/a²`) and kick (`∫dt/a`) factors; start with constant `Δln a` / `Δt`; monitor Layzer–Irvine residual; document symplecticity loss whenever adaptive `Δt` is active. |
| **R3** | **Periodic boundary error (minimum-image truncation)** (MIC gives anisotropic forces and omits background subtraction, causing unphysical fundamental-mode growth; Hernquist, Bouchet & Suto 1991) | High | Medium | Implement Ewald summation for direct periodic gravity (Phase 3) with background subtraction and test zero-force on a uniform lattice + convergence in `(r_cut, k_cut)`. |
| **R4** | **Close-encounter singularities & two-body relaxation** (unsoftened `1/r²` diverges; small-`N` cosmological runs suffer artificial collisional scattering) | High | High | Mandatory Plummer softening `ε > 0` (configurable, validated `ε > 0`); detect & log/clamp timesteps when minimum separation drops below `ε`; explicitly document relaxation limits of low-`N` runs. |
| **R5** | **Floating-point scale distortion & catastrophic cancellation** (squaring SI distances/masses `~10²² m`, `~10⁴⁰ kg`; subtracting near-equal periodic lattice terms or `1 + z` at very small `a`; Ewald cancellation near `r = 0`) | High | Medium | Convert to `O(1)` internal code units inside `cosmogenesis-gravity`; compute `z = 1/a - 1` cleanly and validate `a > 0`; use `erfc` and series expansion around `r → 0` in Ewald real-space term; integrate `t(a)` with transformed variable near `a = 0`. |
| **R6** | **Friedmann domain errors (`E(a)² ≤ 0`)** (certain closed/negative-`Ω_Λ` cosmologies bounce, recollapse, or have no Big Bang, yielding `NaN` in `sqrt`) | Medium | Medium | Explicitly check `E(a)²` across the domain; return structured `CosmologyError::InvalidExpansionRegime` (never `NaN`) for unsupported turnaround/no-Big-Bang parameters until dedicated turnaround handling is built. |
| **R7** | **Quadrature inaccuracy near `a → 0` and root-finding failure in `a(t)`** (`da / (a H(a))` spans many decades from `a = 10⁻¹⁰` to `1`) | Medium | Medium | Integrate `t(a)` in `u = ln a` (or split at radiation–matter equality) with adaptive Gauss–Kronrod / Richardson quadrature and analytic asymptotic tail for tiny `a`; invert `a(t)` with strictly bracketed bisection/Brent root-finding. |
| **R8** | **Two-body/discrete lattice noise & non-ΛCDM initial conditions** (Stage A random perturbations produce shot-noise clustering, not a real ΛCDM matter power spectrum) | Medium | High | Tag Stage A ICs as `InitialConditionClass::Demonstration`; add Eisenstein–Hu + Zel'dovich only in Phase 4 (`PhysicallyMotivated`); keep a 1D Zel'dovich pancake benchmark for clean validation. |
| **R9** | **Non-determinism from parallelism, hash maps, or float formatting** (`HashMap` iteration order is randomized; parallel float reductions vary with thread schedule; `f64` text drift) | High | Medium | Use `BTreeMap` and `ParticleId`-sorted `Vec`s; single-threaded canonical order as deterministic baseline; use `ChaCha20Rng` with serialized state; test bit-exact JSON round-trip and checkpoint resume reproducibility; reject `NaN`/`Inf`. |
| **R10** | **Stiff ODEs in thermal history / recombination** (Phase 5 Peebles ODE is tightly coupled at `z ≳ 1500` where recombination/photoionization rates vastly exceed `H(z)`) | Medium | High | **Resolved (Slice 5A):** explicit RK4 confirmed unstable and abandoned; exact frozen-coefficient exponential integrator (Strang-split, stable deviation-form Riccati + Compton relaxation, `EQ-52`) is unconditionally stable and pinned by convergence + bitwise-determinism tests (Run 12). |
| **R13** | **Recombination model-fidelity spread** (Peebles-era implementations disagree at the `~5–8 %` level in `x_e` crossings and freeze-out — `α_B` fit choice, `β₂` degeneracy bookkeeping, and C-factor channel coverage all shift `z_*` by tens) | Medium | High | Pin every rate to an attributed fit (PBB91 `α_B`, Peebles 1968 C-factor); require the ODE to reduce exactly to Saha at equilibrium; report `z_* = 1079` alongside Planck 2018 `1089.9 ± 0.2` and Caltech-summary crossings (`1210/980/820` vs ours `1273/1063/882`); claim Peebles-era fidelity only — never `RECFAST`/`HyRec` precision. |
| **R11** | **Snapshot corruption or schema drift** (crashing mid-write overwrites the sole checkpoint; changing struct fields silently breaks old files) | High | Medium | Mandatory `format_version`, SHA-256 payload checksum, `deny_unknown_fields` on versioned envelopes, atomic temp-file write + backup rotation, explicit migration errors. |
| **R12** | **Scope creep & unverified MSRV dependencies** (building empty stubs or adding crates requiring `rustc > 1.85.1`) | Medium | High | Enforce strict phase gates, zero empty modules, and crates.io MSRV verification before every `Cargo.toml` edit. |

---

## 6. Deferred TODOs / Open Items

- **Phase 1 cosmology scope boundaries:** Massless-neutrino `Ω_r` only (no `Σm_ν` transition); no contracting/recollapse branch beyond `a_turn`; no `D_M`, `D_A`, `D_L`, or conformal time `η` yet; `redshift::from_scale_factor` rejects extreme `a` where `(1 - a) / a` rounds to `-1.0` (`a ≳ 10¹⁶`) or overflows (`a ≲ 10⁻³⁰⁸`) in `f64`; no dynamical dark energy `(w_0, w_a)`.
- **Phase 2A storage scope notes:** `payload_sha256` covers the canonical compact JSON of `SnapshotPayloadV1` (not the outer `software_version` metadata header field, which is informational); `format_version` and `checksum_algorithm` are checked strictly against exact constants. JSON snapshots are intended for small/medium runs (`N ≲ 10⁴`; measured `133,345` bytes pretty JSON for `N = 512`); `OverwriteWithBackup` buffers the previous snapshot in memory via `fs::read` while creating `<path>.bak` and keeps one `.bak` generation. `sync_dir_best_effort` treats `InvalidInput`/`Unsupported`/`PermissionDenied` on directory `fsync` as non-fatal for virtual/network filesystems. Bit-exact round-trip and live `ChaCha20Rng` resume (`R4`) are verified on `x86_64` Linux (not yet cross-platform across architectures or `libm` implementations for transcendental `ln`/`sqrt`/`sin_cos`).
- **Phase 2B initial-conditions scope & scientific caveats:**
  - **Demonstration `uniform_lattice_perturbed` ICs are NOT calibrated ΛCDM initial conditions.** They apply seeded uncorrelated Gaussian displacements/velocities (plus an optional single 1D sinusoid) on a cell-centered cubic lattice, giving white-noise / shot-noise displacement power rather than a physical cosmological matter power spectrum. They are strictly tagged `InitialConditionClass::Demonstration` (and `ModelKind::Demonstration` inside the snapshot's `model_kinds` map).
  - **EH98-based `gaussian_zeldovich_3d` initial conditions — empirical-fit and 1LPT limits:** Uses Wayne Hu's Eisenstein & Hu (1998) baryonic+CDM fitting formula (`tf_fit.c`, tagged `ModelKind::EmpiricalFit`), **not** a full Boltzmann solver (CAMB/CLASS). For Planck 2018 parameters, EH98 Eq. (4) yields `z_d ≈ 1020.7` and `r_s ≈ 150.77 Mpc` (~3.7% / ~2.5% offset from `RECFAST`/`CAMB` `z_d ≈ 1060`, `r_d ≈ 147.09 Mpc`), fixes `N_eff = 3.04`, treats neutrinos as massless, uses a single total-matter transfer function `T = f_b T_b + (1 - f_b) T_c`, and applies first-order 1LPT Zel'dovich displacements (not 2LPT; start at sufficiently high `z` where `max_disp ≪ 0.5 Δq` to avoid transients). Requires explicit `omega_b` and `t_cmb_0_k` in `[cosmology]` with no silent fallback.
  - **Phase 4C FoF halo finder (`cosmogenesis-structure`) limits:** Uses standard isotropic Friends-of-Friends percolation (Davis et al. 1985), which can occasionally bridge closely neighboring halos. `virial_radius_proxy_*` is the spherical-overdensity **proxy** `R_{Δc} = (3 M_FoF / (4 π Δ_c ρ_crit(a)))^{1/3}` computed from total FoF mass, **not** a re-centered spherical-overdensity (SO) mass integration or substructure unbinding (`SUBFIND`/`ROCKSTAR`). Binding (`K + U < 0`) evaluates isolated Plummer-softened pairwise self-potential `U` (excluding external tidal fields and thermal energy) plus local Hubble flow `H(a) r_phys`, and skips exact `O(k²)` potential evaluation (`is_bound = None`) for groups exceeding `binding_exact_limit` (default `4,096`).
  - **Phase 4D isotropic 3D power spectrum (`cosmogenesis-structure/src/clustering.rs`) limits:** Uses single-grid CIC (`p = 2`) mass assignment with optional `sinc⁻⁴` deconvolution; does **not** remove Nyquist aliasing via interlaced grids or iterative Jing correction (quantitative comparisons are most reliable at `k ≲ 0.5 k_Nyq`). Reports both `power_raw_mpc3` and `power_shot_subtracted_mpc3` using `P_shot = V Σ (m_i / M)²`; because quiet Zel'dovich perturbed lattices carry sub-Poisson shot noise, `P_sub` can be negative at high `z` (inspect `P_raw` there).
  - **Snapshot serialization format (evaluated Phase 4C):** `SnapshotEnvelopeV1` uses SHA-256-sealed JSON (`~174–175 B/particle` compact: `714 KB` at `N = 4,096`, `5.72 MB` at `N = 32,768`; `~303 B/particle` pretty). A custom binary `SnapshotV2` format is deferred until `N ≳ 64³` (`~45.7 MB` compact each) multi-checkpoint campaigns threaten the `128 MB` turn-end snapshot cap.
  - **`zeldovich_pancake_1d` is restricted to flat matter-only Einstein–de Sitter (EdS)** (`Ω_m = 1`, `Ω_r = Ω_k = Ω_Λ = 0` within `1e-12`) where `D(a) = a` and `f = 1` are exact, and strictly to pre-shell-crossing (`a_init < a_cross`) with `n_side >= 2 * mode + 1`. Non-EdS cosmologies are rejected explicitly for the 1D EdS benchmark (general-FLRW `D(a)` is implemented in `cosmogenesis-cosmology/src/growth.rs` and used by Stage B `gaussian_zeldovich_3d`).
  - **Optional `[integrator]` and `[output]` tables (added in Slice 3C):** Both are optional in `schema_version = 1` (`deny_unknown_fields`) and omitted when `None`, so `configs/default_universe.toml` and `configs/stage_a_lattice.toml` retain identical canonical SHA-256 digests.
  - **Particle cap:** `MAX_CONFIG_PARTICLES = 64³ = 262,144` guards against runaway allocation from untrusted configs (and practical JSON snapshots remain much smaller, `N ≲ 10⁴`).
  - **Cross-platform `libm` note:** `DeterministicRng` uses Rust std `f64::ln`, `sqrt`, and `sin_cos` inside Box–Muller (and `lattice.rs` / `zeldovich.rs` use `sin`). Bit-exact reproducibility is verified within a single platform/toolchain (`x86_64` Linux glibc); cross-platform `libm` rounding differences of `≤ 1 ULP` in transcendental functions are possible if snapshots are regenerated from TOML on a different OS/architecture (reloading an existing snapshot JSON remains bit-exact via `serde_json/float_roundtrip`).
  - **CLI pure-PM assignment note:** `PmPeriodicSolver::new_with_assignment` exposes `PmAssignment::Tsc` in Rust, while the CLI/config pure-PM solver uses `Cic` (default) and `PppmPeriodicSolver` always uses `Tsc` (`sinc⁻⁶`). *(The stale `bad_cmb_raw` test comment in `tests/reproducibility/snapshot_storage.rs` was fixed in Slice 4D.)*
- **Phase 3A/3B & 4A gravity scope notes:**
  - **Solver availability (Phase 4A):** `IsolatedDirectSolver` / `step_kdk_isolated` (`CoordinateFrame::IsolatedCartesian`, direct `O(N²)` only — no Barnes-Hut octree yet) and `CoordinateFrame::ComovingPeriodic` (`EwaldPeriodicSolver` reference `O(N²)`, `PmPeriodicSolver` 3D FFT `O(N + N_g³ log N_g)` with CIC/TSC assignment and `Spectral` or `FourthOrderFd` gradient, and `PppmPeriodicSolver` hybrid TSC-deconvolved `sinc⁻⁶` PM + 3D linked-cell short-range PP) are strictly separated at the type level (`GravState` vs. `ComovingState`) and dispatched via `ComovingSolver`.
  - **PM & P³M accuracy and softening constraints:** Pure unsmoothed PM (`PmPeriodicSolver`) has spatial force resolution limited by grid spacing `h = L / N_g` (no sub-cell `1/r²` softening) and includes cell-crossing mesh self-potential variation in `U_com`, so `LayzerIrvineTracker` residuals are much larger than in P³M/Ewald (use `smoothing_cells ≥ 1` or P³M when discrete particle-sheet shot noise matters). `PppmPeriodicSolver` requires `ε_u < r_cut_u = (r_s · cutoff_factor) / N_g < 0.5` and uses TSC (`p = 3`) deconvolution to cut aliasing by ~30–55× vs CIC; at default `(r_s = 1.25, cutoff_factor = 4.5, Spectral)`, matched force-error median vs Ewald is `2.44e-3` (`N = 64`, `ε = 0`) and `4.46e-3` (`N = 512`, `ε = 0.005 L`), tightening to `6.68e-4` / `1.23e-3` under `high_precision` `(1.5, 5.5, Spectral)`. Because `PppmPeriodicSolver` reuses the Ewald-screened Plummer kernel with `α = N_g / (2 r_s)`, hold `N_grid` and `(r_s, cutoff_factor)` constant across a run when `ε > 0`. Both PM and P³M remain single-threaded (`RefCell` scratch buffers: `Send`, `!Sync`) for deterministic `0`-ULP reproducibility.
  - **Ewald-screened Plummer `α`-coupling when `ε > 0`:** `EwaldPeriodicSolver` replaces `|s|` by `√(s² + ε_u²)` in the real-space `erfc(α s_ε)/s_ε` kernel uniformly across `n = 0` and `n ≠ 0` so forces remain strictly conservative and `C^∞`-smooth across minimum-image faces `|d_i| = 0.5` (avoiding even-`N` lattice asymmetry). For `ε = 0`, potentials and forces are strictly `α`-independent; for `ε > 0`, screening introduces an `O(α³ ε_u²)` coupling to `α`, so keep `ε_u ≪ 1/α` and hold `EwaldParams` constant across a run and its checkpoints.
  - **Layzer–Irvine zero-crossing of `U_com`:** Perturbed-lattice initial conditions start with positive `U_com` (Wigner lattice self-potential) and cross `U_com = 0` as structure collapses. Dividing the raw Layzer–Irvine residual by instantaneous `|U_com|` (`LayzerIrvineStatus::relative_residual`) can spike sharply near that zero-crossing (`1.566e-1` in `G10` while `max|res|/|ΔU_com| = 1.971e-3`); prefer `relative_to_delta_u` across the lattice-to-collapse transition. Also note `ComovingDiagnostics::virial_ratio` includes the constant lattice self-energy in `U_phys`.
  - **Softening `ε = 0` permitted only for analytic benchmarks:** `PlummerSoftening::unsoftened()` exists for collision-free analytic tests (`G1`, `G3`–`G7`) and returns `GravityError::ZeroSeparation` if `r² + ε² == 0`. General engine/cosmological configs require `ε > 0` (`allow_zero_softening = true` is restricted to `analytic_benchmark`).
  - **Mid-step error rollback & expanding-only comoving steps:** `step_kdk_isolated` and `step_kdk_comoving` validate arguments and `StepCount` before mutating state; on mid-step `ZeroSeparation` or overflow, `time_code`/`scale_factor` and `step` are not incremented and `accelerations_valid` is cleared — callers must reload the last checkpoint. `step_kdk_comoving` currently requires strictly expanding steps `a_next > a_start` only (no contracting/recollapse integration yet).
  - **Arbitrary vs. power-of-two `CodeUnits`:** Non-power-of-two scales (e.g. `CodeUnits::solar_au()`) may incur `≤ 1 ULP` drift on `(x * L) / L` SI round-trips (and `ComovingState::{from_si, to_si}` clamps rounded `>= L` coordinates to `0.0`). `CodeUnits::from_si_particles_exact_roundtrip` and `from_comoving_box_exact_roundtrip` give 0-ULP round-trips for normal operands when the same scales (persisted in `SnapshotStateV1::code_units_si` by `cosmogenesis-engine`) are reused across checkpoint resume.
  - **Fixed-timestep symplecticity only:** `step_kdk_isolated` (constant `Δt`) and `step_kdk_comoving` (constant `Δln a` or fixed step schedule) are symplectic; `AdaptiveCfl` (Slice 3C) breaks exact symplecticity.
  - **Direct `O(N²)` scaling:** Intended for `N ≲ 1,024` (single-threaded canonical pair order for determinism; in unoptimized debug mode, `8³ = 512` × 40 Ewald steps takes `~15 s`, and `first_cosmology.toml` runs at `~0.37 s/step` — use `--release` for full 197-step runs).
- **Phase 3C engine & CLI scope notes:**
  - **Adaptive CFL is time-reversible but not symplectic:** `TimestepController::AdaptiveCfl` scales `Δt` from `√(2 η ℓ / a_max)` (isolated) or `√(2 η ℓ_com a³ / |g_com|_max)` (comoving), then symmetrizes via the step-size equation `2hh′/(h + h′) = τ` (`timestep::solve_reversible_step`; Binney & Tremaine §3.4) — so the step sequence retraces exactly under time reversal (pinned by `g13_adaptive_kepler_step_sequence_is_time_reversible`) as long as no clamp fires. Min/max clamps (`[min_dt_s, max_dt_s]`, `[min_dln_a, max_dln_a]`) and `target_stop` landings are one-sided and break that symmetry; exact leapfrog symplecticity is still lost (`Initialized.symplectic = false`). Use `FixedDt` or `FixedDlnA` for symplectic baseline runs.
  - **Layzer–Irvine integral across resume:** `LayzerIrvineTracker` restarts accumulation of `∫ K_pec da` from each resumed checkpoint epoch (not persisted inside `SnapshotStateV1`); particle state and `payload_sha256` resume remains 0-ULP bit-identical.
  - **Coarse NGP RMS overdensity:** `compute_ngp_rms_overdensity` uses `N_g = clamp(⌊(N/8)^{1/3}⌋, 2, 16)`. On `first_cosmology.toml` (`8³` cell-centered lattice binned onto `4³`), small displacements (`max_disp < 0.5 dq`) do not cross coarse cell boundaries, so `σ_δ ≈ 1.78e-15` initially until gravity pulls particles across cell faces.
  - **Zero-softening guard:** `allow_zero_softening = true` is strictly restricted to `initial_condition_class = "analytic_benchmark"`.
  - **CSV export scope:** Diagnostics and particle CSV exports emit strict numeric values and ASCII labels directly via `cosmogenesis_storage::write_bytes_atomic` (no `csv` crate dependency); arbitrary quoted user strings are intentionally absent from exported CSV schemas.
- **MSRV policy:** MSRV remains pinned at `1.85.1` (default kept; compatible with both this sandbox and upstream `1.100.1+`).
- Optional: if the user wants a repository linked or cloned inside `/home/user/cosmogenesis`, they can share a public repo URL or initialize/push from their local machine (Arena has no GitHub connector).
- `Vec3::dot`, `norm_sq`, `norm`, `distance_sq`, and `distance` return unchecked `f64` (can overflow above `~10¹⁵⁴`); `cosmogenesis-gravity` enforces `O(1)` internal `CodeUnits` and chained-`hypot` norms in inner solvers/diagnostics.
- No `examples/` programs exist yet (deferred; runnable end-to-end workflows live in `configs/*.toml` and the `cosmogenesis` CLI documented in `README.md`).
- No license field is set in `Cargo.toml` (`publish = false`); add one if the project will be distributed. **Resolved 2026-12-16:** MIT license chosen (matches the project repository `https://github.com/RamProjector/Cosmogenesis`); `LICENSE` added and `license = "MIT"` set workspace-wide.
- Upstream repository: `https://github.com/RamProjector/Cosmogenesis` (MIT). The workspace was `git init`-ed with `origin` set to this remote and an initial commit created; pushing requires the owner's credentials from their own machine or an authenticated session (Arena has no GitHub connector).
- Improvement/fix research survey for the delivered features: `docs/RESEARCH.md` §4 (P0–P3, cited).

## 7. [I4] v2 Stated Gaps (Run 14)

- **No multi-rate gravity yet.** The rung schedule, change rules, and criterion trait are scaffolding; the gravity solver still uses one global step. Multi-rate kicks land with [I4]'s Phase 9 gate.
- **No exact rung-schedule palindrome guarantee.** State-local change rules + `|Δr| ≤ 1` + target attraction cannot produce an exact forward/backward schedule identity (block steps also reference absolute time — Dehnen 2017). Pinned instead: rule conformance, determinism, criterion symmetry. The G13-style trajectory-reversal test over rungs is the named follow-up at multi-rate gravity.
- **Custom subgrid-operator state is not checkpointed.** `SubgridOperator` implementations own state outside snapshots; operators with state will need snapshot fields before real subgrid physics (Phase 6+) uses them.
- **Milestone copies double checkpoint I/O** at milestone steps (deliberate cost for the long-term retention level; Young/Daly `√(2μC)` guidance in NUMERICAL_METHODS §13).
- **Rung criterion is acceleration-only for now.** The tidal criterion (Grudić & Hopkins (2020)) and adaptive force updates are deferred to the first star-cluster science case, per §9.

## 8. Pass-2 Stated Gaps (Run 15)

- **Bitwise determinism is scoped to same target/toolchain.** Transcendentals (`sin/exp/ln/powf`) differ ≤ 1 ulp across platform libms, so digest pins hold on the same binary/machine; cross-platform runs agree to tolerances, not bits (ARCHITECTURE "Floating-point scope"). Optional `libm`-crate hardening recorded in `docs/RESEARCH.md` §4 (deferred).
- **FoF `mass_kg` is an isodensity-surface mass** (edge at δ ≈ 74–81 local for `b = 0.2`, enclosed 250–600 — Warren 2006 / More 2011), not a spherical-overdensity mass; the boundary is fuzzy and resolution-dependent. Percolation is advisory-only (`wraps_box` flag + CLI warning), not enforced.
- **Thermal history is Peebles-level**: `z_star` sits ~1.0 % below Planck 2018 (1079.20 vs 1089.92); He I opacity corrections and intercombination-rate physics are not modeled (NUMERICAL_METHODS §14). Precision-CMB accuracy would need a multilevel solver (HyRec-class), out of zero-dependency scope.
- **Velocity/velocity-acceleration criteria exist but are not wired into the live controller** (only the acceleration criterion drives `AdaptiveCfl`); VINE's step-reject/retry loop is deferred to multi-rate work.

## 9. Phase 6 Fidelity Limits (`cosmogenesis-stars`)

### 9.1 Resolved in the pre-Phase-7 limitations pass (2026-12-16)

Research-first pass (`docs/RESEARCH.md` §4) closed the previously listed
Phase-6 gaps with literature-sourced upgrades, pinned by p6m–p6n and re-verified
p6b/p6i/p6j/p6l:

- yield tables now literature-based (Karakas 2010 AGB; Kobayashi 2006/CK+11 CC;
  Iwamoto 1999 W7 Ia — W7 bins sum to exactly 1.4 M⊙);
- metallicity-dependent remnant boundaries + wind-scaled BHs (Belczynski 2002/2010);
- full SPK optimal-sampling constraint solve (Kroupa 2013 eqs. 3–4 / Schulz 2015);
- deterministic DTD event times (`ia_event_delays_s`, analytic inverse CDF) and the
  cluster-environment efficiency (5.4e-3 M⊙⁻¹, Maoz & Graur 2017) exposed;
- Jeans-leave-behind reserve strictly enforced (residual ≥ one Jeans mass always).

### 9.2 Remaining, design-level gaps

- **Alternative-constant universes are explicitly refused, not supported** (Run 20):
  `[physical_model].constants` may declare the reference set exactly; any deviation
  returns `AlternativeConstantsUnsupported` because the compiled equations are
  calibrated to the reference constants. Parameterized-constant equations would be
  a different (much larger) build; hypothetical-physics switches are likewise
  refused (`HypotheticalPhysicsUnsupported`) rather than silently ignored.
- **Play/observation-speed semantics** (§5 "configure simulation speed"): the
  control plane exposes deterministic stepping and time jumps; wall-clock↔sim-time
  playback mapping is a presentation-layer concern arriving with Phase 10.

- **Parametric stellar tracks (not solved)**: fixed-power-law `t_ms(M, Z)`, ZAMS
  `L(M)`, `T_eff(M)` and a mass-piecewise IFMR — intentionally schematic analytical
  models (not MIST/PARSEC/PADova tracks). Audited Δ log(L) against literature anchors
  is 20–50 % across segments (qualitative L(M) monotonicity and the solar calibration
  pin are exact). Upgrade path: Hurley et al. (2000) SSE closed-form fits
  (M_hook = 1.0185 + 0.16015 z + 0.0892 z², M_HeF = 1.995 + 0.25 z + 0.087 z²,
  M_FGB(z), z = ln(Z/Z⊙)) which carry the MS hook and metallicity-dependent winds
  self-consistently; then MIST/PARSEC table interpolation for precision.
- **Stellar rotation and metallicity-dependent mass-loss winds (not solved)**:
  rotationally mixed tracks (Ekström et al. 2012; Limongi & Chieffi 2018) change
  yields and lifetimes at the tens-of-percent level; not modeled beyond the BH wind
  scaling in the IFMR. Upgrade path: rotational-velocity distribution feeding the SSE
  fits or table tracks.
- **Binary channels (not solved, largest omission)**: no mass transfer, mergers,
  common envelopes, or stripped-He companions. BPASS (Eldridge et al. 2017) shows
  binaries dominate ionizing spectra below 20 Myr and the O-star interaction fraction
  is ~70 % (Sana et al. 2012). Requires a coupled binary-evolution library (Hurley
  et al. 2002 BSE; modern descendants MINT/FITSIC) — planned as its own track crate
  before precision Phase 7+ light/chemistry work; until then enrichment misses the
  SN Ibc/ultra-stripped channel and mass-transfer products. Type Ia remains a
  single-degenerate event type (no double-degenerate channel).
- **Tracked element set**: 8 elements (H, He, C, N, O, Mg, Si, Fe) is a deliberate
  truncation (no r-/s-process, no dust); the remainder carries birth composition and
  mass conservation is exact by construction.
- **Formation physics**: one-zone instantaneous depletion (no bursty feedback, no
  clustered SF), threshold + Jeans + floor criteria only. The Jeans-leave-behind
  reserve is now strictly enforced, but clustered 3D SF and feedback coupling to the
  hydro/gravity layers remain Phase 7+/Phase 9 scope.
- **Sub-0.1 M⊙ extrapolation** of the tracks is mathematical only (lifetimes ≫ Hubble
  time; the mass-clamp floor at 0.01 M⊙ exists to keep conservation exact down to the
  Kroupa 0.08 M⊙ limit).

## 10. Phase 7 Fidelity Limits (`cosmogenesis-galaxies`)

The semi-analytic galaxy model is a **single-zone gas regulator** and stays
within these documented bounds (upgrade paths named, none silently claimed):

- **No radial structure:** one cold disk-averaged reservoir per galaxy; no
  inside-out growth, radial metallicity gradients, or molecular/atomic gas
  split. The Kennicutt law is applied to a disk-averaged `Σ_gas` over
  `r_disc = 0.035 R_vir`.
- **No satellite population:** one galaxy per halo; subhalo orbits, tidal
  stripping, strangulation, and ram-pressure stripping are absent (they
  belong with the Phase 8/9 halo-occupation and merger-tree machinery).
- **Instantaneous recycling:** `R` and `y` are prompt (Phase 6 IMF/yield
  integrals at `z_birth = 0`); delayed metal return beyond the existing
  Phase 6 Type-Ia machinery is not modeled inside the galaxy cycle.
- **Accretion metallicity is a parameter, not an enrichment model:**
  `accretion_metallicity_z` (Run 24) books inflow metals through
  `accreted_metals_msun` so the ledger closes for any constant `Z_acc`
  (pinned p7l); a redshift-dependent or IGM-patchy metallicity field is not
  modeled. The default `0.0` preserves the documented pristine IGM case.
- **Parametric cooling function:** `Λ = Λ₀ (T/10⁶)^α (1 + b Z)` is a
  documented approximation of the Sutherland & Dopita (1993) CIE curve
  (LIMITATIONS §3 P1), not a table interpolation.
- **Caller-driven mergers:** `merge_galaxies` implements the physics of a
  merger; assembling cosmological merger trees from the Phase 4 halo catalog
  is future integration work (Phase 8/9), as is halo–galaxy assignment
  beyond the `host_halo_id` link.
- **Maintenance-mode AGN only:** the Croton/Gabor `t_cool > t_ff` offset is
  implemented; radio-jet kinetic feedback and quasar-mode blowout are not.

## 11. Camera/Observation Fidelity Limits (`cosmogenesis-viz`, Phase 10 groundwork)

What exists today is the *mathematical and API groundwork* for distant
observation, not the deliverable of Phase 10. Stated bounds:

- **No renderer:** no GPU pipeline, shaders, terrain, atmospheres, impostors,
  or cross-fade blending; depth mappings are pinned formulas awaiting a
  backend (reversed-Z needs a floating-point depth buffer).
- **Purity pinned over live state (Run 24):** `v9` runs the full camera
  session over a real stepped `Simulation`, reading particle positions from
  the snapshot and asserting the engine `payload_sha256` is bit-identical
  before/after (with a sensitivity assert that stepping changes it). The pin
  must be re-run against the Phase 10 renderer's observation pipeline when
  it lands (criteria G = 5, 10).
- **No catalog-backed traversal:** `ObservationLevel` bands and
  `screen_error_px` are ready, but no octree/quadtree is built over the halo,
  star, or particle catalogs yet, and no per-object LOD representations
  (point → impostor → model) exist.
- **No camera collision or walking mode:** autopilot stops at an arrival
  radius; terrain collision and surface landing orientation (SpaceEngine
  Shift+G) are not implemented.
- **Look-at has no roll stabilization:** minimal-rotation look-at only; the
  horizon-leveling behaviour of landed cameras is future work.
- **Single depth policy per view:** per-layer scaled-space frames (the
  Mpc/ly/km multi-frame rendering of SpaceEngine-class engines) are not
  implemented; one `ViewTransform` serves all distances.
- **Time is already separated** (engine time control is independent of the
  camera by construction), but presentation-layer speed mapping
  (playback-rate UX) remains Phase 10.

## 12. Statistical-Representation Limits (merger trees, Run 23)

- **Real σ(M) and P08 calibration are in (Run 24):** `BbksVariance`
  (BBKS + Sugiyama, σ₈-normalized) and `TabulatedVariance` replace the
  placeholder as selectable models (mt7), and the P08 perturbing function
  `G(σ₁/σ₂, δ₂/σ₂) = G₀(σ₁/σ₂)^γ₁(δ₂/σ₂)^γ₂` (Millennium fit
  0.57/0.38/−0.01) is applied in both the split rate and the sampler
  (mt8/mt9). The analytic `PowerLawVariance` remains for self-contained
  tests. Remaining tree-generation gaps: self-consistent accretion fraction
  `F` from P08 eq. (5) (config-fixed `smooth_accretion_frac` today), the
  `f_EC` extended-collapse variant (Benson 2013), and the fact that a
  tabulated/BBKS S(M) is still evaluated on a 256-node lnM grid
  (interpolation error ~1e-4 in σ, pinned).
- **Trees are halo-level only:** no subhalo tracks, orbital decay, or
  satellite disruption inside the trees; galaxy-population assignment on top
  of trees is Phase 8/9 work.
- **Statistical, not one history:** a Monte Carlo tree is *a* plausible history
  consistent with the rules' statistics, not *the* history of a simulated
  halo; the two must never be mixed inside one model identity (config
  selection, documented per run).
- **Discreteness bounds:** per the N-body discreteness literature, claims
  below the mean interparticle separation of the driving simulation are
  unsupported — force resolution does not substitute for mass resolution.
- **Learned closures are not implemented** and, when they arrive, must carry
  approximation records + config-digest identity (they generalize poorly
  across subgrid prescriptions — CAMELS evidence).


## 13. Planetary Formation & Interior Limits (Phase 8)

The Phase 8 crates are **documented semi-analytic prescriptions**, not
structure solvers. Stated bounds (upgrade paths named, nothing silently
claimed):

- **No disk evolution:** `Σ(t)` is static over `t_disk` (no viscous
  spreading, no photoevaporation); the snow line moves only through the
  host's luminosity evolution.
- **No migration or dynamics:** Type I/II migration, eccentricity damping,
  and planetesimal scattering are absent; stability is the Gladman/Chambers
  adjacent-pair Hill screen only (no secular analysis/MEGNO, no N-body —
  the optional `cosmogenesis-gravity` isolated-solver reuse is open).
- **Gas envelopes are capped, not structured:** feeding-zone gas limited by
  `t_acc < t_disk` and `4 M_J`; no Pollack/Ikoma envelope-structure
  integration, no gap-opening dynamics.
- **Interiors are parameterized:** uncompressed additive layer volumes (no
  compression correction — real Earth is ~5% smaller), single-zone thermal
  state (no radial `T(r)`), `P_c ≈ 3GM²/(8πR⁴)` is an order-of-magnitude
  polytropic estimate (real Earth ≈ 360 GPa vs the formula's ~160 GPa),
  explicit Euler with a stability-refusal guard (`ΔU > −C_v M T`).
- **Atmospheres are diagnostics:** parameterized greenhouse `g` (no
  opacity/chemistry/`CO₂` cycling), Jeans + energy-limited escape with
  `K(ξ) = 1` (no Roche-lobe tides), `F_XUV` supplied by the caller (no
  stellar XUV-evolution track).
- **No habitability claims, ever:** `surface_temperature_k` and neighbors
  return physical diagnostics only (ROADMAP Phase 8 constraint).
- **Not yet wired end-to-end:** planets take host star mass/metallicity/
  age as explicit inputs; coupling to the galaxy/star-formation event
  stream is Phase 9 integration work (as is tree→galaxy wiring).


## 14. Multi-Rate Coupling Limits (Phase 9)

- **Tree-level halos emit no particle-style events.** The structure
  operator reports halo growth as typed records (`HaloDelta`) and state,
  not `HaloDetected` events: merger-tree halos have no particle-level
  observables (velocity dispersions, centers of mass), and fabricating
  them would violate R1. Particle-based halo detection remains the FoF
  path (`record_halo_catalog_events`).
- **Planetary sampling choice.** One representative `1 M☉` ZAMS host per
  star-formation episode; the metallicity is the real cold-gas `Z`, but
  the host mass is an explicit sampling decision (documented, not a
  measurement). A stellar-population-sampling upgrade (IMF-weighted host
  masses) is a named improvement.
- **Step-function redshift interpolation** over discrete tree levels
  (§21) — no continuous assembly history is invented between levels.
- **Ω_m/Ω_Λ duplication.** `CouplerConfig` carries the model-identity
  cosmology used by the tree layer (the validated `CosmologyParams` keeps
  its density fields private); the caller keeps both copies consistent as
  one `PhysicalModelConfig` identity. A future accessor on
  `CosmologyParams` would remove the duplication.
- **Named upgrades remain open** (as in §12/§13): TreePM long-range
  split, self-consistent F (P08 eq. 5), f_EC (Jiang & van den Bosch 2016),
  BSE/SSE tracks. Phase 9 integration does not silently adopt any of
  them.
- **CLI integration status (Stage A, Run 29) — implemented and tested.**
  The `[universe_evolution]` configuration section (required fields only;
  model identity strings are explicit and validated) drives the
  `UniverseCoupler` through the normal `init/run/step/resume` workflow.
  Every normal checkpoint carries the complete subgrid operator state
  (structure, star formation, planets, shared coupling bookkeeping) plus
  the engine event history and cadence accumulators; `u10a` pins bitwise
  split-vs-uninterrupted equality. The coupler derives Ω_m/Ω_Λ from the
  validated `[cosmology]` block and σ₈ from the validated
  `gaussian_zeldovich_3d` initial conditions — evolution with any other
  IC generator is refused (no buried defaults, one model identity).
- **Event-history semantics (Run 29).** The checkpointed history is the
  computed timeline: `initialized` (once per fresh simulation),
  deterministic numerical events (`epoch_transition`, `timestep_clamped`,
  `softening_breached`), and all physical emissions with dense identifiers
  `0..n` (citation targets). Session-operational events
  (`simulation_completed`, `checkpoint_saved`, `simulation_paused`) appear
  in run event-log exports with session-scoped identifiers (`≥ 2^63`) but
  are never checkpointed and never citable — so resumed sessions continue
  the history bit-exactly. A resumed run's `--events` export contains the
  full restored history plus the new session's records.
- **`softening_breach_steps` continuity.** The cumulative breach counter
  and the breach edge-detection flag are checkpointed (Run 29); older
  checkpoints restore them as `0`/`false` (documented migration).


## 15. Observation & Visualization Limits (Phase 10)

- **Renderer backend**: the shipped renderer is the deterministic
  SVG/`RenderFrame` backend (the ROADMAP-approved lightweight option).
  The GPU renderer, terrain, and impostors remain named upgrades
  (§11); nothing in the gate depends on them.
- **LOD thinning drops, never merges.** Fraedrich 2009 merges same-pixel
  particles into synthesized coarse points; our 1:1 gate forbids drawn
  objects without an individual source record, so sub-cap nodes are
  deterministically subsampled (records omitted from the frame, never
  from the catalog). Coarse aggregate points with node-level provenance
  are a named upgrade.
- **Statistical star views** (D2.8): stars are seeded synthesized views of
  real formed-mass aggregate records (`StarSynthesis`); they are never
  simulation state and their placement inside the host is a documented
  deterministic synthesis, not a computed orbit.
- **Planet frame anchor**: planets draw at (host + a, 0, 0) — the true
  anomaly is not part of the record and is never invented; orbit-phase
  evolution would require dynamics not present in formation records.
- **Extended-record positions**: galaxy/system positions supplied by
  producers (host halo centers of mass, sampled system coordinates) are
  trusted as given; the snapshot-derived levels (background, particles,
  FoF halos) are derived entirely inside the observation layer.
- **Frustum omission is a view effect**: objects outside the view frustum
  are absent from the frame but remain in the catalog (§4).

## 16. Spatial Anchors and Observation-Export Limits (historical record)

- **No galaxy/system/planet positions exist in the current data, and none are
  fabricated.** Monte-Carlo EPS merger trees carry no spatial information by
  construction (Sheth & Lemson 1999; Parkinson et al. 2008); every published
  placement scheme (SHAM, L-GALAXIES, MillenniumTNG) anchors galaxies to
  most-bound-particle positions of subhalo trees extracted from the SAME
  N-body realization — an identity link our MC hosts do not have with live
  FoF halos or particles. Evidence and verdict:
  `docs/RESEARCH.md` §1.
- Consequently galaxy, Monte-Carlo host-halo, sampled stellar-system,
  planetary-system, star-formation-episode, and planet records are exported
  and listed as **spatially unplaced** (`PositionSource::Unplaced`) with full
  physical properties, provenance, and causal references. The renderer lists
  them in an unresolved-records footer and never places them. **Named
  upgrade that would unlock real positions:** extract merger trees from the
  particle data itself (FoF/subhalo tracking with most-bound-particle
  identity) and graft the semi-analytic model onto those trees — tracked as
  future work, not adopted silently.
- **Pre-Stage-B checkpoints** preserve only planet COUNTS per sampled system
  (individual outcomes were discarded at formation before this stage). On
  import the count survives a versioned migration and the export marks the
  individual outcomes `unavailable_pre_stage_b_checkpoint`; nothing is
  fabricated to fill them.
- **Star-formation-episode identity** uses the coupling operator's emission
  ordinals (stable across checkpoint/restore); events without an emission
  ordinal would be refused rather than given an invented identifier.
- **FoF halo records are computed on demand** with explicitly supplied
  detection parameters (documented in the CLI/exports); different `b` /
  `min_particles` give different catalogs — parameters are part of the
  observation identity.
- **SVG is the deterministic reference backend, not a 3D viewer** (§15
  continues to apply): it renders wireframe domain boundaries, circles with
  provenance attributes, and unresolved footers; it has no occlusion,
  lighting, or depth compositing.

## Structure formation and resolution: measured limitations (historical record)

- **IC power amplitude is verified at the field level, with a discrete-lattice
  sampling floor correction** at 100 Mpc / 4,096–32,768 particles: the raw
  shot-noise argument (244.1 / 30.5 Mpc³ vs IC power ≲ 16 Mpc³) does not
  invalidate the field, because CIC-sampled lattices have a discretization
  floor far below the Poisson V/N estimate (measured V/N ÷ floor ≈ 8×10⁹).
  Verified: Hermitian residual 0.0, white-noise variance ratios 1.013/1.001,
  ModeKeyed σ8 rescale 0.7753/0.7763 (16³/32³) vs direct 0.7844/0.7657 —
  within 1% of target. Evidence: `runs/stage_d/ic_diagnostics/` (local),
  hashes in `runs/stage_d/artifacts/manifest.json`.
- **Mass resolution (candidate/empirical, not validated):** the 20-particle
  membership threshold corresponds to 1.94e14 M_⊙ (16³) / 2.42e13 M_⊙ (32³)
  from the particle mass alone; the 10-particle threshold is also carried as
  a candidate. A minimum particle count is NOT a validated halo resolution:
  cross-resolution halo-mass convergence is UNRESOLVED (16³ finds 23/10
  halos at b=0.2/min-10/min-20 vs 32³ 201/108/62, at different floors;
  softening ε-sensitivity shifts low-mass counts by ±25% and massive
  endpoints by ±2%). Neither box resolves Milky-Way-mass (10¹² M_⊙) halos;
  no galaxy-scale claims are made. A detection below the candidate floor is
  labeled, never silently trusted.
- **Phase matching is implemented, but is not a paired evolved experiment:**
  opt-in `phase_matched_rng` (ModeKeyed per-mode RNG; default off) produces
  bit-identical shared-mode ICs across 16³↔32³ (2044/2044 modes). This is
  deterministic mode-keyed initialization; the evolved 16³ and 32³ runs are
  still separate realizations of different grid operators, so cross-resolution
  comparisons remain statistical unless explicitly constructed as paired
  experiments (not done here). Default Sequential seeding gives only
  accidental mode alignment (7 modes).
- **NGP 8³ density-contrast diagnostics are quantized:** at early times no
  particle crosses a cell boundary and the measured contrast is exactly
  zero; growth measurements must use P(k) ratios instead (documented in
  `reports/science/structure_resolution_analysis.md`).
- **D(a)² scaling is verified in the linear regime from raw band powers with
  a measured discreteness-floor correction** (k ≤ 0.12 Mpc⁻¹): the corrected
  ratios track (D_early/D_late)² from the implemented `linear_growth`
  background to within 0.4% per bin (2.114/1.612/3.408 vs 2.115/1.606/3.396
  at z=2/1/0.5→0), inside per-bin 2% / mean 1% bands. Mass growth of the
  most massive halo is NOT linear-growth evidence (nonlinear collapse).
  Later k > 0.12 bins show non-linear ratios 2.04–3.09 and are not used as a
  linear prediction.
- 16³ in 100 Mpc spans only a factor 8 in k between fundamental and
  Nyquist; shape claims about P(k) are restricted accordingly.
