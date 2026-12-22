# COSMOGENESIS — Architecture & Dependency Assessment

**Status:** Phase 4 complete (Slices 4A–4D: all 8 workspace crates implemented — `core`, `cosmology`, `storage`, `initial-conditions`, `gravity`, `structure`, `engine`, and `cli`)  
**Last updated:** 2026-12-16  
**Workspace root:** `/home/user/cosmogenesis/`

---

## 1. Existing Repository & Environment Assessment

Inspection of `/home/user/` on 2026-12-16 confirmed a **greenfield workspace**:

- **Files and directories:** None (empty directory; no `Cargo.toml`, no crates, no `docs/`, no `configs/`, no `tests/`).
- **Version control:** Not a Git repository (`git status` reports `fatal: not a git repository`).
- **Build / test status:** Not applicable (no build targets exist).
- **Existing code or documentation:** None.

### Host Toolchain & Hardware (Measured)

| Item | Observed Value | Notes / Compatibility Impact |
| --- | --- | --- |
| OS | Debian GNU/Linux 13 (`trixie`), `x86_64` | Kernel `6.1.190+` |
| CPU | 2 vCPUs, Intel Xeon @ 2.60 GHz | Supports `sse4_2`, `avx`, `avx2`, `fma`, `avx512f` |
| RAM / Swap | 1.9 GiB total (~1.4 GiB available), 0 B swap | Constrains parallel `rustc` LTO/codegen jobs and peak in-memory particle/grid sizes |
| Filesystem | 20 GiB JuiceFS at `/home/user` | Workspace snapshots are best-effort capped around ~128 MB / 10,000 files; `target/` and `.cache/` are excluded from snapshots |
| `rustc` | `1.85.1` (`4eb161250`, 2025-03-15, LLVM 19.1.7) | Debian package `1.85.1+dfsg1-1+deb13u1`; supports Rust Editions 2021 and 2024 |
| `cargo` | `1.85.1` (`d73d2caf9`, 2024-12-31) | Debian package `1.85.1+dfsg1-1+deb13u1` |
| `rustup` | **Not installed** | `rust-toolchain.toml` will not be enforced automatically by this host |
| `cargo fmt` / `rustfmt` | **Not installed** | Required quality gate cannot run natively without provisioning `rustfmt` |
| `cargo clippy` | **Not installed** | Required quality gate cannot run natively without provisioning `clippy` |
| C compiler / linker | `gcc` 14.2.0, `cc`, `ld`, `cmake`, `pkg-config` | Available for linking and any future build scripts (no `lld`) |
| Privilege elevation | `sudo` requires a password | Cannot run `apt install` for `rustfmt`/`rust-clippy` in non-interactive shells |
| Registry reachability | `https://index.crates.io/config.json` → HTTP/2 200 | Online crate resolution works; `CARGO_HOME` is currently unset (defaults to `/home/user/.cargo`) |

### Key Environment Decisions (Confirmed 2026-12-16)

1. **MSRV & edition:** Pin `rust-version = "1.85.1"`, `edition = "2024"` (latest Rust edition, confirmed by user), and `resolver = "3"` (MSRV-aware). Note: upstream latest Rust stable on `static.rust-lang.org` as of 2026-11-27 is `1.100.1`; keeping MSRV `1.85.1` preserves compatibility with both this sandbox's preinstalled compiler and `1.100.1+`.
2. **`rust-toolchain.toml`:** Committed with `channel = "1.85.1"` and components `["rustfmt", "clippy"]` for external `rustup` environments; this sandbox ignores it because `rustup` is absent.
3. **Repository root:** Nested at `/home/user/cosmogenesis/` (confirmed by user).
4. **Git / GitHub status:** No `.git` directory or `git config` exists in this isolated sandbox, and Arena reports the `github` connector as `unsupported`. No fake local commits or remote URLs are fabricated; `.gitignore` is included inside `/home/user/cosmogenesis/` so the user can initialize/attach their own repository.
5. **Provisioning `rustfmt` & `clippy` (without root):** Researched alternatives on 2026-12-16:
   - `/tmp` is `992 MiB` `tmpfs` (RAM-backed) — **do not** install a ~300 MB `rustup` toolchain there.
   - Debian 13 `trixie` publishes exact ABI-matching `rustfmt` (`2.2 MB`) and `rust-clippy` (`3.3 MB`) `.deb` packages (`1.85.1+dfsg1-1+deb13u1`). Downloading them via non-root `apt-get` configured with `APT::Get::AllowUnauthenticated "false"` and `/usr/share/keyrings/debian-archive-keyring.pgp`, then extracting with `dpkg-deb -x` into `/home/user/.cache/rust-tools` (`21 MB` unpacked; excluded from workspace snapshots), provides working `rustfmt 1.8.0` and `clippy 0.1.85` (both supporting `edition = "2024"`) with exact ABI match to `/usr/bin/rustc` and `/usr/lib/x86_64-linux-gnu/librustc_driver-2ac4dc0e5fac42cf.so`.
   - Because JuiceFS returns `Not a directory (os error 20)` when `rustfmt` probes a missing `~/.config/rustfmt/.rustfmt.toml`, run `cargo fmt` with `XDG_CONFIG_HOME=/var/tmp/empty-config` (after `mkdir -p /var/tmp/empty-config/rustfmt`).
6. **`CARGO_HOME` and `CARGO_TARGET_DIR` (JuiceFS performance & snapshot cap):**
   - `/home/user/.cargo` is **not** excluded from persisted snapshots (~128 MB cap), whereas `.cache/` is. Always set `CARGO_HOME=/home/user/.cache/cargo`.
   - Linking proc-macros (`libserde_derive.so`) directly on JuiceFS FUSE stalls GNU `ld` in uninterruptible I/O sleep (`>180 s` timeout observed). `/var/tmp` resides on local `/dev/root` (`28 GiB`, non-RAM-backed, outside workspace snapshots). Setting `CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target` reduces a clean workspace build to `~10 s` and incremental full verification (`fmt` + `check` + `test` + `clippy` + `doc`) to `~3.3 s`.
   - `Cargo.lock` (`v4`, `16,325` bytes, 72 packages: 8 workspace + 64 external) stays committed inside `/home/user/cosmogenesis/` for reproducible builds.

---

## 2. Proposed Final Architecture (Adapted)

The workspace adopts the 13-crate structure from the master specification, plus a strictly decoupled visualization crate added only in Phase 10, with **just-in-time creation**: **no crate or module file is created until the phase in which it receives real code and tests.**

### Core Requirements Overlay (2026-12-16)

`docs/CORE_REQUIREMENTS.md` (project-owner contract) adds cross-cutting architecture
rules: (1) simulation and observation are strictly separated — the engine never depends
on any viewer, and view operations are pure reads; (2) objects exist only via
condition-triggered physical-model emission (no procedural fabrication, ever);
(3) physical constants are frozen after initialization with the config digest as model
identity; (4) time jumps either decompose into model-appropriate sub-steps or are
refused with a structured explanation — never silently shortened; (5) event history is
a first-class persisted channel alongside snapshots and catalogs. Phase 6B implements
the control plane; see `docs/CORE_REQUIREMENTS.md` Part III for the traceability matrix.

### Key Adaptations from the Draft Spec

1. **Pull `cosmogenesis-storage` forward to Phase 2:** Phase 2 requires saving and restoring initial states. Introducing versioned snapshot envelopes in Phase 2 avoids throwaway serialization code later.
2. **Avoid duplicate particle structs across crates:** `cosmogenesis-gravity` owns kinematic/gravitational state (Structure-of-Arrays `SoA` layout for mass, position, momentum/velocity, acceleration, `ParticleId`, and `MatterKind` tag). `cosmogenesis-matter` (introduced Phase 5A) stores thermodynamic and compositional attributes linked by `ParticleId` / component ID rather than defining a competing `Particle` struct.
3. **Strict unidirectional DAG:** Physics crates never depend on `cosmogenesis-engine`, `cosmogenesis-storage`, or `cosmogenesis-cli`. Serialization crates (`toml`, `serde_json`, `sha2`) live in `cosmogenesis-storage` (and `cosmogenesis-cli` only for display/CLI), while core/physics crates only carry `serde` derives.
4. **Explicit dynamical vs. sub-grid boundary:** Because cosmological scales ($\sim 10^{26}\text{ m}$) and planetary/stellar scales ($\sim 10^{6}\text{–}10^{9}\text{ m}$) cannot be resolved inside a single N-body domain, later crates (`stars`, `galaxies`, `planetary`, `geology`) operate as **causally coupled semi-analytic / 1D sub-models** driven by verified outputs of their parent layer (halos, gas reservoirs, metallicities, stellar tracks), never as disconnected random generators. Every model state records a `ModelFidelity` / `ModelKind` tag (`Dynamical`, `SemiAnalytic`, `EmpiricalFit`, `Demonstration`).
5. **Keep `docs/` synced incrementally:** Create `PHYSICS.md`, `EQUATIONS.md`, `NUMERICAL_METHODS.md` starting in Phase 1 when equations and numerical routines are actually written.

### Planned Workspace Layout & Activation Schedule

```text
/home/user/cosmogenesis/
├── Cargo.toml                         # Workspace manifest (Phase 1A — implemented)
├── Cargo.lock                         # Pinned lockfile v4 (Phase 1A — implemented)
├── rust-toolchain.toml                # Reference toolchain 1.85.1 (Phase 1A — implemented)
├── .gitignore                         # Ignores target/, runs/, .cache/ (Phase 1A — implemented)
├── README.md                          # Project overview & status (Phase 1A — implemented)
├── configs/
│   ├── default_universe.toml          # Reference Planck-2018-based config (Phase 1B — implemented)
│   ├── stage_a_lattice.toml           # Stage A 8^3 = 512, L = 10 Mpc demonstration config (Phase 2B — implemented)
│   ├── kepler_two_body.toml           # Equal-mass e = 0.5 Kepler binary benchmark (Phase 3C — implemented)
│   ├── first_cosmology.toml           # Milestone 1 Stage A 8^3 = 512, L = 100 Mpc run (Phase 3C — implemented)
│   └── planck_lcdm_box.toml           # Stage B Planck 2018 16^3 = 4,096, L = 100 Mpc, P³M 64^3 (Phase 4B — implemented)
├── docs/
│   ├── ARCHITECTURE.md                # This file (Phase 0)
│   ├── ROADMAP.md                     # Phases, gates, Milestone 1 plan (Phase 0)
│   ├── LIMITATIONS.md                 # Feasibility, risks, gaps (Phase 0)
│   ├── VALIDATION.md                  # Reference problems & test records (Phase 0)
│   ├── RESEARCH.md                    # Consolidated research notes
│   ├── CORE_REQUIREMENTS.md           # Requirement contract + traceability (2026-12-16)
│   ├── PHYSICS.md                     # Phase 1A — implemented
│   ├── EQUATIONS.md                   # Phase 1A — implemented
│   ├── NUMERICAL_METHODS.md           # Phase 1A — implemented
│   └── CERTIFICATION.md               # Claim matrix
├── crates/
│   ├── cosmogenesis-core/             # Phase 1A–4C — implemented (units, constants, errors, IDs incl. HaloId, metadata, Vec3)
│   ├── cosmogenesis-cosmology/        # Phase 1B, 3B, 4B, 5A — implemented (FLRW background, drift/kick, linear growth D(a)/f(a), thermal_history: Saha + Peebles recombination + Compton T_b)
│   ├── cosmogenesis-cli/              # Phase 1B–5A — implemented (validate, cosmology, recombination, init, inspect, run, resume, step, stats, halos, power-spectrum, export)
│   ├── cosmogenesis-initial-conditions/ # Phase 2B, 4B — implemented (ChaCha20Rng, Stage A lattice, 1D EdS Zel'dovich, explicit particles, Stage B EH98 + 3D Zel'dovich)
│   ├── cosmogenesis-storage/          # Phase 2A–4B — implemented (SnapshotEnvelopeV1 + code_units_si, TOML config v1 + [integrator]/[output] + PM/P³M + Stage B, SHA-256, atomic I/O)
│   ├── cosmogenesis-gravity/          # Phase 3A–4A — implemented (SoA isolated + periodic comoving state, CodeUnits, direct O(N²), Ewald, fft3d/PM/P³M via rustfft, KDK, diagnostics, Layzer–Irvine)
│   ├── cosmogenesis-stars/            # Phase 6 — implemented (deterministic IMF sampling, parametric tracks, WD/NS/BH remnants, AGB/CC/Ia yields, Jeans+threshold formation)
│   ├── cosmogenesis-engine/           # Phase 3C–4D — implemented (Simulation lifecycle, pause_handle, fixed/adaptive CFL, diagnostics CSV, EventLog + HaloDetected, PeriodicHaloDetection, export, 0-ULP resume)
│   ├── cosmogenesis-structure/        # Phase 4C–4D — implemented (FoF halo finder, BFS unwrap, R_{Δc} proxy, binding check, HaloCatalogV1, isotropic 3D CIC P(k) PowerSpectrumV1 via rustfft)
│   ├── cosmogenesis-matter/           # Phase 5A — implemented (PrimordialComposition (X,Y,Z) reference BBN, MatterComponents baryon/CDM/radiation/dark-energy budget, 8 tests)
│   ├── cosmogenesis-stars/            # Phase 6: formation criteria, simplified evolution, remnants, yields
│   ├── cosmogenesis-galaxies/         # Phase 7: semi-analytic accretion, SFH, feedback, mergers
│   ├── cosmogenesis-planetary/        # Phase 8: disks, accretion, orbits, planet properties
│   ├── cosmogenesis-geology/          # Phase 8: 1D interiors, atmospheres, thermal evolution
│   └── cosmogenesis-viz/              # Phase 10: strictly decoupled snapshot viewer (read-only)
├── tests/                             # Workspace integration tests (added with matching phases)
│   ├── cosmology/                     # Phase 1B+ — implemented (flrw_benchmarks, cli_validation, thermal_history)
│   ├── reproducibility/               # Phase 2 — implemented (snapshot_storage, initial_conditions; R1–R5 passing)
│   ├── gravity/                       # Phase 3A–4A — implemented (isolated_nbody, comoving_ewald, scalable_gravity)
│   ├── structure/                     # Phase 4C–4D — implemented (fof_halos: S1–S9 incl. P(k))
│   └── integration/                   # Phase 3C–4D — implemented (engine_workflow, engine_cli)
└── examples/                          # Deferred (CLI + configs/*.toml cover runnable demos for now)
```

### Crate Dependency Graph (Acyclic)

```text
cosmogenesis-core
 ├── cosmogenesis-cosmology
 │    └── cosmogenesis-matter (Phase 5A)
 ├── cosmogenesis-storage (depends on core, cosmology; owns portable RngStateV1/SnapshotV1 DTOs)
 ├── cosmogenesis-initial-conditions (depends on core, cosmology, storage, rustfft)
 ├── cosmogenesis-gravity (depends on core, cosmology, libm, rustfft, thiserror)
 ├── cosmogenesis-structure (depends on core, cosmology, storage, rustfft)
 ├── cosmogenesis-stars (depends on core, matter)
 ├── cosmogenesis-galaxies (depends on core, cosmology, structure, matter, stars)
 ├── cosmogenesis-planetary (depends on core, matter, stars)
 ├── cosmogenesis-geology (depends on core, matter, planetary)
 └── cosmogenesis-engine (depends on active physics crates + storage)
      └── cosmogenesis-cli (depends on engine, storage, core, cosmology)

cosmogenesis-viz (Phase 10, depends ONLY on storage + core/export schema)
```

*(Note: To prevent any cycle between `cosmogenesis-storage` and `cosmogenesis-engine`, `storage` owns the versioned `SnapshotV1` serialization envelope and atomic-file I/O, while `engine` implements `From<&Simulation>` / `TryFrom<SnapshotV1>` — so `engine -> storage`, never `storage -> engine`.)*

---

## 3. Units, Coordinates, and Internal State Design

### Why Custom Newtypes Instead of `uom`

The highest-risk unit errors in cosmology are **not** meter-vs-second errors; they are mixing distinct physical quantities that share identical SI dimensions:

- Proper length `r` vs. comoving length `x` (`r = a x`)
- Cosmic time `t` vs. conformal time `η` (`dη = dt / a`) vs. lookback time vs. step count `u64`
- Scale factor `a` vs. redshift `z` (`1 + z = 1 / a`)
- Proper velocity `v = H r + v_pec` vs. peculiar velocity `v_pec = a ẋ` vs. canonical conjugate momentum per unit mass `p = a² ẋ = a v_pec`

Therefore, `cosmogenesis-core` will provide zero-cost `#[repr(transparent)]` `f64` newtypes (plus `Vec3<U>` or distinct `ComovingPos3`, `ProperPos3`, `CanonicalMom3`, `PeculiarVel3`) with checked constructors rejecting `NaN`, `±∞`, and out-of-domain values (e.g., `a ≤ 0`, `m < 0`, `z ≤ -1`). This gives compile-time separation of coordinate conventions with trivial `serde` support and minimal compile time.

### Physical Constants & Internal Solver Units

- **Fundamental constants:** CODATA 2022 (NIST SP 961, May 2024): `c = 299_792_458 m s⁻¹` (exact), `G = 6.674_30e-11 m³ kg⁻¹ s⁻²`, `h = 6.626_070_15e-34 J Hz⁻¹` (exact), `σ = 5.670_374_419e-8 W m⁻² K⁻⁴` (exact in terms of SI defining constants).
- **Astronomical conversion constants:** IAU 2012 Resolution B2 (`1 au = 149_597_870_700 m` exact) and IAU 2015 Resolutions B2/B3 (`1 pc = 648_000 / π au ≈ 3.085_677_581_491e16 m`, `(GM)_☉^N = 1.327_124_4e20 m³ s⁻²`). Julian year `1 yr = 31_557_600 s` (365.25 × 86,400 s).
- **CMB reference temperature:** `T_CMB,0 = 2.72548 ± 0.00057 K` (Fixsen 2009, ApJ 707, 916).
- **Reference cosmology (`configs/default_universe.toml`):** Planck 2018 base-ΛCDM (`TT,TE,EE+lowE+lensing`, Planck Collaboration VI, A&A 641, A6, 2020): `H_0 = 67.4 km s⁻¹ Mpc⁻¹`, `Ω_m = 0.315`, `Ω_b h² = 0.0224`, `Ω_c h² = 0.120`, `Ω_r` computed self-consistently from `T_CMB,0` and `N_eff = 3.046` (or `0.0` in explicit matter+Λ benchmark configs), and `Ω_Λ = 1 - Ω_m - Ω_r - Ω_k` with `Ω_k = 0.0` (exact input tuple recorded in config; note that Planck 2018 assumes a single massive neutrino `Σm_ν = 0.06 eV`, so our massless-radiation approximation will be explicitly documented as an approximation).
- **Unit scaling in N-body:** `cosmogenesis-core` stores canonical SI quantities at boundaries, while `cosmogenesis-gravity` converts into a documented internal **code-unit system** `(L_unit, M_unit, T_unit)` — e.g. `(Mpc, 10¹⁰ M_☉, Gyr)` for cosmological runs or `(au, M_☉, yr)` for Kepler validation — keeping intermediate `f64` forces and energies near `O(1)` and avoiding exponent distortion.

### Data Layout & Determinism

- **Gravity state:** Structure-of-Arrays (`SoA`) vectors (`ids: Vec<ParticleId>`, `masses: Vec<f64>`, `pos: Vec<[f64; 3]>`, `mom: Vec<[f64; 3]>`, `acc: Vec<[f64; 3]>`, `kind: Vec<MatterKind>`), kept sorted in deterministic `ParticleId` order (note: dark energy and the homogeneous radiation background are **never** stored as particles).
- **PRNG:** Explicit `ChaCha20Rng` (seeded from a `u64` or 32-byte seed recorded in config), with full RNG state serialized in snapshots via `serde` (or seed + 128-bit word position).
- **Reduction order:** Single-threaded canonical pair iteration order `(i < j)` is the reference deterministic mode. Any future `rayon` parallelization (Phase 4+) will be opt-in or accumulate into per-particle `i` buffers in fixed `j` order so results remain reproducible, and bit-for-bit claims will only be made where tests verify them.
- **Floating-point scope of bitwise claims:** IEEE-754 guarantees bit-exact `+ - * / sqrt` (and `powi`) on all tier-1/2 targets, but transcendental functions (`sin/exp/ln/powf`, …) come from the platform libm and differ by ≤ 1 ulp across glibc/Apple/MSVC. Determinism and digest pins are therefore **same-target/toolchain** guarantees (same binary, same machine); cross-platform equality is asserted to tolerances, never bits. Hardening option (deferred): route transcendentals through the pure-Rust `libm` crate — see `docs/RESEARCH.md` §4 (pass 2).

---

## 4. Dependency Assessment

All candidates below were queried directly against `https://crates.io/api/v1/crates/<name>` on 2026-12-16 to verify existence, latest stable release, MSRV relative to installed `rustc 1.85.1`, and maintenance status. **Currently compiled & locked (Phase 4 complete — Slices 4A–4D):** `serde 1.0.230`, `thiserror 2.0.21`, `serde_json 1.0.157` (with `features = ["float_roundtrip"]`, runtime in `cosmogenesis-storage` / `cosmogenesis-engine` / `cosmogenesis-cli` and dev-dependency in `cosmogenesis-core` / `cosmogenesis-cosmology`), `toml 1.2.3+spec-1.1.0` (`cosmogenesis-storage`), `sha2 0.10.9` (`cosmogenesis-storage`), `rand_chacha 0.10.0` (`cosmogenesis-initial-conditions`, using re-exported `rand_core 0.10.1` + `ppv-lite86 0.2.21` + `zerocopy 0.8.66`; no `rand`, `rand_distr`, `serde` feature, or `getrandom`), `clap 4.6.10` (`cosmogenesis-cli`, `derive`), `libm 0.2.16` (`cosmogenesis-gravity`, for `erfc`, MSRV `1.63`, zero runtime dependencies), and `rustfft 6.4.1` (`cosmogenesis-gravity`, `cosmogenesis-initial-conditions`, `cosmogenesis-structure`, MSRV `1.61`, with `num-complex`) — **73** packages total in `Cargo.lock` v4 (9 workspace + 64 external, `16,500 B`). `cosmogenesis-engine`, `cosmogenesis-structure`, and `cosmogenesis-matter` added **zero** new external dependencies beyond workspace crates (strict numeric/ASCII-label CSV exports write directly via `cosmogenesis_storage::write_bytes_atomic`, keeping `csv` deferred). Remaining crates have not been added yet; their APIs will be verified when introduced.

### Candidate Dependencies (Accepted for Target Phase)

| Crate | Verified Latest (2026-12-16) | MSRV (Latest) | Constraint for `rustc 1.85.1` | Target Phase | Justification |
| --- | --- | --- | --- | --- | --- |
| `serde` | `1.0.230` | `1.71` | `1.0` (pinned via `Cargo.lock`) | Phase 1 | Standard typed serialization for configs, parameters, snapshots, and RNG state |
| `thiserror` | `2.0.21` | `1.77` | `2.0` | Phase 1 | Concise, structured, non-panicking library error types |
| `toml` | `1.2.3+spec-1.1.0` | `1.85` | `1.2` (pin with lockfile) | Phase 1 | Human-readable universe configuration files (`configs/*.toml`) |
| `clap` | `4.6.10` | `1.85` | `4.6` (with `derive`) | Phase 1 | Structured CLI subcommands and validation errors |
| `serde_json` | `1.0.157` | `1.71` | `1.0` | Phase 2 | Inspectable, versioned snapshots and metadata export for small/medium runs (`N ≲ 10⁴`) |
| `rand` | `0.10.5` | `1.85` | `0.10` (or `0.9.5` if API stability preferred; verify in Phase 2) | Phase 2 | Standard RNG traits and distributions |
| `rand_chacha` | `0.10.0` | `1.85` | `0.10` (default features; uses re-exported `rand_core 0.10.1`, no `rand`/`serde`) | Phase 2 (active) | Portable, deterministic, seekable CSPRNG (`ChaCha20Rng`) |
| `rand_distr` | `0.6.0` | `1.85` | `0.6` (defer until Gaussian fields are needed) | Phase 2 | Standard normal distribution for perturbation fields (or Box–Muller directly if tiny) |
| `sha2` | `0.11.3` | **`1.88` (too new!)** | **`=0.11.0` (MSRV `1.85`) or `0.10.9`** | Phase 2 | Standard SHA-256 config & snapshot integrity hashing |
| `csv` | `1.4.0` | `1.73` | `1.4` | Deferred (Phase 4+ if arbitrary-text CSV needed) | Tabular export; Phase 3C writes strict numeric/ASCII-label CSV directly via `write_bytes_atomic` |
| `rayon` | `1.12.0` | `1.80` | `1.12` | Phase 4+ | Data-parallel force evaluation only after direct solver is validated and benchmarked |
| `rustfft` | `6.4.1` | `1.61` | `6.4` | Phase 4A–4D (**active**) | 3D FFT backend for PM/P³M Poisson solvers (`gravity`), Stage B 3D Zel'dovich GRF ICs (`initial-conditions`), and isotropic 3D `P(k)` (`structure`) |
| `criterion` | `0.8.2` | **`1.86` (too new!)** | **`0.7.0` (MSRV `1.80`)** | Phase 4 / 11 | Reproducible statistical benchmarking (dev-dependency only) |

### Evaluated and Rejected (or Deferred)

| Crate | Verified Finding (2026-12-16) | Decision |
| --- | --- | --- |
| `bincode` | Latest `3.0.0` (2025-12-16, 4,323 bytes, `features=[]`) explicitly states **"Bincode is now unmaintained"**. | **Rejected.** Use `serde_json` in Phases 2–3; if binary snapshots are needed in Phase 4+, evaluate an explicit custom headered little-endian IEEE-754 binary format (zero drift across crate updates) or `postcard` (note: `1.2.0` requires MSRV `1.88`; `1.1.3` has no MSRV listed; `2.0.0-rc.5` is prerelease). |
| `uom` | `0.38.0` (MSRV `1.68.0`) | **Rejected.** Heavy compile-time footprint and does not distinguish comoving vs. proper length or canonical momentum vs. peculiar velocity. Custom newtypes are cleaner and stronger. |
| `nalgebra` | `0.35.0` requires MSRV **`1.89.0`** (`0.33.3` older) | **Rejected for Phases 1–4.** Overkill for 3D particle vectors; a small explicit `[f64; 3]` wrapper in `cosmogenesis-core` keeps code transparent and MSRV-safe. |
| `glam` | `0.34.3` (MSRV `1.85.0`) | **Deferred.** Not needed until/unless Phase 10 visualization or measured SIMD bottlenecks justify it. |
| `blake3` | `1.8.9` (no MSRV declared; verify transitive crates) | **Deferred.** `sha2` produces universally inspectable SHA-256 digests matching `sha256sum`. |

## 5. Observation Data Path

### 5.0 CPU Rendering and Interaction Layers

Layer independence (directive §12): physics (`cosmogenesis-universe`) →
observation (`cosmogenesis-universe::observation`) → rendering
(`cosmogenesis-viz`) → interaction (`cosmogenesis-viewer`). Rendering never
changes simulation state (pinned `w5`, `v12`, `v18`); the engine has zero
dependency on the viz/viewer crates (`v11`).

- **CPU rasterizer (`cosmogenesis-viz::raster`):** software-only pixels —
  world→camera→projection on `f64` (`WorldPosition`, `ViewTransform`), an
  `f64` depth buffer (large-coordinate safe to 1e23 m), depth-tested
  point/line/triangle primitives with Liang–Barsky screen clipping, and a
  pick buffer in the same pass (`pick_at`). No GPU rendering API is used or
  required. The SVG backends remain the deterministic reference/regression
  renderer; both draw from the same observation catalog.
- **Procedural assets (`cosmogenesis-viz::procedural`):** `.kkrieger`/
  werkkzeug3-style *generation* philosophy — compact deterministic
  parameters + cache keys (`AssetKey{record, kind, params_fingerprint}`),
  reusable materials, on-demand generation with cache hits. Assets visualize
  source records only (markers, never invented science). (`.kkrieger`
  itself rendered via DirectX 9 hardware; only its generation approach is
  adopted.)
- **Presentation:** CPU-rendered RGBA pixels are presented as a framebuffer
  blit (`<canvas>` 2D image draw). Browser compositing is not a rendering
  dependency: no WebGL/WebGPU/OpenGL anywhere in the stack.
- **Live environment (`cosmogenesis-viewer`):** a persistent application —
  continuous frame loop, in-process simulation with pause/resume/step, live
  scene synchronization (epoch-tagged states; historical vs current
  distinguished), free-fly camera (floating-origin relative positioning,
  camera purity), selection/inspector (stable id, category, position,
  mass/radius, provenance, resolution class, model, parents, causal
  events), and a compact object browser (unplaced inspectable, never
  navigable).

The observation layer is strictly downstream of physics and read-only:

```
SnapshotEnvelopeV1 (+ subgrid_states, events_state)
        │
        ├─ cosmogenesis-storage::observation   — ObservationExportV1 contract
        │     ObjectId/Category · properties · provenance · resolution
        │     SpatialInfo{status, position_m?} · EventRef · parents
        │     validate() = dup ids, dangling refs, NaN, untrustworthy positions
        │
        ├─ cosmogenesis-universe::observation_export(envelope, ModelIdentity, FoF?)
        │     pure adapter: particles (placed) · FoF halos (placed, on demand)
        │     MC host halos / galaxies / SF episodes (unplaced, ModelDerived)
        │     sampled hosts (Estimated, 1 M☉ ZAMS sample) · systems · planets
        │
        ├─ cosmogenesis-viz::catalog     — Geometry::{Celestial, DomainBoundary}
        │     from_snapshot (Background = domain wireframe, radius 0)
        │     ExtendedCatalog::from_observation → UnplacedRecord list (never placed)
        │
        ├─ cosmogenesis-viz::render      — DrawCmd{provenance, wireframe_px}
        │     SVG reference backend: provenance attrs, domain wireframe,
        │     unresolved-records footer (deterministic)
        │
        └─ cosmogenesis-cli `observation` — versioned JSON export + census summary
```

Invariants: the renderer never mutates data; no record is ever given a
position its source cannot justify (`PositionSource::Unplaced` carries no
position — enforced by `validate()`); model-object categories stay distinct
(Monte-Carlo hosts ≠ FoF halos ≠ galaxies); every exported property is the
bitwise source value from operator state or the event log.

## Structure formation and resolution additions (historical record)

- `cosmogenesis_structure::resolution`: mass/spatial/force resolution
  accounting derived from Ωm, ρ_crit (3H₀²/8πG with core constants), box
  volume, and particle count; per-threshold candidate halo-mass floors (minimum catalog inclusion mass from particle-count membership; not a validated halo resolution);
  k_fund/k_Nyquist; σ8 window sampling. Used by the CLI science tooling
  and pinned by tests s1.
- `cosmogenesis_universe::observation`: halo ObjectRecords carry their
  exact FoF detection criteria (`fof_linking_length_b`,
  `fof_min_particles`, `fof_kind`) — one validated settings source
  (structure defaults b = 0.2 / min 10) shared by viewer, CLI, exports.
- The viewer's engine layer is `Engine::ParticleOnly | Engine::Coupled`;
  absence of `[universe_evolution]` never silently activates statistical
  layers.
