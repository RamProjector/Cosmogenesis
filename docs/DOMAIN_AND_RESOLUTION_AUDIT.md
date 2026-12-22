# Domain and Resolution Audit — Phase 0 Ground Truth

**Original report date:** 2026-12-19 (future-dated relative to the 2026-12-16 workspace audit); treat its run-specific statements as historical/unverified here. The resolution arithmetic was independently recalculated on 2026-12-16 from checked-in configuration and constants; the density-conversion correction is noted below.

## 1. Domain and boundary handling (verified source)

| Aspect | Implementation | Evidence |
| --- | --- | --- |
| Periodic box | `CoordinateFrame::ComovingPeriodic`; `wrap_periodic_code` exact wrap, minimum-image `delta_displacement_code` | `core/vec3.rs`, `gravity/ewald.rs:386` |
| Isolated box | `CoordinateFrame::IsolatedCartesian`, direct O(N²), no images | `gravity/isolated.rs` |
| Softening | Plummer `1/sqrt(r²+ε²)`; periodic solvers require `ε < 0.5 L` (error `InvalidSoftening`) | `ewald.rs:396-401` |
| Force convention | periodic potential shifted so `φ_i→0` at infinity (self + `(π/α²)M + m_i·2α/√π` corrections in PM/P³M) | `NUMERICAL_METHODS.md:73-77`, `pm.rs`, `pppm.rs` |
| Velocity export | 3 modes: `peculiar`, `canonical_comoving`, `proper` — distinct conversions | `storage/snapshot.rs` |
| Particle cap | `MAX_CONFIG_PARTICLES = 262,144` (= 64³) | `storage/config.rs:28` |

## 2. Mass resolution math (computed; conventions stated)

Cosmology of the presets: Ω_m = 0.315, Ω_Λ = 0.6849…, h = 0.674 (Planck 2018, `default_universe.toml`).
Critical density today: ρ_c0 = 3 H0²/(8πG) = 1.8788e-26 h² kg/m³ = **8.529e-27 kg/m³** at h = 0.674.
Matter density: ρ_m0 = Ω_m ρ_c0 = 2.68784937658e-27 kg/m³ = **3.97146420968e10 M☉/Mpc³** (comoving). The earlier M☉/Mpc³ conversion `1.612e10` was inconsistent with the SI density and particle-mass table; it is corrected here (2026-12-16) using the listed H0, G, parsec and solar-mass constants.
Particle mass (uniform grid): m_p = ρ_m0 · L³/N. Mean spacing: Δ = L/n_side. Nyquist: k_Ny = π/Δ.

| Config | L (Mpc) | n_side | N | Δ (Mpc) | m_p (M☉) | ε (Mpc) | k_Ny (Mpc⁻¹) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `planck_lcdm_box` | 100 | 16 | 4,096 | 6.25 | 9.6935e12 | 0.3125 (=0.05Δ) | 0.5027 |
| `experiments/stage_d/planck32` | 100 | 32 | 32,768 | 3.125 | 1.2117e12 | 0.15625 | 1.0053 |
| `first_cosmology` | 100 | 8 | 512 | 12.5 | 7.7548e13 | 1.25 (=0.1Δ) | 0.2513 |
| `stage_a_lattice` | 10 | 8 | 512 | 1.25 | 7.7548e10 | 0.125 (=0.1Δ) | 2.513 |
| `stage_c_viewer` | 10 | 8 | 512 | 1.25 | 7.7548e10 | 0.125 | 2.513 |

Cross-checks against recorded evidence (L1):
- README/VALIDATION claim m_p(16³) = 9.70e12 M☉ and m_p(32³) = 1.21e12 M☉ — matches computed values to the quoted digits (`VALIDATION.md` mass paragraph).
- `run_resolution_batch.sh` fixed-declared masses 9.69353e12 / 1.21169e12 M☉ — matches to 6 significant figures.
- Mean spacings and k_Ny match `VALIDATION.md` (Δ = 6.25/3.125; k_Ny = 0.502655/1.00531).

## 3. Resolution science status (evidence in `runs/stage_d/` + `tests/science/`)

| Claim | Status | Evidence |
| --- | --- | --- |
| Linear growth P ∝ D(a)² from raw band powers (2.114/1.612/3.408 vs theory 2.115/1.606/3.396 over k ≤ 0.12 Mpc⁻¹) | `SUPPORTING` | `runs/stage_d/planck16/pklog_z*.json`, `stage_d_s3_bands.rs` |
| Poisson V/N subtraction for displaced lattices | **INVALID** (documented) — zero-control floor ≈1e-12 Mpc³ vs V/N = 244 Mpc³ | `VALIDATION.md` revision note; `control_zero/` |
| Cross-resolution convergence 16³ vs 32³ (halo masses) | `UNRESOLVED` | min-particle thresholds 10/20/32/50 are candidate ranges, not validated resolution |
| Phase matching 8³↔16³ shared modes | `CONFIRMED` (2044/2044 bit-identical) | s9 `phase_matched_rng` |
| ε-sensitivity | ±2% massive endpoints, ±25% low-max halos | `VALIDATION.md` ε-sens paragraph |
| Force resolution k ranges where tested | |ΔP/P| < 2% at k ≤ 0.2 Mpc⁻¹ (16³) / 0.4 (32³); |r| > 0.9 at k ≤ 0.1/0.2 | `VALIDATION.md` |

## 4. Multi-scale domain requirements vs state (§7)

| Requirement | State | Class |
| --- | --- | --- |
| High-res central halo inside lower-res large-scale structure | nested boxes absent | `NOT IMPLEMENTED` |
| Zoom ICs with correct boundary response | absent | `NOT IMPLEMENTED` |
| Exchange between resolutions (CIC-style restricted-zoom validation) | absent | `NOT IMPLEMENTED` |
| Error bounds of each resolution explicitly stated | partial — VALIDATION.md states tested k-ranges; no per-halo error bounds | `SUPPORTING` |
| Documented particle mass per domain | present (this audit + VALIDATION.md) | `CONFIRMED` |
| Documented spatial selection logic | absent (no zoom selection exists to document) | `NOT IMPLEMENTED` |

**Dynamic-range reality check (computed):** 16³ in 100 Mpc resolves halos down to min-particle-10 = 9.7e13 M☉ (candidate floor); Milky-Way-mass halos (≈1e12 M☉) sit *below* one particle at 16³ and ≈1 particle at 32³. A 64³ run (cap allows; `storage/config.rs:28`) reaches m_p = 1.5e11 M☉ — still ≈15 particles per MW halo. Genuine MW-halo resolution at this box size requires L ≈ 25–50 Mpc at 64³ or zoom (Phase 5). This is the quantitative reason Phase 5 cannot be deferred past the galaxy-physics phases.

## 5. Boundary-condition integrity (verified)

- Periodic wrap exact at every drift (`wrap_periodic_code`), tested by `tests/integration/*periodic*`, `g12`-era pins; zero-momentum and supercomoving-decaying-mode guards in run chain (`cmd_run` pre-check).
- Isolated mode rejects comoving-only flags (`--to-z`, `--to-scale-factor`, `--play` z-limits) — executed earlier: kepler `--to-z` errors "redshift targets require comoving mode".
- `default_universe.toml` (background-only) rejected by `init` — no `[domain]`/`[initial_conditions]` (executed).
