# COSMOGENESIS — Numerical Methods & Floating-Point Conventions

**Status:** Phase 4 complete (Slices 4A–4D: includes PM/P³M, general-FLRW Riccati linear growth, Stage B EH98 + 3D Zel'dovich, FoF halos, and isotropic 3D CIC `P(k)`)  
**Last updated:** 2026-12-16

---

## 1. Floating-Point Precision & Representation

- All continuous physical quantities in `cosmogenesis-core` use IEEE-754 double precision (`f64`, 53-bit significand, ~15–17 decimal digits, range `≈ ±1.797 × 10³⁰⁸`).
- **Derived constants** requiring transcendental operations (`σ`, `a_rad`, `(7/8)(4/11)^{4/3}`) are evaluated in 50-digit decimal arithmetic and rounded to the nearest IEEE-754 `f64` constant, then cross-checked against runtime `f64` expressions in `constants::tests` (within `1e-14`–`1e-15` relative tolerance).

## 2. Invariant Enforcement & Serialization Safety

- **No `NaN` or `±∞`:** Every scalar newtype and `Vec3` checks `value.is_finite()` at construction and via `#[serde(try_from = ...)]` during deserialization.
- **Canonical zero normalization (`-0.0 → +0.0`):** `units::normalize_zero` maps `-0.0` to `+0.0` for all accepted values, preventing spurious bit-level or JSON checksum mismatches between mathematically equal zeros (`-0.0` vs. `0.0`).
- **Explicit overflow checking:** Unit conversions (`from_gyr`, `from_mpc`, `from_km_s_mpc`, etc.), `to_proper`/`to_comoving`, `CosmicTime::checked_add_step`, `CosmicTime::checked_elapsed_since`, `Vec3::checked_add`, `checked_sub`, `checked_scale`, `checked_cross`, and `u64` identifier increments (`checked_next`, `checked_add`) return `Err(CoreError::Overflow { .. })` instead of silently saturating, wrapping, or producing `±∞`.
- **Bit-exact IEEE-754 JSON round-trip (`serde_json/float_roundtrip`):** Without `float_roundtrip`, `serde_json`'s default decimal parser drifted by 1 ULP on `H_0 = 2.184285241085502e-18 s⁻¹` (decoding as `2.1842852410855023e-18`), which was caught immediately by `.to_bits()` and `payload_sha256` verification tests. Enabling `serde_json = { version = "1.0", features = ["float_roundtrip"] }` ensures 0-ULP round-trip parsing for all finite `f64` values across both compact and pretty-printed snapshots.
- **Canonical hashing (`cosmogenesis-storage::hash`):** Config and payload SHA-256 digests (`sha2 0.10.9`) hash compact `serde_json::to_vec` output over structs with fixed field order, `BTreeMap` (never `HashMap`), and `-0.0 → +0.0` normalization. `RngStateV1::ChaCha20` stores the 128-bit `word_pos` as a canonical base-10 ASCII string to prevent precision loss in external JSON tools and avoid `serde_json` internally tagged `u128` limitations.
- **Unchecked inner-loop risk note:** `Vec3::dot`, `norm_sq`, `norm`, `distance_sq`, and `distance` return `f64` directly and can overflow to `±∞` if components exceed `~10¹⁵⁴`. Physics solvers must operate in scaled `O(1)` internal code units (introduced in Phase 3).
- **Subnormal underflow note:** Multiplying a very small positive value (e.g., `1e-320 km s⁻¹ Mpc⁻¹`) by `KM_S_MPC_TO_INV_S ≈ 3.24e-20` underflows to `0.0` in `f64`; `HubbleRate::positive_km_s_mpc` catches the resulting `0.0` and returns `CoreError::MustBePositive`.

## 3. Implemented FLRW Quadrature & Root-Finding (`cosmogenesis-cosmology`)

- **Expansion-regime validation (`validate_expansion_interval`):** Fast-paths when `Ω_k ≥ 0` and `Ω_Λ ≥ 0` (since `Ω_r, Ω_m ≥ 0` and `Σ Ω_i ≈ 1 > 0`). Otherwise checks `a_max`, `a_min` (or the `a → 0⁺` leading asymptote when `a_min == 0`), and all interior positive critical points of `P(a) = a⁴ E(a)² = Ω_Λ a⁴ + Ω_k a² + Ω_m a + Ω_r` via `positive_critical_points(om, ok, ol)`. Rejects any interval where `P(a) ≤ 0` with `CosmologyError::InvalidExpansionRegime` (never `NaN`).
- **Adaptive Gauss–Kronrod quadrature (`adaptive_gk15`):**
  - Uses the standard 7/15-point symmetric Gauss–Kronrod abscissae and weights (`dqk15`, Piessens et al. 1983), independently verified against monomials in Python (`max |err(K15)| = 4.788 × 10⁻¹⁶` for degree `≤ 22`; `max |err(G7)| = 5.412 × 10⁻¹⁶` for degree `≤ 12`) and in `expansion::tests::gk15_integrates_even_monomials_to_machine_precision`.
  - **Deterministic best-first refinement:** Subdivides the subinterval with the largest estimated error using a deterministic `BinaryHeap` (with total-ordering tie-breaks via `std::cmp::Ordering`), target relative tolerance `QUAD_REL_TOL = 1e-13`, and hard subdivision budget `QUAD_MAX_SUBDIVISIONS = 4_096`, returning `CosmologyError::QuadratureDidNotConverge` if the tolerance cannot be met.
  - **Variable transforms & `a = 0` Big-Bang integral:**
    - `elapsed_time(a_1, a_2)` and `comoving_distance_between(a_1, a_2)` integrate in `u = ln a` (`da / (a E) = du / E`, `da / (a² E) = e^{-u} du / E`) across equality-epoch breakpoints (`integrate_ln_a_with_breakpoints`), scaling `inv_e_at_ln_a` to avoid `exp(±4 u)` overflow at extreme `a`.
    - `cosmic_age(a)` splits at `a_split = min(a, 1.0, a_eq)` (when `matter_radiation_equality` exists). On `[0, a_split]`, `integrate_age_from_zero_sqrt` applies the exact substitution `a = x²` (`da = 2 x dx`), factoring out powers of `x` so the integrand is analytic at `x = 0` for all three finite-Big-Bang asymptotes: `2 x³ / √(Ω_r + Ω_m x² + Ω_k x⁴ + Ω_Λ x⁸)` (`Ω_r > 0`), `2 x² / √(Ω_m + Ω_k x² + Ω_Λ x⁶)` (`Ω_m > 0`), and `2 x / √(Ω_k + Ω_Λ x⁴)` (`Ω_k > 0`). On `(a_split, a]`, it integrates in `u = ln a` via `integrate_ln_a_with_breakpoints`. Pure de Sitter (`Ω_r = Ω_m = Ω_k = 0`) returns `CosmologyError::NoFiniteBigBang`.
- **Bracketed root-finding for `a(t)` (`scale_factor_at_time`, `scale_factor_after_elapsed`):**
  - Brackets the unique expanding-branch root in `u = ln a` via exponential stepping seeded from an asymptotic / present-epoch guess, then solves with Brent's method (`brent_root`) to `BRENT_XTOL = 1e-13` and relative time tolerance `4 * QUAD_REL_TOL`.
  - **Turnaround singularity removal (`invert_before_turnaround`):** When upward bracketing crosses a turnaround root `a_t` (`P(a_t) = 0`), bisects `(a_lo, a_bad]` to IEEE-754 `f64` precision (up to 80 iterations) and substitutes `a = a_t (1 - z²)`, `da = -2 a_t z dz`. Because `P(a_t) = 0`, the exact degree-4 Taylor quotient `P(a_t(1 - s)) = a_t⁴ s R(s)` (with `s = z²`, `R(s) = -(4 Ω_Λ + 2 Ω_k a_t⁻² + Ω_m a_t⁻³) + (6 Ω_Λ + Ω_k a_t⁻²) s - 4 Ω_Λ s² + Ω_Λ s³`) cancels `s` algebraically, turning the integrable `(a_t - a)^{-1/2}` singularity into the smooth integrand `2(1 - z²) / √R(z²)` without cancellation or overflow as `z → 0`. Rejects loitering (`R(0) ≤ 0`) and `t_target ≥ t(a_t)` cleanly with `CosmologyError::TimeInversionOutOfRange`.

## 4. Deterministic PRNG & Initial-Condition Numerics (`cosmogenesis-initial-conditions`)

- **Seekable ChaCha20 stream (`DeterministicRng`):** Wraps `rand_chacha::ChaCha20Rng` (`0.10.0`, 256-bit key, 64-bit stream ID, 68-bit 32-bit-word offset) without pulling in `rand`, `rand_distr`, or OS entropy (`getrandom`). Uses `rand_chacha`'s re-exported `rand_core 0.10.1`. `from_state` / `from_raw_parts` explicitly rejects `word_pos >= 2^68` instead of allowing `ChaCha20Rng::set_word_pos` to silently discard the upper 60 bits.
- **Exact symmetric open-`(0, 1)` mapping (`uniform_open01`):** Computes `((raw >> 12) as f64 + 0.5) * f64::EPSILON` (52 bits scaled by exact `2^-52`). Every `(k as f64) + 0.5` for `k ∈ [0, 2^52 - 1]` is an exact 53-bit IEEE-754 value, so outputs span `[2^-53, 1 - 2^-53]` with exact `u ↔ 1 - u` symmetry and zero rounding error (avoiding the 53-bit `((2^53 - 1) + 0.5) * 2^-53 == 1.0` rounding defect).
- **Stateless Box–Muller normal draws (`standard_normal_pair`):** Returns both `(r cos(2π u_2), r sin(2π u_2))` with `r = √(-2 ln u_1)` directly without caching a spare draw, consuming exactly two `u64`s (four 32-bit ChaCha20 words) per pair with zero rejection. Because there is no hidden buffer, `to_state()` → `from_state()` preserves the exact continuation stream at *any* point (including mid-block after odd `u32` draws) and insulates realizations from external `rand_distr` table changes.
- **Cross-platform `libm` caveat:** Transcendental calls (`ln`, `sqrt`, `sin_cos`, `sin`) use Rust `std` (`libm`). Bit-exact regeneration from TOML is verified on `x86_64` Linux (glibc); regenerating on a different OS/architecture can differ by `≤ 1 ULP` in transcendental results, whereas loading a saved snapshot JSON remains bit-exact via `serde_json/float_roundtrip`.
- **Periodic wrapping (`wrap_periodic`):** Applies `x.rem_euclid(L)` and clamps the IEEE-754 edge case where `(-tiny).rem_euclid(L) == L` (or `-0.0`) back to `+0.0`, guaranteeing `0.0 <= coord < L` strictly.

## 5. Isolated Newtonian N-Body Numerics (`cosmogenesis-gravity` — Slice 3A)

- **Code-unit scaling (`CodeUnits`):** Validates that `(L, M, T)` and all derived factors (`V`, `A`, `Φ`, `P`, `L_ang`, `E`, `G_code`) are strictly positive normal `f64` values, with log-space overflow fallback in `dynamical_time_s` and `compute_g_code`. `CodeUnits::solar_au` uses `NOMINAL_SOLAR_GM_SI` directly so `2π T` matches the sidereal year without `G * M_☉` rounding. `CodeUnits::from_si_particles_exact_roundtrip` snaps `(L, M, T)` to exact IEEE-754 normal powers of two via `f64::from_bits(x.to_bits() & 0x7ff0_0000_0000_0000)` (`G_code ∈ [0.25, 1.0]`), making all normal `SI ↔ code` conversions 0-ULP bit-exact (exponent-only scaling).
- **Pair-symmetric direct `O(N²)` summation (`IsolatedDirectSolver`):** Iterates strictly over `0 <= i < j < N` in `ParticleId`-sorted SoA arrays, updating `(a_i, a_j)` and `(Φ_i, Φ_j)` with equal-and-opposite pair forces and using `g_inv_r / r2_eps` instead of two multiplications by `inv_r`. Rejects `r² + ε² == 0` (`ZeroSeparation`) and any non-finite intermediate/accumulator (`Overflow`); flags `min_separation_below_softening` when `ε > 0` and `min r_ij < ε`.
- **Symplectic KDK leapfrog (`step_kdk_isolated`):** Performs `K(Δt/2) → D(Δt) → evaluate → K(Δt/2)` with gated FSAL reuse (`accelerations_valid` flag, automatically priming before the first step or after checkpoint load so subsequent steps run 1 force evaluation each). Fixed `Δt` preserves a shadow Hamiltonian (zero observed secular drift across 20 circular and 10 eccentric `e = 0.5` orbits in `G3`/`G4`; `G3` radial oscillation `1.974e-5` matches the analytic `½(ω Δt)²` KDK bound to `< 0.1%`; `G5` convergence slopes `[2.0066, 2.0018, 2.0004, 2.0001]`).
- **Overflow-safe norms:** `vec3_norm` and the `max_acceleration` fallback use chained `f64::hypot` so norms do not overflow when components exceed `~10¹⁵⁴`.

## 6. Periodic Comoving & Ewald Numerics (`cosmogenesis-gravity` — Slice 3B)

- **Comoving drift/kick quadrature (`cosmogenesis-cosmology`):** `comoving_drift_factor` (`∫ dt/a² = H_0⁻¹ ∫ (a² E)⁻¹ d ln a`) and `comoving_kick_factor` (`∫ dt/a = H_0⁻¹ ∫ (a E)⁻¹ d ln a`) reuse `integrate_ln_a_with_breakpoints` (adaptive G7-K15 Gauss–Kronrod, verified against exact EdS formulas to `< 1e-12`). Also fixed the stale `a = a_turn - y²` doc comment on `invert_before_turnaround` to `a = a_turn (1 - z²)`.
- **Exact power-of-two comoving code units:** `CodeUnits::from_comoving_box_exact_roundtrip(box_size_m, total_mass_kg)` snaps `(L, M, T)` to normal IEEE-754 powers of two from strictly conserved `(L, M_tot)` (never instantaneous particle positions), so recomputing `CodeUnits` after reload reproduces the identical scaling and gives 0-ULP `SI ↔ code` checkpoint round-trips.
- **Ewald-periodic summation (`EwaldPeriodicSolver`):** Dimensionless unit-box (`L = 1`) formulation with validated `EwaldParams` (`α ∈ (0, 20]`, `r_cut ∈ [0.9, 10]`, `k_cut ∈ [1, 32]`; presets `standard()` `(3.2, 1.45, 5.5)` with 26 real shifts / 369 half-space `k`-modes and `high_precision()` `(3.5, 1.85, 7.0)` with 80 real shifts / 709 `k`-modes). Uses `libm::erfc` (`libm 0.2.16`, MSRV `1.63`, 0 runtime deps) and precomputes canonical real-space shifts (with `rc2 + 1e-12` boundary guard) and half-space reciprocal modes (`first non-zero h_i > 0`). Reciprocal space is factored via `O(N · N_k)` structure factors `(C_h, S_h)` into scratch buffers instead of `O(N² · N_k)`. Adds `(π / α²) M_tot` background and `m_i [2α/√π - Σ_{n≠0} erfc(α|n|)/|n|]` real-space self-potential so `U_com` is strictly `α`-invariant at `ε = 0` (`1.023e-15` in `G7`).
- **Ewald-screened Plummer softening:** Applies `ψ_real,ε(s) = -erfc(α s_ε) / s_ε` (`s_ε = √(s² + ε_u²)`, `ε_u < 0.5`) uniformly to `n = 0` and all `n ≠ 0` within `r_cut`. This keeps `f_ε = +∇_d ψ_ε` strictly conservative and `C^∞`-smooth across the minimum-image face `|d_i| = 0.5` (up to `erfc(α r_cut)`), eliminating the `O(ε_u²)` half-open face-tie asymmetry on even-`N` lattices (`N = 8, 64` drop from `1.656e-3` to `~1.8e-16` at `ε = 0.015`). When `ε > 0`, `s_ε ≥ ε_u > 0` avoids `s → 0` cancellation without a separate Taylor branch; when `ε = 0`, `s = 0` returns `ZeroSeparation`.
- **Canonical comoving KDK leapfrog (`step_kdk_comoving`):** Splits each expanding step `[a_n, a_{n+1}]` at the geometric midpoint `a_mid = exp(½ (ln a_n + ln a_{n+1}))`, performing `K(a_n, a_mid) → D(a_n, a_{n+1}) → wrap_periodic_code → evaluate → K(a_mid, a_{n+1})` with FSAL reuse (1 force eval/step after priming). Wrappers `step_kdk_comoving_dln_a` and `step_kdk_comoving_dt` (via `scale_factor_after_elapsed`) provide uniform logarithmic and cosmic-time stepping. `to_si` / `from_si` clamp rounded `>= L` coordinates to `0.0` so `[0, L)³` holds strictly.
- **Layzer–Irvine tracker (`LayzerIrvineTracker`):** Accumulates `∫_{a_0}^a K_pec da'` with the second-order trapezoidal rule (`O(Δln a²)` ratios `[3.58, 3.90]` in `G10`) and reports `relative_residual` (`res / |U_com|`), `relative_to_delta_u` (`res / |U_com - U_com,0|`, immune to the positive-to-negative `U_com` zero-crossing of perturbed lattices), and `relative_to_kinetic`.

## 7. Simulation Engine, Timestep Control & Checkpoint Resume (`cosmogenesis-engine` — Slice 3C)

- **Global timestep controllers (`timestep.rs`):**
  - `FixedDt` (isolated & comoving via `step_kdk_comoving_dt`) and `FixedDlnA` (comoving only; `a_next = a exp(Δln a)`). Fixed-step runs preserve KDK symplecticity (`symplectic = true`).
  - `AdaptiveCfl` (`EQ-33`): computes `Δt_acc = √(2 η ℓ / a_max)` (isolated) or `√(2 η ℓ_com a³ / |g_com|_max)` (comoving, mapped to `a_next` via `scale_factor_after_elapsed`), with `ℓ = ε` when `ε > 0` else `min r_ij`. Clamps explicitly to `[min_dt_s, max_dt_s]` (default `η = 0.025`; optional `error_on_min_dt = true` returns `EngineError::TimestepBelowMin` instead of clamping), comoving `[min_dln_a, max_dln_a]` (default `max_dln_a = 0.05`), and the exact target stop (`target_stop`), emitting `EventKind::TimestepClamped` whenever a bound activates.   - **Time-reversible symmetrization (Run 13):** before the clamps, the criterion step `τ` is passed through `solve_reversible_step(prev_dt, τ)` which solves the symmetric step-size equation `2 h h′ / (h + h′) = τ`, i.e. `h′ = τ h / (2h − τ)` (Binney & Tremaine §3.4; Dehnen 2022). This is an involution in `(h, h′)`, so the adaptive step sequence retraces exactly under time reversal (`g13_adaptive_kepler_step_sequence_is_time_reversible`: Kepler round-trip ≤ 10⁻¹⁰, backward sequence regeneration 10⁻¹²). First step (no `prev`) and the no-positive-solution case `2h ≤ τ` fall back to `τ`. Min/max clamps and `target_stop` landings are one-sided and break the symmetry. Because `Δt` still varies dynamically, `AdaptiveCfl` **breaks exact symplecticity** (`symplectic = false`).
- **0-ULP checkpoint/resume (`simulation.rs`, `SnapshotStateV1::code_units_si`):**
  - Every checkpoint emitted by `Simulation::to_snapshot` writes `SnapshotStateV1::code_units_si = Some([L, M, T])` (validated normal `> 0.0`, omitted when `None` for Slice 2B IC snapshots so their `payload_sha256` is unchanged) and always exports comoving velocities as `CanonicalComoving`. Reusing the stored power-of-two `CodeUnits` prevents midpoint exponent shifts when `floor_pow2(max |r_i|)` crosses a power of two during an eccentric isolated orbit (e.g. `0.25 au → 0.5+ au`).
  - `Simulation::from_snapshot` primes forces immediately so adaptive CFL and `SofteningBreached` see the identical `a_max` and `min r_ij` as an uninterrupted run, giving 0-ULP bit-identical `payload_sha256` resume across isolated, comoving fixed, and comoving adaptive CFL runs (`G11`).
  - Periodic checkpoints (`checkpoint_step_{:06}.json`) preserve the existing `metadata.notes` (passing `None`) rather than stamping a per-step note that would diverge from uninterrupted runs on resume. `wall_time_ms` is recorded strictly in diagnostics CSV/console output, never inside snapshots.
  - `LayzerIrvineTracker` restarts accumulation at each resume epoch because `∫ K_pec da` is not persisted in `SnapshotStateV1`.
- **NGP RMS overdensity & atomic exports (`diagnostics.rs`, `export.rs`):** `compute_ngp_rms_overdensity` bins massive particles onto a coarse periodic cubic mesh `N_g = floor((N/8)^(1/3)).clamp(2, 16)` (returning `None` if `N < 2` or `M_tot == 0`). `compute_snapshot_stats` is `O(N)` unless `StatsGravityOptions` is supplied (`--with-gravity`). Snapshots, diagnostics CSV (27 columns), event-log JSON (`EVENT_LOG_FORMAT_VERSION = 1`), and particle/summary exports all share `cosmogenesis_storage::write_bytes_atomic` (temp file + `sync_all` + policy check + atomic rename).
- **Clean pause & `max_steps`:** `Simulation` holds `pause_flag: Arc<AtomicBool>` (`pause()` and thread-safe `pause_handle()`), consumed via `swap(false, AcqRel)` at the top of each step so both pre-`run` and mid-`run` callback/cross-thread pauses halt cleanly at a step boundary and allow subsequent `run()` calls to continue.

## 8. Scalable Periodic Gravity — PM & P³M (`cosmogenesis-gravity`, Phase 4 — Slice 4A)

- **3D FFT wrapper (`fft3d.rs`):** `Fft3dPlan` wraps `rustfft::Fft<f64>` (6.4.1, `#![forbid(unsafe_code)]`) for unnormalized row-major (`z`-contiguous) cubic grids of even/general side `n ∈ 2..=MAX_FFT_GRID_N` (`256`), reusing `Fft3dScratch` (`lane` + 1D scratch). `signed_wave_index` maps DFT bin `q ∈ 0..n` to `h ∈ [-n/2 + 1, n/2]`.
- **Particle-Mesh (`pm.rs`):** `PmPeriodicSolver` (`O(N + N_g³ log N_g)`, `n_grid ∈ 8..=256` even) deposits particle masses `m_g` (not density) onto `grid` in canonical particle order so `M̂[h] = Σ m_g e^{-2π i g·h/N_g}`, multiplies by `Ĝ(h) = -(1/(π |h|²)) · D(h) · exp(-(2π |h| r_s / N_g)²)` with `ψ̂[0] = 0`, and executes an unnormalized inverse FFT returning unit-box `ψ[g]` directly (no `1/N_g³` factor). Supports `PmAssignment::Cic` (`p = 2`, 2³ = 8 stencil, `D = sinc⁻⁴`, default for pure PM) and `PmAssignment::Tsc` (`p = 3`, 3³ = 27 stencil, `D = sinc⁻⁶`), plus `PmGradient::Spectral` (`-(2π i h_a)` with Nyquist `q_a = N_g/2` zeroed; 4 iFFTs) and `PmGradient::FourthOrderFd` (`(ψ_{+2} - 8ψ_{+1} + 8ψ_{-1} - ψ_{-2}) / (12 h)`; 1 iFFT). Both preserve zero single-particle self-force and machine-precision `Σ m_i g_i = 0`.
- **Hybrid P³M (`pppm.rs`):** `PppmPeriodicSolver` sets `α = N_g / (2 · split_cells)` and `r_cut_u = split_cells · cutoff_factor / N_g < 0.5` (defaults `1.25`, `4.5`, `Spectral`; `high_precision`: `1.5`, `5.5`, `Spectral`). The long-range mesh pass uses `PmAssignment::Tsc` with `sinc⁻⁶` deconvolution to suppress `m = ±1` mesh-aliasing error by ~30–55× compared to CIC. The short-range pass uses a 3D linked-cell list (`n_cell = floor(1/r_cut_u)`) with 13 forward half-space neighbor offsets for `n_cell >= 3` (reverse-order insertion gives ascending `ParticleId` traversal for deterministic accumulation) and a direct minimum-image fallback for `n_cell < 3`, reusing `ewald::ewald_real_kernel`. Enforces `ε_u < r_cut_u` so `min_separation_below_softening` is exact, and adds `+(π/α²) M_tot + m_i (2α/√π)` before scaling by `G/L` and `G/L²` to match `EwaldPeriodicSolver`'s potential convention.
- **Runtime dispatch & config:** `PeriodicGravitySolver` abstracts `EwaldPeriodicSolver`, `PmPeriodicSolver`, `PppmPeriodicSolver`, and `ComovingSolver` (with `Pm`/`Pppm` boxed) for `step_kdk_comoving*`. Optional `schema_version = 1` `[integrator]` fields (`gravity_solver`, `pm_grid`, `pm_gradient`, `pm_smoothing_cells`, `pm_deconvolve_cic`, `pppm_split_cells`, `pppm_cutoff_factor`) omit when `None` so all existing config SHA-256 digests remain invariant.

## 9. Linear Growth and Cosmological Initial Conditions

- **General-FLRW linear growth (`cosmogenesis-cosmology/src/growth.rs`):** Solves the scale-invariant, overflow-free `a⁴`-scaled Riccati form `df/d ln a = (3/2) Ω_m(a) - c_1(a) f - f²`, `d ln D / d ln a = f` where `c_1(a) = (1/2)[Ω_m(a) + 2 Ω_k(a) + 4 Ω_Λ(a)]`, using deterministic classical RK4 with `Δln a ≤ 0.002`. Initializes at `a_0 ≪ min(a_eq, a)` on the exact Mészáros growing mode `f_0 = 1.5 y_0 / (1 + 1.5 y_0)` (`y = a / a_eq`) when `Ω_r > 0`, or `f_0 = 1` when `Ω_r == 0`. Rejects `Ω_m ≤ 0` and turnaround/bounce via `validate_expansion_interval`.
- **Transfer function & `σ_8` (`cosmogenesis-initial-conditions/src/transfer.rs`):** `EisensteinHu98` evaluates Wayne Hu's canonical `tf_fit.c` in `f64` (`Mpc`/`Mpc⁻¹`), supporting both `EisensteinHu98Bao` and `EisensteinHu98NoWiggle` (and exact `evaluate_zero_baryon` at `f_b == 0`). `tophat_window` switches to a 4-term Taylor series for `|x| < 10⁻²`. `LinearPowerSpectrum` normalizes `A_s` so `σ(R_8 = 8/h Mpc) = σ_8` via 8,192-panel composite Simpson integration over `ln k`.
- **3D Hermitian GRF & Zel'dovich (`zeldovich3d.rs`):** Generates Fourier modes over the canonical half-space `(q_x, q_y, q_z) ≤ (c_x, c_y, c_z)` with `⟨|Δ(h)|²⟩ = P(k, a_init) / V_mpc` (so `⟨δ(q)²⟩ = (1/V_mpc) Σ_{h≠0} P(k_h, a_init)`), `Δ(0) = 0`, computes `Ψ̂_a(h) = (i k_a / |k|²) Δ(h)` (zeroing `q_a = N/2` Nyquist planes), transforms via self-contained unnormalized row-major 3D IFFT (`rustfft`), subtracts residual floating-point mean displacement, wraps `(i + 0.5) Δq + Ψ` into `[0, L)³`, and assigns exact growing-mode velocities `v_pec = a H f Ψ` (or `p_can = a² H f Ψ`).

## 10. Friends-of-Friends Halo Finder & Power Spectrum (`cosmogenesis-structure`, Phase 4 — Slices 4C & 4D)

- **Spatial linking (`fof.rs`):** Periodic boxes use a 3D linked-cell grid (`n_cell = clamp(⌊L / l_link⌋, 3, 128)`) with 13 forward half-shell neighbor offsets plus same-cell `i < j`; isolated boxes use a sparse `BTreeMap<(i64, i64, i64), Vec<usize>>`; small sets (`n ≤ 64` or `n_cell < 3`) fall back to exact all-pairs. Components are merged with a path-halving Disjoint-Set Union whose canonical root is always the smallest `ParticleId` index, guaranteeing permutation-invariant determinism.
- **Unwrapping & binding:** Groups within `< 0.25 L` of their smallest-ID anchor unwrap via single-pass minimum-image offset; larger groups run a deterministic BFS spanning tree along FoF edges (`≤ l_link`, local cell-indexed when `k > 64`), setting `wraps_box = true` if the span reaches `≥ 0.5 L` or a non-contractible torus cycle is detected. Kinetic energy uses `u_phys = (v_pec - v_cm) + H(a) r_phys` (with `H = 0` in isolated mode); pairwise self-potential `U = -G Σ_{i<j} m_i m_j / √(r_phys,ij² + ε_phys²)` runs exactly for `k ≤ binding_exact_limit` (default `4,096`). Retained halos sort strictly by `(mass desc, count desc, min_particle_id asc)` and seal into SHA-256-verified `HaloCatalogV1`.

- **Isotropic 3D CIC power spectrum (`clustering.rs`, Slice 4D):** Active massive particles are deposited in ascending `ParticleId` order via CIC (`p = 2`) onto an even cubic grid `N_g ∈ 8..=256`, converted to `δ_g = m_g / m̄ - 1`, and transformed with an unnormalized forward 3D FFT (`rustfft`). Per-mode power `P(k_h) = (V / N_g⁶) |Δ[h]|²` is optionally divided by `Π_a sinc(π h_a / N_g)⁴` (`deconvolve_cic = true`, using `1 - u²/6` for `|u| < 10⁻⁸`) and averaged over all `h ≠ 0` modes into linear or logarithmic radial `k` bins across `[k_f, k_Nyq]` (or `[k_f, √3 k_Nyq]` with `include_corner_modes = true`). Generalized Poisson shot noise `P_shot = V Σ (m_i / M_tot)²` is accumulated in normalized mass fractions to avoid overflow (`= V / N_act` for equal masses). Note: simple `sinc⁻⁴` deconvolution does not cancel Nyquist aliasing (accurate for `k ≲ 0.5 k_Nyq`), and quiet Zel'dovich perturbed lattices exhibit sub-Poisson noise so `P_sub` can be negative at high `z` (use `P_raw` there). **Interlacing (Run 13, opt-in `interlaced = true` / `--interlaced`):** a second CIC pass offset by half a cell per axis is combined as `δ̂[h] = ½ (δ₁[h] + e^{+iπ Σ_a h_a / N_g} δ₂[h])` before `|δ̂|²` (Sefusatti et al. 2016), removing the odd aliasing images (the dominant alias contribution) — pinned by `s10_interlaced_paint_removes_odd_aliasing_images` (odd-parity alias power collapses `> 10⁹×`, even-parity modes preserved to `10⁻¹²`). Default `false` keeps all existing digests pinned.

## 11. Thermal History — Exact Frozen-Coefficient Exponential Integrator (`cosmogenesis-cosmology`, Phase 5 — Slice 5A)

- **Stiffness and the abandoned explicit scheme:** The coupled recombination–Compton system is violently stiff (`K_c / H ~ 10⁶` at `z ~ 2500`; eigenvalue products `|λ| Δt ~ 10¹³` on cosmological steps). Classical RK4 (tried first) oscillates and drives `x_e → 10⁻²⁰`; it is **abandoned** and must not be reintroduced. The shipped integrator instead solves each frozen-coefficient sub-step **exactly** (see `EQ-52`): the ionization step `x' = P - Q x - R x²` in the stable deviation form `x = x_eq + d₀ e^{-SΔt} S / (S + R d₀ (1 - e^{-SΔt}))` around the Saha root `x_eq = 2P/(Q+S)` (conjugate form; the naive `(-Q + S)/(2R)` cancels catastrophically when `Q² ≫ 4RP`), and the temperature step `T_b → T_ss + (T_b - T_ss) e^{-(2H + K_c)Δt}` with `T_ss = K_c T_r / (2H + K_c)`.
- **Splitting & freezing:** Strang splitting per uniform redshift step (half `T_b`, full `x_e`, half `T_b`), midpoint-frozen coefficients with the second-order cosmic-time conversion `Δt = Δz / [(1 + z_mid) H(z_mid)]`. Degenerate branches are handled analytically (`S = 0` → `x / (1 + R x Δt)` pure recombination tail; `R = 0` → exponential relaxation to `P/Q`); `exp(-SΔt) → 0` underflow is the physical freeze-out, not an error. All rate evaluations floor `T ≥ 10⁻³⁰⁰ K` to prevent `f64` overflow cascades from denormal `T_b`.
- **Convergence & determinism:** Validated in an independent Python prototype and pinned in tests: `N = 2048 → 8192` keeps `x_e(final)` within `5 %` and `z_*` within `2` in redshift; the solve is bitwise deterministic (identical `to_bits()` outputs across runs). Optical depth uses trapezoid quadrature on the same grid; `z_*` is refined parabolically around the discrete visibility maximum.

## 12. Planned Numerical Methods (Not Yet Implemented)

- **Phase 5:** Implicit ODE stepping for the stiff Peebles (1968) recombination equation and Compton-coupled baryon temperature `T_b(a)`.
- **Future optimization:** Optional isolated Barnes-Hut octree and custom binary `SnapshotV2` format (deferred until `N ≳ 64³` multi-checkpoint runs).

## 13. [I4] v2 Machinery — Checkpoint Rotation, Operator Scheduling, Rung Schedule

**Two-level checkpoint rotation (`checkpoints.rs`).** Periodic checkpoints rotate through `recent/` (rolling window of `recent_keep`, default 4) and every `milestone_every` steps a byte-identical copy is retained in `milestones/` (newest `milestone_keep`, default 8). Filenames stay `checkpoint_step_<NNNNNN>.json`. `find_latest_checkpoint` scans `recent/`, `milestones/`, and legacy flat files (deterministic tie-break: lexicographically greatest path). Young/Daly SCR guidance `W ≈ √(2μC)` (osti.gov/servlets/purl/2406527) informs interval choice and is documented, not enforced. Rotation is opt-in (`None` keeps the legacy flat layout bit-for-bit).

**Operator-split subgrid hooks (`operators.rs`).** `SubgridOperator` declares a `sync_interval` in whole steps (≥ 1) and `advance(step, elapsed_s)` receiving the time accumulated since its previous call (operator-split subcycling). `OperatorScheduler::run_step` accumulates `dt` for all operators and executes the due ones in canonical `OperatorKind` order — Gravity, Hydro, Cooling, Chemistry, StarFormation, Feedback, BlackHole (declaration order = canonical order; stable within equal kinds). Per-step behaviour is a pure function of (operators, step, dt): deterministic by construction. Custom operator state is not yet part of snapshots (stated gap).

**Rung schedule (`rungs.rs`).** Timesteps live on a power-of-two ladder `τ(r) = τ₀·2^(−r)` (Farr & Bertschinger 2007). `RungTracker::step_toward(target)` implements the Makino et al. (2006) / Dehnen (2017) change rules: `|Δr| ≤ 1` per step, promotion (larger dt) any time, demotion (smaller dt) only when the completed-step count on the current rung is even (flip-flop guard at even boundaries of the target rung). The pluggable `StepCriterion` trait carries a `StepContext { accel, velocity, softening }` and is concretized as the acceleration criterion `Δt = √(2ηε/|a|)` (Power et al. 2003), the velocity criterion `Δt = τ ε/|v|`, and the velocity–acceleration criterion `Δt = τ |v|/|a|` (VINE, Nelson 2006, arXiv:0802.4245 eqs. 10–13, τ ≈ 0.5), with `min_criterion_dt_s` taking their minimum; the tidal criterion is deferred. The criterion is evaluated symmetrized: `u = 2hh′/(h+h′)` (`symmetrized_weight_s`, bitwise symmetric in its arguments and pinned equal to the `solve_reversible_step` invariant of §12).

**Known symmetry caveat (honest).** The *criterion* is exactly symmetric; the *schedule* cannot be: state-local rung rules + `|Δr| ≤ 1` + target attraction are mutually incompatible with an exact palindrome (and block steps reference absolute time — Dehnen 2017 §3). The Makino/Dehnen rules replace the linear energy drift of naive adaptation with a random walk. Trajectory-reversal testing over rung schedules is the named follow-up when multi-rate gravity kicks land (Phase 9).

## 14. Known Systematics — FoF Halo Definition and Recombination Accuracy

**FoF boundary fuzziness (Pass 2 research).** Friends-of-Friends with `b = 0.2` traces an isodensity surface, not a spherical-overdensity edge: Warren et al. (2006) and More et al. (2011) find the true FoF edge at local overdensity δ ≈ 74–81 (not the textbook `3/(2πb³) ≈ 180`), with enclosed overdensity ≈ 250–600 depending on concentration and resolution — and it is mass-dependent. The boundary is inherently fuzzy even at millions of particles. Consequently FoF `mass_kg` is an isodensity-surface mass; use `virial_radius_proxy_*` for SO-style estimates. Percolation (fragmented objects bridged into unphysical groups) biases the mass function at percent level; groups with `wraps_box = true` are flagged per-halo and reported via the `percolation_advisory` CLI warning (advisory only — no hard enforcement).

**Recombination accuracy ladder.** The thermal history uses Peebles-level three-level-atom physics with an `alpha_b_fudge` rate normalization (default 1.125; RECFAST-class hydrogen fudge is ≈ 1.14). Against precision references this gives `z_star = 1079.20`, about 1.0 % below Planck 2018 `z_* = 1089.92 ± 0.25` (multilevel HyRec/CosmoRec codes). Unmodeled effects: He I 2¹P–1¹S continuum opacity (Kholupenko et al. 2007: `a_He = 0.36`, `b_He = 0.97`), the He I 2³P–1¹S intercombination rate (~0.1 % in `x_e` around z ≈ 1900), two-photon and Lyman-α radiative transfer. Adequate for demonstration and structure work; **not** precision-CMB accuracy. The `--alpha-b-fudge` sensitivity band (f_H = 1.125 → `x_e(0)` −12 %, `z_star` −0.2) quantifies the dominant knob.

## 15. Stellar Formation & Evolution Prescriptions (`cosmogenesis-stars`, Phase 6)

**IMF.** Kroupa (2001) three-part power law `ξ(m) ∝ m^(−α)`, α = 0.3 / 1.3 / 2.3 with breaks at 0.08 / 0.5 M⊙ (continuity constants `k₁ = 2`, `k₀ = 25` for `k₂ = 1`, per Pflamm-Altenburg & Kroupa 2006); Salpeter (1955) α = 2.35 alternative. Sampling uses the closed-form inverse CDF with 53-bit uniform deviates from `ChaCha20Rng` — deterministic under fixed seed.

**Tracks (parametric, `EmpiricalFit`).** `t_ms(M, Z) = 10 Gyr · M^(−2.5) · (Z/Z⊙)^(−0.05)` (classical M−L scaling + metallicity opacity term; `Z⊙ = 0.02` Hurley convention); post-MS = `t_ms/9` (MS ≈ 90 % of the nuclear lifetime); ZAMS `L(M)` piecewise slopes 2.3 / 4.0 / 3.0 / 2.8 at 0.43 / 2 / 20 M⊙ anchored `L(1 M⊙) = 1`; `T_eff` log-slopes 0.36 / 0.637 / 0.285 at 1 / 10 M⊙ anchored 5772 K; `R/R⊙ = sqrt(L)·(5772 K/T_eff)²`. Calibrated so the solar star is exact (t = 10 Gyr, L = 1, T = 5772 K, R = 1 R⊙) and 0.88 M⊙ ≈ 13.8 Gyr matches the age-of-Universe anchor to 2 %.

**Remnants.** WD: Weidemann (2000) IFMR `M_WD = 0.109 M_i + 0.394` on 0.8–8 M⊙ (He-WD branch `0.5 M_i` below 0.8); NS: 1.36 M⊙; BH: `M_i/2` (RC93-style). Boundaries at 8 / 25 M⊙ are Z-independent (documented simplification).

**Yields.** Net-new metal production tables over anchor masses with log-m linear interpolation, channels: AGB (1–8 M⊙, Karakas 2010 trends at Z = 0.02), core-collapse (8–100 M⊙, Kobayashi et al. 2006 / CK+11 normal-SN grid at Z = 0.02 — O 0.45/3.01/6.3, Fe ≈ 0.07/0.07/0.26 at 13/25/40 M⊙), Type Ia (1.4 M⊙ WD disruption, Iwamoto et al. 1999 W7 after decay: tracked bins C 0.05, O 0.14, Mg 0.015, Si 0.254, Fe 0.941 — exactly 1.4 M⊙, Ni folded into Fe). The unprocessed remainder carries the birth H/He/metal composition (`X:Y = 0.70:0.28` split of `1 − Z`), so `Σ_i ejecta_i = M_i − M_rem` exactly.

**Formation (`SemiAnalytic`).** One-zone `GasReservoir` (mass, Z, T, volume); criteria: density ≥ threshold (default 10 cm⁻³-scale) **and** mass ≥ Jeans mass `M_J = (π/6)(πkT/Gμm_H)^(3/2) ρ^(−1/2)` (μ = 0.62) **and** mass ≥ sampling floor; formation budget leaves one Jeans mass behind; `t_ff = sqrt(3π/32Gρ)`. Enrichment: deaths return ejecta to the reservoir and recompute `Z' = (M·Z + Σ metals)/(M + Σ returned)` — subsequent generations inherit the new Z (causality pinned by `p6d`).

### 15.1 Type Ia delay-time distribution and optimal sampling (pass 3)

**Type Ia DTD (Maoz & Graur 2017).** `DTD(t) = A·(t/Gyr)^s`, `s = −1.1`, support `[40 Myr, 13.7 Gyr]` (no SNe Ia before WDs exist), normalization `A` fixed in closed form so the Hubble-integrated efficiency is exactly `N_Ia/M⋆ = 1.3 × 10⁻³ M⊙⁻¹` (Kroupa-IMF masses). `expected_ia_count(M, t_birth, t_now)` returns the deterministic expectation over delays `d ≤ min(elapsed, 13.7 Gyr)` — an expectation value, not a stochastic event sampler. Type Ia ejecta is a full 1.4 M⊙ CO-WD disruption (W7 fractions after decay, **H/He-free**). `ia_event_delays_s(M)` converts a formed mass into a deterministic event list: `round(M·η)` events at equal-probability quantiles of the DTD (analytic inverse CDF of `t^-1.1`); field η = 1.3e-3 M⊙⁻¹, cluster η = 5.4e-3 M⊙⁻¹ (`ia_event_delays_with_efficiency_s`, Maoz & Graur 2017 — exposed for Phase 7).

**Optimal sampling (Schulz et al. 2015 style).** `Imf::sample_optimal_msun(M_ecl)` places `N` stars at equal-quantile midpoints `(i − 1/2)/N`, with `N` and the top mass `m_max = quantile(1 − 1/(2N))` solved self-consistently against the mass budget, closed by one uniform renormalization (exact to 1e-9). Deterministic and Poisson-free: a 100 M⊙ clump cannot draw a 60 M⊙ star, reproducing the observed tight `m_max–M_ecl` relation (Kroupa et al. 2013). Stochastic ChaCha sampling remains available and is the default in `form_stars`.

## 16. Universe Control Plane (Phase 6B, Run 20)

**Event envelope (VOEvent-inspired).** `SimulationEvent` carries the §6-required
fields: timestamp (id/step/scale-factor/cosmic-time), type (`EventKind` payload),
`context.object_ref` (relevant object or region), `context.trigger` (physical
trigger label), `context.model` (producing `ModelKind` + name), and
`context.cites` (causal predecessor `EventId`s). Discipline: events are emitted
only from actual simulation results (condition-triggered; rule R1). Format v2
JSON; v1 documents remain parseable (`EventLog::from_json_bytes`, strictly
monotonic ids). Queries: `events_in_time_range`, `event_counts_by_kind`.

**Time-jump semantics (FMI-inspired).** `advance_by_duration(span)` /
`advance_to_time(t)` / `advance_by_steps(n)` execute the engine's standard
integration schedule with end-time clipping — never a multiplied timestep.
Before a jump, every registered `ModelSpec` (declared accuracy cadence
`max_step_s`, optional horizon `valid_until_s`) is preflighted: horizon
violations and budget-exceeding cadence requirements (`ceil(span/max_step_s) >
max_steps_per_jump`) are refused with `EngineError::TimeJumpRefused` naming the
blocking model, the reason, `required_steps`, and `step_budget`. Known fixed
point: target landing uses a scale-aware ULP tolerance
(`dt + 8ε·scale ≥ remaining` ⇒ clip-and-land) so targets at exact multiples of a
fixed dt land directly instead of tripping `AlreadyAtTarget` (bug fixed in this
pass; pinned by u5/u6).

**Physical-model configuration (SED-ML-inspired).** `[physical_model]` declares
the law set separately from the simulation procedure: `universe_kind`
(only `"reference"`), `hypothetical` switches (must be empty), and explicit
`[physical_model.constants]` declarations validated bit-for-bit against the
compiled reference table (`G`, `c`, `h`, `k_B`, `sigma_SB`, `a_rad`, `M_sun`,
`au`, `pc`, `yr`). Deviations are refused with
`UnsupportedUniverseKind`/`HypotheticalPhysicsUnsupported`/
`AlternativeConstantsUnsupported`/`UnknownPhysicalConstant`. The section
participates in `config_sha256` (model identity) only when present — existing
config digests are unchanged.

**Diagnostics.** `Simulation::universe_diagnostics()` aggregates the §8 list:
cosmic time, scale factor, redshift, active models (with cadence + validity
notes), current step and last timestep, entity counts, event totals by kind,
softening-breach steps, and machine-readable numerical warnings.

## 17. Semi-analytic galaxy evolution (Phase 7) (single-zone model, exact budgets)

State vector per galaxy: cold gas + metals, hot gas + metals, ejected gas + metals, stellar mass + metals, bulge mass (component of the stars), SMBH mass, cumulative accreted mass, cumulative newly synthesized metals, initial-condition baseline, parents (lineage ids), merger count.

Accretion split (Dekel & Birnboim 2006 threshold, parametric): `T_vir = 35.9 (v_vir/km s⁻¹)² K` with `v_vir = sqrt(G M_vir / R_vir)`; accreted baryons enter the cold reservoir when `T_vir < T_cold` (cold flow, default 10⁶ K ≈ v_vir 175 km s⁻¹) and the hot reservoir otherwise (shock heating).

Cooling (White & Frenk 1991 single-zone form): `t_cool = (3/2) k_B T_vir / (n Λ)`, evaluated at the mean hot density inside `R_vir` (`n = ρ/(μ m_p)`, `μ = 0.6`); the cooling function is the parametric Sutherland & Dopita-like fit `Λ = Λ₀ (T/10⁶ K)^α (1 + b Z_hot/Z⊙)` (defaults `Λ₀ = 10⁻²³ erg cm³ s⁻¹`, `α = −0.7`, `b = 1`); the cooled mass is the exponential-decay form `M_hot (1 − exp(−Δt/t_cool))`, carrying the hot metals with it.

Star formation (Kennicutt 1998): `Σ_SFR = A (Σ_gas / 1 M⊙ pc⁻²)^N` with `A = 2.5×10⁻⁴ M⊙ yr⁻¹ kpc⁻²`, `N = 1.4`, applied to the cold disk of radius `r_disc = 0.035 R_vir` (spin-parameter 0.05 proxy) when `Σ_gas ≥ Σ_min` (default 10 M⊙ pc⁻², Martin & Kennicutt 2001 threshold); the formed mass per step is `min(SFR · Δt, max_cold_frac · M_cold)`.

Enrichment (instantaneous recycling; Tinsley 1980): returned fraction `R` and net metal yield `y` are computed once from the Phase 6 IMF and yield tables (Kroupa 2001 IMF 0.08–100 M⊙, optimal sampling, `z_birth = 0`, metals = all ejecta elements other than H and He); formed gas returns `R · dm` to the cold phase carrying birth metals `Z_cold · R · dm` plus fresh metals `y · dm`; locked mass `(1−R) dm` carries `Z_cold (1−R) dm` into the stars.

Feedback (Guo et al. 2011 / Kang & van den Bosch / Croton forms): reheat loading `ε_rh = min(ε [0.5 + (V₀/v_vir)^β], α_SN (V_SN/v_vir)²)` (energy cap; defaults `ε = 1`, `V₀ = 70 km s⁻¹`, `β = 2`, `α_SN = 0.25`, `V_SN = 630 km s⁻¹`) moves `ε_rh · dm_formed` cold → hot with its metals; ejection loading `η = (V₀/v_vir)^β_e` (defaults 220 km s⁻¹, exponent 2) moves `η · dm_formed` hot → ejected with the hot metallicity; both are capped by the available reservoir.

AGN maintenance mode (Croton et al. 2006 / Gabor 2010 criterion): the SMBH grows `f_BH · SFR · Δt` (default `f_BH = 10⁻³`); when `t_cool > t_ff` (quasi-hydrostatic halo; `t_ff = sqrt(3π/(32 G ρ_hot))`) maintenance heating `κ · dm_BH` (default `κ = 10`) offsets cooling, never exceeding it; the ordering is non-circular (predicted star formation from cold + raw cooling feeds the SMBH growth before the net cooled mass joins the cold phase).

Disk instability (Mo et al. 1998 criterion as in Guo et al. 2011 eq. 17): when `V_c / sqrt(G m_d / r_d) ≤ 1` the disk stars transfer to the bulge until stability is restored (transferred mass `m_d − V_c² r_d / G`); the bulge is a component of the stellar mass (no double counting).

Mergers (Guo et al. 2011): the baryonic mass ratio `q = M_sec/M_pri` sets the class; major mergers (`q ≥ 1/3`, configurable) put all combined stars into the bulge (spheroid); minor mergers add `minor_bulge_fraction` (default 1) of the secondary's stars to the bulge and the secondary's cold gas to the primary's cold reservoir; hot, ejected, and metal reservoirs sum; SMBHs add; lineage records both progenitor ids (and their ancestors) with `merger_count = 1 + pri + sec`.

Conservation invariants: every step transfers exact masses between components, so the baryon residual `(initial + accreted) − (cold+hot+ejected+stars+SMBH)` and metal residual `(initial + accreted_metals + new_metals) − Σ component metals` close to f64 rounding; the acceptance gate asserts `|residual| ≤ 10⁻⁹ · scale` at every step and exactly through mergers; the initial-condition baseline field makes residuals compose across merger trees.

Determinism: pure f64 arithmetic with fixed operation order; the enrichment scalars are deterministic functions of the IMF grid (optimal sampling, no RNG); repeated sequences are bitwise identical (p7g).

Test coverage map (Phase 7, `tests/galaxies/semi_analytic_galaxies.rs`): p7a budgets (200 steps + final); p7b merger conservation + lineage; p7c feedback/ejection/metallicity causality; p7d condition-triggered events (no trigger → no events; full trigger metadata); p7e Kennicutt power law + threshold; p7f cooling scaling + cold/hot flow regimes; p7g bitwise determinism; p7h bulge channels (major/minor/instability); p7i reheat + dwarf ejection + energy cap; p7j AGN maintenance offset; p7k enrichment scalars + metal budget.

## 18. Camera & observation mathematics (Phase 10 groundwork) (SpaceEngine-informed)

Dual-coordinate world positions: each axis is stored as an integer cell of `2⁴⁰` m plus a f64 offset in `[0, 2⁴⁰)`; camera-relative subtraction (`(Δcell)·2⁴⁰ + Δoffset`) is exact for cell differences below `2¹³` and keeps sub-millimetre precision anywhere in the observable volume (plain f64 metres degrade to ≈ 2 m resolution at 10²⁶ m); f64 rounding can land an offset exactly on the upper boundary (tiny negative coordinates), which is carried into the next cell (the `v2` pin found this bug).

Speed auto-tuning (SpaceEngine): `speed = clamp(auto_factor · distance_to_surface, min, max)` with `auto_factor = 0.9 s⁻¹`; free-flight steps translate in the camera frame by `speed·Δt` and then apply intrinsic rotations in the fixed order `roll ∘ yaw ∘ pitch` (deterministic; `v5`).

Log-distance autopilot: straight-line path with geometric distance profile `d(t) = d_end · (d₀/d_end)^(1−u(t))` where `u = smoothstep(t/T)` (eased, zero velocity at both ends) and `d_end = 1.05 · target_radius` (proportional clearance keeps the flight profile exactly scale-invariant: normalized profiles depend only on `d₀/d_end`, `v3`); `TrackTarget` orientation is the minimal-rotation look-at re-centered every sample.

Orientations: f64 unit quaternions; `from_to` uses the half-angle construction with a deterministic perpendicular fallback at 180°; `slerp` is shortest-path with a normalized-lerp fallback above `dot = 0.9995`; look-at is minimal-rotation (no roll stabilization).

View transform: floating origin (only `world − camera` is computed), pinhole projection `x = (f/aspect)·x_v/w`, `y = f·y_v/w` with `f = 1/tan(fov/2)`; depth mappings — reversed-Z `(1/w − 1/far)/(1/near − 1/far)` (SpaceEngine 2015 reversed floating-point depth buffer: near → 1, far → 0, linear in `1/w`) and logarithmic `log(Cw+1)/log(C·far+1)` (Kemen: near → ≈ 0, far → 1, `C = 1/near` for near-metre resolution) (`v7`).

Observation levels (CORE_REQUIREMENTS §4): the eight contract levels are selected by viewport span `L = 2·d·tan(fov/2)` over hard monotone bands (`Planet < 10⁸ m ≤ Star < 10¹¹ ≤ PlanetarySystem < 10¹⁴ ≤ StellarSystem < 10¹⁸ ≤ Galaxy < 10²² ≤ GalaxyCluster < 10²⁴ ≤ CosmicWeb < 10²⁶ ≤ Universe`); selection is deterministic and never oscillates with distance (`v6`); `screen_error_px = (node_size/distance)·(h/2)/tan(fov/2)` feeds Phase 10 LOD traversal.

Camera purity: every operation is a pure function over read-only inputs returning new state; the mock-state pin (`v1`) shows a full navigation session leaves the state hash unchanged (the Phase 10 gate repeats this over live `Simulation` state); full sessions are bitwise reproducible (`v8`).

Test coverage map (camera, `tests/viz/camera_observation.rs`): v1 purity; v2 dual-coordinate precision; v3 log-distance autopilot; v4 speed auto-tuning; v5 free-flight semantics; v6 observation levels + screen error; v7 depth mappings; v8 determinism.

## 19. Monte Carlo EPS merger trees (Phase 9 groundwork) (statistical representation)

State per node: mass, redshift, collapse threshold `ω`, progenitor list, descendant link, smooth-accretion mass. Trees are generated backwards from the host: each level steps `Δω` back in collapse threshold (`ω(z) = δ_c0 / D(z)`, `δ_c0 = 1.686`; the growth factor `D(a)` is the Peebles integral `D(a) ∝ E(a) ∫₀^a da'/(a'E(a'))³` for a flat universe, integrated on a fixed 512-point log-`a` grid and normalized to `D(0) = 1`; exact `D = a` in the EdS limit).

Branching (Cole et al. 2000 / GALFORM binary-with-accretion): with `P = ∫_{M_res}^{M₂/2} dN/dM₁ dM₁` the expected progenitor count one step back and `R ~ U[0,1)`, `R > P` keeps a single progenitor `M₂(1−F)`; `R ≤ P` samples `M₁` from the progenitor mass function over `[M_res, M₂/2]` and assigns `M₂(1−F) − M₁` to the companion; `F` is the fixed smooth-accretion fraction from sub-resolution halos. Splitting is only attempted when `M₂(1−2F) ≥ 2 M_res`; leaves carry zero booked accretion.

Extended Press-Schechter ingredients (sharp-`k` filter; Bond et al. 1991, Bower 1991, Lacey & Cole 1993): `f_SC(S₁,ω₁|S₂,ω₂) = (1/√(2π))·Δω/ΔS^{3/2}·exp(−Δω²/(2ΔS))` with `S ≡ σ²(M)`, `ΔS = S₁−S₂`, `Δω = ω₁−ω₂`; the progenitor mass function `dN/dM₁ = (M₂/M₁)·f_SC·|dS₁/dM₁|` is integrated and inverted as `dN/dln M₁ = (M₂/M₁)·f_SC·slope·S₁` on a fixed 128-point log-mass grid (trapezoid + first-crossing inversion). The mass-variance model is the documented power law `S(M) = σ₀²(M/M₀)^(−slope)` (analytic placeholder; wiring real `σ(M)` from the Phase 4 power spectrum is the LIMITATIONS §12 upgrade); the Parkinson, Cole & Helly (2008) Millennium calibration `n = n_EPS·G(S₁/S₂, ω²/S₂)` is the accuracy upgrade.

Conservation invariants: every branching satisfies `descendant = Σ progenitors + smooth accretion` (mt2, internal nodes) and the global ledger `host = Σ leaves + Σ smooth accretion` closes to f64 rounding (mt6); no resolved node falls below `M_res` (mt3). Determinism: uniform draws come from a seeded `rand_core` 0.10 stream (`next_u32 · 2⁻³²`), identical seeds give bitwise-identical trees (mt1); branching counts match the analytic `Σ P` within binomial noise (mt4). Redshifts are read from a 257-entry monotone `ω → z` table built once per tree (the growth integral is far too expensive per node — this replaced a 700× slower per-node inversion).

Test coverage map (trees, `tests/structure/merger_trees.rs`): mt1 determinism + non-degeneracy; mt2 per-branching conservation; mt3 resolution floor; mt4 branching statistics; mt5 termination + lineage; mt6 global ledger + variance-model inversion.


## 19.4 Variance models & Millennium calibration (Run 24 update)

The PMF weight is now generic in the variance model:
`dN/dlnM₁ = (M₂/M₁)·f_SC·|dS/dlnM₁|·G`, with `|dS/dlnM| = |dlnS/dlnM|·S`
evaluated by finite differences of `ln S` (valid for any `S(M)`, not just
power laws).

- **`VarianceModel`** selects `PowerLawVariance` (analytic),
  `TabulatedVariance` (log–log interpolation of a deterministic S(M) table,
  clamped at the boundaries), or `BbksVariance`: BBKS CDM transfer function
  with the Sugiyama shape parameter, `σ²(R) = (1/2π²)∫k²P(k)W²(kR)dk` on a
  fixed 4096-point log-k grid, amplitude fixed by `σ₈` (exact by
  construction on the same quadrature), cached as a 256-node lnM table for
  the hot path.
- **`ParkinsonCalibration`** multiplies the PMF by the P08 perturbing
  function `G(σ₁/σ₂, δ₂/σ₂) = G₀(σ₁/σ₂)^γ₁(δ₂/σ₂)^γ₂` in both the split-rate
  integral and the CDF-inversion sampler (σ₁/σ₂ = √(S₁/S₂), δ₂/σ₂ = ω/√S₂).
  `millennium_fit()` = (0.57, 0.38, −0.01); `identity()` = (1, 0, 0) is
  bitwise-equivalent to no calibration (pinned mt8). The calibration is
  optional config (`None` = pure EPS) and forms part of the model identity.

## 20. Planetary formation & thermal numerics (Run 25)

- **Annulus sweep (deterministic).** Oligarchic annuli from `a_in` outward
  with `Δa = β̃ R_H(a, M)`; feeding zones are **midpoint-tiled** — each
  embryo owns `[b_{i−1}, b_i]` with `b_i` at the orbit midpoint, so zones
  partition `[a_in, a_out]` exactly and `Σ solid_used ≤ solid_budget` holds
  by construction (pinned p8d). Embryo solids are clamped to their zone
  (`min(M_iso, zone mass)`); the raw Kokubo–Ida `M_iso` is kept as the
  formation record.
- **Mass integrals.** `∫ 2πa Σ(a) da` evaluated in closed form per
  power-law segment (`Σ = Σ₁ a^(−p)`, primitive `a^{2−p}/(2−p)`), split at
  the snow line for the `f_ice` jump. Unit discipline: `1 g cm⁻² = 10 kg m⁻²`.
- **Thermal evolution.** Explicit Euler with the **exact discrete ledger**
  `ΔU = (H − L)Δt` (the report's ΔU *is* `H−L` by construction, pinned
  bitwise), re-derived from `C_v M ΔT` to 1e-9. Steps that would drive
  `T_int ≤ 0` are **refused** (never silently integrated past stability);
  with the insulating `ε_eff`, geological steps (≤ 50 Myr in the pin) are
  well inside the limit.
- **Shell quadrature.** Gravitational energy `U = −Σ_i G m_i Δm/r_i` over
  equal-mass shells with mid-volume radii; reproduces `−(3/5)GM²/R` for
  uniform density to <1% at 2000 shells (pinned); differentiation energy
  `E = U_mixed − U_separated ≥ 0` converges to <0.5% between 1000/2000
  shells.
- **Hill screening.** `R_H,mut = ((m_i+m_j)/(3M_*))^{1/3} (a_i+a_j)/2`;
  criterion `Δa/R_H,mut > 2√3` on adjacent pairs sorted by `a`.


## 21. Multi-rate scheduler synchronization (Run 26)

The unified scheduler (AMUSE-style) coordinates per-model cadences under
one global monotone clock:

- **Clock**: `FrameInfo { step, scale_factor, cosmic_time_s }` is captured
  once per engine step (post-update) and passed to every operator whose
  cadence falls due. Operators never read the wall clock and never
  interpolate the frame.
- **Cadence**: `OperatorScheduler::run_step(step, dt, frame)` accumulates
  `dt` for every operator and calls `advance(step, elapsed_s, frame)` only
  when `step % sync_interval == 0`, in canonical `OperatorKind` order
  (Structure → Gravity → Hydro → Cooling → Chemistry → StarFormation →
  Feedback → BlackHole → Planets). The accumulated `elapsed_s` is exactly
  the physical time since that operator's last advance — per-model
  timestep separation without multiplying the global timestep.
- **Data flow**: inter-operator coupling is typed and unidirectional
  (`HaloDelta` from structure, `StarFormationRecord` from galaxies),
  written before readers run within the same `run_step` (canonical order
  guarantees this). No operator mutates another's state.
- **Events**: operators enqueue `PendingEmission` with ordinal-based
  citations; the coupler records them after each step in ordinal order
  and resolves citations to `EventId`s (a citation must target an already
  recorded emission — refused otherwise, never fabricated).
- **Jump equivalence** (pinned u9d): `advance_by_duration` ≡ manual
  `step(Some(RunTarget::CosmicTime(t_end)))` to completion ≡
  `advance_to_time(t)` — bitwise identical, including operator syncs and
  their exported states, across epoch boundaries.
- **State round-trip** (pinned u9c/u9f): every operator exports opaque
  state into the snapshot (`subgrid_states`); trees regenerate
  deterministically from stored seeds. Restarts at any synchronization
  boundary rejoin the unbroken run bitwise.

Documented interpolation rule: main-progenitor mass at a redshift uses the
first chain node with `z_node >= z_target` (step function over discrete
tree levels — no continuous interpolation that would invent resolution
the tree does not have).


## 22. Octree LOD selection for observation (Run 27)

The observation octree (`cosmogenesis-viz::octree`) implements the
Fraedrich 2009 sub-pixel criterion over a read-only catalog:

- **Build**: camera-independent spatial octree in the precision-safe frame
  of the first object (`WorldPosition::to_relative_m`), split threshold +
  max depth, degenerate (single-octant) splits stop refinement. Each node
  stores its subtree's catalog indices.
- **Selection** (`SceneOctree::select`): a node is refined into its
  children when `screen_error_px(2·half_extent, distance, fov_y,
  viewport_h) > τ`; otherwise it emits its subtree objects. Emission
  respects the density-weighted per-node cap via a deterministic
  hash-seeded subsample (splitmix64 of (node, object) ids). Selected
  indices are sorted + deduplicated — same view ⇒ identical draws.
- **Purity**: selection reads the catalog and the view only; omitted
  objects remain in the catalog (existence is camera-independent, §4).
- **Rendering** (`render_frame`): NDC projection → pixel coordinates,
  radius from physical radius / distance, `MIN_R_PX = 0.5` raster floor
  (drawn size only — the record's physical radius is unchanged), painter
  ordering by depth with source-record tie-break. SVG serialization is
  fixed-format deterministic text with per-element `data-source`
  provenance.

## 23. Convergence & stability verification (Run 28)

The leapfrog (KDK) integrator's second-order convergence is verified
numerically on the kepler reference problem (`val1`): measured observed
order 1.999/2.000 over successive halvings (energy-envelope ratios ≈ 4.0),
pinned within band `[1.5, 2.5]`. Long-run stability (`val3`, 2000 steps) is
pinned as bounded, non-secular energy drift (second-half envelope ≤ 5×
first-half; measured 1.00×) plus relative angular-momentum drift ≤ 1e-10.
Tables and the reproducibility digest are published in
`docs/VALIDATION.md` (Run 28); see `docs/CERTIFICATION.md` for
criterion-level verdicts.

## P(k) estimator and its validity

Measured spectra use CIC mass assignment on a periodic grid with sinc⁻⁴
window deconvolution and Poisson shot-noise subtraction V/N; the full
parameter set is stored in every `PowerSpectrumV1` payload. Comparison to
theory is restricted to k < k_Nyquist with P well above shot noise;
growth checks use fixed-k ratios between epochs (window/aliasing biases
cancel) and require P > 3×shot at both epochs. NGP 8³ contrast
diagnostics are quantized at early times (no cell crossings) and are not
used for growth measurement.
