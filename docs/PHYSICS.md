# COSMOGENESIS — Physical Models & Foundations

**Status:** Phase 4 complete (Slices 4A–4D: `cosmogenesis-core`, `cosmogenesis-cosmology` background + drift/kick + linear growth, `cosmogenesis-storage`, `cosmogenesis-initial-conditions` Stage A & B, `cosmogenesis-gravity` isolated + Ewald + PM + P³M, `cosmogenesis-structure` FoF + `P(k)`, `cosmogenesis-engine`, `cosmogenesis-cli`)  
**Last updated:** 2026-12-16

---

## 1. Purpose

This document describes only the physical conventions, approximations, and models **currently implemented** in COSMOGENESIS. Planned models (matter components, thermal history, stars, galaxies, planetary systems, geology) are tracked in `docs/ROADMAP.md` and will be added here only when their code exists and passes tests.

---

## 2. Implemented Physical Conventions (`cosmogenesis-core`)

### 2.1 Unit System and Constants

- All scalar physical quantities are stored internally in **SI base units** (`s`, `m`, `kg`, `K`, `J`) or as dimensionless ratios (`a`, `z`, `Ω_i`).
- **Fundamental constants** follow **CODATA 2022** (NIST SP 961 / SP 959, May 2024): `c`, `h`, and `k_B` are exact SI defining constants; `σ` and `a_rad` are exact in terms of those defining constants and rounded to nearest IEEE-754 `f64`; `G = 6.674 30(15) × 10⁻¹¹ m³ kg⁻¹ s⁻²` carries a relative standard uncertainty of `2.2 × 10⁻⁵`.
- **Astronomical conversions** follow **IAU 2012 Resolution B2** (`au`), **IAU 2015 Resolution B2** (`pc = 648_000 / π au`), **IAU 2015 Resolution B3** (exact nominal mass parameters `(GM)_☉^N`, `(GM)_E^N`, `(GM)_J^N`), and the IAU **Julian year** (`365.25 × 86_400 s`).
- **Solar mass approximation / uncertainty note:** `NOMINAL_SOLAR_MASS_KG = (GM)_☉^N / G` inherits the `2.2 × 10⁻⁵` relative standard uncertainty of `G`. Future orbital solvers requiring higher precision should use `GM` parameters directly.
- **Reference background constants:** `REFERENCE_CMB_TEMP_K = 2.72548 ± 0.00057 K` (Fixsen 2009) and `PLANCK_2018_N_EFF = 3.046` (Planck Collaboration VI, 2020) are provided strictly as documented reference defaults, never silently assumed for every universe configuration.

### 2.2 Coordinate Conventions (8-Point Approximation Record)

1. **Phenomenon:** Relating proper physical distances to expanding comoving coordinates in a homogeneous, isotropic FLRW spacetime.
2. **Governing equation:** `r(t) = a(t) · x`, with present-day normalization `a_0 = 1` and `a(t) > 0`.
3. **Approximation:** Exact at the background FLRW level; ignores local metric perturbations `Ψ, Φ` (weak-field assumption).
4. **Assumptions:** Smooth FLRW background with strictly positive scale factor `a(t) > 0`.
5. **Validity range:** Any classical FLRW epoch with `a > 0` where weak-field sub-horizon Newtonian coordinates apply.
6. **Numerical method:** Direct `f64` multiplication/division in `ComovingLength::to_proper` and `ProperLength::to_comoving` with explicit overflow checks.
7. **Known limitations:** Does not represent conformal time `η`, curvature-dependent transverse comoving distance `D_M`, angular diameter distance `D_A`, or luminosity distance `D_L` (deferred to `cosmogenesis-cosmology`).
8. **Validation tests:** `units::tests::comoving_and_proper_length_conversion` in `cosmogenesis-core`.

### 2.3 Neutrino-to-Photon Energy Ratio Factor

- **Constant:** `NEUTRINO_TO_PHOTON_ENERGY_FACTOR = (7 / 8) × (4 / 11)^(4 / 3)`.
- **Approximation & assumptions:** Standard massless relativistic fermions after instantaneous `e⁺e⁻` annihilation and neutrino decoupling, giving `T_ν / T_γ = (4 / 11)^(1 / 3)` (entropy conservation) and Fermi–Dirac factor `7 / 8`.
- **Limitations:** Neglects finite neutrino masses (e.g., Planck 2018 baseline assumes `Σm_ν = 0.06 eV`, where neutrinos become non-relativistic at late times) and non-instantaneous decoupling (partially absorbed into `N_eff = 3.046` vs. `3.0`). Not valid prior to `e⁺e⁻` annihilation (`T ≳ 0.5 MeV`).

### 2.4 Domain Constraints & Provenance Tags

- `ScaleFactor`: `a > 0`, finite.
- `Redshift`: `z > -1`, finite (values in `(-1, 0)` denote future epochs with `a > 1`).
- `TimeStep`: `Δt > 0`, finite.
- `TimeDelta`: signed finite elapsed duration `Δt = t_2 - t_1` in seconds (distinct from strictly positive `TimeStep` and from `CosmicTime`).
- `CosmicTime`: finite `t` in seconds (may be negative relative to a chosen epoch, e.g., de Sitter; `CosmicTime::non_negative` enforces `t ≥ 0`). Strictly separated from `StepCount(u64)`.
- `Mass`, `MassDensity`, `Temperature`: finite and `≥ 0`.
- `DensityParameter`: finite (negative allowed for `Ω_k` and `Ω_Λ`; `non_negative` enforces `≥ 0` for matter and radiation).
- `ModelKind`, `InitialConditionClass`, `CoordinateFrame`, and `MatterKind` (`DarkMatter`, `Baryonic`, `CombinedMatter`, `TestParticle` — never dark energy or radiation) tag provenance, coordinate conventions, and particle species across all downstream crates.

---

---

### 2.5 Primordial Composition & Matter-Component Budget (`cosmogenesis-matter` — Slice 5A)

1. **Phenomenon:** Primordial element mass fractions `(X, Y, Z)` (H, He, metals) and distinct matter-component accounting across baryons, cold dark matter, radiation, and dark energy.
2. **Governing relations:** `X + Y + Z = 1` (bitwise closure: `PrimordialComposition::new` folds the residual `1 - X - Y` into `Z`), `n_H = X ρ_b / m_p`, `f_He = Y / (4 X)`, species mass densities `ρ_i = w_i ρ`, and component budget `Σ_i Ω_i = Ω_m + Ω_r + Ω_Λ` with `ComponentBudget::closure_residual` (`≤ 4 ε` gate).
3. **Approximation:** Reference BBN input values `(X, Y, Z) = (0.7536, 0.2464, 0)` (`PrimordialComposition::reference_bbn`) — explicitly **not** computed by a BBN solver; metals are a single lumped `Z` species; `MatterKind`-linked attributes only (no competing `Particle` struct).
4. **Assumptions:** Fully ionized-free composition bookkeeping only; `ρ_c` supplied by the cosmology; all getters are `Result`-returning (`MatterError`, 9 variants) with no silent clamping.
5. **Validation tests:** 8 tests in `cosmogenesis-matter` (closure bitwise invariants, `from_mass_fractions` rejection of `X + Y > 1`, budget conservation, density-parameter construction, `Result` error paths) — Runs 11–12.

---

## 3. Implemented FLRW Background Cosmology (`cosmogenesis-cosmology`)

### 3.1 Homogeneous, Isotropic FLRW Expansion (8-Point Approximation Record)

1. **Phenomenon:** Large-scale cosmic expansion rate `H(a)`, critical density `ρ_crit(a)`, epoch-dependent energy-density fractions `Ω_i(a)`, deceleration parameter `q(a)`, cosmic time `t(a)`, elapsed time `Δt`, lookback time `t_L(z)`, and line-of-sight comoving distance `χ(z)`.
2. **Governing equations:** First Friedmann equation `H(a)² = H_0² [Ω_r a⁻⁴ + Ω_m a⁻³ + Ω_k a⁻² + Ω_Λ]`, `1 + z = 1 / a`, `ρ_crit(a) = 3 H(a)² / (8 π G)`, `q(a) = Ω_r(a) + ½ Ω_m(a) - Ω_Λ(a)`, `dt = da / (a H(a))`, `dχ = c da / (a² H(a))` (see `docs/EQUATIONS.md`, EQ-10 through EQ-20).
3. **Approximation:** Exact homogeneous and isotropic general-relativistic FLRW background with four uncoupled barotropic/constant-`w` components: massless radiation (`w = +1/3`), pressureless matter (`w = 0`), spatial curvature (`w_eff = -1/3`), and a cosmological constant (`w = -1`). No inhomogeneous backreaction, no dynamical dark energy (`w_0, w_a`), no decaying/interacting dark sector, and no massive-neutrino transition.
4. **Assumptions:** Strictly expanding classical regime (`a > 0`, `E(a)² > 0` across every queried interval; `a_0 = 1`); closure `|Ω_r + Ω_m + Ω_k + Ω_Λ - 1| ≤ closure_tolerance` (default `1e-6`). Dark energy and radiation are homogeneous background quantities, never massive particles.
5. **Validity range:** Post-`e⁺e⁻`-annihilation (`T ≲ 0.5 MeV`, `z ≲ 10⁹`) classical FLRW expansion up to arbitrarily large `a` (provided `E(a)² > 0`). Closed/negative-`Ω_Λ` models are supported strictly on the expanding branch prior to turnaround (`a < a_turn`); turnaround/recollapse, loitering (`E² = 0` with `d(a⁴ E²)/da = 0`), and bounce (no-Big-Bang) intervals return explicit errors rather than `NaN`. Pure de Sitter (`Ω_r = Ω_m = Ω_k = 0, Ω_Λ > 0`) has no finite Big Bang (`cosmic_age` returns `CosmologyError::NoFiniteBigBang`), while `elapsed_time` and `scale_factor_after_elapsed` remain valid.
6. **Numerical method:** Deterministic best-first adaptive 7/15-point Gauss–Kronrod quadrature (`dqk15`) in `u = ln a` with equality-epoch breakpoints, paired with an exact `a = x²` substitution on `[0, a_split]` (`a_split = min(a, 1, a_eq)`) for `cosmic_age` so the integrand stays analytic at `x = 0`, bracketed Brent root-finding for `a(t)`, and exact polynomial-factored substitution `a = a_turn (1 - z²)` for inverting `a(t)` close to a simple turnaround root (see `docs/NUMERICAL_METHODS.md`).
7. **Known limitations:**
   - **Massless-neutrino approximation:** `Ω_r = [1 + N_eff (7/8)(4/11)^{4/3}] a_rad T_CMB,0⁴ / (ρ_crit,0 c²)` treats all `N_eff` neutrino species as strictly massless at all `a`. Planck 2018 base-ΛCDM includes `Σm_ν = 0.06 eV` (yielding `t_0 = 13.797 ± 0.023 Gyr`); our reference `configs/default_universe.toml` yields `13.790687 Gyr` (`-0.0063 Gyr`, `0.27 σ` below the Planck mean, combining the massless-ν approximation and 3-digit rounded `H_0 = 67.4`, `Ω_m = 0.315`).
   - **No curvature-dependent angular/luminosity distances yet:** Only line-of-sight comoving distance `χ(z)` is implemented; transverse comoving distance `D_M`, angular-diameter distance `D_A`, luminosity distance `D_L`, and conformal time `η` are deferred.
   - **Redshift floating-point ceiling/floor:** `redshift::from_scale_factor` computes `(1 - a) / a` (avoiding one rounding step of cancellation near `a = 1`) and returns `CosmologyError::RedshiftPrecisionLoss` when `a` is so large (`a ≳ 10¹⁶`) that `z` rounds to `-1.0` in `f64`, or so small (`a ≲ 10⁻³⁰⁸`) that `z` overflows; callers can still operate on `ScaleFactor` directly.
   - **No contracting branch:** `scale_factor_at_time` only returns the unique expanding-branch root `a ∈ (0, a_turn)`.
   - **Closure tolerance in `H(1)`:** If a caller passes a non-zero residual `|Σ Ω_i - 1| ≤ 1e-6`, `E(1)² = Σ Ω_i` is not silently rescaled (so `H(1)` differs from `H_0` by `≈ ½ (Σ Ω_i - 1)`), while `Ω_i(a) = Ω_i a^{-3(1+w_i)} / E(a)²` remains normalized to `1` by definition.
8. **Validation tests:** 10 unit tests in `cosmogenesis-cosmology` plus 11 integration benchmark tests (`C1`–`C11`, including radiation-only, EdS, flat Λ+matter, de Sitter, Milne, closed-matter turnaround, equality epochs, inverse `a(t)` round-trip, lookback consistency, Planck 2018 age, and bounce/invalid-input rejection) in `tests/cosmology/flrw_benchmarks.rs`.

### 3.2 Configuration Schema & Provenance (`cosmogenesis-storage` & `cosmogenesis-cli`)

- TOML schema `schema_version = 1` with `#[serde(deny_unknown_fields)]` on all structs, now owned by `cosmogenesis-storage::config` (with canonical SHA-256 hashing over compact zero-normalized JSON).
- `configs/default_universe.toml` encodes the Planck 2018 flat ΛCDM reference (`h0_km_s_mpc = 67.4`, `omega_m = 0.315`, `omega_k = 0.0`, `t_cmb_0_k = 2.72548`, `n_eff = 3.046`, `omega_lambda = 0.6849079066487018`, `initial_redshift = 50.0`, `final_redshift = 0.0`), tagged `initial_condition_class = "demonstration"` (with `CosmologyParams` reporting `ModelKind::Dynamical` for the background equation). `omega_b` and `omega_c` are deliberately left unset in that file because `0.0224/0.674² + 0.120/0.674² = 0.313466` differs from rounded `Ω_m = 0.315` by `0.001534` (rounding + omitted `Σm_ν = 0.06 eV`); when a user provides both `omega_b` and `omega_c`, the validator enforces `|Ω_b + Ω_c - Ω_m| ≤ closure_tolerance`.
- `cosmogenesis validate <file>` verifies schema, parameter closure, positivity, strict `E(a)² > 0` across `[a_start, a_end]`, and optional `[domain]`/`[initial_conditions]` rules (printing a `domain:` summary line when present).
- `cosmogenesis cosmology <file> (--z <z> | --a <a>)` prints `a`, `z`, `E(a)`, `H(a)`, `ρ_crit(a)`, `Ω_i(a)`, `q(a)`, dominant component, `t(a)` (or an explicit `undefined` note for de Sitter), lookback time `t_L`, `χ(z)`, and equality epochs `a_eq`, `a_mΛ`.
- `cosmogenesis init <config.toml> -o/--output <snapshot.json> [--overwrite-with-backup | --overwrite] [--compact]` generates a `step = 0` initial snapshot via `cosmogenesis-initial-conditions` and saves it atomically (`WritePolicy::CreateNew` by default).
- `cosmogenesis inspect <snapshot.json>` verifies `format_version = 1`, `payload_sha256`, and all semantic snapshot invariants via `cosmogenesis-storage::load_snapshot`, then prints a summary.

### 3.3 General-FLRW Linear Perturbation Growth (`cosmogenesis-cosmology` — Slice 4B)

1. **Phenomenon:** Linear growth of sub-horizon pressureless cold-matter density perturbations `δ(a) ∝ D(a)` on an arbitrary expanding FLRW background `(Ω_r, Ω_m, Ω_k, Ω_Λ)` with `Ω_m > 0`.
2. **Governing equations:** `EQ-37`–`EQ-38` (`df/d ln a = (3/2) Ω_m(a) - c_1(a) f - f²`, `d ln D / d ln a = f`, `c_1(a) = ½[Ω_m(a) + 2 Ω_k(a) + 4 Ω_Λ(a)]`), normalized to `D(1) = 1`.
3. **Approximation:** Linear, sub-horizon, Newtonian-gauge / comoving matter perturbation theory assuming radiation is unperturbed and `c_s = 0` (`ModelKind::Dynamical` background ODE; `approximation` relative to full Boltzmann hierarchy).
4. **Assumptions:** `Ω_m > 0`; strictly expanding interval up to `max(a, 1)` (no turnaround/bounce); massless neutrinos included solely inside smooth background `Ω_r`.
5. **Validity range:** Linear regime `|δ| ≪ 1`, sub-horizon scales `k ≫ a H / c`, all open/flat/closed FLRW cosmologies with `Ω_m > 0` before turnaround.
6. **Numerical method:** Classical RK4 in `x = ln a` (`Δx ≤ 0.002`) using `a⁴`-scaled density fractions, initialized at `a_0 ≪ min(a_eq, a)` on the exact Mészáros (1974) growing mode (`Ω_r > 0`) or EdS `f_0 = 1` (`Ω_r = 0`).
7. **Known limitations:** Scale-independent (no massive-neutrino free-streaming or baryonic acoustic drag — those enter via the transfer function in §4.4); rejects `Ω_m = 0` and post-turnaround scale factors.
8. **Validation tests:** 4 unit tests in `cosmogenesis-cosmology/src/growth.rs` (EdS exact, Mészáros exact, flat ΛCDM vs Heath 1977 `< 1e-10`, open & closed FLRW vs Heath 1977 `< 1e-10` + turnaround rejection, 3-component Planck 2018 & convenience wrappers; Runs 9 & 11).

---

### 3.4 Thermal History — Recombination & Baryon Temperature (`cosmogenesis-cosmology` & `cosmogenesis-matter` — Slice 5A)

1. **Phenomenon:** Post-BBN plasma thermal history: photon temperature `T_r(a) = T_CMB,0 / a`, matter–radiation equality `z_eq`, Saha vs Peebles hydrogen recombination with freeze-out of the residual ionization `x_e ~ 10⁻⁴`, visibility-function decoupling peak `z_* ≈ 1080`, and Compton-coupled baryon temperature `T_b` locked to `T_r` before cooling adiabatically `∝ a⁻²`.
2. **Governing equations:** `EQ-46`–`EQ-52` (Saha relation, Peebles effective three-level-atom ODE with PBB91 case-B `α_B`, two-channel C-factor, Compton `T_b` equation, visibility function, exact frozen-coefficient integrator).
3. **Approximation:** Hydrogen-only Peebles (1968) effective three-level atom: n ≥ 2 in radiative equilibrium with the continuum (Boltzmann-weighted `β_eff`, which makes the ODE equilibrate to the Saha relation **exactly**), case-B recombination coefficient (Pequignot, Petitjean & Boisson 1991 fit, `~20 %` band vs Peebles' original), `C`-factor through the 2s two-photon + Lyα redshift-escape channels. `ModelKind::Dynamical` ODE; Peebles-era accuracy (`z_* = 1079` vs Planck 2018 `1089.9 ± 0.2`), explicitly **not** the `0.1 %` precision of `RECFAST`/`HyRec`/`CosmoRec`.
4. **Assumptions:** Homogeneous plasma; blackbody photons; Saha-initialized `x_e` with `T_b = T_r` at `z_initial = 2500`; primordial fractions `(X, Y, Z)` are reference BBN input values `(0.7536, 0.2464, 0)` unless overridden (bitwise-closed); `omega_b` and `t_cmb_0_k` are required configuration fields (strict errors, no fallbacks); no helium ionization, metals, or molecules.
5. **Validity range:** `0 ≤ z ≤ 10⁶`, `a > 0`, `T > 0`, `n_H > 0`, `16 ≤ steps ≤ 2^20` uniform redshift grid; `x_e ∈ [0, 1]` clamped.
6. **Numerical method:** Unconditionally stable exact frozen-coefficient Strang-split exponential integrator (`EQ-52`; explicit RK4 abandoned as stiff — `|λ| Δt ~ 10¹³` at `z ~ 2500`): midpoint-frozen `(P, Q, R)`, stable deviation-form Riccati update around the Saha root `x_eq = 2P/(Q+S)`, exact Compton exponential relaxation, trapezoid optical depth, parabolic `z_*` refinement. Deterministic and bitwise reproducible; converges under 4× step refinement (`x_e(final)` within `5 %`, `z_*` within `2`).
7. **Known limitations:** Hydrogen-only; α_B fit band; Milne `β₂` convention absorbs the `g₂/g₁` weight in the excited-state population; `x_e` crossing bands pinned to Peebles-era summaries (e.g. Caltech Ph217 notes: `z_half ≈ 1210`, `z_x10 ≈ 980`, `z_x100 ≈ 820` — our two-channel model gives `1273/1063/882`, the documented `~5–8 %` structural spread across Peebles-model implementations). See `docs/LIMITATIONS.md`.
8. **Validation tests:** 11 unit tests (`thermal_history.rs`: PBB91 α_B pins, Saha limits, the acceptance pin `peebles_ode_equilibrium_reduces_exactly_to_saha` (ODE equilibrium ≡ Saha to `10⁻¹²`, now also pinned for mixed temperatures `(T_m, T_r)`), C-factor probability bounds, freeze-out `x_e(0) ∈ [1, 6]×10⁻⁴`, crossings `z_half ∈ [1230, 1320]` / `z_x10 ∈ [1010, 1110]` / `z_x100 ∈ [830, 930]`, `z_* ∈ [1050, 1120]`, `T_b` lock `< 10⁻³` rel at `z = 1500` + adiabatic ratio `36 ± 10 %`, bitwise determinism, step-refinement convergence, `z_eq` analytic `≤ 1e-12`, options validation), 6 integration (`tests/cosmology/thermal_history.rs`, config-loaded Planck 2018 box, incl. `peebles_alpha_b_fudge_rate_sensitivity_band`) + 2 CLI (`tests/cosmology/cli_validation.rs`) — Runs 12–13.
9. **Temperature convention & rate sensitivity (Run 13):** the Saha/recombination rates use the split-temperature convention of Ali-Haïmoud & Hirata (2011) — case-B `α_B` at the matter temperature `T_m` (baryons), stimulated-emission/Boltzmann factor and `n_Q` at the radiation temperature `T_r` (photons) via `saha_rhs_general(n_H, T_m, T_r)`; the two track to ≲ 0.1 % through recombination, so all historical pins are unchanged. The `alpha_b_fudge` option (CLI `--alpha-b-fudge`, RECFAST `f_H` style) quantifies rate-normalization sensitivity: `f_H = 1.125` lowers `x_e(0)` by ~12 % but moves `z_*` by only −0.2 — the freeze-out level is ~10–12 % rate sensitive while visibility crossings are robust (Run 13).

---

## 4. Implemented Initial Conditions (`cosmogenesis-initial-conditions`)

### 4.1 Demonstration Initial Conditions — Perturbed Uniform Cubic Lattice (8-Point Approximation Record)

1. **Phenomenon:** Discretizing a nearly homogeneous periodic comoving cosmological matter volume into equal-mass macro-particles with controlled small perturbations for early pipeline and gravity-solver testing.
2. **Governing equations:** Cell-centered Lagrangian lattice `q_i = (i_x + ½, i_y + ½, i_z + ½) Δq` (`Δq = L / N_side`, `N = N_side³`), mass conservation `M_tot = Ω_m ρ_crit,0 L³`, `m_i = M_tot / N`, zero-mean displacement `Δx_i = g_i - ⟨g⟩` (plus optional 1D sinusoid `A Δq sin(k q_{x,i})`), periodic wrap `x_i = (q_i + Δx_i) mod L ∈ [0, L)`, and zero-mean peculiar velocity `v_pec,i = u_i - ⟨u⟩` (converted to canonical comoving momentum `p_i = a v_pec,i` when `velocity_convention = canonical_comoving`; see `docs/EQUATIONS.md` EQ-21–EQ-23).
3. **Approximation:** **Uncorrelated white-noise Gaussian displacements/velocities** (plus optional single sinusoid) — **not** a correlated Gaussian random field drawn from a cosmological matter power spectrum `P(k)` (e.g., Eisenstein & Hu 1998). Dark energy and radiation remain strictly in the homogeneous background solver (`MatterKind` forbids them).
4. **Assumptions:** Flat/general FLRW background with `Ω_m > 0`; periodic comoving cube `[0, L)³`; equal-mass collisionless macro-particles; strictly tagged `InitialConditionClass::Demonstration` (and `ModelKind::Demonstration` in the snapshot's `model_kinds` map).
5. **Validity range:** `1 ≤ N_side` with `N_side³ ≤ MAX_CONFIG_PARTICLES = 262,144` (`64³`); `L > 0`; `sinusoid_mode` satisfies Nyquist `N_side ≥ 2 m + 1` when `sinusoid_amplitude_grid > 0`. Valid solely for reproducibility, mass conservation, and qualitative small-`N` numerical tests — **not** quantitative ΛCDM cosmology.
6. **Numerical method:** Deterministic `ChaCha20Rng` via `DeterministicRng` (exact symmetric 52-bit `uniform_open01` + stateless Box–Muller, 2 pairs / 3D vector with 4th scalar discarded so displacements consume `8 N` `u32` words when `σ_x > 0` and velocities consume `8 N` `u32` words when `σ_v > 0`); mean subtraction before periodic wrapping; `wrap_periodic` guards IEEE-754 `(-tiny).rem_euclid(L) == L` and `-0.0`.
7. **Known limitations (Stage A):** No physical transfer function, no primordial spectral tilt `n_s`, no `σ_8` normalization, no growing-mode velocity–displacement coupling, and no baryon/CDM transfer split. For calibrated linear ΛCDM ICs, use Stage B (`gaussian_zeldovich_3d`, Phase 4B): Eisenstein & Hu (1998) baryonic+CDM empirical transfer fit (`tf_fit.c`, `ModelKind::EmpiricalFit`), `σ_8` normalization, general-FLRW linear growth `D(a)` & `f(a)` (Riccati RK4, initialized on Mészáros/EdS), Hermitian 3D Gaussian random field, and first-order 3D Zel'dovich displacements/velocities (e.g. `configs/planck_lcdm_box.toml`).
8. **Validation tests:** `r1_deterministic_stage_a_reproducibility_and_default_hash_preserved`, `r2_seed_and_stream_sensitivity`, `r3_mass_density_conservation_centering_and_wrapping`, `r4_snapshot_round_trip_and_live_chacha20_1000_draws` in `tests/reproducibility/initial_conditions.rs`, plus `wrap_periodic_handles_negative_tiny_and_boundaries` and `rng::tests::*`.

### 4.2 1D Zel'dovich Pancake (8-Point Approximation Record)

1. **Phenomenon:** Exact 1D plane-wave gravitational collapse of pressureless dust in an expanding Einstein–de Sitter universe prior to shell crossing (Zel'dovich 1970).
2. **Governing equations:** Along chosen `axis ∈ {x, y, z}` with `k = 2π m / L`: `x(q, a) = q + (1 / k)(a / a_cross) sin(k q)`, `dx/dt = (H(a) / k)(a / a_cross) sin(k q)`, `v_pec = a dx/dt`, `p = a² dx/dt = a v_pec`, and `m_i = ρ_crit,0 L³ / N` (see `docs/EQUATIONS.md` EQ-24).
3. **Approximation:** Exact solution of the 1D pressureless fluid/Vlasov–Poisson equations in EdS *before* shell crossing (`a < a_cross`). Uses the EdS linear growth factor `D(a) = a` and growth rate `f = d ln D / d ln a = 1`.
4. **Assumptions:** Strictly flat matter-only Einstein–de Sitter cosmology (`Ω_m = 1`, `Ω_r = Ω_k = Ω_Λ = 0` within `1e-12`); periodic comoving cube; cold (zero thermal dispersion) collisionless dust; pre-shell-crossing (`0 < a_init < a_cross`). Purely analytic (draws `0` RNG words). Tagged `InitialConditionClass::AnalyticBenchmark` (or `Demonstration`), with `ModelKind::Dynamical` for the IC.
5. **Validity range:** `0 < a_init < a_cross`, `m ≥ 1`, `N_side ≥ 2 m + 1` (Nyquist limit), `N_side³ ≤ 262,144`. Non-EdS cosmologies, `a_cross ≤ a_init`, and under-resolved modes are rejected explicitly.
6. **Numerical method:** Direct closed-form `f64` evaluation of `sin(k q)` on the cell-centered lattice using `cosmogenesis_cosmology::hubble_rate`, followed by `wrap_periodic`.
7. **Known limitations:** Breaks down at and after shell crossing (`a ≥ a_cross`, where trajectories cross and caustics form). Does not yet compute general-FLRW linear growth `D(a)` / `f(a)` (deferred to Phase 4).
8. **Validation tests:** `zeldovich_pancake_1d_exact_and_guards` in `tests/reproducibility/initial_conditions.rs` (exact IC coordinates/velocities to `≤ 1e-14`, mass conservation, EdS/crossing/Nyquist rejection). Dynamic evolution against the analytic curve is Phase 3 benchmark `G9`.

### 4.3 Explicit Small-`N` Particle Lists

- `explicit_particles` accepts user-supplied particle lists (masses in `kg` or `solar_mass`, positions in `m`, `au`, `kpc`, or `mpc`, velocities in `m_s` or `km_s`, optional strictly matching all-or-none `id`s, and `MatterKind` including massless `test_particle`) for exact isolated Newtonian benchmarks such as two-body Kepler orbits (sets `cosmic_time = Some(0)` in `IsolatedCartesian` with `box_size_m = None` and `velocity_convention = proper`). Out-of-box particles in `ComovingPeriodic` are rejected without silent wrapping.

---

### 4.4 EH98-Based Cosmological Initial Conditions (`cosmogenesis-initial-conditions`)

1. **Phenomenon:** Gaussian, statistically homogeneous and isotropic linear cosmological matter density and velocity fluctuations on a periodic cubic volume at high redshift `z_init`.
2. **Governing equations:** `EQ-39`–`EQ-41` — Eisenstein & Hu (1998) transfer function `T(k)`, `σ_8`-normalized linear spectrum `P(k) = A_s k^{n_s} T(k)²`, Hermitian 3D Gaussian random field `Δ(h)`, and 1LPT Zel'dovich displacements/velocities `x = q + Ψ`, `v_pec = a H f Ψ`.
3. **Approximation:** Empirical baryonic+CDM transfer-function fitting formula (`tf_fit.c`, tagged `ModelKind::EmpiricalFit`) plus first-order Lagrangian perturbation theory (1LPT). Not a full Boltzmann solver (`CAMB`/`CLASS`) and not 2LPT.
4. **Assumptions:** `InitialConditionClass::PhysicallyMotivated`; `CoordinateFrame::ComovingPeriodic`; explicit `omega_b` (`0 ≤ f_b < 1`) and `t_cmb_0_k` in `[cosmology]`; single total-matter fluid `T = f_b T_b + (1 - f_b) T_c`; fixed `N_eff = 3.04` inside the EH98 fit.
5. **Validity range:** High-redshift pre-shell-crossing regime (`max |Ψ| ≪ 0.5 Δq`, e.g. `z = 50` on `16³`, `100 Mpc` gives `max_disp = 0.096 Δq`). EH98 Eq. (4) exhibits a known ~3.7% drag-epoch offset (`z_d ≈ 1020.7`, `r_s ≈ 150.77 Mpc` vs `RECFAST`/`CAMB` `z_d ≈ 1060`, `r_d ≈ 147.09 Mpc` for Planck 2018).
6. **Numerical method:** `EisensteinHu98` (`f64`, `Mpc`/`Mpc⁻¹`), 8,192-panel composite Simpson integration over `ln k` for `σ_8` (4-term Taylor series for top-hat `|x| < 10⁻²`), deterministic half-space `ChaCha20Rng` Box–Muller sampling, self-contained row-major 3D IFFT via `rustfft`, residual mean subtraction.
7. **Known limitations:** 1LPT decays decaying-mode transients slower than 2LPT; single-fluid IC omits distinct baryon/CDM transfer functions and supersonic baryon–CDM relative velocities; no primordial non-Gaussianity or massive neutrinos.
8. **Validation tests:** 2 transfer unit tests (`transfer.rs`) + 2 Stage B integration tests (`tests/reproducibility/initial_conditions.rs`: determinism, velocity–displacement coupling `< 1e-14`, 16-seed variance `rel = 1.658e-2`, BAO vs no-wiggle, `Peculiar` vs `CanonicalComoving`, seed/stream sensitivity, validation guards; Runs 9 & 11).

## 5. Implemented Gravitational Dynamics (`cosmogenesis-gravity` — Slices 3A, 3B & 4A)

### 5.1 Isolated Direct Newtonian Gravity with Plummer Softening (8-Point Approximation Record)

1. **Phenomenon:** Mutual gravitational attraction and orbital/free-fall dynamics of `N` point-like or macro-particles in isolated, non-expanding 3D space.
2. **Governing equations:** `a_i = G_code Σ_{j ≠ i} m_j (r_j - r_i) / (|r_j - r_i|² + ε²)^{3/2}`, `Φ_i = -G_code Σ_{j ≠ i} m_j / (|r_j - r_i|² + ε²)^{1/2}`, `K = ½ Σ m_i |v_i|²`, `U = ½ Σ m_i Φ_i`, `P = Σ m_i v_i`, `L = Σ m_i (r_i × v_i)`, `Q = 2K / |U|` (see `docs/EQUATIONS.md`, EQ-25–EQ-28).
3. **Approximation:** Classical weak-field, non-relativistic, static-background Newtonian gravity with optional Plummer force softening `ε ≥ 0` (exact `1/r²` at `ε = 0`). No general-relativistic corrections, no finite speed of light / retardation, no cosmic expansion, no periodic boundary conditions, and no hydrodynamics/pressure forces.
4. **Assumptions:** `CoordinateFrame::IsolatedCartesian` open boundary; finite non-negative masses (`TestParticle` iff `m = 0`); constant `ε ≥ 0`; strictly increasing `ParticleId` ordering; internal `O(1)` mechanical code units (`CodeUnits`).
5. **Validity range:** Weak-field (`|Φ| / c² ≪ 1`), slow-motion (`v / c ≪ 1`), isolated systems (such as planetary orbits, few-body benchmarks, or small isolated star clusters) with `N ≲ 1,024` (due to `O(N²)` cost). `ε = 0` is restricted to collision-free analytic benchmarks (`r = 0` returns `GravityError::ZeroSeparation`). Not valid for periodic/expanding cosmological volumes (use Slice 3B Ewald + comoving KDK).
6. **Numerical method:** Single-threaded canonical `0 <= i < j < N` pair-symmetric summation in SoA `f64` arrays (`IsolatedDirectSolver`), coupled with fixed-step symplectic Kick–Drift–Kick (KDK) velocity-Verlet leapfrog (`step_kdk_isolated`) with FSAL acceleration reuse (1 force evaluation/step after priming). See `docs/NUMERICAL_METHODS.md` Section 5.
7. **Known limitations:** `O(N²)` pair count; Plummer softening modifies the potential at `r ≲ ε` (softened Kepler orbits precess); fixed `Δt` only in Slice 3A (adaptive stepping in Slice 3C breaks exact symplecticity); no relativistic perihelion advance; non-power-of-two `CodeUnits` can introduce `≤ 1 ULP` drift on SI checkpoint round-trips (use `CodeUnits::from_si_particles_exact_roundtrip` for 0-ULP round-trips).
8. **Validation tests:** 10 unit tests in `cosmogenesis-gravity` plus 7 isolated integration tests (`G1`–`G5`, `G8`, and 0-ULP IC → gravity → SI snapshot resume) in `tests/gravity/isolated_nbody.rs` (Run 5/6).

### 5.2 Periodic Comoving Gravitational Dynamics (`cosmogenesis-gravity` — Slice 3B)

1. **Physical phenomenon:** Weak-field Newtonian self-gravity of collisionless macro-particles on an expanding spatially flat FLRW periodic cubic 3-torus `[0, L)³` with homogeneous neutralizing background subtraction (Jeans swindle), driving linear and pre-/post-shell-crossing gravitational instability.
2. **Mathematical formulation:** `EQ-29`–`EQ-32` (`docs/EQUATIONS.md`). Comoving coordinates `x ∈ [0, L)³` (`r = a x`), specific canonical momentum `p = a² ẋ = a v_pec`, static comoving potential `∇_x² φ_com = 4π G [Σ_j m_j δ_per³(x - x_j) - M_tot / L³]` (`φ_phys = φ_com / a`), and static comoving acceleration `g_com = -∇_x φ_com` obeying `dx/dt = p / a²` and `dp/dt = g_com / a`. Evaluated via Ewald summation with Ewald-screened Plummer softening `ψ_real,ε(s) = -erfc(α √(s² + ε_u²)) / √(s² + ε_u²)` (`ε_u = ε / L ∈ [0, 0.5)`).
3. **Model class:** `approximation` (periodic Newtonian perturbation theory over an unperturbed homogeneous FLRW background; excludes relativistic horizon-scale gauge terms, backreaction, and hydrodynamics; `EwaldPeriodicSolver` is exact for `ε = 0` up to `(r_cut, k_cut)` truncation).
4. **Assumptions:** `CoordinateFrame::ComovingPeriodic` cubic box `L > 0`; strictly separate `ComovingState` type (cannot silently mix proper velocities with canonical momenta); strictly expanding steps `a_next > a_start`; constant `EwaldParams` `(α, r_cut, k_cut)` and `ε < 0.5 L`; `CodeUnits::from_comoving_box_exact_roundtrip` for 0-ULP `SI ↔ code` checkpoint round-trips.
5. **Validity range:** Sub-horizon (`L ≪ c / H(a)`), weak-field (`|Φ| / c² ≪ 1`), non-relativistic peculiar speeds (`|v_pec| ≪ c`), `N ≲ 1,024` for direct Ewald (use Phase 4A `PmPeriodicSolver` or `PppmPeriodicSolver` for `N ≳ 1,024`). Keep `ε_u ≪ 1/α` when `ε > 0` so Ewald screening does not distort force profiles at `r ~ L`.
6. **Numerical method:** Factored `O(N · N_k)` half-space reciprocal structure-factor sum plus canonical `0 <= i < j < N` real-space Ewald sum (`EwaldPeriodicSolver`, using `libm::erfc`), integrated with symplectic canonical comoving KDK leapfrog (`step_kdk_comoving`, `step_kdk_comoving_dln_a`, `step_kdk_comoving_dt`) using `cosmogenesis-cosmology` G7-K15 adaptive quadrature for `D(a_1, a_2) = ∫ dt/a²` and `K(a_1, a_2) = ∫ dt/a` and trapezoidal Layzer–Irvine tracking (`LayzerIrvineTracker`).
7. **Known limitations:** `O(N²)` real-space cost; for `ε > 0`, Ewald-screened Plummer introduces an `O(α³ ε_u²)` coupling to `α` (exact `α`-invariance holds at `ε = 0`); `U_com` includes the positive Wigner lattice self-potential (`≈ +2.83729747948062 G m_i / L`) so perturbed-lattice runs start with `U_com > 0` and cross zero during collapse (normalizing Layzer–Irvine by `|U_com|` spikes near that zero-crossing; use `relative_to_delta_u = res / |U_com - U_com,0|`); strictly expanding steps only; fixed `Δln a` / `Δt` only for symplecticity.
8. **Validation tests:** 3 Ewald unit tests in `cosmogenesis-gravity/src/ewald.rs` (Wigner lattice constant `2.8372974794806067` vs. `2.837297479480619`, softened finite-difference gradient + `d = (-0.5, 0, 0)` face symmetry, parameter validation + `α`-invariance) plus 6 integration tests (`G6`, `G7`, `G9`, `G10`, EdS drift/kick analytic check, `O(Δln a²)` Layzer–Irvine convergence + wrappers, and 0-ULP comoving JSON snapshot resume) in `tests/gravity/comoving_ewald.rs` (Run 6).

### 5.3 Simulation Engine Coupling & Diagnostics (`cosmogenesis-engine` — Slice 3C)

`cosmogenesis-engine` introduces no new physical force laws; it couples the validated FLRW background (`cosmogenesis-cosmology`), initial conditions (`cosmogenesis-initial-conditions`), and isolated/periodic gravity solvers (`cosmogenesis-gravity`) with:
- **Strict frame separation:** `CoordinateFrame::IsolatedCartesian` runs `IsolatedDirectSolver` + `step_kdk_isolated` (requiring explicit `dt` and `softening` when no `[integrator]` table is supplied; rejecting `--to-z`/`--to-a`/`fixed_dln_a`), while `CoordinateFrame::ComovingPeriodic` runs `ComovingSolver` (`EwaldPeriodicSolver`, `PmPeriodicSolver`, or `PppmPeriodicSolver`) + `step_kdk_comoving*` (tagging `"gravity" => ModelKind::Dynamical`).
- **Condition-triggered events:** `EventKind::EpochTransition` fires strictly when a comoving step crosses `matter_radiation_equality` (`a_eq = Ω_r / Ω_m`), `matter_lambda_equality` (`a_mΛ = (Ω_m / Ω_Λ)^{1/3}`), or changes `DominantComponent`. `SofteningBreached` fires once per entry into `min r_ij < ε` (while `softening_breach_steps` counts every breaching step). `HaloDetected` fires strictly for each retained FoF group discovered by `Simulation::detect_halos` (or exported by `cosmogenesis halos --events`) above explicit `(b, N_min, M_min)` criteria. No cosmetic or scripted events are emitted.
- **Softening guard:** `allow_zero_softening = true` is rejected unless `initial_condition_class = "analytic_benchmark"` (e.g. `configs/kepler_two_body.toml`).
- **Time-reversible adaptive stepping (Run 13):** `AdaptiveCfl` proposals are symmetrized through the step-size equation `2 h h′ / (h + h′) = τ` (`timestep::solve_reversible_step`; Binney & Tremaine 2nd ed. §3.4, Dehnen 2022) with `τ = √(2 η ℓ / a_max)`; the equation is an involution in `(h, h′)`, so the step sequence retraces exactly under time reversal (pinned by `g13_adaptive_kepler_step_sequence_is_time_reversible`) while no clamp fires. Min/max clamps and target-stop landings are one-sided and break the symmetry; exact symplecticity is still lost (use `FixedDt`/`FixedDlnA` for symplectic baselines).
- **Softening advisory (Run 13):** `validate` prints a non-fatal `eps/dq` advisory (`Δq = L/N^{1/3}`) with the Power et al. (2003) `ε ≈ 4 r₂₀₀/√N` band and its `α = 2` revision (halved; Ludlow et al. 2019) using the equal-volume sphere proxy `r_e = 0.62035 L`; see `docs/RESEARCH_IMPROVEMENTS.md` #7. No enforcement.
- **Coarse NGP RMS overdensity (`EQ-34`):** Nearest-grid-point mass binning onto `N_g = clamp(⌊(N/8)^{1/3}⌋, 2, 16)` provides a quick `O(N)` clustering indicator, not a high-resolution power-spectrum or halo-mass diagnostic (use `cosmogenesis-structure` FoF halos and CIC `P(k)` in §6).

---

### 5.4 Scalable Periodic Gravity — PM & Hybrid P³M (`cosmogenesis-gravity` — Slice 4A)

1. **Phenomenon:** Same weak-field periodic comoving Newtonian self-gravity as §5.2, accelerated from `O(N²)` to `O(N + N_g³ log N_g)` (PM) or `O(N + N_g³ log N_g + N · n_nbr)` (P³M) for `N ≳ 1,024`.
2. **Governing equations:** `EQ-35`–`EQ-36` (Hockney & Eastwood 1988; Springel 2005).
3. **Approximation:** Mesh-discretized Poisson solver (`ModelKind::Dynamical`, numerical approximation to exact Ewald §5.2). Pure PM smears forces below cell size `h = L / N_g`; P³M restores sub-cell Ewald-screened Plummer resolution down to `ε`.
4. **Assumptions:** Even cubic mesh `N_g ∈ 8..=256`; for P³M, `ε_u < r_cut,u = r_s c_cut / N_g < 0.5` so every short-range pair is its unique minimum image; constant `(N_g, r_s, c_cut)` when `ε > 0`.
5. **Validity range:** Uniform to moderately clustered periodic boxes `N ≲ 10⁵` (single-threaded); unclustered/linear to halo-scale nonlinear collapse (for extreme deep-cluster density contrasts, short-range linked-cell cost grows locally as `O(n_cell²)`).
6. **Numerical method:** Unnormalized 3D FFT via `rustfft` (`Fft3dPlan`). Pure PM defaults to CIC (`p = 2`, optional `sinc⁻⁴` deconvolution and Gaussian smoothing; TSC available via `PmPeriodicSolver::new_with_assignment`). P³M uses TSC (`p = 3`, `sinc⁻⁶`) for the Gaussian-filtered long-range mesh (cutting `m = ±1` aliasing by ~30–55× vs CIC) plus a 13-offset half-shell linked-cell short-range pass (`r_s = 1.25, c_cut = 4.5` default). Both support `Spectral` and `FourthOrderFd` gradients.
7. **Known limitations:** Single-threaded (`RefCell` scratch: `Send`, `!Sync`) for strict 0-ULP determinism; pure PM includes mesh cell-crossing self-potential jitter in `U_com` (larger Layzer–Irvine residuals than P³M/Ewald); no isolated Barnes-Hut octree yet (isolated mode remains direct `O(N²)`).
8. **Validation tests:** 3 unit tests (`fft3d.rs`, `pm.rs`, `pppm.rs`) + 3 active integration tests + 1 ignored release benchmark in `tests/gravity/scalable_gravity.rs` (matched force-error histograms vs Ewald, `|ΔU/U|`, lattice zero-force, `G9` pancake, 0-ULP `3+3` resume, guards, `N = 4,096` & `32,768` timings; Run 8).

---

## 6. Implemented Structure Detection & Clustering (`cosmogenesis-structure` — Slices 4C & 4D)

### 6.1 Friends-of-Friends (FoF) Halo Finder & Gravitational Binding (Slice 4C)

1. **Phenomenon:** Identification of collapsed, overdense matter halos and verification of self-gravitational boundedness directly from simulated particle snapshots.
2. **Governing equations:** `EQ-42`–`EQ-43` (Davis et al. 1985).
3. **Approximation:** Isotropic percolation graph (`ModelKind::EmpiricalFit` — `b = 0.2` corresponds roughly to isodensity contour `δ ~ 80–100` for an isothermal profile) with spherical-overdensity virial-radius **proxy** `R_{Δc}` and isolated pairwise Plummer self-binding check `K + U < 0`.
4. **Assumptions:** Active positive-mass non-test particles; canonical ascending `ParticleId` ordering; periodic boxes use `l_link = b (V / N_act)^{1/3}` (or explicit override); isolated snapshots require explicit `explicit_linking_length_m` and have `H = 0`.
5. **Validity range:** Non-percolating collapsed groups (`span < 0.5 L`); exact `O(k²)` binding runs for `k ≤ binding_exact_limit` (default `4,096`; larger groups return `is_bound = None`).
6. **Numerical method:** Linked-cell grid (`n_cell ∈ 3..=128`, 13 forward neighbor offsets) or sparse `BTreeMap` (isolated), smallest-ID-root DSU, anchor-relative unwrap with deterministic BFS spanning-tree fallback for groups spanning `≥ 0.25 L` (`wraps_box = true` if `≥ 0.5 L` or non-contractible cycle), sorted `(mass desc, count desc, min_id asc)`, sealed into SHA-256 `HaloCatalogV1`.
7. **Known limitations:** FoF can bridge close neighboring halos; `R_{Δc}` is computed from total FoF mass (not a re-centered SO integration); no substructure unbinding (`SUBFIND`/`ROCKSTAR`); `U` omits external tidal fields and thermal pressure.
8. **Validation tests:** 8 integration tests `S1`–`S8` in `tests/structure/fof_halos.rs` (incl. `N > 64` periodic/isolated cell-list vs brute-force and `0.40 L` / `0.60 L` BFS unwrap), 2 engine tests in `tests/integration/engine_workflow.rs` (incl. live `PeriodicHaloDetection`), and CLI tests in `tests/integration/engine_cli.rs` (Runs 10 & 11).

### 6.2 Isotropic 3D Matter Power Spectrum `P(k)` (Slice 4D)

1. **Phenomenon:** Scale-dependent two-point clustering amplitude of the periodic comoving matter overdensity field `δ(x)`.
2. **Governing equations:** `EQ-44`–`EQ-45`.
3. **Approximation:** Finite-mesh CIC (`p = 2`) DFT estimator with optional `sinc⁻⁴` window deconvolution and generalized Poisson shot-noise subtraction (`ModelKind::EmpiricalFit`).
4. **Assumptions:** `CoordinateFrame::ComovingPeriodic`; even cubic mesh `N_g ∈ 8..=256`; active massive particles binned in ascending `ParticleId` order.
5. **Validity range:** Most accurate at `k ∈ [k_f, 0.5 k_Nyq]` (`k_Nyq = π N_g / L`). Quiet perturbed-lattice ICs carry far less than Poisson shot noise, so `P_sub` can be negative at high `z` (inspect `P_raw` there).
6. **Numerical method:** CIC mass assignment → `δ_g = m_g / m̄ - 1` → unnormalized 3D forward FFT (`rustfft`) → radial linear or log `k`-bin averaging over all `h ≠ 0` modes → overflow-safe `P_shot = V Σ (m_i / M)²` → SHA-256-sealed `PowerSpectrumV1`.
7. **Known limitations:** Simple `sinc⁻⁴` deconvolution does **not** remove Nyquist aliasing (no interlaced grids or iterative Jing correction); single-threaded.
8. **Validation tests:** `S9` (`s9_power_spectrum_lattice_sine_stage_b_and_roundtrip` in `tests/structure/fof_halos.rs`: uniform lattice, exact 1D cosine mode, 16-seed Planck 2018 Stage B recovery, round-trip, guards), CLI `power-spectrum` test, and release `z = 50 → 0` growth check (Run 11).

---

## 7. Implemented Stellar Formation & Evolution (`cosmogenesis-stars` — Phase 6)

1. **Stellar initial mass function:** Kroupa (2001) multi-part power law (`ImfKind::Kroupa2001`) and Salpeter (1955) single slope, each valid over a configurable mass range (`M ∈ [m_min, m_max]`, defaults 0.08–100 M⊙); the sampling design is *optimal sampling* (Kroupa et al. 2013): masses partition the sorted IMF deterministically so a fixed sample mass always yields the same stars, hence bitwise-reproducible populations with no RNG.

2. **Prompt stellar yields:** each sampled star is evaluated at `z_birth = 0` metallicity against the curated yield set in `yields.rs`: Kobayashi et al. (2006) for core-collapse (six metallicity grids) and Type Ia W7 (Nomoto et al. 1997), Karakas (2010) for AGB; tables are extended below/above their grid edges by clamping (documented extrapolation policy).

3. **Returned mass and enrichment:** `returned_mass_msun(m, Z)` gives the mass a star returns promptly; `ejecta_composition_msun(m, Z)` gives eight element buckets (H, He, C, N, O, Mg, Si, Fe); the prompt metal yield is all returned material except H and He; this feeds the Phase 7 instantaneous-recycling scalars `R` and `y`.

4. **Delay channels:** Type Ia supernovae follow the Maoz & Graur (2017) `t⁻¹.1` delay-time distribution with a calibration of 5.4 events per 10³ M⊙ formed (`TYPE_IA_EFFICIENCY_PER_MSUN_CLUSTER`); each event returns 1.4 M⊙ of ejecta and an `EventContext` citing the DTD model (VOEvent-style causal citation).

5. **Solar-system validation:** `SolarSystem` fixtures (`solar_composition`, `scaled_solar_nebula`) drive p6k/p6m conservation, granularity, and precision pins of the yield pipeline.

6. **Numerical method:** deterministic optimal-sampling loop → yield lookup with clamped edges → element-wise summation in fixed order → conservation checks in the accretion/expulsion tests; time inputs are seconds and seconds⁻¹.

7. **Known limitations:** yields are evaluated at `z_birth = 0` only (metallicity-dependent yield variation deferred to §LIMITATIONS 9.2 with the Hurley SSE/BSE upgrade path); single stellar evolution is not tracked (instantaneous recycling is used inside the galaxy model).

8. **Validation tests:** p6a–p6n (`tests/stars/stellar_populations.rs`, `tests/stars/solar_evolution.rs`) plus p6m units/precision pins.

---

## 8. Implemented Semi-Analytic Galaxy Evolution (`cosmogenesis-galaxies` — Phase 7)

1. **Gas-regulator model:** each Phase 4 halo hosts a galaxy whose state is the four-reservoir baryon cycle (cold, hot, ejected, stars + SMBH) with exact metal bookkeeping; the accretion split into cold flow vs shock heating is controlled by the virial-temperature threshold `T_vir = 35.9 v_vir²` (Dekel & Birnboim 2006).

2. **Cooling:** single-zone White & Frenk (1991) cooling time `t_cool = (3/2) k_B T/(n Λ)` at the mean hot density inside `R_vir`, with the parametric cooling function `Λ = Λ₀ (T/10⁶)^α (1 + b Z)` and exponential-decay mass transfer carrying metals.

3. **Star formation:** Kennicutt (1998) surface-density law `Σ_SFR = 2.5×10⁻⁴ Σ^1.4` on a disk of radius `0.035 R_vir`, gated by the Martin & Kennicutt (2001) density threshold; consumption capped at 90 % of the cold reservoir per step.

4. **Enrichment:** instantaneous recycling (Tinsley 1980) with `R` and `y` derived from the Phase 6 Kroupa IMF and Kobayashi/Karakas yields; metals follow gas exactly through every transfer.

5. **Feedback:** Guo et al. (2011) reheating `ε[0.5 + (V₀/v_vir)^β]` capped by the SN energy budget `α_SN (V_SN/v_vir)²`, and ejection loading `(V₀/v_vir)^β_e` moving gas beyond the halo; both are capped by the available reservoir (nothing is created or destroyed).

6. **AGN:** SMBH growth `f_BH · SFR` with Croton/Gabor maintenance-mode heating offsetting cooling exactly when `t_cool > t_ff` (quasi-hydrostatic halos).

7. **Disk instability & mergers:** Mo et al. (1998) stability criterion transfers over-massive disks to the bulge; mergers follow the Guo et al. (2011) major (`q ≥ 1/3` → spheroid) and minor (satellite stars → bulge, cold gas → disk) prescriptions with full parent/child lineage.

8. **Numerical method:** fixed-order f64 transfers per step (accretion → cooling → star formation → enrichment → feedback → SMBH → instability); the baryon and metal budgets close to rounding and are asserted every step; no RNG, hence bitwise reproducibility.

9. **Known limitations:** single-zone (no radial structure, no satellites on subhalo orbits, no tidal stripping); instantaneous recycling (no delayed enrichment besides the Phase 6 Ia machinery); metal-free accretion; galaxy hosts are Monte-Carlo EPS merger trees generated by `cosmogenesis-structure::merger_tree` (statistical histories — not particle-derived halo histories; see §11).

10. **Validation tests:** p7a–p7k (`tests/galaxies/semi_analytic_galaxies.rs`), covering budgets, mergers and lineage, causality, event emission, KS scaling, regimes, determinism, bulge channels, feedback, AGN offset, and enrichment conservation.

---

## 9. References

See the verified bibliography in `docs/VALIDATION.md` (Section 4).

## 10. Planetary Formation & Interiors (Phase 8 — M12/M13)

- **Disk (MMSN-class).** `Σ_gas = 1700 f_d (a/AU)^(−p)` g cm⁻² and
  `Σ_solid = 7 (Z/Z⊙) f_d f_ice(a) (a/AU)^(−p)` (Hayashi 1981; `p = 3/2`
  default); passive irradiation temperature `T = 280 (L/L⊙)^(1/4) (a/AU)^(−1/2)`
  K; snow line at `T = 170 K`; `f_ice = 4.2` beyond it (Kokubo & Ida 2002).
  Disk metallicity is inherited from the host star; **solids scale exactly
  linearly in `Z`** (acceptance pin p8b).
- **Core accretion.** Isolation mass (Kokubo & Ida 2000):
  `M_iso = 0.16 (β̃/10)^{3/2} (Σ/10)^{3/2} (a/AU)³ (M_*/M⊙)^{−1/2} M⊕` with
  oligarchic spacing `Δa = β̃ R_H` (`β̃ = 10`); feeding zones tile the disk at
  orbit midpoints (exact solid ledger). Gas giants form under the Hayashi
  et al. (1985) condition `M_iso ≥ M_crit` and `t_acc < t_disk`, with the
  envelope capped by the feeding-zone gas and `4 M_J`.
- **Stability.** Adjacent-pair mutual-Hill screening at `Δ > 2√3` (Gladman
  1993; Chambers et al. 1996). The isolation-mass skeleton is stable by
  construction; post-formation envelope growth can trip the screen — the
  check exists to catch exactly that (p8e).
- **Climate diagnostics (never habitability).** `T_eq = [L(1−A)/(16πσβa²)]^{1/4}`
  (Méndez & Rivera-Valentín 2017) driven by the Phase 6 track law
  `L(u)/L_zams = 1.6/(1.6−u)` (Gough 1981 form, solar anchors); greenhouse
  `T_s = T_eq/(1−g)^{1/4}` (Raval & Ramanathan 1989). Escape: Jeans
  parameter/regimes and the energy-limited rate `ε π F_XUV R_XUV³/(GM)`
  (Watson et al. 1981), with mechanical power bounded by absorbed XUV.
- **Interiors (parameterized 1D).** Layered core/mantle/water model
  (uncompressed additive volumes), polytropic pressure scale
  `P_c ≈ 3GM²/(8πR⁴)`, Kelvin–Helmholtz cooling `C_v M dT/dt = H_rad − L`
  with `L = ε_eff 4πR²σT⁴` (`ε_eff ≈ 1e-9` for Earth-like insulation) and
  three-isotope radiogenic heating (K-40 1.248 Gyr, U-238 4.468 Gyr,
  Th-232 14.05 Gyr); differentiation energy from numerical equal-mass
  shells (mixed vs separated) with the uniform-sphere limit
  `U → −(3/5)GM²/R` pinned.


## 11. The Astrophysical Chain: Structure → Galaxies → Planets (Phase 9)

The Phase 9 coupling wires the real models end-to-end (CORE_REQUIREMENTS
D2.8 closure; R1 — every state change carries the real trigger):

1. **Structure** — Monte Carlo EPS merger trees generated from the model
   identity (Ω_m, Ω_Λ, σ₈ via `PowerLawVariance`, Parkinson et al. 2008
   optional calibration). Main-progenitor mass growth between
   synchronization points is delivered as `HaloDelta` records. Varying Ω_m
   changes collapse epochs, mass trajectories, and therefore everything
   downstream (pinned u9b: halo-mass history, derived collapse epoch, SFR,
   and enrichment all respond).
2. **Galaxies** — one semi-analytic galaxy per host halo evolved by the
   real [`evolve_galaxy`] step (Kennicutt–Schmidt, cooling, AGN, SN
   reheating/ejection, enrichment) with the halo growth as accretion.
   Condition-triggered `GalaxyStarFormation` and `EnrichmentApplied`
   events carry the actual formed masses, SFRs, and cold-gas metallicity.
3. **Planets** — sampled planetary systems: one representative `1 M☉`
   ZAMS host per star-formation episode (explicit documented sampling, not
   a fabricated measurement), with the disk inheriting the episode's real
   cold-gas metallicity `Z` and the host luminosity from the pinned
   stellar track (Gough 1981 law). Formation runs the Phase 8 chain
   (isolation masses Kokubo & Ida 2000, critical-core gas accretion) and
   emits `PlanetFormed` events that **cite their star-formation cause**
   (VOEvent citations resolved to real `EventId`s).

Every event carries full context (object, physical trigger, responsible
model, citations). Diagnostics only — nothing here claims confirmed
habitability.

### Tree mass-variance model (theoretical, IC-spectrum-consistent; Phase 1 milestone M-A2, 2026-12-19)

**Terminology (fixed M0-05, 2026-12-19):** the value used by the Monte-Carlo
EPS generator is the **theoretical, IC-spectrum-consistent variance** — the
variance the σ8-normalized initial-condition power-spectrum model implies on
each EPS mass scale. It is NOT the measured sample variance of one finite
random realization (that would be realization noise, ∝1/N_modes, and is not
what the EPS formalism requires).

The Monte-Carlo EPS generator draws its mass variance `S(M) = σ²(M)` from the
**IC-spectrum-consistent model**: the same Eisenstein & Hu (1998) transfer function the
`gaussian_zeldovich_3d` pipeline uses (`EisensteinHu98`, full-BAO or
no-wiggle per the IC `no_wiggle` toggle), normalized to the declared `σ₈`
through the spherical top-hat window
`σ²(R) = (1/2π²) ∫ k² P(k) W²(kR) dk`, `R(M) = (3M/(4πρ̄))^(1/3)`,
`ρ̄ = Ω_m · 2.775e11 h² M☉/Mpc³`. The identity is resolved from the
validated cosmology in one place (`CouplerConfig::resolve_tree_variance`,
`cosmogenesis-universe`): `Ω_m, Ω_Λ, Ω_b, h, T_CMB` come from `[cosmology]`;
`n_s, σ₈`, and the transfer model come from `[initial_conditions]`; a
declared identity that disagrees with the validated cosmology is rejected
beyond `1e-6`. The result is a fixed 256-mass × 4096-k-sample deterministic
table (`TabulatedVariance`), replacing the former
`PowerLawVariance{σ₈², slope 1.0}` placeholder.

- **Verified:** the wired table reproduces an independent dense quadrature of
  the same transfer model to max relative deviation **6.3×10⁻⁵** over
  `10¹⁰…10¹⁵ M☉` (interpolation level; `tests/science/variance_model.rs`).
- **Rejected shortcut (documented):** a BBKS+Sugiyama variance differs from
  the realized EH98 variance by up to **22.97 %** near `M ≈ 3.16×10¹⁰ M☉`
  (characterization pin in the same test file) — the reason M-A2 wires EH98
  rather than BBKS.
- **Demonstration fallback (recorded, never silent):** lattice
  (`Demonstration`-class) chains declare no primordial spectrum and may lack
  `ω_b`; the identity then records `used_reference_inputs = true` with the
  documented reference `Ω_b = 0.049` / `T_CMB = 2.7255 K`
  (`REFERENCE_OMEGA_B`, `REFERENCE_T_CMB_K` in `cosmogenesis-universe`).
- **Performance (P14):** table build ≈ 150 ms one-time at coupler
  construction; `S(M)` lookups O(1) at ≈ 64 ns (release, Xeon 2.6 GHz).
- **Remaining approximation:** the EPS *process* itself (binary
  Monte-Carlo EPS + Parkinson-free default) stays statistical — the variance
  model being realized does not make the trees particle-derived (Phase 4
  work).

## Structure emergence and resolution (historical scientific campaign)

Structure forms only from the configured initial perturbations evolved by
real N-body integration — nothing is placed. The particle mass is
m_p = Ωm ρ_crit(0) V / N (9.70e12 M_⊙ for the 16³ Planck box; measured
7.8969e46 kg total / 4096 exactly). Halos are particle groups under one
validated FoF configuration; membership thresholds map to physical mass
floors n·m_p and are recorded with every detection. Statistical
(monte-carlo/EPS) layers remain explicit opt-ins and are never matched to
live FoF detections.
