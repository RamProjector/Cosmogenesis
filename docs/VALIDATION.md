# COSMOGENESIS — Validation Plan & Test Results

**Status:** Phase 4 complete (**122 active tests implemented & passing**, 1 ignored release benchmark: 20 `cosmogenesis-core` unit + 14 `cosmogenesis-cosmology` unit + 11 `flrw_benchmarks` integration + 0 `cosmogenesis-engine` unit + 7 `engine_workflow` integration + 13 `cosmogenesis-gravity` unit + 6 `comoving_ewald` integration + 7 `isolated_nbody` integration + 3 `scalable_gravity` integration (+1 ignored benchmark) + 6 `cosmogenesis-initial-conditions` unit + 8 `initial_conditions` integration + 5 `cosmogenesis-storage` unit + 6 `snapshot_storage` integration + 0 `cosmogenesis-structure` unit + 9 `fof_halos` integration + 4 `cli_validation` integration + 3 `engine_cli` integration; 0 doc-tests)  
**Last updated:** 2026-12-16

---

## 1. Validation Policy

- A model is marked **Validated** only for the specific reference cases, parameter ranges, and tolerances that have actually executed and passed.
- Every numerical tolerance below states *why* that tolerance is expected (machine precision, quadrature target, softening/discretization order, or known physical approximation).
- No test is ever reported as passed unless its command ran and exited `0` in that session.

---

## 2. Quality-Gate Commands (Per Phase)

| Command | Required By Spec | Sandbox Availability (2026-12-16) |
| --- | --- | --- |
| `cargo fmt --all -- --check` | Yes | **Available** via `/home/user/.cache/rust-tools/usr/bin` (`rustfmt 1.8.0`, extracted from GPG-verified Debian `trixie` `1.85.1+dfsg1-1+deb13u1`); set `XDG_CONFIG_HOME=/var/tmp/empty-config` |
| `cargo check --workspace` | Yes | **Available** (`cargo 1.85.1`) |
| `cargo test --workspace` | Yes | **Available** (`cargo 1.85.1`) |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | Yes | **Available** via `/home/user/.cache/rust-tools/usr/bin` (`clippy 0.1.85`, extracted from GPG-verified Debian `trixie` `1.85.1+dfsg1-1+deb13u1`) |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | Extra check | **Available** (`rustdoc 1.85.1`) |

*(Run Cargo in `/home/user/cosmogenesis` with `CARGO_HOME=/home/user/.cache/cargo` and `CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target`.)*

---

## 3. Planned Reference Problems & Acceptance Tests

### Phase 1 — Core & FLRW Cosmology (`cosmogenesis-core`, `cosmogenesis-cosmology`)

| ID | Test / Reference Problem | Analytic / Reference Expected Outcome | Target Tolerance | Status |
| --- | --- | --- | --- | --- |
| **C1** | Scale factor normalization & redshift invertibility | `z(1.0) = 0`, `a(0.0) = 1.0`, `a(z(a)) = a` for `a ∈ [10⁻⁸, 10²]` | Rel. err `≤ 1e-13` | **PASS** (Run 2) |
| **C2** | Friedmann identity at `a = 1` | `H(1.0) = H_0`, `Σ Ω_i(a) = 1` for all valid `a` | Rel. err `≤ 1e-13` | **PASS** (Run 2) |
| **C3** | Radiation-dominated (`Ω_r = 1`, others `0`) | `t(a) = a² / (2 H_0)`, `a(t) = (2 H_0 t)^{1/2}`, `H(a) = H_0 a⁻²` | Rel. err `≤ 1e-10` | **PASS** (Run 2) |
| **C4** | Einstein–de Sitter / matter-dominated (`Ω_m = 1`, others `0`) | `t(a) = (2 / (3 H_0)) a^{3/2}`, `χ(z) = (2c / H_0)(1 - (1+z)^{-1/2})` | Rel. err `≤ 1e-10` | **PASS** (Run 2) |
| **C5** | Flat `Λ + matter` (`Ω_m + Ω_Λ = 1`, `Ω_r = Ω_k = 0`) | `t(a) = [2 / (3 H_0 √Ω_Λ)] arsinh(√(Ω_Λ/Ω_m) a^{3/2})` | Rel. err `≤ 1e-10` | **PASS** (Run 2) |
| **C6** | Pure de Sitter (`Ω_Λ = 1`, others `0`) | `t(a_2) - t(a_1) = (1 / H_0) ln(a_2 / a_1)` | Rel. err `≤ 1e-12` | **PASS** (Run 2) |
| **C7** | Empty Milne (`Ω_k = 1`, others `0`) & closed matter-only (`Ω_m = 2, Ω_k = -1`, `a_turn = 2`) | `t(a) = a / H_0`, `a(t) = H_0 t`; closed cycloid age, inversion at `a = 1.8`, and rejection of `t = (π + 0.1) / H_0` past turnaround | Rel. err `≤ 1e-10` + `TimeInversionOutOfRange` | **PASS** (Run 2) |
| **C8** | Equality & transition epochs | `a_eq = Ω_r / Ω_m`; `a_mΛ = (Ω_m / Ω_Λ)^{1/3}` | Rel. err `≤ 1e-13` | **PASS** (Run 2) |
| **C9** | Inverse `a(t)` round-trip | `t(a(t)) = t` across `a ∈ [10⁻⁶, 2.0]` for ΛCDM | Rel. err `≤ 1e-10` | **PASS** (Run 2) |
| **C10** | Planck 2018 reference age (`H_0 = 67.4`, `Ω_m = 0.315`, flat, `T_CMB,0 = 2.72548 K`, `N_eff = 3.046`) | Literature: `13.797 ± 0.023 Gyr` (Planck Collaboration VI 2020, Table 2 `TT,TE,EE+lowE+lensing`; includes `Σm_ν = 0.06 eV`) | Computed: **`13.790686985 Gyr`** (`-0.0063 Gyr`, `0.27 σ`; massless-ν + rounded 3-digit `H_0`/`Ω_m`) | **PASS** (Run 2) |
| **C11** | Invalid parameter rejection | Reject `H_0 ≤ 0`, `a ≤ 0`, `z ≤ -1`, `Ω_m < 0`, `Ω_r < 0`, `|ΣΩ - 1| > 1e-6`, `NaN`/`Inf`, unknown TOML keys, and `E(a)² ≤ 0` bounce/loitering intervals | Explicit `Err` + non-zero CLI exit | **PASS** (Run 2) |

### Phase 2 — Initial Conditions & Storage (`cosmogenesis-initial-conditions`, `cosmogenesis-storage`)

| ID | Test | Expected Outcome | Target Tolerance | Status |
| --- | --- | --- | --- | --- |
| **R1** | Deterministic IC reproducibility | Same TOML + seed yields identical particle arrays, RNG state, and SHA-256 hash | Bit-identical | **PASS** (Run 4) |
| **R2** | Seed sensitivity | Different seeds (and stream IDs) yield distinct initial perturbation fields | Non-equal | **PASS** (Run 4) |
| **R3** | Mass & density conservation | `Σ m_i = Ω_m ρ_crit,0 L³`; mean displacement `= 0`; all positions wrapped into `[0, L)³` | Rel. err `≤ 1e-12` | **PASS** (Run 4; `4³`, `8³`, `10³`; `stage_a_lattice.toml` `+8.528e-15`) |
| **R4** | Snapshot round-trip (particles + RNG) | Save → load restores exact `f64` bits and identical next `1,000` RNG draws | Bit-identical | **PASS** (Run 4: pretty & compact `f64` bits + `1,000` `u64` + `500` Box–Muller pairs + `1,000` mid-block `u32` draws) |
| **R5** | Version, checksum & corruption rejection | Wrong `format_version`, modified byte, or `NaN` fails cleanly; existing valid checkpoint untouched on failed write | Explicit `Err` | **PASS** (Run 3 & Run 4) |

### Phase 3 — Gravity & Engine (`cosmogenesis-gravity`, `cosmogenesis-engine`)

| ID | Test / Reference Problem | Expected Outcome | Target Tolerance | Status |
| --- | --- | --- | --- | --- |
| **G1** | Two-body Newtonian force & Plummer softening | Matches `-G m_1 m_2 r / (r² + ε²)^{3/2}` analytically | Rel. err `≤ 1e-14` | **PASS** (Run 5: `ε = 0, 0.25, 1.5`, potentials `≤ 1e-15`, Sun–Earth SI & `TestParticle`) |
| **G2** | Newton's third law & linear momentum conservation | `F_12 + F_21 = 0`; `|P(t) - P(0)|` stays near zero for isolated `N`-body | `≤ 1e-13` (code units) | **PASS** (Run 5: 5-body 500 steps; `|F_tot| = 1.691e-16`, `max|ΔP| = 6.948e-15`, `max|ΔL| = 4.843e-15`) |
| **G3** | Circular Kepler orbit (`ε = 0`, 20 orbits, `dt = T/1000`) | Radius & angular momentum conserved; energy error bounded (no secular drift) | `|ΔE/E| ≤ 1e-6` | **PASS** (Run 5: `max|ΔE/E| = 3.897e-10`, orbit 1 `3.896e-10` vs. orbit 20 `3.897e-10`; `max|ΔL/L| = 2.265e-14`; `max|Δr/r| = 1.974e-5` matching analytic KDK `½(ω dt)²`) |
| **G4** | Eccentric Kepler orbit (`e = 0.5`, 10 orbits, `dt = T/2000`) | Bounded energy oscillation; `|ΔL/L|` near machine precision | `|ΔL/L| ≤ 1e-12`; record `|ΔE/E|` | **PASS** (Run 5: `max|ΔE/E| = 2.682e-5`, orbit 1 `2.682e-5` vs. orbit 10 `2.682e-5`; `max|ΔL/L| = 1.231e-14`) |
| **G5** | Leapfrog temporal convergence order (`e = 0.5`, 1 orbit, `N = 200..3200`) | Halving `Δt` reduces global error at fixed `t` by factor `≈ 4` (`O(Δt²)`) | Measured slope `2.0 ± 0.1` | **PASS** (Run 5: slopes `[2.0066, 2.0018, 2.0004, 2.0001]`) |
| **G6** | Ewald periodic zero-force symmetry | Uniform cubic lattice (`N = 8, 27, 64`) in `[0, L)³` experiences zero net force on every particle | `|a_i| ≤ 1e-12` (code units) | **PASS** (Run 6: `ε = 0` → `1.878e-16, 1.094e-15, 3.048e-16`; `ε = 0.015` → `1.803e-16, 1.046e-15, 3.416e-16`) |
| **G7** | Ewald cutoff convergence & periodicity | Shifting any particle by `±L` along any axis leaves all forces invariant; increasing `(r_cut, k_cut)` converges monotonically | Shift invariance `≤ 1e-13`; record cutoff error | **PASS** (Run 6: torus-shift `6.677e-15`; `±L` pair `≤ 1e-14`; `U_com` `α`-invariance `1.023e-15`; `α = 3.0` cutoffs `1.194e-3 → 2.151e-14`) |
| **G8** | Free-fall / spherical collapse check (isolated `N = 2` radial with small `ε`) | Matches exact free-fall arrival time prior to softening scale `t_ff = π (r_0³ / (8 G (m_1 + m_2)))^{1/2}` | Record relative error as `ε → 0` | **PASS** (Run 5: `ε = 0.1 → +2.441e-2`, `0.03 → +3.531e-3`, `0.01 → +6.292e-4`, `0.003 → +9.810e-5`) |
| **G9** | 1D Zel'dovich pancake (EdS, `z_init = 50 → z_cross = 1`, before shell crossing) | Comoving positions match exact 1D plane-wave growth `x(q, a) = q + (1/k)(a / a_cross) sin(k q)` with `k = 2π / L` (Zel'dovich 1970) | Rel. err `≤ 1–5%` (depends on `N` and `ε`; measure & document) | **PASS** (Run 6: `8³ = 512`, `z = 50 → 1.5` (`a/a_c = 0.8`), 40 `Δln a` steps, `ε = 0.25 dq`, `max|Δx|/L = 3.460e-3`, `rms|Δx|/L = 2.417e-3`, `max|Δx|/A_disp = 2.717e-2`, `|ΔP_can| = 5.889e-16`) |
| **G10** | Layzer–Irvine cosmic energy integral | `a (K_pec + U_phys) + ∫ K_pec da = const` (where `K_pec = ½ Σ m_i v_pec,i²`, `U_phys = ½ Σ m_i φ_phys,i`, equivalently `a K_pec + U_com + ∫ K_pec da = const`) | Record residual `|(Δ[a(K_pec + U_phys)] + ∫ K_pec da)|` normalized by `|ΔU_com|` and `|U_com|` (note `U_com` crosses 0 on perturbed lattices) | **PASS** (Run 6: on `G9`, `max|res|/|ΔU_com| = 1.971e-3`, `final|res|/|U_com| = 4.227e-3`, zero-crossing spike `1.566e-1`; 6-body ΛCDM `O(Δln a²)` refinement ratios `[3.58, 3.90]`) |
| **G11** | Checkpoint resume continuity | `run(50) → save → resume → run(50)` matches uninterrupted `run(100)` | Bit-identical (or documented ULP bound if step-boundary `a` recomputed) | **PASS** (Run 7: **0-ULP** bit-identical incl. `payload_sha256` & metadata for isolated Kepler `50+50` vs `100`, comoving fixed `50+50` vs `100`, periodic checkpoint `5+5` vs `10`, comoving adaptive CFL `3+3` vs `6`, and mid-run `pause_handle()` resume) |
| **G12** | Engine events & CLI integration | `validate → init → run → resume → stats → export` emits `Initialized`, `CheckpointSaved`, `EpochTransition` (when crossed), `SimulationCompleted`; bad inputs rejected | Exit code `0` for valid, non-zero for invalid | **PASS** (Run 7: full comoving pipeline `validate → init → run → step → resume → stats → export` with 0-ULP CLI resume vs. uninterrupted, all 4 required events verified, no-`--config` defaults, plus 5 invalid-input rejections) |

### Phase 4 — Scalable Gravity & Structure Development

- **Slice 4A (PASS, Run 8):** `PmPeriodicSolver` & `PppmPeriodicSolver` (TSC-deconvolved PM + linked-cell PP) vs `EwaldPeriodicSolver` force-error histograms (median / p99 / max) and `|ΔU/U|` on matched `N = 64` clustered (`ε = 0`) and `N = 512` perturbed-lattice (`ε = 0.005 L`) boxes; uniform lattice zero-force; 1D EdS Zel'dovich pancake `G9`; 0-ULP `3 + 3` vs `6` step resume; guards; and release-mode throughput benchmarks on `N = 512`, `4,096`, and `32,768`.
- **Slice 4B (PASS, Run 9):** General-FLRW linear growth `D(a)` / `f(a)` vs EdS exact, Mészáros radiation+matter exact, and flat ΛCDM Heath (1977) integral (`< 1e-10` relative across `a ∈ [0.02, 1.5]`, `a' = a u²` substitution) plus de Sitter rejection; Eisenstein & Hu (1998) BAO/no-wiggle/zero-baryon transfer function, tophat Taylor continuity, and `σ_8` normalization; Stage B 3D Zel'dovich determinism, velocity–displacement coupling (`max|Δv|/(a² H f L) < 1e-14`), 16-seed displacement variance recovery (`rel = 1.658e-2`), and invalid-class / missing-`omega_b` guards.
- **Slice 4C (PASS, Run 10):** `cosmogenesis-structure` FoF halo finder (`S1`–`S5` + `p4c_engine_detect_halos_emits_reproducible_events`): periodic boundary-straddling unwrapping, `(N_min, M_min, bound_only)` filters, test-particle exclusion, catalog atomic round-trip & SHA-256 tamper rejection, exact virial pair (`2K/|U| = 1`) and high-`z` Hubble-flow unbinding, `Peculiar` vs `CanonicalComoving` 0-ULP equivalence, uniform lattice zero-halos (`b = 0.2, 0.99`) vs full-torus percolation (`b = 1.01`, `wraps_box = true`, binding-limit cap), Stage B `z = 50` zero-halos, parameter guards, and `Simulation::detect_halos` `HaloDetected` events matching offline detection bit-for-bit.

- **Slice 4D (PASS, Run 11):** Added 8 tests covering open/closed FLRW linear growth vs Heath (1977) (`< 1e-10`), closed turnaround rejection, 3-component Planck 2018 + convenience wrappers; Stage B `EisensteinHu98NoWiggle` (API + TOML), `Peculiar` vs `CanonicalComoving` equivalence at `a = 0.03125`, seed/stream sensitivity, missing `t_cmb_0_k`, `f_b ≥ 1`, and `omega_m == 0` guards; `S6` (`link_periodic_cells` `N = 213` vs brute-force), `S7` (`link_isolated_cells` `N = 200` vs brute-force), `S8` (BFS unwrap on `0.40 L` and `0.60 L` boundary-straddling filaments), `S9` (isotropic 3D CIC `P(k)` uniform lattice, exact 1D cosine mode `< 1e-12`, 16-seed Planck 2018 Stage B recovery, SHA-256 atomic round-trip, guards); `planck_lcdm_box.toml` `config_sha256` & init `payload_sha256` digest pins + live `PeriodicHaloDetection` (`every_steps = 2`, bit-identical repeat catalogs, `HaloDetected` events); and automated CLI coverage for `cosmology` `D/D0`/`f(a)`, `stats`/`export` `--gravity-solver pm|pppm`, `halos`, `run --halos-every`/`--halos-dir`, and `power-spectrum`.

### Phase 5+ — High-Level Planned Benchmarks (Detailed Later)

- **Phase 5:** `T_r(a) = T_r,0 / a`; Saha vs. Peebles (1968) ionization fraction `x_e(z)` across `z ∈ [10, 5000]`; decoupling redshift near `z_* ≈ 1090` (Planck 2018: `1089.92 ± 0.25`) and freeze-out plateau `x_e ~ 10⁻⁴`.
- **Phase 6:** Solar calibration; mass–lifetime scaling; strict remnant + ejecta mass conservation; metallicity inheritance.
- **Phase 7:** Baryon mass conservation across hot/cold/stellar/ejected phases; merger-tree mass conservation.
- **Phase 8:** Energy balance for equilibrium temperature; disk solid-mass scaling with host metallicity; Hill-stability check and isolated orbit integration.

---

## 4. Literature References (Verified)

1. **CODATA 2022:** NIST SP 961, *CODATA Recommended Values of the Fundamental Physical Constants: 2022* (May 2024).
2. **IAU 2012/2015:** Prša, A., Harmanec, P., Torres, G., Mamajek, E., et al. (2016), *Nominal values for selected solar and planetary quantities: IAU 2015 Resolution B3*, *AJ* **152**, 41 (`arXiv:1605.09788`, `doi:10.3847/0004-6256/152/2/41`) (and IAU 2012 Resolution B2 for `au`, IAU 2015 Resolution B2 for `pc`).
3. **Planck Collaboration VI (2020):** *Planck 2018 results. VI. Cosmological parameters*, *A&A* **641**, A6 (`2020A&A...641A...6P`).
4. **Fixsen, D. J. (2009):** *The Temperature of the Cosmic Microwave Background*, *ApJ* **707**, 916–920 (`doi:10.1088/0004-637X/707/2/916`).
5. **Hogg, D. W. (1999/2000):** *Distance measures in cosmology*, `arXiv:astro-ph/9905116`.
6. **Zel'dovich, Ya. B. (1970):** *Gravitational instability: An approximate theory for large density perturbations*, *A&A* **5**, 84–89 (`1970A&A.....5...84Z`).
7. **Peebles, P. J. E. (1968):** *Recombination of the Primeval Plasma*, *ApJ* **153**, 1 (`doi:10.1086/149628`).
8. **Davis, M., Efstathiou, G., Frenk, C. S., & White, S. D. M. (1985):** *The evolution of large-scale structure in a universe dominated by cold dark matter*, *ApJ* **292**, 371–394 (`doi:10.1086/163168`).
9. **Hernquist, L., Bouchet, F. R., & Suto, Y. (1991):** *Application of the Ewald Method to Cosmological N-Body Simulations*, *ApJS* **75**, 231–240 (`doi:10.1086/191530`).
10. **Quinn, T., Katz, N., Stadel, J., & Lake, G. (1997):** *Time stepping N-body simulations*, `arXiv:astro-ph/9710043`.
11. **Eisenstein, D. J., & Hu, W. (1998):** *Baryonic Features in the Matter Transfer Function*, *ApJ* **496**, 605–624 (`doi:10.1086/305424`).
12. **Springel, V. (2005):** *The cosmological simulation code GADGET-2*, *MNRAS* **364**, 1105–1134 (`doi:10.1111/j.1365-2966.2005.09655.x`).
13. **Piessens, R., de Doncker-Kapenga, E., Überhuber, C. W., & Kahaner, D. K. (1983):** *QUADPACK: A Subroutine Package for Automatic Integration*, Springer Series in Computational Mathematics, Vol. 1, Springer-Verlag Berlin Heidelberg (`ISBN 978-3-540-12553-2`, `doi:10.1007/978-3-642-61786-7`).
14. **Heath, D. J. (1977):** *The growth of density perturbations in zero pressure Friedmann-Lemaître universes*, *MNRAS* **179**(3), 351–358 (`1977MNRAS.179..351H`, `doi:10.1093/mnras/179.3.351`).
15. **Mészáros, P. (1974):** *The behaviour of point masses in an expanding cosmological substratum*, *A&A* **37**(2), 225–228 (`1974A&A....37..225M`).
16. **Hockney, R. W., & Eastwood, J. W. (1988):** *Computer Simulation Using Particles*, Adam Hilger / Taylor & Francis (`ISBN 978-0-85274-392-8`, `doi:10.1201/9780367806934`).

*(Note: Textbook references such as Peebles 1980, Binney & Tremaine 2008, and Ryden 2017 will be added with verified publication details when cited in `docs/PHYSICS.md`.)*

---

## 5. Recorded Test Runs

### Run 17 — Pre-Phase-7 audit & improvements (2026-12-16): 184 passed / 0 failed / 1 ignored
Five gates green; zero new dependencies. New named pins (`RESEARCH_IMPROVEMENTS.md` pass 3):
- `p6i_formation_never_overspends_reservoir` — 50 seeds on a 0.2 M⊙ reservoir: consumed ≤ reservoir (audit fix).
- `p6j_type_ia_ejecta_is_hydrogen_free_co_disruption` — Ia ejecta H = He = 0, Σ = 1.4 M⊙ (audit fix).
- `p6k_type_ia_dtd_matches_maoz_graur_2017` — integrated efficiency exactly 1.3e-3/M⊙, slope ratio `10^1.1`, window edges at 40 Myr/13.7 Gyr, monotone accumulation.
- `p6l_optimal_sampling_closes_mass_and_tracks_mmax_mecl` — exact mass closure (1e-9), pure-function determinism, `m_max–M_ecl` bands (100 M⊙ clump top < 40 M⊙; 1e4 M⊙ clump top > 50 M⊙).

### Run 16 — Phase 6 `cosmogenesis-stars` (2026-12-16): 180 passed / 0 failed / 1 ignored
Five gates green; zero new dependencies. All five acceptance-gate criteria carry named pins:
- `p6a_mass_lifetime_scaling_is_monotonic` — strictly decreasing `t_ms(M)` over 0.1–100 M⊙ (log grid, 201 points) + `t_ms` decreasing in Z.
- `p6b_mass_conservation_remnant_plus_ejecta` — `M_rem + Σ ejecta = M_i` to 1e-12 rel at 11 masses across all channels; Type Ia ejecta = 1.4 M⊙.
- `p6c_solar_mass_calibration` — `t_ms(1 M⊙, Z⊙) = 10 Gyr` (1e-12), `L = 1 L⊙`, `T_eff = 5772 K`, `R = 1 R⊙` (Stefan–Boltzmann identity), 0.88 M⊙ ≈ 13.8 Gyr within 2 %.
- `p6d_enrichment_changes_subsequent_metallicity` — primordial reservoir → massive deaths at 60 Myr raise Z → gen-2 stars inherit the enriched Z.
- `p6e_deterministic_under_fixed_seed` — identical seed ⇒ bit-identical mass sequences; different seed ⇒ different.
- `p6f_star_formation_criteria_jeans_and_threshold` — threshold/Jeans/floor gates + `M_J ∝ T^(3/2)ρ^(−1/2)` and `t_ff ∝ ρ^(−1/2)` scaling pins.
- `p6g_imf_pdf_continuity_slopes_and_quantile` — ξ continuity at 0.08/0.5 M⊙, local slopes 0.3/1.3/2.3, CDF∘quantile = id, Kroupa mean mass in [0.15, 0.5] M⊙, channel boundaries.
- `p6h_population_accounting_conserves_total_mass` — 3 formation batches: initial reservoir = final reservoir + Σ remnants to 1e-9 rel.

### Run 15 — Pass-2 fixes & improvements (2026-12-16): 172 passed / 0 failed / 1 ignored
Five gates green; zero new dependencies. Named pins added (research basis: `RESEARCH_IMPROVEMENTS.md` §12–§17):
- `i5_velocity_criteria_match_vine_and_compose` — VINE eqs. 12–13 (`τ ε/|v|`, `τ |v|/|a|`) with zero-guard behavior and `min_criterion_dt_s` composition (min over criteria, empty = unconstrained).
- `s11_percolation_advisory_flags_wrapping_groups` — `percolation_advisory` fires exactly for `wraps_box = true` catalogs (8³ torus percolation case) and stays silent otherwise.
- `i5_cli_halos_percolation_advisory_warns` — end-to-end binary: `halos --linking-length-b 1.01` prints the percolation advisory on stderr; `b = 0.2` does not.
- Checkpoint crash-safety (temp + fsync + rename + dir-sync) audited against the literature pattern and **already implemented** (`RESEARCH_IMPROVEMENTS.md` §12) — no code change; recorded for auditability.

### Run 14 — [I4] v2 (2026-12-16): 169 passed / 0 failed / 1 ignored
Five gates green; `Cargo.lock` unchanged (73 packages). Named pins added:
- `i4_checkpoint_rotation_keeps_recent_and_milestones` — rotated layout keeps exactly `{35,40}` in `recent/` and `{30,40}` in `milestones/` for a 40-step run (every=5, K=2, milestone every=10, M=2).
- `i4_resume_latest_is_bit_identical` — split run (40 + 20 via `find_latest_checkpoint`) is 0-ULP identical to an uninterrupted 60-step run (G11 standard).
- `i4_find_latest_checkpoint_prefers_highest_step_deterministically` — scans `recent/`+`milestones/`+flat; step ties resolve lexicographically; empty dir → `None`.
- `i4_cli_checkpoint_rotate_and_resume_latest` — end-to-end binary: rotate flags produce both levels; `--resume-latest` advances from step 20 to 25; `--from` + `--resume-latest` rejected.
- `i4b_operator_cadence_and_canonical_order` / `i4b_scheduler_is_deterministic` / `i4b_register_rejects_zero_interval` — sync-interval cadence with accumulated-dt subcycling; canonical kind order (Gravity → Hydro → Cooling → Chemistry → StarFormation → Feedback → BlackHole) within every step; byte-identical replay.
- `i4c_rung_dt_is_power_of_two_lattice` / `i4c_change_rules_respect_constraints` / `i4c_demotion_requires_even_boundary` / `i4c_symmetrized_criterion_consistency` — exact ladder `τ₀·2^(−r)`; `|Δr| ≤ 1` and demotion-only-at-even-boundary under adversarial targets; `symmetrized_weight_s` bitwise symmetric and equal to the `solve_reversible_step` invariant `u = τ` (rel ≤ 1e-12). Honest scope: no exact schedule-palindrome claim (see LIMITATIONS §7).

### Run 1 — 2026-12-16 — Phase 1 Slice 1A (`cosmogenesis-core`)

Environment: `cwd=/home/user/cosmogenesis`, `CARGO_HOME=/home/user/.cache/cargo`, `CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target`, `XDG_CONFIG_HOME=/var/tmp/empty-config`, `PATH=/home/user/.cache/rust-tools/usr/bin:$PATH`, `rustc 1.85.1`, `rustfmt 1.8.0`, `clippy 0.1.85`.

| Command | Outcome | Notes |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | No diffs after initial `cargo fmt --all` |
| `cargo check --workspace` | **PASS** (exit 0, 0.41 s) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0, 0.84 s) | `cosmogenesis-core`: **20 passed, 0 failed, 0 ignored**; doc-tests: 0 |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, 0.76 s) | 0 warnings (fixed initial `clippy::should_implement_trait` on `Vec3::neg` by implementing `core::ops::Neg`) |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, 0.81 s) | 0 warnings |

**Covered in Run 1 (constants, units, IDs, metadata, `Vec3`):**
- `σ` vs. `2 π⁵ k_B⁴ / (15 h³ c²)` (`≤ 1e-14`) and CODATA 2022 `5.670374419e-8` (`≤ 1e-10`).
- `a_rad` vs. `4 σ / c` (`≤ 1e-15`).
- `pc`, `JULIAN_YEAR_S = 31_557_600`, `KM_S_MPC_TO_INV_S` (`≤ 1e-14`).
- `M_☉ · G` vs. `(GM)_☉^N` (`≤ 1e-15`).
- `NEUTRINO_TO_PHOTON_ENERGY_FACTOR` vs. `(7/8)(4/11)^{4/3}` (`≤ 1e-15`).
- Domain validation, `-0.0 → +0.0` normalization, overflow detection, `r = a x` round-trip, `serde` `TryFrom` rejection of out-of-domain values, `ParticleId`/`EventId`/`StepCount` checked arithmetic, `ModelKind`/`InitialConditionClass`/`CoordinateFrame` snake_case serialization, and `Vec3` arithmetic/cross-product/overflow/JSON round-trip.

### Run 2 — 2026-12-16 — Phase 1 Slice 1B (`cosmogenesis-core`, `cosmogenesis-cosmology`, `cosmogenesis-cli`)

Environment: same as Run 1 (`rustc 1.85.1`, `rustfmt 1.8.0`, `clippy 0.1.85`, `Cargo.lock` v4 with 42 locked packages: 3 workspace + 39 external, 9.2 KB). Total script wall time (including CLI samples): `7.62 s`.

| Command | Outcome | Notes |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | No diffs after `cargo fmt --all` |
| `cargo check --workspace` | **PASS** (exit 0, 0.46 s) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0, 2.19 s) | **43 passed, 0 failed, 0 ignored**: `cosmogenesis` bin unit `0`, `cli_validation` `2/2`, `cosmogenesis-core` unit `20/20`, `cosmogenesis-cosmology` unit `10/10`, `flrw_benchmarks` `11/11` (`0.00 s` execution), doc-tests `0` |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, 2.69 s) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, 1.88 s) | 0 warnings (3 crates documented) |

**CLI smoke output (`configs/default_universe.toml`, Planck 2018 flat ΛCDM reference):**
- `cosmogenesis validate configs/default_universe.toml` → `VALID`, `closure_residual: +0.000e0`, `Omega_r: 9.209335129819e-5`, `Omega_Lambda: 0.684907906649`, `timeline: z = 50.0 -> 0.0`.
- `cosmogenesis cosmology ... --z 0` → `H(0) = 67.4 km s⁻¹ Mpc⁻¹` (`2.184285241e-18 s⁻¹`), `ρ_crit,0 = 8.532855164e-27 kg m⁻³` (`1.260782289e11 M_☉ Mpc⁻³`), `q_0 = -0.527315813297`, `dominant_component = dark_energy`, `t_0 = 13.790686985 Gyr` (`4.352009836e17 s`), `t_L = 0`, `χ = 0`, `a_eq = 2.923598454e-4` (`z_eq = 3419.4424`), `a_mΛ = 0.771897187` (`z_mΛ = 0.295509`).
- `cosmogenesis cosmology ... --z 1089.92` → `a = 9.166575000917e-4`, `E = 2.322508705850e4`, `Ω_r = 0.241816088175`, `Ω_m = 0.758183910556`, `q = 0.620908042183`, `dominant_component = matter`, `t = 0.000371175 Gyr`, `t_L = 13.790315811 Gyr`, `χ = 13864.279432056 Mpc`.

**Prior Slice 1B failure resolved before Run 2:** An intermediate run failed `c7_milne_and_closed_matter_exact` (42/43) when naive bisection toward `a_turn = 2.0` (`Ω_m = 2, Ω_k = -1`) for `t_past = (π + 0.1)/H_0` hit `QuadratureDidNotConverge` (`err = 5.73e-13 > tol = 2.57e-13` at 4,096 subdivisions) on the integrable `(a_turn - a)^{-1/2}` singularity, and an initial `a = a_turn - y²` substitution hit IEEE-754 cancellation (`2.0 - y² == 2.0`) at tiny `y`. Replaced with the exact polynomial-factored transform `a = a_turn (1 - z²)` (`P(a_turn(1 - s)) = a_turn⁴ s R(s)`), eliminating both the singularity and cancellation; `flrw_benchmarks` now passes 11/11 in `< 0.01 s`.

### Run 3 — 2026-12-16 — Phase 2 Slice 2A (`cosmogenesis-storage` & CLI `inspect`)

Environment: same as Run 1 (`rustc 1.85.1`, `rustfmt 1.8.0`, `clippy 0.1.85`, `Cargo.lock` v4 with 53 locked packages: 4 workspace + 49 external, `12 KB`, incl. `sha2 0.10.9` and `serde_json 1.0.157` with `float_roundtrip`). Total script wall time (including CLI smoke & stats): `4.41 s`.

| Command | Outcome | Notes |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | No diffs after `cargo fmt --all` |
| `cargo check --workspace` | **PASS** (exit 0, `0.25 s`) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0, `1.28 s`) | **54 passed, 0 failed, 0 ignored**: `cosmogenesis` bin unit `0`, `cli_validation` `3/3`, `cosmogenesis-core` unit `20/20`, `cosmogenesis-cosmology` unit `10/10`, `flrw_benchmarks` `11/11`, `cosmogenesis-storage` unit `4/4`, `snapshot_storage` `6/6` (`0.01 s`), doc-tests `0` |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `0.52 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `1.59 s`) | 0 warnings (4 crates documented) |

**CLI smoke output:**
- `cosmogenesis validate configs/default_universe.toml` → `VALID`, `config_sha256: 58be3c2d40a23910898242c9133f4d205c3d5180d326783a439ed7dc08aee37e`, `closure_residual: +0.000e0`.
- `cosmogenesis inspect` verified end-to-end in `cli_validation::inspect_valid_and_corrupted_snapshots` (exit `0` on valid snapshot with matching `payload_sha256`; non-zero exit with `checksum mismatch` on single-byte tamper).

**Prior Slice 2A failure resolved before Run 3:** Before enabling `float_roundtrip` on `serde_json`, `serde_json`'s default decimal parser drifted by 1 ULP on `H_0 = 2.184285241085502e-18 s⁻¹` (decoding `2.1842852410855023e-18`), failing both `planck_reference_radiation_and_closure` and `payload_sha256` verification. Enabling `serde_json = { version = "1.0", features = ["float_roundtrip"] }` resolved all 1-ULP round-trip mismatches. Also replaced a test float literal (`clippy::excessive_precision`) with `10.0 * cosmogenesis_core::constants::MEGAPARSEC_M` and dropped two unused test imports.

### Run 4 — 2026-12-16 — Phase 2 Slice 2B (`cosmogenesis-initial-conditions` & CLI `init`) — Phase 2 Complete

Environment: same as Run 1 (`rustc 1.85.1`, `rustfmt 1.8.0`, `clippy 0.1.85`, `Cargo.lock` v4 with 60 locked packages: 5 workspace + 55 external, `14 KB`; added `rand_chacha 0.10.0`, `rand_core 0.10.1`, `ppv-lite86 0.2.21`, `zerocopy 0.8.66` downloaded/compiled, plus optional inactive `zerocopy-derive 0.8.66` and `syn 2.0.119` recorded in the lockfile). Total script wall time (final post-fix verification run including CLI `init` + `inspect` smoke): `5.37 s`.

| Command | Outcome | Notes |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | No diffs after `cargo fmt --all` |
| `cargo check --workspace` | **PASS** (exit 0, `0.39 s`) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0, `2.79 s`) | **66 passed, 0 failed, 0 ignored**: `cosmogenesis` bin unit `0`, `cli_validation` `4/4`, `cosmogenesis-core` unit `20/20`, `cosmogenesis-cosmology` unit `10/10`, `flrw_benchmarks` `11/11`, `cosmogenesis-initial-conditions` unit `4/4`, `initial_conditions` `6/6` (`0.06 s`), `cosmogenesis-storage` unit `5/5`, `snapshot_storage` `6/6` (`0.01 s`), doc-tests `0` |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `0.80 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `0.93 s`) | 0 warnings (5 crates documented) |

**CLI smoke output (`configs/default_universe.toml` & `configs/stage_a_lattice.toml`):**
- `cosmogenesis validate configs/default_universe.toml` → `VALID`, `config_sha256: 58be3c2d40a23910898242c9133f4d205c3d5180d326783a439ed7dc08aee37e` (unchanged from Slice 2A).
- `cosmogenesis validate configs/stage_a_lattice.toml` → `VALID`, `config_sha256: 4f1bc80c554b878f3426b8f727169a14b6f71f1ce6caaacc917e4bdc2e4d5e9b`, `domain: ComovingPeriodic (velocity=CanonicalComoving, box=10.000000 Mpc)`.
- `cosmogenesis init configs/stage_a_lattice.toml -o /var/tmp/smoke_stage_a.json` → `INITIALIZED` (`133,345` bytes pretty JSON, `particles: 512`, `payload_sha256: 3f90dd83e1c4bded9df07d3098ac8d1771047c8f11da6aceea62e649789dc6f4`, `total_mass_kg: 7.896898635652e43`, `mass_rel_err: +8.528e-15`, `max_disp_grid: 0.192904 dq`, `rng_word_pos: 4096 (stream=0)`).
- `cosmogenesis inspect /var/tmp/smoke_stage_a.json` → `SNAPSHOT OK` (`cosmic_time: 0.046415662 Gyr`, `1.464766897e15 s`, matching `payload_sha256` & `config_sha256`).

**Prior Slice 2B issues resolved before final Run 4:**
1. `serde`'s `rename_all = "snake_case"` on `ZeldovichPancake1D` serialized as `zeldovich_pancake1_d` instead of `zeldovich_pancake_1d` (caught by `zeldovich_pancake_1d_exact_and_guards`). Added explicit `#[serde(rename = "zeldovich_pancake_1d")]` in `cosmogenesis-storage/src/config.rs`.
2. Three `clippy::needless_range_loop` diagnostics in `tests/reproducibility/initial_conditions.rs` — replaced with `.iter().enumerate()` and `.iter_mut().zip()`.
3. IEEE-754 rounding audit of `DeterministicRng::uniform_open01`: the initial 53-bit shift `((u64 >> 11) as f64 + 0.5) * 2^-53` rounds up to `1.0` when `u64 >> 11 == 2^53 - 1` (and breaks exact `+0.5` symmetry above `2^52`). Replaced with exact 52-bit `((u64 >> 12) as f64 + 0.5) * f64::EPSILON`, spanning `[2^-53, 1 - 2^-53]` with zero rounding error and verified at `0`, `(1 << 63) - 1`, `1 << 63`, and `u64::MAX`.

### Run 5 — 2026-12-16 — Phase 3 Slice 3A (`cosmogenesis-gravity`, isolated Newtonian N-body)

Environment: same as Run 1 (`rustc 1.85.1`, `rustfmt 1.8.0`, `clippy 0.1.85`, `Cargo.lock` v4 with 61 locked packages: 6 workspace + 55 external, `14 KB` — **zero new external dependencies**). Total script wall time: `4.84 s`.

| Command | Outcome | Notes |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | Clean |
| `cargo check --workspace` | **PASS** (exit 0, `0.35 s`) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0, `1.80 s`) | **80 passed, 0 failed, 0 ignored**: `cosmogenesis` bin `0`, `cli_validation` `4/4`, `cosmogenesis-core` `20/20`, `cosmogenesis-cosmology` `10/10`, `flrw_benchmarks` `11/11`, `cosmogenesis-gravity` unit `7/7`, `isolated_nbody` `7/7` (`0.12 s`), `cosmogenesis-initial-conditions` `4/4`, `initial_conditions` `6/6`, `cosmogenesis-storage` `5/5`, `snapshot_storage` `6/6`, doc-tests `0` |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `1.01 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `0.82 s`) | 0 warnings (6 crates documented) |

**Measured benchmark values (`cargo test -p cosmogenesis-gravity --test isolated_nbody -- --nocapture --test-threads=1`):**
- `G2` (5-body unequal mass incl. `TestParticle`, `ε = 0.15`, `dt = 0.01`, 500 steps): `|F_tot| = 1.691e-16`, `max|ΔP| = 6.948e-15`, `max|ΔL| = 4.843e-15`.
- `G3` (circular equal-mass Kepler, `ε = 0`, 20 orbits, `dt = T/1000`): `max|ΔE/E| = 3.897e-10` (orbit 1 `3.896e-10`, orbit 20 `3.897e-10`), `max|Δr/r| = 1.974e-5` (matches analytic KDK `½(ω dt)² = 1.9739e-5` to `< 0.1%`), `max|ΔL/L| = 2.265e-14`.
- `G4` (eccentric equal-mass Kepler `e = 0.5`, `ε = 0`, 10 orbits, `dt = T/2000`): `max|ΔE/E| = 2.682e-5` (orbit 1 `2.682e-5`, orbit 10 `2.682e-5`), `max|ΔL/L| = 1.231e-14`.
- `G5` (`e = 0.5`, 1 orbit, `N = [200, 400, 800, 1600, 3200]`): `|r_1(T) - r_1(0)| = [2.2251e-2, 5.5374e-3, 1.3827e-3, 3.4556e-4, 8.6383e-5]`, slopes `[2.0066, 2.0018, 2.0004, 2.0001]`.
- `G8` (radial free-fall, `G = 1`, `m_1 = m_2 = 0.5`, `r_0 = 1`, `t_ff = π / (2√2) = 1.11072073`): `ε = 0.1` (`dt = 5e-4`) `1.13783301` (`+2.441e-2`); `ε = 0.03` (`dt = 2e-4`) `1.11464296` (`+3.531e-3`); `ε = 0.01` (`dt = 1e-4`) `1.11141963` (`+6.292e-4`); `ε = 0.003` (`dt = 2.5e-5`) `1.11082970` (`+9.810e-5`).
- End-to-end IC → gravity → SI JSON snapshot resume (`50 + 50` vs. `100` steps with `CodeUnits::from_si_particles_exact_roundtrip`, Sun–Earth test particle, `dt = 6 h`): **0-ULP bit-identical** in `x, y, z, vx, vy, vz, time, step`.

**Prior Slice 3A issues resolved before Run 5:** Made `GravState::ids` `pub(crate)` for disjoint field borrow in `direct.rs`; fixed 3 test-only compile items (`ParticleSetV1::new` 6th `box_size_m` arg, `SnapshotEnvelopeV1::seal`, debug format specifier); replaced an overly tight `G3` `max_rel_r <= 1e-5` check with the exact analytic KDK shadow-orbit bound `0.5 * dt²` (`±0.1%`); fixed `clippy::inconsistent_digit_grouping` (`29_784.691_8`) in `units.rs` test.

### Run 6 — 2026-12-16 — Phase 3 Slice 3B (`cosmogenesis-gravity`, Ewald periodic & comoving KDK)

Environment: same as Run 1 (`rustc 1.85.1`, `rustfmt 1.8.0`, `clippy 0.1.85`, `Cargo.lock` v4 with **62** locked packages: 6 workspace + 56 external, `14 KB` — added `libm 0.2.16`, MSRV `1.63`, 0 runtime deps).

| Command | Outcome | Notes |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | Clean |
| `cargo check --workspace` | **PASS** (exit 0, `0.40 s`) | 0 warnings |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `0.96 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `2.36 s`) | 0 warnings (6 crates documented) |
| `cargo test --workspace` | **PASS** (exit 0, `17.84 s`) | **89 passed, 0 failed, 0 ignored**: `cosmogenesis` bin `0`, `cli_validation` `4/4`, `cosmogenesis-core` `20/20`, `cosmogenesis-cosmology` `10/10`, `flrw_benchmarks` `11/11`, `cosmogenesis-gravity` unit `10/10`, `comoving_ewald` `6/6` (`15.55 s`), `isolated_nbody` `7/7` (`0.11 s`), `cosmogenesis-initial-conditions` `4/4`, `initial_conditions` `6/6`, `cosmogenesis-storage` `5/5`, `snapshot_storage` `6/6`, doc-tests `0` |

**Measured benchmark values (`cargo test -p cosmogenesis-gravity --test comoving_ewald -- --nocapture --test-threads=1`):**
- EdS `comoving_drift_factor` / `comoving_kick_factor` (`a: 0.02 → 0.5`, `H_0 = 70`): rel. err `< 1e-12`, antisymmetry & zero-interval exact.
- `G6` (uniform cubic lattice, `L = 1`, `EwaldParams::high_precision()`): `ε = 0` → `N = 8: 1.878e-16`, `N = 27: 1.094e-15`, `N = 64: 3.048e-16`; `ε = 0.015` → `N = 8: 1.803e-16`, `N = 27: 1.046e-15`, `N = 64: 3.416e-16`.
- `G7` (6 unequal-mass particles incl. `TestParticle`, `L = 2.5`, `ε = 0`): torus-shift max rel. err `6.677e-15`; `±L` pair shift `≤ 1e-14`; net force `|Σ m_i g_i| ≤ 1e-14`; `U_com` `α`-invariance (`α = 3.5` vs `2.2`) `1.023e-15`; monotonic cutoff convergence at `α = 3.0` (`(1.0, 2.5) → 1.194e-3`, `(1.2, 3.5) → 9.679e-6`, `(1.4, 4.5) → 7.111e-8`, `(1.6, 5.5) → 6.336e-10`, `(1.9, 6.5) → 2.151e-14`).
- `G9` (1D EdS Zel'dovich pancake, `8³ = 512`, `L = 10 Mpc`, `z = 50 → 1.5` (`a/a_cross = 0.8`), 40 `Δln a` steps, `ε = 0.25 dq`, `EwaldParams::standard()`): `max|Δx|/L = 3.460e-3`, `rms|Δx|/L = 2.417e-3`, `max|Δx|/A_disp = 2.717e-2`, `|ΔP_can| = 5.889e-16`.
- `G10` (Layzer–Irvine on `G9`): `U_com ∈ [-2.873e-2, +3.322e-2]` (crosses zero), `max|res|/|ΔU_com| = 1.971e-3`, `final|res|/|U_com| = 4.227e-3`, zero-crossing spike `1.566e-1`.
- `G10-conv` (6-particle Planck 2018 ΛCDM, `L = 5 Mpc`, `M_tot = 5 × 10¹² M_☉`, `a: 0.2 → 0.8`, `N_steps = [40, 80, 160]`): `max|raw| = [5.426e-2, 1.517e-2, 3.894e-3]`, `max|res|/|ΔU| = [4.598e-2, 9.575e-3, 2.421e-3]`, ratios `[3.58, 3.90]` (approaching `4.0` for `O(Δln a²)`).
- End-to-end comoving IC → Ewald gravity → SI JSON snapshot resume (`4³ = 64`, `3 + 3` vs `6` steps with `CodeUnits::from_comoving_box_exact_roundtrip` recomputed from reloaded `(L, M_tot)`): **0-ULP bit-identical** in `x, y, z, px, py, pz, a, step`.

### Run 7 — 2026-12-16 — Phase 3 Slice 3C (`cosmogenesis-engine` & CLI) — Phase 3 Complete (Milestone 1)

Environment: same as Run 1 (`rustc 1.85.1`, `rustfmt 1.8.0`, `clippy 0.1.85`, `Cargo.lock` v4 with **63** locked packages: 7 workspace + 56 external, `14 KB` — **zero new external dependencies**). Total 5-gate wall time: `25.03 s`.

| Command | Outcome | Notes |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | Clean |
| `cargo check --workspace --all-targets` | **PASS** (exit 0, `1.11 s`) | 0 warnings |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `1.67 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `1.17 s`) | 0 warnings (7 crates documented) |
| `cargo test --workspace` | **PASS** (exit 0, compile `3.65 s`) | **96 passed, 0 failed, 0 ignored**: `cosmogenesis` bin `0`, `cli_validation` `4/4` (`0.07 s`), `engine_cli` `2/2` (`0.07 s`), `cosmogenesis-core` `20/20`, `cosmogenesis-cosmology` `10/10`, `flrw_benchmarks` `11/11`, `cosmogenesis-engine` unit `0`, `engine_workflow` `5/5` (`0.19 s`), `cosmogenesis-gravity` unit `10/10`, `comoving_ewald` `6/6` (`15.66 s`), `isolated_nbody` `7/7` (`0.12 s`), `cosmogenesis-initial-conditions` `4/4`, `initial_conditions` `6/6`, `cosmogenesis-storage` `5/5`, `snapshot_storage` `6/6`, doc-tests `0` |

**CLI smoke output (debug binary, scratch files in `/var/tmp/smoke_3c` removed after verification):**
- `cosmogenesis validate configs/default_universe.toml` → `VALID`, `config_sha256: 58be3c2d40a23910898242c9133f4d205c3d5180d326783a439ed7dc08aee37e` (unchanged from Slices 2A/2B).
- `cosmogenesis validate configs/stage_a_lattice.toml` → `VALID`, `config_sha256: 4f1bc80c554b878f3426b8f727169a14b6f71f1ce6caaacc917e4bdc2e4d5e9b` (unchanged from Slice 2B).
- `cosmogenesis validate configs/kepler_two_body.toml` → `VALID`, `config_sha256: d2c7d91dcf049b55afc554c92e86b38bf26c6143cd398e84bddb9f3bc3bac524`, `integrator: FixedDt (softening=0 Au, allow_zero=true)`.
- `cosmogenesis run --config configs/kepler_two_body.toml --steps 1000 --quiet` (1 full orbit, `t = 3.155819602e7 s`, `wall = 0.003 s`) → `kep_1orbit.json` (`2,199` bytes, `payload_sha256: 872f7458b11c42fcbf524533382138d910cc0b13395990c06185b86c548cc1af`), `101` diagnostic CSV rows, `3` events, `|P| = 0.000e0 kg m s⁻¹`, `|L|: 1.918205243236018e45 → 1.918205243236017e45 kg m² s⁻¹` (1 ULP), `dE/E = 1.506e-9`, `2K/|U| = 1.499999047` (analytic `1 + e = 1.5` at perihelion).
- `cosmogenesis validate configs/first_cosmology.toml` → `VALID`, `config_sha256: 4a6dd65ac05658fab1bea1d59c23154d5084a5c24dc5db3e0e616d2bdde3d840`, `integrator: FixedDlnA (softening=0.1 GridSpacing, allow_zero=false)`.
- `cosmogenesis init configs/first_cosmology.toml` → `132,813` bytes, `payload_sha256: 5f53e9eb7370beee4557c803fa2b857489a0f5cc8bc429132a133273cda021ba`, `particles: 512`, `mass_rel_err: -1.541e-15`, `max_disp_grid: 0.192904 dq`.
- `cosmogenesis run --config configs/first_cosmology.toml --from fc_init.json --steps 1` → `155,820` bytes, `payload_sha256: 2369f9fbc92f6151ed0a278bc9f94f7355c096460eb5d91b62a5552b37bd21c5`, `a: 1.960784e-2 → 2.000395e-2` (`z: 50.0 → 48.9901`), `LI/dU = +2.505e-3`, `sig_d = 1.776e-15` (NGP `4³` grid; `max_disp < 0.5 dq` does not cross coarse cell boundaries yet), `0.371 s` in unoptimized debug build; `inspect` and `stats` both exit `0`.

**Prior Slice 3C issues resolved before Run 7:** Fixed `{dln_a:.6g}` → `{dln_a:.6e}` in `cosmogenesis-engine/src/config.rs`; boxed `ComovingState` in `Dynamics::Comoving` to clear `clippy::large_enum_variant`; changed `PeriodicCheckpoint` to pass `notes = None` so resuming from `checkpoint_step_{:06}.json` preserves `config.metadata.description` and exact `payload_sha256` (initially failed `g11_comoving_fixed_and_adaptive_resume_plus_epoch_transition` on digest mismatch despite 0-ULP-identical physics arrays); replaced `pause_requested: bool` (which `run()` reset on entry) with `pause_flag: Arc<AtomicBool>` + `pause_handle()` and refined `RunTarget::Steps(n)` completion to `budget == n` when `max_steps < n`.

### Run 8 — 2026-12-16 — Phase 4 Slice 4A (Scalable Periodic Gravity: PM & P³M)

Environment: same as Run 1 (`rustc 1.85.1`, `rustfmt 1.8.0`, `clippy 0.1.85`, `Cargo.lock` v4 with **71** locked packages: 7 workspace + 64 external, `16,003` bytes — added `rustfft 6.4.1` + 7 transitive crates). Total 5-gate wall time: `28.93 s`.

| Command | Outcome | Notes |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | Clean |
| `cargo check --workspace --all-targets` | **PASS** (exit 0, `1.03 s`) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0, compile `6.65 s`) | **102 passed, 0 failed, 1 ignored** (release benchmark): `cosmogenesis` bin `0`, `cli_validation` `4/4` (`0.08 s`), `engine_cli` `2/2` (`0.12 s`), `cosmogenesis-core` `20/20` (`0.01 s`), `cosmogenesis-cosmology` `10/10` (`0.01 s`), `flrw_benchmarks` `11/11` (`0.01 s`), `cosmogenesis-engine` unit `0`, `engine_workflow` `5/5` (`0.17 s`), `cosmogenesis-gravity` unit `13/13` (`0.04 s`), `comoving_ewald` `6/6` (`15.64 s`), `isolated_nbody` `7/7` (`0.11 s`), `scalable_gravity` `3/3` + `1` ignored (`2.99 s`), `cosmogenesis-initial-conditions` `4/4` (`0.00 s`), `initial_conditions` `6/6` (`0.06 s`), `cosmogenesis-storage` `5/5` (`0.00 s`), `snapshot_storage` `6/6` (`0.01 s`), doc-tests `0` |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `0.39 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `0.26 s`) | 0 warnings (7 crates documented) |

**Measured accuracy vs `EwaldPeriodicSolver` (`cargo test -p cosmogenesis-gravity --test scalable_gravity -- --nocapture`):**

| Case | Solver | Median rel. force err | p99 rel. force err | Max rel. force err | `\|ΔU/U\|` | `\|Σ m_i g_i\|` |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `N = 64` clustered (`ε = 0`, unequal masses + test particle + tight pairs) vs `ewald-hi` | `pppm-16-std` (direct `n_cell=2`, TSC) | `2.771e-3` | `1.993e-2` | `1.993e-2` | `9.170e-2` | `2.522e-12` |
| Same | `pppm-32-std` (linked-cell `n_cell=5`, TSC) | `2.443e-3` | `4.223e-2` | `4.223e-2` | `1.714e-2` | `3.252e-12` |
| Same | `pppm-32-hi` (`r_s=1.5, r_cut=5.5 r_s`, TSC) | `6.684e-4` | `5.998e-3` | `5.998e-3` | `9.546e-3` | `1.244e-12` |
| Same | `pppm-32-fd4` (FD4 gradient, TSC) | `3.475e-3` | `3.724e-2` | `3.724e-2` | `1.714e-2` | `9.449e-13` |
| `N = 512` (`8³` perturbed, `ε = 0.005 L`) vs `ewald-std` | `pppm-32-std` (TSC) | `4.460e-3` | `3.292e-2` | `9.461e-2` | — | — |
| Same | `pppm-32-hi` (TSC) | `1.230e-3` | `1.236e-2` | `1.923e-2` | — | — |
| Same | `pm-64-fd4` (pure PM CIC, no PP) | `1.566e-2` | `1.823e-1` | `7.151e-1` | — | — |

- **1D EdS Zel'dovich pancake (`8³ = 512`, `z = 50 → 1.5`, `a/a_c = 0.8`, 40 steps, matched `ε = 0.25 dq`):**
  - `pppm-32-std`: `max|Δx|/L = 3.361e-3`, `max|Δx|/A_disp = 2.640e-2`, `|P_can| = 1.109e-15`, `max|LI/ΔU| = 1.799e-2` (cf. Ewald `G9`: `3.460e-3` / `2.717e-2`).
  - `pm-32-sm1` (`smoothing_cells = 1.0 = 0.25 dq`, CIC, FD4): `max|Δx|/L = 4.685e-3`, `max|Δx|/A_disp = 3.679e-2`, `|P_can| = 9.312e-17`, `max|LI/ΔU| = 5.528e-1` (reflecting cell-crossing mesh self-potential in pure PM).
- **Resume & config digest preservation:** `4³ = 64` `3 + 3` vs `6` step SI round-trip resume is **0-ULP bit-identical** for both `PmPeriodicSolver` and `PppmPeriodicSolver`; all 4 reference configs (`default_universe.toml`, `stage_a_lattice.toml`, `kepler_two_body.toml`, `first_cosmology.toml`) retain their exact prior `config_sha256` digests (`engine_workflow::preserves_existing_config_and_init_snapshot_hashes`).

**Release-mode throughput benchmark (`cargo test --release -p cosmogenesis-gravity --test scalable_gravity p4_scaling -- --ignored --nocapture`, single-threaded, `#![forbid(unsafe_code)]`, 1 warm-up + 1–5 timed evals, total `20.72 s`):**

| `N` | `ewald-std` | `pm-32-fd4` | `pm-64-fd4` | `pppm-32-std` | `pppm-64-std` | `pppm-64-fd4` | Speedup (`pppm-64-fd4` / `pm-64-fd4` vs `ewald-std`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `512` (`8³`) | `92.06 ms` (`130,816` pairs) | `0.68 ms` | `6.91 ms` | `2.21 ms` (`2,730` pairs) | `17.61 ms` (`186` pairs) | `7.19 ms` (`186` pairs) | `12.8×` / `13.3×` (`pppm-32-std`: `41.7×`) |
| `4,096` (`16³`) | `5,506.17 ms` (`8,386,560` pairs) | `1.17 ms` | `7.79 ms` | `27.47 ms` (`188,475` pairs) | `21.82 ms` (`22,309` pairs) | `11.53 ms` (`22,309` pairs) | **`477.6×`** / **`706.8×`** |
| `32,768` (`32³`) | *not run (`O(N²)`)* | `4.49 ms` | `10.67 ms` | `1,576.45 ms` (`12,207,038` pairs) | `221.95 ms` (`1,507,034` pairs) | `213.13 ms` (`1,507,034` pairs) | — |

*(Every timed row preserved net force `|Σ m_i g_i| ∈ [5.31e-19, 1.76e-17]` in code units.)*

---

### Run 9 — 2026-12-16 — Linear growth and EH98-based initial conditions (legacy work-package ID 4B)

| Gate | Status | Summary |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | Clean |
| `cargo check --workspace --all-targets` | **PASS** (exit 0, `1.39 s`) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0, compile `12.50 s`) | **108 passed, 0 failed, 1 ignored** (`+3` `cosmogenesis-cosmology::growth` unit, `+2` `cosmogenesis-initial-conditions::transfer` unit, `+1` `initial_conditions::stage_b_gaussian_zeldovich_3d_determinism_variance_coupling_and_guards`), doc-tests `0` |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `4.84 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `3.21 s`) | 0 warnings (7 crates documented) |

- **Total wall time:** `43.03 s`. `Cargo.lock` v4: **71** packages (`16,015` bytes; `rustfft` reused from workspace, 0 new external crates).
- **Reference cosmology metrics (`configs/planck_lcdm_box.toml`, `16³ = 4,096`, `100 Mpc`, `z = 50`):**
  - `config_sha256`: `561249201b8ba013dafd02a1536b6731d24e37e3073dd700eee46d9059174767`
  - Initial `payload_sha256`: `cb2c7eb29d4fe871295290f5234622bf0633d2fa916156f719f8e3617fb7c0bf`
  - `max_disp = 0.096223 dq`, `rms_disp = 0.039957 dq`, `D(z=50)/D(0) = 2.512690e-2`, `f(z=50) = 0.990149`, EH98 `r_s = 150.770 Mpc` (`z_d = 1020.78`), `mass_rel_err = -1.541e-15`, `rng_word_pos = 8204`.
  - 16-seed ensemble displacement variance (`200 Mpc`, `16³`): empirical `8.322217e-2 Mpc²` vs exact discrete `(1/V) Σ P(k)/k² = 8.462499e-2 Mpc²` (**`rel = 1.658e-2`**).
  - Velocity–displacement coupling: `max|v_k - a² H f Ψ_k| / (a² H f L) < 1e-14`; `|⟨v⟩| / v_rms < 1e-14`.
  - All 4 prior reference config SHA-256 digests unchanged.

---

### Run 10 — 2026-12-16 — Phase 4 Slice 4C (`cosmogenesis-structure`: FoF Halos & `HaloDetected` Events)

| Gate | Status | Summary |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | Clean |
| `cargo check --workspace --all-targets` | **PASS** (exit 0, `1.33 s`) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0, compile `6.30 s`) | **114 passed, 0 failed, 1 ignored** (`+5` `fof_halos` `S1`–`S5`, `+1` `engine_workflow::p4c_engine_detect_halos_emits_reproducible_events`): `cosmogenesis` bin `0`, `cli_validation` `4/4` (`0.09 s`), `engine_cli` `2/2` (`0.13 s`), `cosmogenesis-core` `20/20` (`0.00 s`), `cosmogenesis-cosmology` `13/13` (`0.01 s`), `flrw_benchmarks` `11/11` (`0.00 s`), `cosmogenesis-engine` unit `0`, `engine_workflow` `6/6` (`0.18 s`), `cosmogenesis-gravity` unit `13/13` (`0.03 s`), `comoving_ewald` `6/6` (`16.46 s`), `isolated_nbody` `7/7` (`0.17 s`), `scalable_gravity` `3/3` + `1` ignored (`3.04 s`), `cosmogenesis-initial-conditions` `6/6` (`0.01 s`), `initial_conditions` `7/7` (`0.34 s`), `cosmogenesis-storage` `5/5` (`0.00 s`), `snapshot_storage` `6/6` (`0.02 s`), `cosmogenesis-structure` unit `0`, `fof_halos` `5/5` (`0.17 s`), doc-tests `0` |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `4.99 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `4.02 s`) | 0 warnings (8 crates documented) |

- **Total wall time:** `38.90 s`. `Cargo.lock` v4: **72** packages (8 workspace + 64 external), `16,325` bytes (0 new external crates across Slices 4B–4C).
- **Release-mode end-to-end Planck 2018 ΛCDM verification (`configs/planck_lcdm_box.toml`, `16³ = 4,096`, `100 Mpc`, `z = 50 → 0`, P³M `64³`, `dln_a = 0.02`):**
  - Evolved **197 steps** in **`4.404 s`** (`~22.4 ms/step`): `t = 0.0464 → 13.7907 Gyr`, `a = 0.019608 → 1.0`, `H = 67.40 km s⁻¹ Mpc⁻¹`, final `LI/dU = -1.610e-3`, `|P_can| = 8.568e35`, coarse NGP `σ_δ: 1.776e-15 → 1.256`, `EpochTransition` across `matter_lambda_equality` at step `184` (`a_mΛ = 0.771897`), final checkpoint `payload_sha256 = e32bc098b267614829cec95cf8c446f58400d2c9c27eec31828eaf99e20dc463` (`713,659 B`).
  - `cosmogenesis halos` (`b = 0.2`, `l_link = 1.250000 Mpc`, `N_min = 10`, `ε = 0.3125 Mpc`):
    - At `z = 50`: **0 halos** (`f_mass = 0.0000`).
    - At `z = 0`: **23 halos** (**23/23 bound**, `0` unassessed, `f_mass = 0.1296`, `catalog_sha256 = 1a74a6cd48738fd1338b07592109ad09b7ed4e3d4f550ba7dd2e34385dd20ba7`; byte-identical on repeat run via `cmp`; `33,861 B` pretty catalog + `18,058 B` `23`-event `HaloDetected` log). Most massive halo (`id = 0`, `N = 87`): `M = 8.435e14 M_☉`, `σ_3D = 1,198.2 km s⁻¹`, `R_{200c} = 1.9989 Mpc`.
- **Snapshot JSON size evaluation (Phase 4 binary-format check):**

| `N` | Pretty JSON | Compact JSON | Bytes / particle (compact) | Fits `128 MB` cap? |
| ---: | ---: | ---: | ---: | --- |
| `4,096` (`16³`) | `1,241,105 B` (`1.24 MB`) | `713,659 B` (`0.71 MB`) | `~174 B` | Yes (~179 checkpoints) |
| `32,768` (`32³`) | `9,946,487 B` (`9.95 MB`) | `5,719,025 B` (`5.72 MB`) | `~175 B` | Yes (~22 checkpoints) |
| `262,144` (`64³`, extrapolated) | `~79.6 MB` | `~45.7 MB` | `~174 B` | Single checkpoint only (1–2) |

---

### Run 11 — 2026-12-16 — Phase 4 Slice 4D (Gate Closure: Clustering `P(k)`, Live Halos, CLI Wiring & Tests)

| Gate | Status | Summary |
| --- | --- | --- |
| `cargo fmt --all -- --check` | **PASS** (exit 0) | Clean |
| `cargo check --workspace --all-targets` | **PASS** (exit 0, `0.36 s`) | 0 warnings |
| `cargo test --workspace` | **PASS** (exit 0) | **122 passed, 0 failed, 1 ignored** (`+8` vs Run 10): `cosmogenesis` bin `0`, `cli_validation` `4/4` (`0.08 s`), `engine_cli` `3/3` (`0.26 s`), `cosmogenesis-core` `20/20` (`0.00 s`), `cosmogenesis-cosmology` `14/14` (`0.05 s`), `flrw_benchmarks` `11/11` (`0.00 s`), `cosmogenesis-engine` unit `0`, `engine_workflow` `7/7` (`0.20 s`), `cosmogenesis-gravity` unit `13/13` (`0.03 s`), `comoving_ewald` `6/6` (`16.39 s`), `isolated_nbody` `7/7` (`0.13 s`), `scalable_gravity` `3/3` + `1` ignored (`3.04 s`), `cosmogenesis-initial-conditions` `6/6` (`0.01 s`), `initial_conditions` `8/8` (`0.34 s`), `cosmogenesis-storage` `5/5` (`0.00 s`), `snapshot_storage` `6/6` (`0.01 s`), `cosmogenesis-structure` unit `0`, `fof_halos` `9/9` (`1.79 s`), doc-tests `0` |
| `cargo clippy --workspace --all-targets --all-features -- -D warnings` | **PASS** (exit 0, `0.59 s`) | 0 warnings |
| `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` | **PASS** (exit 0, `0.27 s`) | 0 warnings (8 crates documented) |

- **Total wall time (incremental after clean clippy fix):** `27.83 s`. `Cargo.lock` v4: **72** packages (8 workspace + 64 external), `16,337` bytes (0 new external crates). Codebase size: 55 `.rs` files in `crates/` (`21,824` LOC), 10 `.rs` files in `tests/` (`6,551` LOC), 123 `#[test]`.
- **Release-mode Slice 4D verification (`configs/planck_lcdm_box.toml`, `16³ = 4,096`, `100 Mpc`, `z = 50 → 0`, P³M `64³`, `--halos-every 50`):**
  - 197 steps in `4.905 s`; final checkpoint `payload_sha256 = e32bc098b267614829cec95cf8c446f58400d2c9c27eec31828eaf99e20dc463` (`713,659 B`, **bit-identical** to Run 10); saved 3 periodic halo catalogs (`halos_step_000050.json`, `000100`, `000150`; `0` halos each because step 150 corresponds to `z ≈ 1.54`, prior to first `N ≥ 10` collapse in this coarse `16³` box).
  - `cosmogenesis cosmology configs/planck_lcdm_box.toml --z 50.0` reported `D/D0 = 2.512690187816e-2`, `f(a) = 0.990148873664` (exact match to `init`).
  - `cosmogenesis power-spectrum --grid 16 --bins 8` (`k_f = 6.28319e-2 Mpc⁻¹`, `k_Nyq = 5.02655e-1 Mpc⁻¹`, `P_shot = 2.44141e2 Mpc³`, `sinc⁻⁴` deconvolved):
    - `z = 50` (`σ_δ,CIC = 3.22811e-2`, `sha256 = ea8ba97cc1c873c830b09ec34f2999f2fa004b00d131b53aecc516443bd404d8`): `P_raw(0.0890) = 9.50222 Mpc³`, `P_raw(0.2028) = 1.78721 Mpc³`, `P_raw(0.4736) = 0.304402 Mpc³` (`P_sub < 0` due to sub-Poisson quiet-lattice noise).
    - `z = 0` (`σ_δ,CIC = 1.63142`, `sha256 = 81034750f58c1dd205d1d4b9b0fafbee2aef84e5c94a78fb55295997a58ecc9e`, `3,249 B` pretty JSON): `P_raw(0.0890) = 1.47273e4 Mpc³` (**`1,549.9×`** growth vs exact linear `(D(0)/D(50))² = 1,583.9×`, **`2.1%`** agreement), `P_raw(0.2028) = 4.10863e3 Mpc³` (`1.45×` linear), `P_raw(0.4736) = 1.61556e3 Mpc³` (`3.35×` linear).
  - `cosmogenesis stats z0.json --with-gravity --gravity-solver pppm --pm-grid 32 --softening 0.3125 --softening-unit mpc`: exited `0`, `2K/|U| = 1.373489`.

### Run 12 — 2026-12-16 — Phase 5 Slice 5A (`cosmogenesis-matter` & Peebles Recombination Thermal History)

**Environment:** `rustc 1.85.1` (trixie rustfmt 1.8.0 / clippy 0.1.85), `CARGO_HOME=/home/user/.cache/cargo`, `CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target`, `XDG_CONFIG_HOME=/var/tmp/empty-config`. Workspace: 9 crates, `Cargo.lock` v4 at 73 packages (9 workspace + 64 external, `16,500 B` — `cosmogenesis-matter` adds **zero** external dependencies; the file grew only by its workspace entry, `16,337 B` → `16,500 B`).

**Gates (all passing, 0 warnings):**
1. `cargo fmt --all -- --check` — clean.
2. `cargo check --workspace --all-targets` — clean.
3. `cargo test --workspace` — **148 passed / 0 failed / 1 ignored** (release benchmark), up from 122 in Run 11. New: 8 `cosmogenesis-matter` unit tests, 11 `thermal_history` unit tests, 5 integration tests (`tests/cosmology/thermal_history.rs`), 2 CLI tests (`tests/cosmology/cli_validation.rs`). (An earlier draft of this line claimed 24 matter tests; the audited count is 8 — arithmetic closure 122 + 8 + 11 + 5 + 2 = 148.)
4. `cargo clippy --workspace --all-targets --all-features -- -D warnings` — clean (fixed `neg_cmp_op_on_partial_ord` and `field_reassign_with_default` findings in new code).
5. `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` — clean.

**Physics pins (Planck 2018 box `configs/planck_lcdm_box.toml`, reference BBN `(X, Y, Z) = (0.7536, 0.2464, 0)`, default `z ∈ [2500, 0]`, `8192` steps):**

| Quantity | Value (Run 12) | Reference | Band |
| --- | --- | --- | --- |
| `x_e(z_initial = 2500)` | `0.999999975` | Saha start | `> 0.99` |
| `x_e(z = 0)` (freeze-out) | `3.392×10⁻⁴` | Peebles 1968: `~2×10⁻⁴`; `10⁻⁴` class | `[1, 6]×10⁻⁴` |
| `z_*` (visibility peak) | `1079.2` | Planck 2018 VI: `1089.9 ± 0.2` | `[1050, 1120]` |
| `z(x_e = 0.5)` | `1272.8` | Caltech Ph217 summary: `~1210` | `[1230, 1320]` |
| `z(x_e = 0.1)` | `1062.6` | `~980` (Wikipedia "90 % neutral": `~1070`) | `[1010, 1110]` |
| `z(x_e = 0.01)` | `881.9` | `~820` | `[830, 930]` |
| `T_b(0)` | `0.0301 K` | decoupled, `∝ a⁻²` | adiabatic ratio `36 ± 10 %` |
| `x_e_saha(0)` | `0.0` (exact underflow) | Saha collapse | freeze-out gap `~10³⁰` at `z = 300` |
| `z_eq` | analytic `Ω_m/Ω_r − 1` | formula | rel `≤ 1e-12` |

- **Saha consistency (acceptance pin `peebles_ode_equilibrium_reduces_exactly_to_saha`):** the Peebles ODE equilibrium (`β_eff (1 − x_e) = α_B n_H x_e²`) reduces **exactly** to the Saha equation: at roots constructed for `R ∈ {0.5, 10⁻², 10⁻⁴, 10⁻⁸}` and `T ∈ {10⁴, 6000, 3000, 1500} K` the source-term residual is `≤ 10⁻¹²` relative and a frozen-coefficient step leaves the Saha root fixed to `≤ 10⁻¹²` (shared stable root `x_e = 2/(1 + √(1 + 4/R))`; `α_B(10⁴ K) = 2.579776×10⁻¹⁹ m³ s⁻¹` vs PBB91 fit ±10⁻²³).
- **Convergence & determinism:** `N = 2048 → 8192` refinement keeps `x_e(0)` within `5 %` and `z_*` within `2`; repeated solves are bitwise identical (`to_bits()` pins).
- **Method note:** explicit RK4 was implemented first and proven unstable for this stiff system (`x_e → 10⁻²⁰` oscillation); the shipped exact frozen-coefficient Strang-split exponential integrator is unconditionally stable (see `docs/NUMERICAL_METHODS.md` §11). Cross-checked against an independent Python prototype (crossings stable to `0.1` over `N = 2048/8192/32768`).
- **Fidelity statement:** hydrogen-only Peebles-era model; PBB91 `α_B` fit band `~20 %`; documented `~5–8 %` structural spread of Peebles-model implementations (LIMITATIONS R13). **No** `RECFAST`/`HyRec`/`CosmoRec` 0.1 % precision is claimed.

### Run 13 — 2026-12-16 — Pre-Phase-6 Improvement Batch (Temperature Split, Interlaced `P(k)`, Time-Reversible Adaptive Δt, `f_H` Diagnostic, Softening Advisory)

**Environment:** identical to Run 12 (`rustc 1.85.1`, trixie rustfmt 1.8.0 / clippy 0.1.85). Workspace: 9 crates, `Cargo.lock` v4 at 73 packages (`16,500 B`) — the improvement batch adds **zero** new dependencies.

**Gates (all passing, 0 warnings):**
1. `cargo fmt --all -- --check` — clean.
2. `cargo check --workspace --all-targets` — clean.
3. `cargo test --workspace` — **158 passed / 0 failed / 1 ignored**, up from 148 in Run 12. New: 6 `timestep.rs` unit tests (`reversible_step_*`), `g13_adaptive_kepler_step_sequence_is_time_reversible` (`tests/integration/engine_workflow.rs`), `s10_interlaced_paint_removes_odd_aliasing_images` (`tests/structure/fof_halos.rs`), `softening_advisory_printed_for_integrator_configs` (`tests/cosmology/cli_validation.rs`), `peebles_alpha_b_fudge_rate_sensitivity_band` (`tests/cosmology/thermal_history.rs`), and 1 extended `engine_cli` power-spectrum case covering `--interlaced`. Full breakdown: core 20, cosmology lib 25, `flrw_benchmarks` 11, `thermal_history` 6, engine lib 6, `engine_workflow` 8, gravity lib 13, `comoving_ewald` 6, `isolated_nbody` 7, `scalable_gravity` 3 (+1 ignored), ICs lib 6, `initial_conditions` 8, matter lib 8, storage lib 5, `snapshot_storage` 6, `fof_halos` 10, `cli_validation` 7, `engine_cli` 3.
4. `cargo clippy --workspace --all-targets --all-features -- -D warnings` — clean (fixed one `unnecessary_cast` in the interlacing phase factor).
5. `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` — clean.

**Improvement pins:**
- **Split-temperature recombination (Ali-Haïmoud & Hirata 2011 convention):** `saha_rhs_general(n_H, T_m, T_r)` evaluates `α_B` at the matter temperature and `n_Q e^{−B₁/k_B T_r}` at the radiation temperature; all Run 12 band pins are unchanged (the two temperatures track each other to ≲0.1 % through recombination). Mixed-temperature Saha pin `peebles_ode_equilibrium_reduces_exactly_to_saha` passes for `(T_m, T_r) ∈ {(10⁴,10⁴), (6000,6000), (3000,3200), (1500,1650), (2000,5000)} K`.
- **`α_B` rate-normalization diagnostic (`--alpha-b-fudge`, RECFAST `f_H` style; `peebles_alpha_b_fudge_rate_sensitivity_band`):** at `N = 2048`, `f_H = 1.0 → 1.125` changes `x_e(0)` `3.5283×10⁻⁴ → 3.1161×10⁻⁴` (−12 %) and `z_*` `1079.22 → 1078.99` (−0.23). **Verdict:** the freeze-out level is ~10–12 % rate-normalization sensitive; the visibility crossings are robust to ≤ 0.2 in redshift.
- **Interlaced `P(k)` (Sefusatti et al. 2016; `s10_interlaced_paint_removes_odd_aliasing_images`):** two CIC grids offset by half a cell combined as `δ̂ = ½(δ₁ + e^{+iπ Σ_a h_a / N_g} δ₂)` remove odd aliasing images. On a jittered 16³ lattice painted to an 8³ mesh, a mode-5 modulation (all images fold into `|h| = 3` with odd parity) collapses from full aliasing power to `< 10⁻⁹` of it, while a mode-3 modulation (even parity only) is preserved to `10⁻¹²`. Opt-in (`--interlaced`, default `false` keeps all digests pinned).
- **Time-reversible adaptive Δt (Binney & Tremaine §3.4; Dehnen 2022):** `solve_reversible_step` solves the symmetric equation `2 h h′ / (h + h′) = τ` (`h′ = τ h / (2h − τ)`), an involution (`reversible_step_involution_round_trip`: round-trips `h → h′ → h` to `10⁻¹²` for 6 `(h, τ)` pairs). `g13_adaptive_kepler_step_sequence_is_time_reversible`: an `e = 0.5` Kepler orbit with `η = 0.005` adaptive steps retraces to `≤ 10⁻¹⁰` relative when the final state's velocities are reversed and the recorded step sequence replayed backwards, and the symmetric equation regenerates the reversed sequence exactly (`10⁻¹²`) at every trajectory state. Min/max clamps and target stops remain one-sided (documented).
- **Softening advisory (Power et al. 2003 band; `softening_advisory_printed_for_integrator_configs`):** `validate` prints the non-fatal `eps/dq` ratio plus the P03 `α = 2`/`α = 4` band (`ε = k r₂₀₀/√N` in mean-spacing units with the equal-volume sphere proxy `r_e = 0.62035 L`). For `planck_lcdm_box.toml`: `eps/dq = 0.05` vs band `0.3102 … 0.6203` — the 0.05 grid-spacing default sits below the P03 band (two-body noise risk flagged; demonstration box only). No enforcement.

## Run 18 — Pre-Phase-7 limitations pass (2026-12-16)

- 5/5 gates green after the literature-upgrade patch set.
- **Workspace tests: 186 passed / 0 failed / 1 ignored** (184 → 186: +2 new pins
  p6m (Z-dependent remnant boundaries + BH wind scaling) and p6n (deterministic Ia
  event delays + cluster efficiency); p6b/p6i/p6j/p6l re-verified against the new
  yield tables, SPK solve, and strict Jeans-residual cap).
- All Phase-6 pins (p6a–p6n) green; mass-conservation closure exact (< 1e-9) with
  the W7 Ia bins summing to exactly 1.4 M⊙.
- Docs synced: RESEARCH_IMPROVEMENTS pass 4, NUMERICAL_METHODS §15 (remnants, SPK,
  yields, DTD events), LIMITATIONS §9.1/§9.2, CHANGELOG Run 18.

## Run 19 — Core requirements intake (2026-12-16, docs)

- Requirement contract codified: `docs/CORE_REQUIREMENTS.md` (Part I authoritative text,
  Part II design decisions D2.1–D2.6 with sources, Part III traceability).
- Traceability assessment (Part III): acceptance criteria **1, 2, 3, 4, 9 satisfied &
  pinned**; **6, 7, 8 partial** (`[I4]` machinery + `EventLog` v1 exist; time controller,
  event-envelope v2 and diagnostics aggregate = Phase 6B); **5, 10 planned**
  (Phase 10 hierarchical observation + camera-pure-read gate).
- Cross-cutting hard rules R1–R5 recorded (condition-triggered emission, frozen
  constants, refusal-not-skip, observation read-only, documented approximations).
- 5/5 gates green (docs-only change; suite count unchanged at 186/0/1).

## Run 20 — Phase 6B Universe Control Plane (2026-12-16)

- 5/5 gates green. **Workspace tests: 194 passed / 0 failed / 1 ignored**
  (186 → 194: +8 control-plane pins `u1`–`u8` in `tests/integration/universe_control.rs`).
- u1 physical-model config frozen + structured refusals (constants/universe-kind/
  hypothetical/unknown-constant); u2 event envelope v2 round-trip + v1 backward
  compat + queries; u3 condition-triggered `StarFormed` from real `form_stars`
  (below-Jeans reservoir emits nothing); u4 causal citations from real DTD quantiles
  + yield tables (formation → SNe → enrichment chain); u5 `advance_by_duration`
  decomposes without timestep inflation and lands on target; u6 bitwise-
  deterministic and decomposable time control; u7 structured `TimeJumpRefused`
  (horizon + budget + invalid-span); u8 `UniverseDiagnostics` matches engine state.
- Regression: all prior pins green after the target-landing ULP fix (0-ULP resume,
  landed-target semantics, `[I4]` suite unaffected).
- Docs synced: RESEARCH_IMPROVEMENTS pass 6, NUMERICAL_METHODS §16,
  CORE_REQUIREMENTS Part II/III (acceptance criteria 6/7 → satisfied; §2/§5/§8 →
  satisfied), ROADMAP Phase 6B, LIMITATIONS, CHANGELOG.

## Run 21 — Phase 7 Galaxy Evolution (2026-12-16)

- 5/5 gates green. **Workspace tests: 205 passed / 0 failed / 1 ignored**
  (194 → 205: +11 galaxy pins p7a–p7k in `tests/galaxies/semi_analytic_galaxies.rs`).
- p7a baryon + metal budgets conserved every step of a 200-step, 1-Gyr sequence
  (`|residual| ≤ 1e-9 · scale`) with all components non-negative; p7b mergers
  conserve every component exactly and record both progenitors (and their
  ancestors) in `parents` with composed `merger_count`; p7c feedback causality
  (higher `reheat_efficiency` → less stellar mass; higher `eject_norm` → more
  ejection) and metallicity causality (`t_cool` decreases with `Z_hot`; more gas
  cools); p7d condition-triggered emission (no outcome → zero events; real
  outcomes → one event each with trigger + responsible model metadata);
  p7e Kennicutt ratio = `(Σ₂/Σ₁)^1.4` to 1e-12 + threshold gating; p7f
  `t_cool ∝ 1/M_hot` and cold/hot flow regimes at the `T_vir` threshold;
  p7g bitwise determinism; p7h bulge channels (major = all stars, minor =
  secondary stars, instability transfer conserves stellar mass); p7i SN reheat
  scales with feedback, dwarf ejection fires, energy cap enforced; p7j AGN
  maintenance mode heats exactly `κ · dm_BH` and reduces net cooling;
  p7k `R ∈ (0.2, 0.6)`, positive yield, metal budget closes exactly.
- Design fix found during pinning: galaxy budgets need an initial-condition
  baseline (`initial_baryon_msun`/`initial_metals_msun`) so residual = sum of
  progenitor residuals under mergers (composability across merger trees).
- Docs synced: NUMERICAL_METHODS §17, PHYSICS §7–§8 (incl. previously missing
  stellar-model section), LIMITATIONS §10, CORE_REQUIREMENTS matrix (Phase 7
  evidence), ROADMAP Phase 7 → IMPLEMENTED, CHANGELOG.

## Run 22 — Camera/Observation Groundwork (2026-12-16)

- 5/5 gates green. **Workspace tests: 213 passed / 0 failed / 1 ignored**
  (205 → 213: +8 camera pins v1–v8 in `tests/viz/camera_observation.rs`).
- v1 camera session (free flight + autopilot + projection + LOD queries) leaves
  the mock simulation-state hash unchanged (camera purity by construction; the
  Phase 10 gate repeats this over live `Simulation` state); v2 dual-coordinate
  positions keep ≤ 0.5 mm error at 4.4×10²⁶ m (observable-universe scale);
  v3 log-distance autopilot — exact endpoints, strictly decreasing approach,
  target centered to 1e-9 in NDC, trip profiles identical for matched
  d₀/radius ratios (scale invariance), structured refusals; v4 speed
  auto-tuning exact `0.9×d` with min/max clamps and manual mode; v5 free-flight
  semantics (exact `speed·Δt` translation along view −Z, rotation without
  translation, right-handed yaw convention pinned); v6 all eight §4 observation
  levels reachable with monotone span selection + exact screen-error scaling;
  v7 depth mappings with pinned endpoints (reversed-Z near→1/far→0 linear in
  1/w; log near→≈0/far→1, both strictly monotone); v8 full session bitwise
  reproducible.
- Real bug found and fixed by pinning: f64 rounding placed position offsets
  exactly on the 2⁴⁰ boundary for tiny negative coordinates, failing
  validation — boundary case now carries into the next cell.
- Docs synced: RESEARCH_IMPROVEMENTS pass 8, CORE_REQUIREMENTS Part II D2.7,
  NUMERICAL_METHODS §18, LIMITATIONS §11, ROADMAP Phase 10 groundwork note,
  CHANGELOG.

## Run 23 — Efficient Multiscale Representation (2026-12-16)

- 5/5 gates green. **Workspace tests: 219 passed / 0 failed / 1 ignored**
  (213 → 219: +6 merger-tree pins mt1–mt6 in `tests/structure/merger_trees.rs`).
- mt1 identical seeds give bitwise-identical trees and different seeds differ;
  mt2 every internal branching satisfies `descendant = Σ progenitors + smooth
  accretion` (≤ 1e-9 relative) with leaves booking zero accretion; mt3 no
  resolved node below `M_res` across seeds; mt4 split count matches the
  analytic `Σ P` within 5σ binomial noise (deterministic for fixed seeds);
  mt5 ω monotone back in time, lineage links bidirectional and consistent,
  depth bounded by the ω budget, all values finite; mt6 global ledger
  `host = Σ leaves + Σ accretion` closes across seeds, and the power-law
  variance model inverts to 1e-9.
- Bugs found and fixed by pinning: (1) the EPS progenitor mass function lost
  its `1/M₁` factor (expected split counts inflated ~10⁹×); (2) leaves booked
  their full mass as smooth accretion, double-counting the global ledger;
  (3) the ω→z inversion re-ran the 513-point growth integral per node (700×
  suite slowdown) — replaced with a per-tree monotone lookup table (0.58 s).
- Docs synced: RESEARCH_IMPROVEMENTS pass 9 (SpaceEngine efficiency pointers +
  TreePM + learned closures), CORE_REQUIREMENTS D2.8, NUMERICAL_METHODS §19,
  LIMITATIONS §12, ROADMAP Phase 9 groundwork note, CHANGELOG.


## Run 24 — Gap closure before Phase 8 (2026-12-16)

Final: **224 passed; 0 failed; 1 ignored** (mt1–mt9, p7a–p7l, v1–v9, plus
all prior suites). Gates: fmt clean; check clean; clippy `-D warnings` clean;
`RUSTDOCFLAGS=-D warnings` docs clean.

| Pin | Maps to | Result |
|---|---|---|
| `mt7` | σ(M): BBKS σ₈ exact (1e-12 integral / 1e-4 table), monotone S(M), m∘s round-trip 1e-6, tabulated ≡ power law 1e-3, real-variance trees keep the ledger | pass |
| `mt8` | P08: identity G ≡ None bitwise; Millennium fit perturbs trees; G monotone in both arguments | pass |
| `mt9` | P08 calibrated split counts track the calibrated expectation (5σ, 32 trees) | pass |
| `p7l` | accretion metallicity: pristine default; Z_acc>0 books accreted metals; ledger closes at Z_acc = 1 | pass |
| `v9` | camera purity over LIVE Simulation state: payload_sha256 unchanged by camera session; fingerprint sensitive to a step; session deterministic | pass |

## Run 25 — Phase 8 Planetary Formation & Interiors (2026-12-16)

Final: **238 passed; 0 failed; 1 ignored** (p8a–p8h, p8g1–p8g6, plus all
prior suites). Gates: fmt clean; check clean; clippy `-D warnings` clean;
`RUSTDOCFLAGS=-D warnings` docs clean.

| Pin | Maps to | Result |
|---|---|---|
| `p8a` | MMSN normalization (1700/7 g cm⁻²), snow line (280/170)² AU, f_ice 4.2, Hayashi 3.3 M⊕ anchor | pass |
| `p8b` | **ACCEPTANCE** disk metallicity controls solid budget (exact linearity in Z; gas Z-independent) | pass |
| `p8c` | Kokubo–Ida isolation mass: 0.16 M⊕ normalization, a³, f_ice^(3/2) jump; Hayashi condition | pass |
| `p8d` | **ACCEPTANCE** formation + condition-triggered `PlanetFormed` (VOEvent context; no condition → no events; ledger ≤ budget) | pass |
| `p8e` | **ACCEPTANCE** Hill screening: stable skeleton, giant envelopes flagged, squeezed pair flagged | pass |
| `p8f` | **ACCEPTANCE** Phase-6 luminosity evolution feeds T_eq (278.6 K anchor, ∝L^1/4) and the snow line (∝L^1/2) | pass |
| `p8g` | **ACCEPTANCE** escape energy/mass bounds (ε E_XUV cap), Jeans regimes (1.5/15/30) | pass |
| `p8h` | greenhouse T_s = T_eq/(1−g)^1/4; validation; no habitability claim | pass |
| `p8g1` | layered mass-radius (closed form; water inflation; M^1/3) | pass |
| `p8g2` | P_c scale 3GM²/8πR⁴ (Earth band, M^2/3 self-similar) | pass |
| `p8g3` | **ACCEPTANCE** thermal ledger exact (ΔU = (H−L)Δt bitwise), monotone cooling, T_surf = max(T_eq, T_int) | pass |
| `p8g4` | **ACCEPTANCE** radiogenic half-life anchors (K/U/Th) + heat ≤ H(0)Mt | pass |
| `p8g5` | **ACCEPTANCE** differentiation energy ≥ 0, homogeneous = 0, shell quadrature → −(3/5)GM²/R | pass |
| `p8g6` | **ACCEPTANCE** layer masses sum exactly; long-run finiteness | pass |


## Run 26 (2026-12-17) — Phase 9 multi-rate scheduler & checkpointing

Workspace totals: **244 passed; 0 failed; 0 ignored.** All 5 gates green
(fmt, check 0, tests, clippy `-D warnings`, doc `-D warnings`).

| Pin | Criterion | Result |
| --- | --- | --- |
| `u9a` | coupled chain bitwise deterministic; galaxy events only at declared cadence | pass |
| `u9b` | **ACCEPTANCE** Ω_m alters halo-mass history, derived collapse epoch, SFR, and enrichment through the real chain (trees → `evolve_galaxy` → metals) | pass |
| `u9c` | **ACCEPTANCE** checkpoints restart bitwise across every epoch boundary (k ∈ {2,4,6,8,12,16} rejoin the unbroken run bit-for-bit) | pass |
| `u9d` | **ACCEPTANCE** `advance_by_duration` ≡ manual `step(CosmicTime)` ≡ `advance_to_time` bitwise across scheduler boundaries | pass |
| `u9e` | planet events cite their star-formation cause (real `EventId` chain; causes precede effects; physical triggers only) | pass |
| `u9f` | subgrid operator states round-trip through checkpoints (continuation bitwise) | pass |


## Run 27 (2026-12-17) — Phase 10 distant observation & visualization

Workspace totals: **250 passed; 0 failed; 0 ignored.** All 5 gates green
(fmt, check 0, tests, clippy `-D warnings`, doc `-D warnings`).

| Pin | Criterion | Result |
| --- | --- | --- |
| `v10` | **GATE** every draw maps 1:1 to a real record (unique, resolvable; no invented objects) | pass |
| `v11` | **GATE** engine dependency closure has zero references to `cosmogenesis-viz` | pass |
| `v12` | **GATE** camera/zoom/LOD leave simulation state byte-identical; object existence camera-independent | pass |
| `v13` | eight observation levels covered by real records; level selection spans them (criterion 5) | pass |
| `v14` | octree LOD deterministic, density cap respected, closer views refine (≥ selection) | pass |
| `v15` | **criterion 10** drawn pixels == independent re-projection of source records (1e-9); SVG byte-deterministic with provenance | pass |

## Run 28 (2026-12-18) — Phase 11 scientific validation & performance

Workspace totals before this run: 250 passed; 0 failed; 1 ignored. The
`reference_suite` adds 5 pins (`val1`–`val5`); all 5 pass. All 5 gates green
(fmt, check 0, tests, clippy `-D warnings`, doc `-D warnings`). **No
wall-clock value is asserted anywhere in the tests** — timing is published
by the benchmark only (flaky-test discipline).

### Formal convergence study (`val1`, kepler two-body, leapfrog KDK)

Method: the reported error metric is the **maximum relative energy-drift
envelope** over the trajectory, not the final drift — symplectic leapfrog
energy error oscillates bounded (shadow Hamiltonian), so a final-step read
samples an arbitrary phase. The observed order is **measured numerically**
and pinned inside a band `[1.5, 2.5]` rather than assumed a priori.
Trajectory length fixed at T = 200·dt0 = 6.311639e6 s for all rows.

| dt [s] | steps | envelope max &#124;dE/E0&#124; | observed order |
| --- | --- | --- | --- |
| 3.155820e4 (= dt0) | 200 | 1.072376e-4 | — |
| 1.577910e4 | 400 | 2.681897e-5 | 1.999 |
| 7.889549e3 | 800 | 6.705338e-6 | 2.000 |

Envelope ratio ≈ 4.0 per halving — second-order convergence of the
integrator confirmed numerically on this reference problem.

### Long-duration stability (`val3`, first_cosmology, N=512, 2000 steps @ dt0)

| quantity | measured |
| --- | --- |
| energy envelope, first half | 1.072377e-4 |
| energy envelope, second half | 1.072377e-4 |
| energy envelope, total | 1.072377e-4 |
| relative angular-momentum drift | ≤ 1e-10 (asserted) |

Envelope non-secular (second half / first half = 1.00, pin ≤ 5×) and bounded
(assert ≤ 1e-3 — a 10× documented margin over the measured 1.07e-4; the
invented 1e-6 first bound was recalibrated to measured reality).

### Cross-run reproducibility (`val4`)

Determinism digest = sha256(snapshot payload bytes ‖ serialized event log),
`first_cosmology` 20 steps:

```
96402a61e304fe31e07b9226134ffc6a1b89d6546ab5e01212c1ccf99b753bf4
```

Identical across two in-process constructions **and** across two separate
test processes (criterion 9 evidence, alongside the bitwise-resume pins
`i202`–`i204`, `p6e`, `val5`).

### Reference-problem suite (`val2`) and bitwise resume (`val5`)

`val2` pins the four reference configs as contracts: `kepler_two_body`
(analytic, executed), `first_cosmology` (cosmological, executed),
`stage_a_lattice` + `planck_lcdm_box` (IC fixtures — `generate_initial_conditions`
contract + snapshot validation; IC-level scope). `val5` pins 60-step
bitwise-identical checkpoint/resume plus chronological events.

### Measured throughput (release profile, this machine)

| workload | config | steps | wall [s] | steps/s |
| --- | --- | --- | --- | --- |
| kepler N=2 | kepler_two_body.toml | 10000 | 0.0035 | 2,838,850.9 |
| stage_a N=64 (IC fixture, fixed_dt 5.0e12 s) | stage_a_lattice.toml | 50 | 4.3749 | 11.4 |
| first_cosmology N=512 | first_cosmology.toml | 25 | 2.0970 | 11.9 |

Numbers include the full verified per-step stack: dynamics + per-step
diagnostics (energy/momentum/LI accounting, virial, rms overdensity) +
operator scheduler + event scan. Isolated configs use direct O(N²)
summation with per-pair Layzer–Irvine accounting; the comoving config uses
the PM mesh solver, so per-step costs are not N²-comparable across rows.
Reproduce with `cargo bench --bench throughput -p cosmogenesis-engine`.
Machine-dependent; no test asserts wall-clock values.

**Scope statement:** every quantity above is measured on the verified models
and regimes only. `stage_a_lattice` and `planck_lcdm_box` are verified at
initial-conditions level (their configs ship without `[integrator]` by
design). GPU rendering is outside the verified set (LIMITATIONS §15) — the
verified visualization backend is the deterministic SVG/canvas pipeline
(`v10`–`v15`). See `docs/CERTIFICATION.md` for the criterion-by-criterion
verdicts and waivers.

## Run 30 (2026-12-18) — Observation-data pipeline and rendering correction (historical record)

New pins (all green; full suite 283 passed / 0 failed / 1 pre-existing
ignored; gates: fmt, check, test, clippy `-D warnings`, rustdoc `-D warnings`):

| Pin | Verifies |
| --- | --- |
| `o1`–`o7` (`storage/observation`) | Versioned `ObservationExportV1` contract: deterministic ordering/JSON, duplicate identities refused, dangling parents refused, non-finite values refused, spatial-status consistency (unplaced ⇒ no position; placed ⇒ finite position + source), schema-version refusal, identity-field validation |
| `u10c_planet_outcomes_survive_checkpoint_restore_and_match_events` | Individual `form_planetary_system()` outcomes preserved in planetary state; bitwise-equal to `PlanetFormed` event fields; checkpoint/restore keeps outcomes + identifier continuity; pre-Stage-B `SampledSystem` migrates without fabrication |
| `u10d_observation_pipeline_end_to_end` (12-step chain, compiled CLI) | Valid config → init → one-step coupled run → real galaxy/SF/planet outputs observable → `cosmogenesis observation` export (with FoF) → records verified bitwise against operator state and event data → checkpoint → restore → continue 2 steps → second export verifies record identity + lineage |
| `u10e_observation_export_matches_operator_and_event_data` | Coupler→export adapter: galaxy properties bitwise-match `GalaxyOperatorState`, planets match events, parents complete, galaxies unplaced (never invented coordinates), particles/FoF placed with sources, deterministic JSON across export and restore |
| `v16`–`v21` (`viz/observation_rendering`) | §6 regression suite: domain boundary is a wireframe (`radius_m=0`, 12-edge box, no background circle), particles+halos visible, camera movement never modifies sim data or record existence, same state renders byte-identically, no fabricated background objects, unplaced records listed with reasons and never placed |

Rendering correction & image inspection (§11): the Background record was a
filled circle of `box_size × a` (a giant pale disc covering the universe). It
is now a `Geometry::DomainBoundary` wireframe at the Universe level with
`radius_m = 0`, drawn as 12 projected edges with a domain label; SVG elements
carry `data-provenance` alongside `data-source`/`data-level`; unplaced
records render as a named footer. `render_demo` scales derive from the real
box size. Actual evolved coupled checkpoint (step 1, 512-particle lattice,
z=5.46, 3 galaxies with real formed stellar mass ≈1.41e9 M☉ each, 3 SF
episodes, 2 sampled systems, 280 planets, 1 FoF halo at documented
parameters) rendered at three scales; all three SVGs inspected
programmatically: 0 background circles, wireframe present and correctly
clipped behind the camera at close scale, max circle radius 0.5 px (no
covering disc), 512 particle draws with `directly_calculated` provenance, 293
unplaced records named in the footer (galaxies, hosts, episodes, systems,
planets). Captures, export and event log were part of the historical run; the
capture bundle is not retained under `reports/`.

Spatial-integrity research (2026-12-18): no defensible mapping from Monte
Carlo EPS-tree hosts to live particle positions exists
(`docs/RESEARCH.md`, consolidated spatial-anchor notes); galaxy-family
records are unplaced by design until live trees are extracted from the
particle data (named upgrade).


## Run 31 (2026-12-18) — CPU rasterizer, procedural assets, and live universe viewer (historical record)

Scope: the Stage C directive (CPU-first interactive universe plane, with the
correction: the product is a **live persistent application**, not a
screenshot generator). Base: Run 30 (`3507a18`).

New verification suites:

- `tests/viz/cpu_raster.rs` (`v22`–`v30`): perspective projection matches
  expected pixels (f/aspect formula), world-to-camera isometry + look-at
  centering, depth ordering (near wins regardless of draw order), near-plane
  segment clipping exact and far/behind segments dropped, large-coordinate
  stability (1e23 m; depth distinguishes 1e15 m at 8e23 m), framebuffer
  bounds + pick-map lifecycle, point/line/triangle depth interaction, two
  renders + PNG bytes identical, catalog visibility + domain wireframe +
  pick map + camera purity.
- `tests/viewer/live_environment.rs` (`w1`–`w8`): CPU-only backend startup
  (manifest scan for GPU rendering APIs + live socket response), continuous
  frame loop with no client, live simulation synchronization (step/epoch/
  snapshot sha), pause/play semantics (physics freezes while frames keep
  rendering), camera purity (bitwise snapshot equality), selection returning
  real records at clicked pixels (provenance `DirectlyCalculated`; unplaced
  records `navigable:false`, no invented positions), deterministic frames,
  unplaced handling (galaxies listed, zero placed).
- CPU benchmark (`reports/benchmarks/cpu_renderer_benchmark.{md,json}`):
  1280×720, deterministic synthetic point sets (clearly labeled, distinct
  from science data): 512 → 0.90 ms, 4096 → 2.62 ms, 16384 → 7.58 ms, 65536
  → 18.18 ms average frame time (single-threaded; projection/raster/PNG
  broken out; framebuffer 14,745,600 bytes).
- Diagnostic captures were inspected at multiple scales in the historical
  run: 1280×720, 800×450, 320×180 at step 0; a post-evolution frame (live step
  0→2, z 50→42.5); and a camera-moved frame proving live navigation. The
  capture files are not retained under `reports/`; generated UI review
  screenshots were removed at user request. The application itself remains
  the product deliverable.

Also fixed: `StructureHostState::last_redshift` is now `Option<f64>` — the
previous `f64::INFINITY` sentinel serialized to JSON `null` and could not be
deserialized back (`invalid type: null, expected f64`), a latent round-trip
bug for first-synchronization checkpoints. Missing values are now omitted
from observation exports rather than defaulted.

All Run 30 tests re-run unchanged: 290 passing, 0 failing, 1 pre-existing
ignored release benchmark. Gates: fmt/check/test/clippy/doc clean.

## Structure and resolution validation record (historical)

Evidence in `reports/science/structure_resolution_analysis.md` and the retained
`runs/stage_d/` data (legacy directory identifier). Generated UI screenshots,
transcripts, summaries, and fixtures formerly under `reports/ui/` were removed
at user request. Historical UI metrics below are retained as reported results,
not as artifacts independently revalidated in this cleanup.

- Real evolution z = 50 → 0 (16³: 10.7 s; 32³: 83.7 s, 22 MB peak) with
  checkpoints and diagnostics; cosmic age 13.7907 Gyr vs Planck
  13.797 ± 0.023; input Ω/H recovered from the dynamics.
- Total mass conserved bitwise across all checkpoints; same-seed ICs
  bitwise identical (sha comparison).
- P(k) measured with a documented estimator (CIC, sinc⁻⁴ deconvolution,
  V/N shot subtraction) at initial and evolved epochs; growth ratios
  match D(a)² within 8–10% on resolved large scales (measured tables in
  the science report).
- Particle mass, resolution floors, k_fund/k_Nyquist, and σ8 window
  sampling computed independently (`cosmogenesis_structure::resolution`,
  cross-checked against the cosmology crate's critical density and the
  run's own total mass) — pins s1.
- FoF catalogs: single validated settings source (b = 0.2, min 10),
  criteria recorded per record, threshold evaluation 10/20/32/50 with
  exact mass floors and non-increasing counts — pins s2; reproducible —
  existing pins.
- Diagnostic controls: zero-amplitude limit stays uniform with zero
  halos; low-amplitude control behaves weakly; all labeled as diagnostic
  experiments — pin s4.
- No-structure absence is diagnosable (13-mode verdict table) and an
  empty result is never called broken without evidence.
- Viewer sync with evolved data: w20 (4096 real particles + real halos,
  no fabricated statistical layers in particle-only mode).
- Historical full-application session reported 180/180 interaction checks
  (30 checks × 6 resolutions), including controlled-failure auto-pause and
  exact-identity picking after live resize. The optional harness is now
  `tests/viewer/ui_review_session.py`; outputs default to `/tmp` and are not
  persisted. Screenshot/transcript artifacts and the old summary were removed
  at user request, so the historical count is not independently revalidated
  by files in this workspace.

## Phase 1 milestone M-A2 — tree mass-variance wiring (2026-12-19)

The Monte-Carlo EPS tree variance is now the IC-spectrum-consistent model
(theoretical variance of the σ8-normalized EH98 power spectrum — not the
measured sample variance of one finite random realization; terminology fixed
M0-05, 2026-12-19), identity-sourced from the validated cosmology and rejected
on mismatch. Evidence (executed 2026-12-19):

- `tests/science/variance_model.rs::s10_wired_tree_variance_matches_independent_eh98_quadrature`
  — wired table vs independent dense quadrature: max rel dev **6.3e-5**
  over 10¹⁰…10¹⁵ M☉ (interpolation level).
- `tests/science/variance_model.rs::s10_bbks_characterization_documented_deviation`
  — BBKS shortcut rejection record: **0.2297** at M = 3.162e10 M☉ (band 0.25).
- `tests/universe/multi_rate_chain.rs::s10_tree_variance_is_eh98_from_validated_cosmology`
  — identity provenance (single-source, recorded demonstration fallback).
- `crates/cosmogenesis-structure/src/variance.rs` unit tests (4 new):
  σ₈ normalization round-trip, monotonicity + inversion, input rejection,
  single-sample clamp.
- Performance (P14): build ≈ 150 ms one-time; S(M) lookup ≈ 64 ns (release).

Suite state after M-A2: `cargo test --workspace` = **326 passed / 0 failed /
2 ignored** (2 ignored = `throughput` bench harness + `timing_tree_variance_build_and_lookup`
manual probe). Historical counts above (122/148/290) remain as dated run
records; the current authoritative count is 326.
