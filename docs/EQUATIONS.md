# COSMOGENESIS — Equations & Implementation Index

**Status:** Phase 4 complete (Slices 4A–4D: `cosmogenesis-core`, `cosmogenesis-cosmology`, `cosmogenesis-storage`, `cosmogenesis-initial-conditions`, `cosmogenesis-gravity`, `cosmogenesis-structure`, `cosmogenesis-engine`, `cosmogenesis-cli`)  
**Last updated:** 2026-12-16

---

## 1. Notation & Base Units

| Symbol | Quantity | SI Unit | Rust Type |
| --- | --- | --- | --- |
| `t` | Cosmic time | `s` | `CosmicTime` |
| `Δt` | Positive integration step | `s` | `TimeStep` |
| `Δt_signed` | Signed elapsed time `t_2 - t_1` | `s` | `TimeDelta` |
| `n` | Discrete step counter | count (`u64`) | `StepCount` |
| `a` | FLRW scale factor (`a_0 = 1`) | dimensionless | `ScaleFactor` |
| `z` | Cosmological redshift (`z > -1`) | dimensionless | `Redshift` |
| `H` | Hubble expansion rate `ȧ / a` | `s⁻¹` | `HubbleRate` |
| `Ω_i` | Density parameter `ρ_i / ρ_crit` | dimensionless | `DensityParameter` |
| `x` | Comoving length | `m` | `ComovingLength` |
| `r` | Proper (physical) length | `m` | `ProperLength` |
| `m` | Mass | `kg` | `Mass` |
| `ρ` | Mass density | `kg m⁻³` | `MassDensity` |
| `v` | Velocity component / speed | `m s⁻¹` | `Velocity` |
| `T` | Thermodynamic temperature | `K` | `Temperature` |
| `E` | Energy | `J` | `Energy` |

---

## 2. Implemented Equations

| ID | Equation | Notes | Implementation |
| --- | --- | --- | --- |
| **EQ-1** | `σ = 2 π⁵ k_B⁴ / (15 h³ c²)` | Stefan–Boltzmann constant (`W m⁻² K⁻⁴`), exact SI defining formula | `cosmogenesis-core/src/constants.rs::STEFAN_BOLTZMANN_SI` |
| **EQ-2** | `a_rad = 4 σ / c` | Radiation energy-density constant (`J m⁻³ K⁻⁴`) | `cosmogenesis-core/src/constants.rs::RADIATION_DENSITY_CONSTANT_SI` |
| **EQ-3** | `1 pc = (648_000 / π) au` | IAU 2015 Resolution B2 (`1 au = 149_597_870_700 m`) | `cosmogenesis-core/src/constants.rs::PARSEC_M` |
| **EQ-4** | `1 yr = 365.25 × 86_400 s` | IAU Julian year (`31_557_600 s`) | `cosmogenesis-core/src/constants.rs::JULIAN_YEAR_S` |
| **EQ-5** | `M_☉ = (GM)_☉^N / G` | Inherits `2.2 × 10⁻⁵` uncertainty of `G` | `cosmogenesis-core/src/constants.rs::NOMINAL_SOLAR_MASS_KG` |
| **EQ-6** | `f_ν = (7 / 8) (4 / 11)^{4/3}` | Massless neutrino-to-photon energy ratio per species | `cosmogenesis-core/src/constants.rs::NEUTRINO_TO_PHOTON_ENERGY_FACTOR` |
| **EQ-7** | `r = a · x`, `x = r / a` | Proper ↔ comoving length (`a > 0`) | `cosmogenesis-core/src/units.rs::ComovingLength::to_proper`, `ProperLength::to_comoving` |
| **EQ-8** | `h = H / (100 km s⁻¹ Mpc⁻¹)` | Dimensionless Hubble parameter | `cosmogenesis-core/src/units.rs::HubbleRate::little_h` |
| **EQ-9** | `u · v = Σ_i u_i v_i`, `‖u‖ = √(u · u)`, `(u × v)_k = ε_{ijk} u_i v_j` | Euclidean 3-vector algebra | `cosmogenesis-core/src/vec3.rs::Vec3` |
| **EQ-10** | `1 + z = 1 / a`, `z = (1 - a) / a`, `a = 1 / (1 + z)` | `a > 0`, `z > -1`; precision-loss guard on `z` | `cosmogenesis-cosmology/src/{scale_factor,redshift}.rs` |
| **EQ-11** | `ρ_crit(a) = 3 H(a)² / (8 π G)` | Critical mass density (`kg m⁻³`) | `cosmogenesis-cosmology/src/friedmann.rs::critical_density` |
| **EQ-12** | `Ω_r = [1 + N_eff (7/8)(4/11)^{4/3}] · a_rad T_CMB,0⁴ / (ρ_crit,0 c²)` | Present massless-radiation + `N_eff` massless-neutrino density parameter | `cosmogenesis-cosmology/src/parameters.rs::compute_radiation_density_parameter` |
| **EQ-13** | `E(a)² = Ω_r a⁻⁴ + Ω_m a⁻³ + Ω_k a⁻² + Ω_Λ`, `H(a) = H_0 E(a)` | Dimensionless & physical first Friedmann equation (`E(a)² > 0`) | `cosmogenesis-cosmology/src/friedmann.rs::{e_squared,dimensionless_hubble,hubble_rate}` |
| **EQ-14** | `Ω_r(a) = Ω_r a⁻⁴ / E²`, `Ω_m(a) = Ω_m a⁻³ / E²`, `Ω_k(a) = Ω_k a⁻² / E²`, `Ω_Λ(a) = Ω_Λ / E²` | Epoch-dependent density parameters (`Σ Ω_i(a) = 1`) | `cosmogenesis-cosmology/src/friedmann.rs::density_parameters_at` |
| **EQ-15** | `q(a) = Ω_r(a) + ½ Ω_m(a) - Ω_Λ(a)` | Deceleration parameter `-ä a / ȧ²` | `cosmogenesis-cosmology/src/friedmann.rs::deceleration_parameter` |
| **EQ-16** | `a_eq = Ω_r / Ω_m`, `a_mΛ = (Ω_m / Ω_Λ)^{1/3}` | Matter–radiation and matter–Λ equality scale factors (`Ω_i > 0`) | `cosmogenesis-cosmology/src/friedmann.rs::{matter_radiation_equality,matter_lambda_equality}` |
| **EQ-17** | `Δt(a_1, a_2) = (1 / H_0) ∫_{a_1}^{a_2} da / (a E(a))`, `t(a) = lim_{ε→0⁺} Δt(ε, a)` | Elapsed cosmic time and cosmic age since Big Bang | `cosmogenesis-cosmology/src/expansion.rs::{elapsed_time,cosmic_age}` |
| **EQ-18** | `t_L(z) = Δt(a(z), 1)` | Lookback time relative to present epoch `a = 1` (negative for `z < 0`) | `cosmogenesis-cosmology/src/expansion.rs::lookback_time` |
| **EQ-19** | `χ(a_1, a_2) = (c / H_0) ∫_{a_1}^{a_2} da / (a² E(a))`, `χ(z) = χ(a(z), 1)` | Line-of-sight comoving distance (Hogg 1999, Eq. 15) | `cosmogenesis-cosmology/src/expansion.rs::{comoving_distance_between,comoving_distance}` |
| **EQ-20** | `P(a) = a⁴ E(a)² = Ω_Λ a⁴ + Ω_k a² + Ω_m a + Ω_r`; at `a = a_t(1 - z²)`, `da/(a E) = 2(1 - z²) dz / √R(z²)` | Factored turnaround integrand (`P(a_t) = 0`), removing `(a_t - a)^{-1/2}` singularity | `cosmogenesis-cosmology/src/expansion.rs::invert_before_turnaround` |
| **EQ-21** | `u = (⌊r / 2¹²⌋ + ½) · 2⁻⁵²`, `r ∈ [0, 2⁶⁴ - 1]`; `z_0 = √(-2 ln u_1) cos(2π u_2)`, `z_1 = √(-2 ln u_1) sin(2π u_2)` | Exact symmetric open-`(0, 1)` mapping `[2⁻⁵³, 1 - 2⁻⁵³]` and stateless Box–Muller transform | `cosmogenesis-initial-conditions/src/rng.rs::{uniform_open01,standard_normal_pair}` |
| **EQ-22** | `M_tot = Ω_m ρ_crit,0 L³`, `m_i = M_tot / N`, `N = N_side³` | Equal-mass comoving box macro-particle mass assignment (`Ω_m > 0`) | `cosmogenesis-initial-conditions/src/lattice.rs::compute_uniform_cosmological_mass` |
| **EQ-23** | `p = a² ẋ = a v_pec` | Canonical comoving conjugate momentum vs. peculiar velocity | `cosmogenesis-initial-conditions/src/{lattice,zeldovich}.rs` |
| **EQ-24** | `x(q, a) = q + (1 / k)(a / a_cross) sin(k q)`, `ẋ = (H(a) / k)(a / a_cross) sin(k q)`, `k = 2π m / L` | Exact 1D EdS Zel'dovich pancake (`D(a) = a`, `a < a_cross`; Zel'dovich 1970) | `cosmogenesis-initial-conditions/src/zeldovich.rs::zeldovich_pancake_displacement_and_xdot` |
| **EQ-25** | `V = L / T`, `A = L / T²`, `E_u = M V²`, `G_code = G_SI M T² / L³` | Mechanical code-unit scaling (`G_code = 1` when `T = √(L³ / (G M))`) | `cosmogenesis-gravity/src/units.rs::CodeUnits` |
| **EQ-26** | `a_i = G_code Σ_{j≠i} m_j (r_j - r_i) / (r_ij² + ε²)^{3/2}`, `Φ_i = -G_code Σ_{j≠i} m_j / √(r_ij² + ε²)` | Pair-symmetric Plummer-softened isolated Newtonian acceleration & specific potential (`ε ≥ 0`) | `cosmogenesis-gravity/src/direct.rs::IsolatedDirectSolver::evaluate` |
| **EQ-27** | `v_{n+1/2} = v_n + ½ Δt a_n`, `x_{n+1} = x_n + Δt v_{n+1/2}`, `v_{n+1} = v_{n+1/2} + ½ Δt a_{n+1}` | Symplectic KDK velocity-Verlet leapfrog (`O(Δt²)`, FSAL reuse) | `cosmogenesis-gravity/src/integrator.rs::step_kdk_isolated` |
| **EQ-28** | `K = ½ Σ m_i |v_i|²`, `U = ½ Σ m_i Φ_i`, `P = Σ m_i v_i`, `L = Σ m_i (r_i × v_i)`, `Q = 2K / |U|` | Isolated N-body mechanical diagnostics | `cosmogenesis-gravity/src/diagnostics.rs::compute_isolated_diagnostics` |
| **EQ-29** | `D(a_1, a_2) = ∫_{a_1}^{a_2} dt / a² = H_0⁻¹ ∫ (a³ E(a))⁻¹ da`, `K(a_1, a_2) = ∫_{a_1}^{a_2} dt / a = H_0⁻¹ ∫ (a² E(a))⁻¹ da` | Comoving KDK drift & kick factors (EdS: `2 H_0⁻¹ (a_1^{-1/2} - a_2^{-1/2})`, `2 H_0⁻¹ (a_2^{1/2} - a_1^{1/2})`) | `cosmogenesis-cosmology/src/expansion.rs::{comoving_drift_factor, comoving_kick_factor}` |
| **EQ-30** | `ψ_ε(d) = -Σ_n erfc(α s_ε) / s_ε - π⁻¹ Σ_{h≠0} [e^{-π² h² / α²} / h²] cos(2π h·d) + π / α²`, `s_ε = √(|d+n|² + ε_u²)`, `f_ε = +∇_d ψ_ε` | Unit-box Ewald periodic Green's function (`∇²ψ = 4π(δ_per³ - 1)`) with Ewald-screened Plummer softening (`ε_u = ε/L < 0.5`; self-potential `ξ ≈ +2.83729747948062`) | `cosmogenesis-gravity/src/ewald.rs::EwaldPeriodicSolver` |
| **EQ-31** | `a_mid = √(a_n a_{n+1})`, `p_{n+1/2} = p_n + K(a_n, a_mid) g_com,n`, `x_{n+1} = wrap_L(x_n + D(a_n, a_{n+1}) p_{n+1/2})`, `p_{n+1} = p_{n+1/2} + K(a_mid, a_{n+1}) g_com,n+1` | Canonical comoving KDK leapfrog (`p = a² ẋ = a v_pec`, `g_com = -∇_x φ_com`; Quinn et al. 1997; Springel 2005) | `cosmogenesis-gravity/src/comoving.rs::step_kdk_comoving` |
| **EQ-32** | `Δ[a (K_pec + U_phys)] + ∫_{a_0}^{a} K_pec da = 0`, with `K_pec = ½ a⁻² Σ m_i |p_i|²`, `U_phys = U_com / a = (2a)⁻¹ Σ m_i φ_com,i` | Layzer–Irvine cosmic energy integral (trapezoidal quadrature; reports `res / |U_com|`, `res / |U_com - U_com,0|`, and kinetic-scaled residual) | `cosmogenesis-gravity/src/comoving.rs::LayzerIrvineTracker` |
| **EQ-33** | `Δt_acc = √(2 η ℓ / a_max)` (isolated); `Δt_acc = √(2 η ℓ_com a³ / |g_com|_max)` (comoving, since `ℓ_phys = a ℓ_com`, `a_phys = |g_com| / a²`), with `ℓ = ε` if `ε > 0` else `min r_ij` | Global adaptive CFL/acceleration timestep estimator (clamped to `[min_dt, max_dt]`, comoving `[min_dln_a, max_dln_a]`, and target stop; breaks exact symplecticity) | `cosmogenesis-engine/src/timestep.rs::{propose_isolated_step,propose_comoving_step}` |
| **EQ-34** | `δ_c = (m_c - m̄) / m̄`, `σ_δ = √(N_g⁻³ Σ_c δ_c²)`, `N_g = clamp(⌊(N/8)^{1/3}⌋, 2, 16)` | Coarse nearest-grid-point (NGP) RMS overdensity diagnostic on `[0, L)³` | `cosmogenesis-engine/src/diagnostics.rs::compute_ngp_rms_overdensity` |
| **EQ-35** | `Ĝ(h) = -(π |h|²)⁻¹ D_p(h) exp(-(2π |h| r_s / N_g)²)` (`h ≠ 0`, `Ĝ(0) = 0`), `D_p(h) = Π_a sinc(π h_a / N_g)^{-2p}` | Unit-box periodic Particle-Mesh Green's function for unnormalized mass FFT (`p = 2` CIC `sinc⁻⁴`, `p = 3` TSC `sinc⁻⁶`; spectral `-2π i h_a` or 4th-order FD gradient; Hockney & Eastwood 1988) | `cosmogenesis-gravity/src/pm.rs::PmPeriodicSolver` |
| **EQ-36** | `α = N_g / (2 r_s)`, `r_cut,u = r_s c_cut / N_g < 0.5`; `φ_com = (G/L)[ψ_PM,TSC + Σ_{r<r_cut} m_j ψ_real,ε + (π/α²) M_tot + m_i (2α/√π)]` | Hybrid P³M Ewald-split periodic gravity combining TSC-deconvolved PM (`sinc⁻⁶`) with 3D linked-cell Ewald-screened Plummer real-space pairs (`ε_u < r_cut,u`) | `cosmogenesis-gravity/src/pppm.rs::PppmPeriodicSolver` |
| **EQ-37** | `df / d ln a = (3/2) Ω_m(a) - c_1(a) f - f²`, `d ln D / d ln a = f`, `c_1(a) = ½[Ω_m(a) + 2 Ω_k(a) + 4 Ω_Λ(a)]` | General-FLRW linear matter perturbation growth factor `D(a)/D(1)` and logarithmic growth rate `f = d ln D / d ln a` (Riccati form, `a⁴`-scaled, `Ω_m > 0`) | `cosmogenesis-cosmology/src/growth.rs::{linear_growth,linear_growth_factor,linear_growth_rate,linear_growth_ratio}` |
| **EQ-38** | `D_M(y) = 1 + (3/2) y`, `f_M(y) = 1.5 y / (1 + 1.5 y)` (`y = a / a_eq`); `D_H(a) ∝ E(a) ∫_0^a da' / (a' E(a'))³` (`Ω_r = 0`) | Exact Mészáros (1974) radiation+matter growing mode (used to initialize RK4 when `Ω_r > 0`) and Heath (1977) zero-radiation integral benchmark | `cosmogenesis-cosmology/src/growth.rs` |
| **EQ-39** | `T(k) = f_b T_b(k) + (1 - f_b) T_c(k)`, `P(k) = A_s k^{n_s} T(k)²` (`f_b = Ω_b / Ω_m`) | Eisenstein & Hu (1998) baryonic+CDM transfer function (`tf_fit.c`, BAO and no-wiggle `T_0`, plus zero-baryon limit; `ModelKind::EmpiricalFit`) | `cosmogenesis-initial-conditions/src/transfer.rs::{EisensteinHu98,LinearPowerSpectrum}` |
| **EQ-40** | `σ²(R) = (2π²)⁻¹ ∫_0^∞ k² P(k) W(k R)² dk`, `W(x) = 3 (sin x - x cos x) / x³`, `R_8 = 8 / h Mpc` | Spherical top-hat linear RMS density fluctuation (fixes `A_s` to match `σ_8`; 4-term Taylor series for `|x| < 10⁻²`) | `cosmogenesis-initial-conditions/src/transfer.rs::LinearPowerSpectrum::new` |
| **EQ-41** | `⟨|Δ(h)|²⟩ = P(k_h, a) / V`, `Ψ̂_a(h) = (i k_a / |k|²) Δ(h)` (`h ≠ 0`), `x = wrap_L(q + Ψ)`, `v_pec = a H f Ψ`, `p_can = a² H f Ψ` | 3D Hermitian Gaussian random field & 1LPT Zel'dovich approximation (`P(k, a) = [D(a)/D(1)]² P(k, 1)`; Nyquist planes zeroed; Zel'dovich 1970) | `cosmogenesis-initial-conditions/src/zeldovich3d.rs::generate_gaussian_zeldovich_3d` |
| **EQ-42** | `l_link = b (L³ / N_act)^{1/3}`, `R_{Δc} = [3 M_FoF / (4π Δ_c ρ_crit(a))]^{1/3}` | Friends-of-Friends percolation linking length (default `b = 0.2`; Davis et al. 1985) and spherical-overdensity virial-radius **proxy** (default `Δ_c = 200`) | `cosmogenesis-structure/src/fof.rs::find_halos_in_payload` |
| **EQ-43** | `u_phys,i = (v_pec,i - v_cm) + H(a) r_phys,i`, `K = ½ Σ m_i |u_phys,i|²`, `U = -G Σ_{i<j} m_i m_j / √(r_phys,ij² + ε_phys²)` | Hubble-flow-corrected group internal kinetic energy and Plummer-softened pairwise self-potential (`is_bound ⇔ K + U < 0`, exact for `k ≤ 4,096`; `H = 0` isolated) | `cosmogenesis-structure/src/fof.rs::summarize_group` |
| **EQ-44** | `δ_g = m_g / m̄ - 1`, `P(k_h) = (V / N_g⁶) |Δ[h]|² / Π_a sinc(π h_a / N_g)⁴` (`h ≠ 0`, `k_h = (2π/L) |h|`) | Isotropic 3D CIC matter power spectrum estimator (`Mpc³`; optional `sinc⁻⁴` deconvolution; `k ∈ [k_f, k_Nyq]` default, `k_Nyq = π N_g / L`) | `cosmogenesis-structure/src/clustering.rs::compute_power_spectrum` |
| **EQ-45** | `P_shot = V (Σ m_i²) / (Σ m_i)²` (`= V / N_act` equal mass), `P_sub(k) = P_raw(k) - P_shot` | Generalized Poisson shot noise and shot-noise-subtracted binned power spectrum. **Scientific audit correction:** `P_shot` subtraction is valid only for genuinely Poisson-sampled tracers; for displaced-lattice ICs it is **invalid** (measured zero-control floor 10⁻¹²–10⁻⁹ Mpc³ at physical k vs `V/N = 244` Mpc³, with lattice aliasing concentrated near the estimator grid Nyquist — use the zero-control run as the floor instead of subtracting `V/N`). | `cosmogenesis-structure/src/clustering.rs::compute_power_spectrum` |
| **EQ-46** | `T_r(a) = T_CMB,0 / a`, `ρ_b = Ω_b ρ_c,0 (1 + z)³`, `n_H = X ρ_b / m_p`, `f_He = Y / (4 X)` | Post-BBN thermal state: photon temperature, baryon mass density, hydrogen number density, and helium-to-hydrogen number ratio from primordial mass fractions `(X, Y, Z)` (reference BBN `(0.7536, 0.2464, 0)`) | `cosmogenesis-cosmology/src/thermal_history.rs`, `cosmogenesis-matter/src/composition.rs` |
| **EQ-47** | `n_Q = (m_e k_B T / (2π ħ²))^(3/2)`, `x_e² / (1 - x_e) = n_Q exp(-B₁ / k_B T) / n_H`, `x_e(R) = 2 / (1 + √(1 + 4/R))` | Saha ionization equilibrium (`B₁ = 13.6 eV` hydrogenic) and its numerically stable root (`x_e ~ √R` as `R → 0`, `x_e → 1` without cancellation) | `cosmogenesis-cosmology/src/thermal_history.rs::{saha_rhs, saha_equilibrium_fraction, saha_electron_fraction}` |
| **EQ-48** | `α_B = 4.309×10⁻¹³ y^(-0.6166) / (1 + 0.6703 y^0.53) cm³ s⁻¹` (`y = T / 10⁴ K`), `β_eff = α_B n_Q exp(-B₁ / k_B T)`, `dx_e/dt = C [β_eff (1 - x_e) - α_B n_H x_e²]` | Peebles (1968) effective three-level-atom hydrogen recombination ODE with the Pequignot, Petitjean & Boisson (1991) case-B fit; `β_eff` is Saha-consistent (n = 2 Boltzmann weight), so equilibrium reproduces EQ-47 exactly | `cosmogenesis-cosmology/src/thermal_history.rs::{case_b_recombination_m3_s, solve_recombination}` |
| **EQ-49** | `C = [1 + K Λ_2s n_H (1 - x_e)] / [1 + K (Λ_2s + β₂) n_H (1 - x_e)]`, `K = λ_α³ / (8π H)`, `β₂ = α_B n_Q exp(-B₂ / k_B T)`, `B₂ = B₁ / 4`, `λ_α = h c / (B₁ - B₂)` | Peebles survival probability through the n = 2 bottleneck: 2s two-photon decay (`Λ_2s = 8.22458 s⁻¹`) plus Lyα redshift-escape channels (`β₂` in the Milne convention of Peebles-model implementations) | `cosmogenesis-cosmology/src/thermal_history.rs::peebles_c_factor` |
| **EQ-50** | `dT_b/dt = -2 H T_b + K_c (T_r - T_b)`, `K_c = 8 σ_T a_R T_r⁴ x_e / [3 m_e c (1 + f_He + x_e)]` | Compton-coupled baryon temperature: `T_b` locked to `T_r` while `K_c ≫ H`, then adiabatic `T_b ∝ a⁻²` cooling after decoupling | `cosmogenesis-cosmology/src/thermal_history.rs::{compton_step, solve_recombination}` |
| **EQ-51** | `dτ/dz = c σ_T n_e / [(1 + z) H]` (`n_e = x_e n_H`), `g(z) = (dτ/dz) e^{-τ(z)}`, `z_* = argmax_z g(z)` | Thomson optical depth of free electrons and the photon visibility function; `z_*` (peak decoupling redshift) by parabolic refinement on the uniform grid | `cosmogenesis-cosmology/src/thermal_history.rs::solve_recombination` |
| **EQ-52** | `S = √(Q² + 4RP)`, `x_eq = 2P / (Q + S)`, `x(t+Δt) = x_eq + d₀ e^{-SΔt} S / [S + R d₀ (1 - e^{-SΔt})]` (`d₀ = x - x_eq`); `T_b → T_ss + (T_b - T_ss) e^{-(2H + K_c)Δt}`, `T_ss = K_c T_r / (2H + K_c)` | Exact frozen-coefficient step for `x' = P - Q x - R x²` (`P = Q = C β_eff`, `R = C α_B n_H`; stable deviation form of the Riccati solution around the Saha root) and exponential Compton relaxation, combined by Strang splitting (half `T_b`, full `x_e`, half `T_b`) | `cosmogenesis-cosmology/src/thermal_history.rs::{riccati_step, compton_step, solve_recombination}` |

## Resolution accounting relations

ρ_crit(0) = 3H₀²/(8πG); m_p = Ωm ρ_crit(0) L³/N;
mean spacing Δ = L/N^(1/3); k_fund = 2π/L; k_Nyq = π/Δ;
minimum trustworthy halo mass at threshold n_min = n_min · m_p;
P(k,a) ∝ D(a)² on linear scales only (validated at the 8–10% level for
k ≲ 0.09 Mpc⁻¹ at z ≲ 2 in the 100 Mpc box; see the science report for
the measured tables and the non-linear excess bounds).
