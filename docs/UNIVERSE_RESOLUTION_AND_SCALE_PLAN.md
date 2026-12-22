# COSMOGENESIS — Resolution and Scale Plan

**Audit date:** 2026-12-16. Numerical values below use the checked-in configurations and the project resolution audit; they describe macro-particle resolution, not galaxy resolution.

## Reproducible mass-resolution calculation

For a uniform equal-mass periodic box,

`rho_crit,0 = 3 H0^2 / (8 pi G)`, `rho_m,0 = Omega_m rho_crit,0`,
`m_p = rho_m,0 L^3 / N`, `N = n_side^3`, `Delta = L/n_side`, and `k_Ny = pi/Delta`.

Inputs are `H0=67.4 km s^-1 Mpc^-1`, `Omega_m=0.315`, `G=6.67430e-11 m^3 kg^-1 s^-2`, `1 Mpc=3.085677581491367e22 m`, and project nominal solar mass `1.9884098706980507e30 kg` (constants in `cosmogenesis-core/src/constants.rs`). The resulting values are `rho_crit,0 = 1.26078228879e11 M_sun Mpc^-3` and `rho_m,0 = 3.97146420968e10 M_sun Mpc^-3`.

| Checked config | L | n_side | N | Delta | m_p | k_Ny | Honest interpretation |
|---|---:|---:|---:|---:|---:|---:|---|
| `configs/planck_lcdm_box.toml` | 100 Mpc | 16 | 4,096 | 6.25 Mpc | 9.6935e12 M_sun | 0.5027 Mpc^-1 | MW-mass halo (~1e12 M_sun) is below one particle mass. |
| `configs/experiments/stage_d/planck32.toml` | 100 Mpc | 32 | 32,768 | 3.125 Mpc | 1.2117e12 M_sun | 1.0053 Mpc^-1 | MW-mass halo is about one particle, not a resolved galaxy. |
| 100 Mpc, 64^3 arithmetic projection | 100 Mpc | 64 | 262,144 | 1.5625 Mpc | ~1.5146e11 M_sun | 2.0106 Mpc^-1 | Only ~6.6 particles per 1e12 M_sun; still not adequate internal galaxy resolution. |

The 64³ row is a formula-based projection at the storage configuration cap (`MAX_CONFIG_PARTICLES=64^3`), not a claim that that full production run was executed. A minimum FoF particle count is a candidate catalog filter, not a convergence demonstration.

## Force/spatial resolution and domain

- The 100 Mpc volume is a finite periodic computational domain, not the edge of the physical universe.
- For a regular lattice the mean spacing is `Delta`; the linear grid Nyquist is `pi/Delta`. These do not alone certify nonlinear force resolution.
- `configs/planck_lcdm_box.toml` has `softening=0.05` in grid-spacing units; at 16³ that is 0.3125 Mpc. At the 32³ config it is 0.15625 Mpc. This parameter does not substitute for a measured force-error curve.
- Initial particle structure is a uniform mesh perturbed by 1LPT displacement; total-matter particle representation currently does not constitute separate baryon gas + CDM dynamics.

## Memory/compute estimate policy

The current snapshot SoA stores per-particle IDs, masses, 3-position, 3-velocity/momentum and matter tag. Field payload is approximately 65 bytes per particle before vector capacity, engine work arrays, FFT grids, neighbor/index data, outputs, and allocator overhead. A raw-payload floor is therefore ~2.0 MiB at 32³ and ~16.3 MiB at 64³. This is a lower bound derived from source fields, not measured process RSS; PM grid and solver scratch can dominate at small N. Record actual peak RSS and wall-time for each solver/config before setting workload limits.

For a candidate finite-volume gas solver, a minimal conserved state (density, 3 momenta, total energy; five float64 values) is at least `40 bytes/cell`, before auxiliary variables, gradients, fluxes, refinement trees, ghost cells and scratch. At 32³ that lower bound is ~1.25 MiB; it is not a full solver memory estimate. A particle hydro method additionally needs neighbor structures and per-particle thermodynamic state. No production estimate is available until method selection and prototype benchmark.

## Zoom plan (NOT IMPLEMENTED)

Investigate nested initial conditions (Hahn & Abel 2011 MUSIC) as a design reference: preserve long modes and phase hierarchy, generate high-frequency constrained/refined modes, control coarse/fine boundary errors, check low-resolution contamination, force consistency and mass conservation. Acceptance must include matched coarse-volume power, shared-mode identity, boundary force/density residuals and a refined-target convergence study. No zoom or AMR production solver exists now.

## Reporting contract

Every run manifest should include box length and boundary, `N`, particle/cell mass, grid/cell spacing, force-softening/force accuracy, Nyquist, initial/final redshift, solver, timestep, seeds/phases, and limitations. Do not label objects resolved solely from a FoF threshold.
