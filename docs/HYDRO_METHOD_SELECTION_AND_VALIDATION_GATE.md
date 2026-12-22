# Hydrodynamics method selection and validation gate

**Status: research/design only. Hydro is `NOT IMPLEMENTED`.** This document narrows the research question and specifies a decision experiment; it does not pick a production solver, claim a prototype, or alter existing physics. Audit performed 2026-12-16 against source and cited literature.

## Source-grounded inventory

A repository source scan found no gas-state hydrodynamics solver, Euler flux solver, SPH density/force kernel, mesh reconstruction, Riemann solver, or hydro time integration in the Rust crates. The existing `cosmogenesis-stars::GasReservoir` is a semi-analytic reservoir and is not a spatially resolved gas fluid. Gravity and the galaxy/SAM paths are not hydrodynamics. Thus the scientific status remains `NOT IMPLEMENTED`.

The present repository is CPU-capable and Rust-first. The engine already has a deterministic `SubgridOperator` scheduler with `Hydro` ordered after gravity and before cooling/chemistry, and operators receive elapsed seconds plus step/scale-factor/cosmic-time metadata. This interface is a cadence hook, not a fluid state API or hydro integrator; operator-private state is checkpointable as opaque bytes, but the snapshot schema currently has particle SoA fields (IDs, masses, positions, velocities, matter kinds) and no gas thermodynamic state, cell topology, or hydro-specific conserved fields. The state contract also distinguishes isolated Cartesian and comoving periodic frames, with position and velocity conventions that a hydro integration must explicitly honor. These are source facts (`crates/cosmogenesis-engine/src/operators.rs`, `crates/cosmogenesis-storage/src/snapshot.rs`), not an approved design for persisting gas. A first hydro method needs an approachable serial/reference path, deterministic tests, and explicit limits; elaborate adaptive geometry is not a sensible first implementation target without a demonstrated need. Avoid choosing the method merely because it is fashionable or because another code has published large-run performance.

## Candidate families: evidence and trade-offs

| Candidate | Discretization and conservation target | Important known risks / implementation burden | Fit for first isolated Rust prototype |
|---|---|---|---|
| Classic density-entropy SPH | Particle/kernel estimates; pairwise antisymmetric forces can conserve momentum; Lagrangian mass elements | Contact discontinuities, mixing/instability behavior, kernel consistency and artificial viscosity/conductivity choices affect results; neighbor search and smoothing-length iteration | Lower geometry burden, but a modern, explicitly specified formulation and dissipation policy are mandatory; cannot select “SPH” generically |
| Static-grid Godunov finite volume | Cell averages and conservative face fluxes from a Riemann solver | Advection errors/Galilean non-invariance and grid-alignment effects; uniform 3-D grids are memory-expensive; AMR is a separate major subsystem | Best transparent reference if implemented as a small fixed Cartesian mesh, but not adaptive cosmological-scale solution |
| Moving-mesh finite volume (AREPO-like) | Voronoi control volumes and moving-face fluxes; conservative finite-volume update | Robust tessellation, mesh motion/regularization, geometric fluxes, topology changes and extensive verification | High engineering and memory burden; defer until a measured need and resources exist |
| AMR Eulerian finite volume | Conservative cell fluxes on nested/refined grids | Refinement/coarsening, coarse-fine flux correction, synchronization, load balancing and refinement criteria | Potential scale route, but infrastructure larger than a first solver; a fixed-grid prototype would not validate AMR |
| Meshless finite-volume / MFM-like | Particle-defined volume partition, reconstructed states and Riemann fluxes; mass stays with elements in MFM | Neighbor/volume estimates, gradient conditioning, face/overlap geometry, consistency and noise; method is materially more complex than its name suggests | Candidate only if benchmark demonstrates high value; not a shortcut to SPH |

The cited results are method-specific. Springel's AREPO paper presents moving Voronoi finite volume and argues benefits against stationary-grid advection and classic SPH limitations; that is not a guarantee for a new code. Hopkins (2015) compares meshless finite-volume methods with SPH, moving mesh and stationary mesh and also discusses noise/mesh issues; those conclusions apply to his tested implementation and problem suite. A more recent multi-code dwarf-galaxy comparison reports meaningful solver-dependent differences under common physical prescriptions, particularly tied to unresolved Jeans collapse and feedback. Therefore solver comparison must separate discretization effects from subgrid feedback and resolution; galaxy outcome agreement is not an isolated hydro verification test.

## CPU/memory lower-bound worksheet (not a resource forecast)

A solver-specific peak-RSS estimate cannot yet be made because the discretization, neighbor representation, reconstruction fields, time-step policy, and target problem are not selected. To make the scaling concrete without implying an implementation, consider only a hypothetical minimal 3-D conservative element state in FP64: mass (1), position (3), momentum (3), total energy (1), volume (1), and ID (1) = 10 × 8 = **80 bytes/element**. This is a payload lower bound, not a complete allocation model; excludes density/pressure, primitive/conserved duplicate arrays, gradients, neighbor lists, mesh/AMR topology, gravity, temporary fluxes, allocator/Vec capacities, and checkpoints.

| Uniform element count | Raw 80-byte state floor | Interpretation |
|---:|---:|---|
| 32³ = 32,768 | 2.50 MiB | Small verification fixture only |
| 128³ = 2,097,152 | 160 MiB | Not a realistic RSS prediction; overhead may dominate |
| 256³ = 16,777,216 | 1.25 GiB | Raw state alone; real working set necessarily larger |

Formula: `M_floor = N_elements × bytes_per_element`; if each spatial axis doubles, state grows by 8×. Uniform-grid cells are not interchangeable with Lagrangian particles or AMR active cells, so these rows compare only element counts. No performance or available-memory claim follows. On method selection, measure peak RSS and wall-time directly for each prototype and record exact CPU, compiler, thread count, test state, and data structures.

## Decision criteria (score only after equivalent tests)

No weighted total score is assigned yet: weights would be arbitrary without a target problem and resource envelope. Before selection, agree target hardware/memory, intended gas resolution, cosmological coordinates/expansion coupling, and whether first delivery is a small verification solver or a cosmological production method. Then evaluate each viable candidate on:

1. **Conservation:** mass, momentum, and total energy error across periodic and isolated problems, distinguishing truncation/solver error from source terms and expansion work.
2. **Accuracy and convergence:** shock position/profile, contact smearing, L1/L2 norms against analytic/reference solutions; at least three resolutions where meaningful.
3. **Symmetry and frame response:** rotated problems, uniform bulk-velocity boost, and grid-orientation sensitivity.
4. **Mixing and shear:** Kelvin–Helmholtz and blob/entropy-advection tests with declared perturbation, diffusivity, and diagnostics; distinguish physical mixing from numerical diffusion.
5. **Hydro-gravity coupling:** adiabatic self-gravitating collapse/Evrard test; force/hydro timestep and energy accounting, then expansion/background source tests before cosmological coupling.
6. **Resource scaling:** measured wall time, peak RSS, neighbor/face counts, and scaling versus resolution on stated CPU hardware; no extrapolation from other codes.
7. **Maintainability:** amount of geometry/AMR machinery, robustness under pathological states, deterministic serial reference, and ability to retain a CPU baseline.

## Cosmological coordinate contract to derive and verify

For comoving position `x`, scale factor `a(t)`, peculiar velocity `u = a dx/dt`, physical gas density `rho_phys`, comoving density `rho_c = a^3 rho_phys`, physical pressure `p`, and peculiar gravitational potential `phi`, the continuum mass and peculiar-velocity equations in a Newtonian expanding background are commonly expressed as

`∂t rho_c + (1/a) ∇x·(rho_c u) = 0`,

`∂t u + H u + (u·∇x)u/a = -(1/(a rho_phys)) ∇x p - (1/a)∇x phi`.

These are research equations for the comoving contract, not an implemented discretization. Source inspection of `VelocityConventionV1` confirms snapshots distinguish peculiar velocity `u = a dx/dt` from canonical comoving momentum per unit mass `p_can = a² dx/dt = a u`; isolated positions instead use proper Newtonian velocity. Thus any hydro operator receiving canonical comoving state must convert with `u = p_can/a` at the correct scale factor, and may not pass canonical momentum into Euler fluxes as though it were peculiar velocity. Before discretizing, trace the engine's exact time-centering and gravity-potential units, derive the conservative transformations, then verify dimensions, homogeneous expansion, and static-background limit. Total-energy source terms must be derived consistently with the chosen energy variable and equation of state; they are intentionally not guessed here. See Springel (2010) and the cosmological integration formulations in GADGET-4 references for convention cross-checks.

## Required staged verification (before coupling to production)

- **Stage H0 — contracts:** define conserved state variables, units, coordinate convention, EOS, admissibility checks, boundary conditions, and failure policy. Start with ideal gas, gamma-law EOS and no cooling, chemistry, star formation, or feedback.
- **Stage H1 — 1-D Riemann problems:** Sod plus strong-shock test; compare against exact Riemann solution at fixed times. Report density, velocity, pressure and total-energy norms; verify positivity and boundary behavior. An analytic Sod reference generator now exists at `scripts/hydro_sod_exact.py`, with its 1001-point fixture and usage at `reports/reference/hydro/`; this is reference tooling only, not a hydro solver or project hydro validation.
- **Stage H2 — multi-D:** Sedov–Taylor blast (energy conservation and radial profile), Gresho vortex (subsonic pressure balance/angular momentum), and Kelvin–Helmholtz/contact or blob tests (growth/mixing). State dimensionality and initial data exactly.
- **Stage H3 — frame/geometry:** repeat suitable tests after rotation and uniform boost; quantify deviations rather than relying on plots.
- **Stage H4 — self-gravity:** Evrard collapse or equivalent published setup with a declared gravity solver and softening/resolution study; account for gravitational work and timestep errors.
- **Stage H5 — cosmological coupling:** homogeneous expanding gas and linear adiabatic perturbation tests, with continuity/Euler source terms in the selected comoving/proper variables verified analytically. Only then can hydrodynamics be integrated into the cosmological engine.

### H1 measurement contract

Use conserved variables `U=(rho, rho*u, E)` with `E=p/(gamma-1)+rho*u²/2`, and report each component separately. For a uniform mesh with cell width `Δx`, the discrete L1 error against the exact profile is `L1(q)=Σ_i |q_i-q_exact(x_i,t)| Δx`; normalize only with a declared nonzero physical scale, never pointwise relative error near vacuum/zero crossings. For finite-volume methods, compare with the cell-average target `Ubar_i=(1/Δx)∫cell U_exact(x,t)dx` rather than treating pointwise samples as cell averages. The default CSV is point-sampled; `scripts/hydro_sod_exact.py --cell-averages` numerically evaluates these averages with 8-point Gauss-Legendre quadrature split at wave fronts. It is a high-order quadrature reference for the exact profile, not symbolic integration. A reproducible N=128 fixture is `reports/reference/hydro/sod_cell_averages_t0.2_n128.csv`; independent SciPy adaptive quadrature in `scripts/verify_sod_cell_averages.py` agrees to 1.332e-15 absolute in the recorded run. These references still do not validate a solver. Also report shock/contact position error, pre/post-shock extrema/positivity, and global mass, momentum and total-energy drift from the initial Riemann data. Fix the domain, boundary treatment, discontinuity location, sample time, gamma and states, and refine at least three meshes; archive the specific reference projection and CSV digest. Shock problems are not expected to exhibit smooth-solution formal order across discontinuities, so report observed errors, not a claimed order unless supported by the sequence.

Pass thresholds are deliberately not guessed here. For each test, pin reference data/analytic solution, norms, tolerance, refinement sequence, compiler/build, seeds, and exact outputs before running; separate software regression limits from science-acceptance tolerances.

## Research references

- Springel, V. (2010), “E pur si muove: Galilean-invariant cosmological hydrodynamical simulations on a moving mesh,” *MNRAS* 401, 791. https://doi.org/10.1111/j.1365-2966.2009.15715.x — AREPO moving-mesh method and test discussion.
- Hopkins, P. F. (2015), “A New Class of Accurate, Mesh-Free Hydrodynamic Simulation Methods,” *MNRAS* 450, 53. https://doi.org/10.1093/mnras/stv195 — meshless finite-volume/mass methods and systematic method comparisons.
- Teyssier, R. (2002), “Cosmological hydrodynamics with adaptive mesh refinement,” *A&A* 385, 337. https://doi.org/10.1051/0004-6361:20011817 — RAMSES AMR approach.
- Agertz et al. (2007), “Fundamental differences between SPH and grid methods,” *MNRAS* 380, 963. https://doi.org/10.1111/j.1365-2966.2007.12183.x — blob/shear/contact comparison; historical implementations, not all modern SPH.
- Hu et al. (2023), “Code Comparison in Galaxy-scale Simulations with Resolved Supernova Feedback: Lagrangian versus Eulerian Methods.” https://arxiv.org/abs/2301.07137 — multi-code differences and dependence on unresolved collapse/feedback; not a clean solver-only ranking.
- Sod, G. A. (1978), “A survey of several finite difference methods for systems of nonlinear hyperbolic conservation laws,” *JCP* 27, 1. https://doi.org/10.1016/0021-9991(78)90023-2 — canonical shock tube.
- Gresho & Chan (1990), “On the theory of semi-implicit projection methods for viscous incompressible flow,” *JCP* 88, 553. https://doi.org/10.1016/0021-9991(90)90134-6 — vortex benchmark lineage; adapt carefully to compressible solver formulation.

## Gate and next action

Hydro method selection is **OPEN**. Next bounded step: extract the project's actual engine coordinate/time integration contracts and CPU target constraints; then write a minimal benchmark specification and resource envelope. A new gas struct or a Sod-only toy is not a functional cosmological hydro capability. Production integration remains blocked until H0–H4 are implemented and pass, H5 is specified, and resolution/resource requirements are demonstrated.
