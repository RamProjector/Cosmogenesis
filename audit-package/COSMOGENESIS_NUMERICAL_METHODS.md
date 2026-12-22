# COSMOGENESIS Numerical Methods Reference

**Scope:** method trade-offs and verification logic for a multi-scale cosmology project. “Faster” is never a scientific accuracy claim. Current project settings remain unchanged.

## 1. Error budget and verification vocabulary

For each observable, decompose error into model-form, parameter/input, discretization (space/mass, time, force), sampling/shot noise, finite-volume/cosmic variance, data reduction/selection, and numerical reproducibility. Verification asks whether the code solves the chosen equations; validation asks whether those equations/model describe data. Cross-code agreement tests independent implementation consistency, not nature or correctness by itself.

A method should have analytic/unit tests, conservation/invariant checks, standard test problems, refinement/order studies, independent reference comparisons and application-level observable comparisons. Report resolution, box, seed/phase, compiler/hardware, tolerances, walltime, output cadence and all run settings. Benchmark only comparable workloads and include warmup/I/O/analysis costs or state exclusions.

## 2. Background and stiff ODEs

FLRW integrals and growth ODEs: adaptive high-order Runge–Kutta or collocation with absolute/relative tolerances, independent quadrature checks and known limits (Einstein–de Sitter, radiation/matter scalings, flatness closure). Recombination/chemistry: stiff implicit BDF/Rosenbrock or validated specialized methods, positivity-preserving abundance handling and rate-table uncertainty; explicit methods can be prohibitively small-step or unstable. Test asymptotic eras and integrate independently with a second library/code.

## 3. Linear perturbations / Boltzmann hierarchy

Evolve coupled Einstein constraints, fluid and angular-multipole hierarchies with controlled hierarchy truncation, k/time sampling, tight-coupling and line-of-sight approximations. Gauge and initial-mode conventions are integral to the calculation. CAMB/CLASS numerical-accuracy settings and likelihood implementations are part of provenance. Compare spectra/transfers at common cosmology and report maximum fractional residual as a function of ℓ/k, not one aggregate value.

## 4. Initial conditions and stochastic fields

FFT Gaussian field: enforce Hermitian conjugacy, correct Fourier normalization/box convention, zero/Nyquist handling and expected power distribution. Test ensemble mean/covariance over seeds and exact reproducibility for fixed seed. LPT: validate displacement divergence against density, growing/decaying modes, periodic displacement, 1LPT/2LPT convergence and transient decay from starting redshift. Zoom ICs need nested-field consistency, tidal buffer, contamination analysis and resolution transition validation.

## 5. Gravity solver families

| Method | Scaling / strength | Main error or cost to measure | Best fit |
|---|---|---|---|
| Direct pair | O(N²), transparent reference | softening, summation order; no large-N scalability | unit/regression reference, small N |
| Barnes–Hut tree | typically O(N log N) | opening criterion/multipole truncation; domain imbalance | isolated/zoom, broad dynamic range |
| TreePM | O(N log N) FFT + short-range tree | split scale, mesh assignment/interpolation, tree force residual, periodic model | large periodic collisionless/hydro |
| FMM | typically O(N) for bounded accuracy under suitable conditions | expansion order, interaction lists, periodic correction, parallel distribution | high-accuracy large N, workload-specific |
| PM | O(N log N) | mesh-scale force resolution, anisotropy, mass assignment and force gradient | very large-volume, large-scale structure |
| P³M | PM + short-range pairs | transition overlap/force matching; density-dependent short-range work | moderate-density periodic runs |
| Ewald | direct real+reciprocal sums | truncation/convergence and O(N²)-like workload | periodic reference/test at small N |

Measure force error against direct summation on controlled particle distributions, momentum/energy behavior and matter power/correlation functions under refinement. Softening controls bias below a scale; decreasing it does not monotonically improve finite-N dynamics. Time integration diagnostics include reversibility, orbital phase error, timestep convergence and cosmological Layzer–Irvine residual.

## 6. Hydrodynamics and MHD

- **Classic SPH:** Lagrangian, adaptive mass resolution and strong conservation structure; kernel consistency, contact discontinuity, mixing, weak-shock/turbulence and neighbor-count dependence require tests. Modern pressure-entropy, higher-order kernels and switches ameliorate specific known pathologies; assess rather than assume solved.
- **Moving-mesh finite volume:** conservative Godunov fluxes, fluid-following resolution and reduced advection error; mesh geometry/deformation/topology, flux reconstruction and gravity coupling introduce distinct errors.
- **Eulerian AMR:** sharp shocks, flexible local spatial refinement; refinement criteria, coarse-fine refluxing, time subcycling, anisotropic grid artifacts and load balance matter.
- **Meshless finite volume / finite mass:** avoids a fixed mesh, with reconstructed face fluxes; neighbor geometry, noise and conservation properties are scheme dependent.
- **MHD:** divergence control (constrained transport, cleaning or other method), shock-capturing, resistivity and resolution of turbulent dynamo need independent verification.

Common tests: Sod and strong blast shocks, Sedov, Kelvin–Helmholtz, Rayleigh–Taylor, Noh, Evrard collapse, Gresho vortex, driven turbulence, magnetized shock, Orszag–Tang, radiative fronts and cosmological Santa Barbara cluster. No single test validates a galaxy model. Compare at equal mass and effective spatial resolution; identical particle/cell count alone is not equal resolution.

## 7. Radiation, chemistry, star formation

Radiation options (ray tracing, moment closure M1, flux-limited diffusion, variable Eddington tensor) trade angular detail, shadows, cost and parallel scalability. Test optically thin/free streaming, diffusion limit, shadows, ionization-front speeds, energy conservation and source coupling. Chemistry networks are stiff, rate uncertainties propagate; use positivity and detailed balance where applicable.

Subgrid stellar/AGN feedback has unresolved-scale closure/calibration error that is often larger than discretization error. Use parameter ensembles, calibrate to explicit training observables, report held-out predictions, and redo calibration/strong/weak convergence tests at changed resolution. Do not infer one uniquely correct feedback law from matching one mass function.

## 8. Structure, histories and analysis

FoF linking length, SO overdensity, unbinding, center definition and subhalo finder affect catalogs. Temporal identity matching should use particle overlap/core ranking and allow skipped snapshots; persistent ID alone, nearest-center distance, or tree probability is not evidence of shared matter. Statistical EPS trees must remain labeled as ensemble model outputs.

Power spectra: mass assignment (NGP/CIC/TSC), interlacing, window deconvolution, aliasing, shot noise, binning, finite volume and covariance matter. Validate against analytic linear P(k), manufactured fields and independent estimators; compare cross spectra and phases where useful. Light-cone construction must use actual worldlines/interpolated solver state with declared interpolation error and selection function; presentation interpolation is separate.

## 9. Stellar/planetary methods

Stellar evolution: implicit nonlinear structure/composition solves, adaptive mesh/timestep; verify polytropes, solar calibration, evolutionary benchmarks, conservation and cross-code comparisons. Planet orbit dynamics: symplectic integrators (Wisdom–Holman where near-Keplerian; other splitting methods as appropriate), close-encounter handling and energy/angular-momentum error. Dissipative disk/thermal evolution needs adaptive ODE/PDE treatment. Interior models require EOS, phase, conductivity and radiogenic/primordial heat uncertainties. A hydrostatic 1D profile is not a resolved planet-formation simulation.

## 10. Performance engineering and reproducibility

Choose solver by the observed bottleneck (force, neighbor search, FFT, chemistry, communication, I/O, analysis), then profile representative distributions. Parallel scalability depends on load imbalance, communication, memory locality, synchronization and output. A task graph (e.g. SWIFT) is an architecture option, not a mandate. Determinism can trade speed for reproducibility; record nondeterminism boundaries and test scientific-statistic stability across thread counts. Snapshot and analysis I/O may dominate costs.

Recommended benchmark protocol: freeze same ICs/cosmology/precision, compare equal scientific accuracy (force residual and P(k) residual), run repeated trials, report median/spread, hardware/compiler/build flags, peak memory, throughput and walltime. Existing local benchmarks lack a demonstrated pre-M1 comparable baseline; they are not evidence of scaling superiority.
