# COSMOGENESIS Research-Code Comparison

**Comparative purpose:** select ideas and external references, not “pick a winner.” Capabilities below refer to published code/project scope and do not imply identical physics or comparable accuracy. Resolution, subgrid models, initial conditions, output cadence and analysis pipelines can dominate differences.

## 1. Core numerical codes

| Code | Primary approach / scope | Strong fit | Limitations / transfer lesson |
|---|---|---|---|
| **GADGET-4** | Collisionless N-body and SPH; TreePM, optional momentum-conserving FMM, hierarchical steps, FoF/SUBFIND/HBT, LPT IC, light cones. | Flexible large cosmological volumes and zooms; mature community workflow. | SPH family still needs method-aware fluid tests; optional features/configs are not all defaults. Study its explicit force/IC/tree infrastructure. Springel et al. 2021, MNRAS 506, 2871, DOI 10.1093/mnras/stab1855. |
| **AREPO** | Moving Voronoi finite-volume Godunov hydro with mesh motion; gravity coupled in cosmological simulations; AREPO-RT variants. | Galilean-invariant quasi-Lagrangian fluid resolution, shocks/contact discontinuities and galaxy formation. | Mesh regularity/topology, reconstruction and feedback choices; not automatically more accurate in every flow. Code release: Weinberger et al. 2020, MNRAS 494, 606, DOI 10.1093/mnras/staa102. |
| **SWIFT** | Open gravity/SPH cosmology and astrophysics; FMM + optional PM; task-graph parallelism, async communication, workload-aware decomposition; neutrino and subgrid modules. | Modern HPC scheduling, reproducibility/tests/docs and workload balance. | SPH remains a method family with resolution/model caveats; task graph adds engineering complexity. Schaller et al. 2024, MNRAS 530, 2378, DOI 10.1093/mnras/stae922. |
| **RAMSES** | Particle-mesh gravity and Godunov hydro on octree AMR with subcycling. | Local high spatial resolution, cosmological gas/galaxies, zooms. | Refinement/coarse-fine flux synchronization and timestep hierarchy are part of error budget. Teyssier 2002, A&A 385, 337, DOI 10.1051/0004-6361:20011817. |
| **ENZO** | Block-structured AMR; hydro/MHD, N-body, cosmology, chemistry/cooling, radiation and feedback options. | Broad astrophysical/cosmic-dawn studies; mature configurable AMR. | A package capability list is not an accuracy result; modules/versions need case-specific validation. Bryan et al. 2014, ApJS 211, 19, DOI 10.1088/0067-0049/211/2/19; Enzo 2.6 JOSS 2019, DOI 10.21105/joss.01636. |
| **FLASH** | Modular block-AMR compressible reactive hydro, EOS/reaction networks, broad astrophysical applications. | Thermonuclear flows, shocks, local multi-physics. | Not a turnkey full cosmological structure pipeline; purpose and boundaries matter. Fryxell et al. 2000, ApJS 131, 273, DOI 10.1086/317361. |
| **Athena++** | Structured-grid Godunov hydro/MHD, task lists, mesh/block AMR framework and astrophysical modules. | High-quality local fluid/MHD problems, turbulence and shocks. | Not a complete N-body cosmological galaxy-formation ecosystem by itself. Stone et al. 2020, ApJS 249, 4, DOI 10.3847/1538-4365/ab929b. |
| **CLASS** | Einstein-Boltzmann linear cosmology, background, thermodynamics, perturbations, transfer and spectra. | Precision linear theory and cosmological inference support. | Not nonlinear galaxy hydrodynamics/N-body. Lesgourgues 2011, arXiv:1104.2932; compare with CAMB. |
| **CAMB** | CMB anisotropy, lensing, transfer/power, background and selected extensions; Python interface with modern Fortran numerical core. | Precision CMB/linear observable calculations. | Not a full nonlinear structure simulator. Canonical code paper Lewis, Challinor & Lasenby 2000, ApJ 538, 473, DOI 10.1086/309179; official current docs/citation should be version-pinned. |
| **MUSIC** | Multiscale cosmological ICs; constrained Gaussian fields, nested zoom regions, 1LPT/2LPT options. | Consistent zoom IC generation. | Does not evolve the simulation; nested resolution cannot invent unique subgrid detail. Hahn & Abel 2011, MNRAS 415, 2101, DOI 10.1111/j.1365-2966.2011.18820.x. |

## 2. Flagship simulations and suites (not codes)

| Suite | What it is / contribution | Caution |
|---|---|---|
| **IllustrisTNG** | AREPO cosmological gravito-MHD simulations with calibrated subgrid galaxy physics; multiple volumes/resolutions and public catalogs/snapshots. Pillepich et al. 2018, MNRAS 473, 4077, DOI 10.1093/mnras/stx2656; data release Nelson et al. 2019, Comput. Astrophys. Cosmol. 6, 2, DOI 10.1186/s40668-019-0028-x. | Results inherit calibration, resolution, finite volume and cosmology. Public-data reuse is often more feasible than reproducing flagship runs. |
| **EAGLE** | GADGET-3-based cosmological hydro suite; feedback calibrated to z~0 stellar mass function/BH relation and galaxy sizes, with variants and resolution tests. Schaye et al. 2015, MNRAS 446, 521, DOI 10.1093/mnras/stu2058. | Authors emphasize unresolved subgrid uncertainty; calibration observables are not independent predictions. |
| **Millennium** | GADGET-2 DMO, 2160³ (~10¹⁰) particles in 500 h⁻¹ Mpc, WMAP1 cosmology; 64 outputs and particle-informed halo trees, often used with SAMs. Springel et al. 2005, Nature 435, 629, DOI 10.1038/nature03597. | Historical cosmological parameters differ from current constraints; finite particle threshold and cadence affect tree fidelity. |
| **AbacusSummit** | Abacus high-accuracy GPU-oriented DMO suite, ~60 trillion particle updates/particles across suite, 97 cosmologies, high-volume runs and covariance boxes; catalogs/lightcones/snapshots. Maksimova et al. 2021, MNRAS 508, 4017, DOI 10.1093/mnras/stab2484; code Garrison et al. 2021, DOI 10.1093/mnras/stab2482. | DMO does not include baryonic feedback; suite size/performance is HPC-class and not a relevant laptop benchmark. |

## 3. Comparison dimensions that matter

1. **Question:** linear CMB/transfer, nonlinear DMO, gas shocks, galaxy populations, local ISM, stellar interiors, or planet disks are distinct workloads.
2. **Discretization:** particles, SPH, moving Voronoi, Cartesian/AMR, meshless FV, phase-sheet. Compare equal error in target observable, not raw resolution count.
3. **Gravity:** TreePM/FMM/PM/P³M/direct; periodicity, force softening, conservation, timestep scheme and long-/short-range matching.
4. **Baryons:** hydro method plus cooling, chemistry, MHD, radiation, star formation, stellar feedback, AGN, dust, metal enrichment; state calibration targets and held-out tests.
5. **Temporal and object provenance:** outputs, on-the-fly structure finding, subhalo persistence, particle IDs, merger-tree algorithm and selection limits.
6. **Performance:** hardware/parallel layout, memory, IO, load balance and accuracy per wall-clock. Published petascale throughput cannot be compared to local crate benchmarks.
7. **Access/reproducibility:** source/license, version, configs, initial phases, analysis code, data release, citation and compute needs.

## 4. What is practical for COSMOGENESIS

- **Adopt as references, do not rewrite blindly:** GADGET-4/Abacus force and accuracy tests; CLASS/CAMB linear reference outputs; MUSIC-style IC provenance; particle-overlap/core-tracking tree principles; SWIFT workload profiling/documentation/testing.
- **Local first:** analytical solver regression fixtures, common-format import/export, small controlled cross-code test results and public-catalog analyses. These cost far less than HPC production runs and can improve scientific auditability.
- **Only after an agreed science question:** prototype an alternate hydro/force scheme behind explicit interfaces in a research branch; compare equal ICs and calibrated observables; require external numerical and astrophysical validation before promotion.
- **Avoid:** selecting a code for language, novelty, speed claims or visual appeal; recasting a published suite’s outcomes as a validation of the local code; calling parameterized SAM objects “resolved galaxies.”

## 5. Key primary sources

GADGET-4 [doi:10.1093/mnras/stab1855](https://doi.org/10.1093/mnras/stab1855); AREPO [doi:10.1093/mnras/staa102](https://doi.org/10.1093/mnras/staa102); SWIFT [doi:10.1093/mnras/stae922](https://doi.org/10.1093/mnras/stae922); RAMSES [doi:10.1051/0004-6361:20011817](https://doi.org/10.1051/0004-6361:20011817); ENZO [doi:10.1088/0067-0049/211/2/19](https://doi.org/10.1088/0067-0049/211/2/19); FLASH [doi:10.1086/317361](https://doi.org/10.1086/317361); Athena++ [doi:10.3847/1538-4365/ab929b](https://doi.org/10.3847/1538-4365/ab929b); CLASS [arXiv:1104.2932](https://arxiv.org/abs/1104.2932); CAMB [doi:10.1086/309179](https://doi.org/10.1086/309179); MUSIC [doi:10.1111/j.1365-2966.2011.18820.x](https://doi.org/10.1111/j.1365-2966.2011.18820.x); IllustrisTNG [doi:10.1186/s40668-019-0028-x](https://doi.org/10.1186/s40668-019-0028-x); EAGLE [doi:10.1093/mnras/stu2058](https://doi.org/10.1093/mnras/stu2058); Millennium [doi:10.1038/nature03597](https://doi.org/10.1038/nature03597); AbacusSummit [doi:10.1093/mnras/stab2484](https://doi.org/10.1093/mnras/stab2484).
