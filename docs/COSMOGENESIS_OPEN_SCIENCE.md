# COSMOGENESIS Open Science and Unresolved Questions

**Purpose:** keep unresolved questions visible without turning them into implementation promises. Status as of 2026-12-16. Every item separates the question, current evidence, what would discriminate explanations, and whether this project can address it.

## 1. Cosmology and fundamental physics

| Question | State of evidence / competing accounts | Discriminating evidence | COSMOGENESIS role |
|---|---|---|---|
| What generated primordial perturbations? | Inflationary mechanisms fit broad CMB/LSS observations; the field/initial state/reheating are not directly known. Alternatives exist but have distinct signatures and theoretical constraints. | Primordial B modes, non-Gaussianity, features, tensor/scalar relation with foreground/systematic control. | Do not claim to simulate inflation from first principles. Could later compare explicitly parameterized primordial spectra. |
| What is dark matter? | Gravitational evidence supports a dominant nonbaryonic component in standard cosmology, but particle identity and small-scale properties are unknown. CDM remains a successful reference. | Direct detection, particle physics, lensing/structure and small-scale astrophysics jointly. | Controlled variants (warm, self-interacting, ultralight) only with sourced equations/parameters and observational likelihoods. |
| Is dark energy a cosmological constant? | Planck-era baseline fits well. DESI DR2+CMB+SNe fit-level preference for evolving w(a) reaches ~3–4σ for selected combinations; DES Y6 and 2026 reanalyses show dependence on calibration, likelihood and Bayesian penalty. No decisive model-independent discovery as cutoff. | Independent BAO/CMB/SN/lensing combinations, covariance validation, robust evidence and physically consistent field model. | Preserve ΛCDM as reference; research branch may compare w0-wa as a model, not silently replace constants/defaults. |
| Hubble/S8 discrepancies: new physics or systematics? | Tensions vary by probe, calibration, scale cuts and inference assumptions; no single adjudication. | Independent calibration and overlapping-probe likelihoods, forward-modeled systematics. | Compare observables and likelihoods only; do not tune a simulator to erase one discrepancy. |
| Is full GR required at late times? | Most large-volume structure uses Newtonian/sub-horizon weak-field evolution on FLRW background. Numerical relativity becomes relevant for strong, relativistic, horizon-scale inhomogeneity or questions where symmetry/perturbation assumptions fail; costs/initial constraints/gauge are substantial. | Demonstrate regime where post-Newtonian/Newtonian corrections affect a target observable beyond error budget. | A full NR rewrite is not an initial priority. Record approximation domain and perhaps use external NR results. |

## 2. Early universe, BBN and recombination

- **BBN lithium problem:** observed metal-poor-star Li-7 remains below standard BBN prediction. Stellar depletion/atmospheric modeling, nuclear reaction rates and exotic early physics are active explanations. D/H and helium more broadly agree with standard BBN using CMB baryon density. A trustworthy assessment requires homogeneous network plus data systematics, not an altered galaxy solver.
- **Recombination precision:** effective Peebles/RECFAST-type approximations are valuable but differ from high-precision HyRec/CosmoRec modeling and do not subsume helium, radiative transfer and all corrections. Forecasts at sub-percent CMB precision must use external validated reference calculations.
- **Neutrinos:** mass ordering, absolute mass, nonstandard interactions/Neff and cosmological degeneracies remain topics. A DESI+CMB mass limit can be tight under ΛCDM and relax under w0-wa; do not present it without model and dataset labels.
- **Inflation/reheating/baryogenesis:** no direct observation selects one mechanism. Avoid simulated “first particles” claims without a QFT/thermal model and validated transition rates.

## 3. Nonlinear structure and galaxy formation

1. **Cold dark matter phase-space resolution:** conventional particles sample the Vlasov sheet; discreteness/force-softening and two-body relaxation are numerical limitations. Sheet-tessellation can reveal streams/caustics, but strongly nonlinear distortion can require adaptive refinement and can bias densities. It is a research option, not a drop-in correctness fix.
2. **Baryonic feedback:** star formation, stellar radiation/winds/SNe, AGN, magnetic fields, cosmic rays, chemistry and radiation interact below representative-volume resolution. EAGLE/TNG successes combine resolution and calibrated subgrid models. Matching calibration targets does not uniquely identify the physical closure; held-out observables and parameter/resolution ensembles are essential.
3. **Hydro-method differences:** SPH, moving mesh, AMR and meshless FV can differ in mixing, shocks, turbulence, angular momentum and gas stripping. Modern variants improve known pathologies; no simple universal ranking. Equal-IC, equal-observable-accuracy comparison is necessary.
4. **Halo and merger identity:** FoF bridging, SO definitions, subhalo disruption, output spacing and tree algorithms change reported histories. Statistical EPS realizations are not particle-derived histories. Need persistent identity provenance and algorithm cross-comparison before feeding galaxies.
5. **Subgrid and resolution convergence:** “convergence” can mean fixed parameters (strong) or recalibration (weak); a galaxy property may vary as spatial/mass resolution and subgrid calibration change. Report both when scientifically relevant.

## 4. JWST cosmic-dawn findings: active, not settled crisis

- Spectroscopic detections such as MoM-z14 (published 2026) directly extend the observed frontier to z=14.44, with a spectrum, line/break evidence and compact morphology. The measured redshift is more robust than inferred stellar mass, star-formation history, IMF, enrichment pathway, number density, or implication for ΛCDM.
- The bright high-z luminosity function appears higher than many pre-JWST expectations. Proposed explanations span selection/cosmic variance, bursty star formation, efficiency/feedback, IMF, nebular lines, dust/SED fitting, lensing, and halo abundance. Recent analyses find stellar-mass SED uncertainties and steep-tail/Eddington bias can materially alter inferred baryon-conversion efficiencies. Confirmed samples remain small.
- “Too massive too early” claims compare inferred stellar mass and number density to halo mass functions; both sides have uncertainty. A single spectroscopic galaxy can challenge a model’s astrophysical prescription without falsifying ΛCDM. Forward modeling of selection, detection and spectra is the relevant test.
- Little Red Dots and compact red sources may host accreting black holes, dense gas or mixed stellar/AGN emission; labels are interpretations, not a settled new object class mechanism.

## 5. Galaxy spin, isotropy and statistical controversy

Reported spiral-handness asymmetry/dipoles use image annotation/classification algorithms, with survey footprint, mirroring, selection and multiple testing as potential confounders. Patel & Desmond’s peer-reviewed multipole analysis found consistency with isotropy to within 3σ in the public datasets studied; Stiskalek & Desmond found no HSC DR3 signal under their model. Proponent responses dispute statistical sensitivity and annotation. Thus neither “proven anisotropy” nor “every possible signal ruled out” is justified. A meaningful future study needs preregistration, independent blind labels, synthetic injections with known monopole/dipole/quadrupole, exposure/footprint selection modeling, cross-survey replication and open code/data.

## 6. Primordial black holes and bounce/black-hole origin

PBHs are a viable constrained candidate in some mass windows, with limits dependent on abundance distribution, accretion, evaporation, microlensing, dynamics and astrophysics. “Window” means constraints are model-dependent, not a guaranteed allowed population. Black-hole universe/bounce scenarios include Einstein–Cartan torsion/spin fluids and scalar-field/energy-condition-violating constructions. Numerical solutions establish behavior under chosen equations and initial/boundary conditions; they do not establish the scenario describes our Universe. Search for unique, quantitatively predicted CMB/GW/large-scale signatures before treating as testable alternatives.

## 7. Planetary systems, geology and life

Core accretion and disk instability are competing/complementary formation routes; migration, disk lifetime, dust/pebbles, fragmentation, stellar environment and initial entropy are uncertain. Direct-imaging/exoplanet demographics test population predictions but selection effects are substantial. Planetary interior/geochemical evolution depends on composition, EOS, impacts, tectonics, atmosphere and stellar irradiation. Abiogenesis and emergence of complex life have no established predictive probability law. These domains should be explicitly optional downstream models; universal “civilization emergence” is not a scientifically justified output.

## 8. Decision ledger

For each future hypothesis, maintain: (1) claim and proponent source/date/status; (2) observable versus inferred property; (3) mathematical model and assumptions; (4) independent/contradictory analyses; (5) measurable discriminator; (6) data access/covariance; (7) code validation route; (8) what would falsify the project’s favored interpretation. Revisit only when new primary data or reproducible analysis materially changes the balance.

## Selected sources

- Planck VI (2020), [doi:10.1051/0004-6361/201833910](https://doi.org/10.1051/0004-6361/201833910).
- DESI DR2 (2025), [doi:10.1103/tr6y-kpc6](https://doi.org/10.1103/tr6y-kpc6); 2026 combined analysis, [doi:10.1093/mnras/stag1607](https://doi.org/10.1093/mnras/stag1607).
- PDG (2024) [BBN review](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-bbang-nucleosynthesis.pdf).
- Naidu et al. (2026), MoM-z14 [doi:10.33232/001c.156033](https://doi.org/10.33232/001c.156033); MAST JADES DR4 [official archive](https://archive.stsci.edu/hlsp/jades).
- Krishnan & Abazajian, “Statistics meet systematics,” [arXiv:2511.13708](https://arxiv.org/abs/2511.13708), 2025 preprint/revised 2026; conclusions remain an analysis, not a collaboration result.
- Patel & Desmond (2024), [doi:10.1093/mnras/stae2158](https://doi.org/10.1093/mnras/stae2158); Stiskalek & Desmond (2024), [doi:10.3847/2515-5172/ad8fb1](https://doi.org/10.3847/2515-5172/ad8fb1); Shamir response [arXiv:2411.08723](https://arxiv.org/abs/2411.08723), preprint.
- Gorton & Green (2024) [SciPost PBH constraints](https://scipost.org/SciPostPhys.17.2.032); Corman et al. (2022) [bounce](https://doi.org/10.1088/1475-7516/2022/09/063); Popławski (2016) [Einstein–Cartan scenario](https://doi.org/10.3847/0004-637X/832/2/96).
- Aurrekoetxea, Clough & Lim (2025), “Cosmology using numerical relativity,” [Living Reviews](https://doi.org/10.1007/s41114-025-00058-z).
