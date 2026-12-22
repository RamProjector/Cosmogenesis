# COSMOGENESIS Scientific Foundation

**Research status:** literature-grounded synthesis, 2026-12-16. This is a scientific map, not a claim that current software implements these domains. Model results, direct measurements, and hypotheses are labeled separately. Production equations/defaults are unchanged in this research phase.

## 1. The universe is a hierarchy of effective descriptions

There is no single known, experimentally validated equation set that can be integrated from a quantum-gravity regime to planets and life. General relativity (GR) is the classical theory of spacetime and gravity; quantum field theory (QFT) governs known microscopic fields on backgrounds where that description is adequate; the Standard Model specifies particle interactions; nuclear networks describe BBN and stellar burning; kinetic theory/fluids describe macroscopic matter; collisionless Vlasov-Poisson or its N-body approximation describes dark matter structure on sub-horizon scales; magnetohydrodynamics and radiation transport become important for gas; stellar/planetary interior equations apply only to already-formed bound objects. Each is an effective domain with boundary conditions, resolution limits, and model-specific observables.

The engineering consequence is **not** “one simulator per scale with arbitrary handoff.” It is a hierarchy of specialized solvers coupled through explicit, versioned state-transfer contracts: shared units and provenance, conserved quantities where meaningful, synchronization time, spatial domain, mapping error, stochastic seed, and uncertainty. A transferred galaxy catalog is not a resolved baryon field; a zoom region is not inherited microscopic knowledge; an interpolated rendering is not a physical update.

## 2. Cosmic history: what is measured, inferred, and unknown

| Epoch/domain | Well-supported description | Open/limited aspect | Numerical object suited to it |
|---|---|---|---|
| Planck era / earliest times | GR plus QFT work in appropriate limits; CMB constraints on primordial perturbations and background are precise. | Quantum gravity, initial singularity, actual inflaton/reheating mechanism, baryogenesis, and whether inflation occurred remain unresolved. Inflation is a successful family of explanatory models, not a directly observed episode. | Effective field theory, semiclassical QFT, perturbation calculations; numerical relativity only when strong nonlinear gravity and loss of symmetry make background perturbation methods inadequate. |
| Radiation era and BBN (seconds–minutes) | Standard Model weak/nuclear reaction network plus expansion predicts light-element abundances; D/H and He broadly agree with CMB-inferred baryon density. | Lithium-7 remains discrepant by roughly a factor of a few, with stellar depletion/atmospheric systematics and new-physics explanations debated. | Homogeneous thermal-history and stiff reaction-network ODEs, not cosmological N-body particles. |
| Recombination / CMB (~380 kyr) | Atomic kinetics, radiative transfer and linear perturbations predict recombination visibility and CMB anisotropies; Planck fits base six-parameter flat ΛCDM well. | Residual recombination and foreground/systematic errors, neutrino sector, and parameter extensions remain. | Einstein-Boltzmann solvers (CAMB/CLASS), recombination solvers (HyRec/RECFAST/others), likelihood inference. |
| Linear matter era | Linear perturbation theory and transfer functions predict scale-dependent growth from initial spectrum. | Dark matter microphysics below current direct constraints and primordial spectrum features are not uniquely known. | Einstein-Boltzmann transfer functions; LPT initial-condition generation. |
| Nonlinear large-scale structure | GR's weak-field, non-relativistic limit on sub-horizon scales gives expanding-coordinate Vlasov-Poisson; N-body approximates its cold phase-space sheet. | Finite volume/mass/force resolution, baryon feedback, neutrinos, and cosmic variance limit inferred observables. | PM, TreePM, FMM, direct N-body, Vlasov/phase-sheet methods, nested zooms. |
| Gas, galaxies, stars | Euler/MHD/radiation equations plus microphysics in resolved regions; subgrid prescriptions for unresolved star formation/feedback. | Star formation and feedback emerge from multiphase turbulence, chemistry, magnetic fields, radiation and clustered sources; cosmological volume runs do not resolve all these jointly. | AMR, moving-mesh, SPH/meshless finite-volume, radiation-MHD, local high-resolution experiments; semi-analytic population models for large volume. |
| Stellar and planetary evolution | Hydrostatic stellar structure/evolution and orbital mechanics are mature for defined initial/boundary conditions. | Binary interaction, rotation, magnetic transport, disk thermodynamics, migration, impacts, atmospheres and geological histories remain model-dependent. | 1D stellar codes, population synthesis, N-body/symplectic orbit integration, disk and interior evolution models. |
| Chemistry and biology | Chemical pathways and evolutionary mechanisms can be modeled in constrained settings. | Abiogenesis probability, pathway completeness, and emergence of life/intelligence are not established predictive laws. | Reaction networks, stochastic ecology/population models, hypothesis-driven ensembles—not a default unavoidable lifecycle. |

The Planck 2018 parameter paper reports flat base ΛCDM values inferred under that model (e.g. Ωm=0.315±0.007, H0=67.4±0.5 km/s/Mpc, σ8=0.811±0.006), and finds no compelling evidence for extensions within its explored comparisons. These are conditional, model-inferred parameters, not measurements free of assumptions [S1]. DESI DR2 BAO (three survey years, >14 million tracers) reports dataset-combination-dependent preference for evolving w0-wa dark energy over ΛCDM; a 2026 analysis combining DESI DR2, DES Y6, Planck and supernova compilations reports about 3σ fit-level deviation but an inconclusive Bayesian model comparison. This is an active inference question, not settled discovery [S2,S3].

## 3. Fundamental equations: reference skeleton

With metric signature (−,+,+,+), one common convention is

\[
G_{\mu\nu}+\Lambda g_{\mu\nu}=\frac{8\pi G}{c^4}T_{\mu\nu},\qquad \nabla_\mu T^{\mu\nu}=0.
\]

For FLRW with scale factor a(t), curvature k and total mass-equivalent density ρ and pressure p:

\[
H^2=\left(\frac{\dot a}{a}\right)^2=\frac{8\pi G}{3}\rho-\frac{k c^2}{a^2}+\frac{\Lambda c^2}{3},\qquad
\frac{\ddot a}{a}=-\frac{4\pi G}{3}\left(\rho+\frac{3p}{c^2}\right)+\frac{\Lambda c^2}{3}.
\]

Component continuity gives \(\dot\rho_i+3H(\rho_i+p_i/c^2)=0\); for constant equation-of-state w, \(\rho_i\propto a^{-3(1+w)}\). ΛCDM sets radiation w=1/3, nonrelativistic matter w≈0, and cosmological constant w=−1. A common phenomenological extension is CPL \(w(a)=w_0+w_a(1-a)\), which is a parameterization, not a microphysical model.

For scalar linear perturbations, gauge choice matters; the linearized Einstein-Boltzmann hierarchy couples metric perturbations, density/velocity perturbations, photon multipoles, neutrinos, recombination and source functions. One cannot replace that hierarchy with a single Newtonian force solve when predicting CMB anisotropies.

For late-time collisionless, non-relativistic matter in comoving x, a representative canonical system uses \(\mathbf p=a^2\dot{\mathbf x}=a\mathbf v_{\rm pec}\) and Hamiltonian \(H=|p|^2/(2ma^2)+m\phi\), with a comoving Poisson equation sourced by density contrast. Conventions vary by time coordinate and potential scaling; they must be derived from each integrator, not guessed from variable names. The phase-space density obeys Vlasov (collisionless Boltzmann), with Poisson coupling. N-body particle sums approximate this continuum equation but have discreteness, force-softening, sampling and time-integration errors [S4].

Fluid physics uses conservation of mass, momentum, total energy and species, e.g. compressible Euler equations with fluxes; MHD adds induction and divergence constraints, radiation hydro adds radiation moments/transport and matter coupling, and chemistry adds stiff source terms. A one-temperature ideal-gas Euler solve is not radiation-MHD or multiphase ISM physics.

## 4. Objects and causal provenance

A physical object catalogue should distinguish: (i) resolved numerical elements; (ii) aggregates measured from them (FoF halo, SO halo); (iii) model objects (SAM galaxy); (iv) population samples; (v) interpolated visualization states. These are not interchangeable. For each transition preserve source IDs, time, coordinate frame, units, model version, parameter set, stochastic seed, data transform and uncertainty. Every transition can be labeled as directly measured/calculated, model-derived, calibrated, sampled, or unavailable.

A halo merger is a matter-structure relation. A galaxy merger additionally requires baryonic-galaxy identities, subhalo/orbit or an explicit merger-time prescription. A subgrid star particle is a stellar population packet, not an individually resolved star. A pixel is not an object record.

## 5. Controlled theory exploration

Reference cosmology remains a clearly named baseline, not a claim of uniqueness. Alternative models should be isolated branches/configurations with equations, domain, parameter priors, initial-state rules and changed observables: curvature, w(a), massive neutrinos, warm/self-interacting/ultralight dark matter, modified gravity, non-Gaussian/feature initial spectra, inflationary alternatives and bounce models. Compare on a common observable/likelihood layer. A model that merely matches a single anomaly while ignoring CMB/BAO/lensing/growth constraints is not independently supported.

Black-hole-bounce proposals illustrate proper status discipline: Einstein–Cartan spin/torsion and ghost-scalar nonsingular-bounce calculations are mathematically defined research models, with numerical papers studying particular assumptions. They are not evidence our Universe formed inside a black hole; many constructions rely on unverified matter sectors/energy-condition violation and lack distinguishing observational confirmation [S5].

## 6. Selected primary references

- **S1** Planck Collaboration (Aghanim et al.), “Planck 2018 results. VI. Cosmological parameters,” A&A 641 A6 (2020), DOI [10.1051/0004-6361/201833910](https://doi.org/10.1051/0004-6361/201833910). CMB likelihood inference under base ΛCDM and extensions; model-conditioned constraints.
- **S2** DESI Collaboration (Abdul-Karim et al.), “DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints,” Phys. Rev. D 112, 083515 (2025), DOI [10.1103/tr6y-kpc6](https://doi.org/10.1103/tr6y-kpc6). >14M tracers, 3.1σ w0wa fit preference with CMB; significance varies with SN compilation; not a 5σ discovery.
- **S3** Lozano Torres (2026), “Dynamical dark energy from DESI DR2 and DES Year 6 BAO, supernovae, and cosmic chronometers: a 3σ preference without decisive Bayesian evidence,” MNRAS 551, stag1607, DOI [10.1093/mnras/stag1607](https://doi.org/10.1093/mnras/stag1607). Full combinations; explicit Bayes-factor caution.
- **S4** Garrison et al., “The Abacus cosmological N-body code,” MNRAS 508, 575 (2021), DOI [10.1093/mnras/stab2482](https://doi.org/10.1093/mnras/stab2482); Springel et al., GADGET-4, DOI [10.1093/mnras/stab1855](https://doi.org/10.1093/mnras/stab1855); Abel, Hahn & Kaehler, “Tracing the Dark Matter Sheet in Phase Space,” MNRAS 427, 61 (2012), DOI [10.1111/j.1365-2966.2012.21754.x](https://doi.org/10.1111/j.1365-2966.2012.21754.x).
- **S5** Corman, East & Ripley (2022), “Evolution of black holes through a nonsingular cosmological bounce,” JCAP 09 063, DOI [10.1088/1475-7516/2022/09/063](https://doi.org/10.1088/1475-7516/2022/09/063); Popławski (2016), Einstein–Cartan black-hole universe scenario, DOI [10.3847/0004-637X/832/2/96](https://doi.org/10.3847/0004-637X/832/2/96). Hypothesis/model studies, not observational detections.
