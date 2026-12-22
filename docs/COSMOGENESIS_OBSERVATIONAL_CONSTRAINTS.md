# COSMOGENESIS Observational Constraints and Dataset Feasibility

**Status cutoff:** 2026-12-16. Numerical values are tied to named model/data combinations. Material appearing after the cutoff is intentionally excluded. “Observable” means instrument-level signal or catalog measurement; derived masses, ages, cosmological parameters and physical explanations add model assumptions.

## 1. Cosmology anchor datasets

| Dataset/probe | Direct measurement | Inference and status | Feasibility / pitfalls |
|---|---|---|---|
| Planck 2018 CMB | Temperature/polarization maps and lensing-related products over sky; likelihood products. | Base flat ΛCDM: Ωm≈0.315±0.007, H0≈67.4±0.5, σ8≈0.811±0.006 (68%); derived conditional on model/likelihood. Supports base ΛCDM well, not proof of every assumption [1]. | Official likelihood, code/version, masks, foregrounds, nuisance priors and covariance; importing a quoted parameter is not a likelihood fit. |
| DESI DR1 BAO | BAO distance ratios from >6M tracers across z~0.1–4.2. | BAO alone broadly ΛCDM-compatible; combinations with CMB/SNe in w0-wa give ~2.5–3.9σ depending on SN sample. Suggestive and combination-dependent [2]. | Public data/release products and covariance; must use exact covariance, tracer selection, sound-horizon assumptions. |
| DESI DR2 BAO | BAO from >14M galaxy/quasar tracers plus Lyα forest; 3-year survey [3]. | Published 2025 analysis: ~3.1σ w0-wa preference with CMB; 2.8–4.2σ with different SN compilations. Fit preference, not established discovery. Later 2026 combinations and calibration revisions underscore sensitivity [4]. | Public cosmology chains/covariance; underlying spectra not all public as of official DESI docs consulted. Feasible background likelihood only if validated data products used. |
| DES Y3 weak lensing/clustering | 5000 deg² imaging; shear, galaxy clustering, galaxy-galaxy lensing. | 3x2pt ΛCDM S8=0.776±0.017, Ωm=0.339 +0.032/−0.031; consistent with Planck prediction in paper's test; nuisance/photometric-z/shear calibration matter [5]. | Large catalogs, masks, photo-z and covariance; ingest published likelihood/summary rather than recalculate from raw images initially. |
| DES Y6 / evolving DE analyses | Completed survey's shear/clustering/SN/BAO products are released over time. | DES Collaboration's official page reports Y6 3x2pt+DESI DR2+CMB CPL preference ~3.0σ; parameters depend on combination and analysis [6]. | Use official paper/covariance/likelihood, not secondary headline. Check overlap/correlations and calibration versions. |
| BBN abundance data | Spectral abundance measurements of primordial/deuterium systems and metal-poor stars; CMB baryon density. | D and He generally concordant with standard BBN; Li-7 discrepancy unresolved. Abundance determination has astrophysical/systematic error [7]. | A separate homogeneous reaction network plus abundance likelihood, not particle field. Data/sample selection and nuclear-rate uncertainties essential. |
| Type Ia SN | Light curves, spectra, redshifts and calibrated distance moduli/covariances. | Expansion history constraints are relative distance-calibration/model inferences; SN compilation/calibration choice can shift w0-wa significance [3,4]. | Use complete sample covariance, calibration version, selection and low-z peculiar velocities. Avoid counting same SN or shared calibration as independent. |
| CMB lensing / cosmic shear | Lensing reconstruction/shear correlations. | Matter clustering and geometry inferred with nonlinear/baryonic modeling; S8 “tension” is probe/model comparison, not direct evidence of new physics by itself. | Scale cuts, baryonic feedback and intrinsic alignment are first-order choices. |

## 2. Large-scale catalogs and practical use

- **SDSS:** imaging/spectroscopy, redshifts, galaxy clustering and spectra across DRs. DR20 release listed by SDSS in July 2026; choose release and targeting/selection documentation for the exact analysis. Useful for local luminosity/mass functions, environment and spectroscopic validation; not a uniform all-sky complete census [8].
- **DESI:** DR1 is public; DR2 cosmology chains/products were made public in 2025, but official documentation consulted says underlying DR2 spectra/redshifts are not yet fully released. Suitable for reproducing official BAO parameter-chain results, not yet unrestricted full-catalog analysis [9].
- **JADES/JWST:** imaging and NIRSpec spectra; MAST lists DR4 (Oct 2026) as a re-reduction with robust redshifts for 3,297 galaxies and superseding much prior spectroscopy [10]. Highly valuable high-z individual/census constraints, but deep fields have small sky area, selection and cosmic variance. SED-derived masses/SFR/dust remain model dependent.
- **Planck/ACT/SPT:** CMB temperature/polarization/lensing likelihoods; data and likelihood releases need exact version, masks, foreground and covariance configuration.
- **Cluster lensing/X-ray/SZ:** constraints on cluster mass, gas and concentration use calibration (hydrostatic bias, lens models, temperature, selection), not just visible morphology.
- **Galaxy spin catalogs:** binary handedness is algorithmically annotated from images, not directly measured angular-momentum vectors for arbitrary galaxies. Use independent classification, mirroring tests, footprint/selection models, blind analyses and pre-registered multipole statistic.

## 3. Recent object claims: measurement versus interpretation

### MoM-z14
Published in The Open Journal of Astrophysics in 2026 after 2025 preprint. JWST/NIRSpec spectrum supports \(z_{spec}=14.44\pm0.02\) via Lyman break and several ~3σ UV lines; observed photons correspond to ~280 Myr after Big Bang under adopted cosmology. Its bright abundance in a ~350 arcmin² survey is estimated >100x pre-JWST consensus predictions with large asymmetric uncertainty. The redshift is observationally strong; abundance, stellar mass, age, SFR, IMF/metallicity and required efficiency are inference/model/selection dependent. Compact morphology suggests UV is not AGN-dominated, but does not alone settle the population physics [11].

### XLSSC 122
X-ray/SZ observations establish a high-redshift cluster around z≈1.99 with temperature/metallicity and model-derived mass. JWST strong-lensing arcs in 2025 support an unusually concentrated core under lens reconstruction and profile assumptions. It is one cluster; its concentration is sensitive to lens model, projection, baryons and halo definition, not a cosmological verdict [12,13].

### GLIMPSE-17775 and “black-hole star” terminology
JWST spectroscopy places GLIMPSE-17775 near z≈3.501; the published analysis interprets many lines as a dense gas cocoon and infers black-hole mass/Eddington ratio under radiative-transfer/line and lensing assumptions. “Black-hole star” is a nickname for a proposed accretion-powered source, not a claim of normal stellar fusion by a black hole. No direct horizon image or model-independent mass measurement follows from the nickname [14].

### Galaxy-spin asymmetry
Shamir papers report dipole/monopole-like imbalances from algorithmic spiral-arm handedness, including JWST samples. Independent Bayesian analyses by Patel & Desmond and Stiskalek & Desmond find no significant multipole anisotropy (up to ℓ=2) across their examined public datasets, and identify statistical/selection/classification concerns; Shamir published a methodological rebuttal. These are disputed analyses of annotated catalogs, not a settled violation of isotropy. Preregistered blind analyses and independent annotations are required [15].

### PBHs and bounce/black-hole cosmogenesis
PBH mass windows are constrained by evaporation, lensing, accretion and dynamical/thermal effects, but exclusion strength depends on PBH mass function and astrophysical assumptions; do not present a single universal excluded interval [16]. Black-hole/bounce papers are theoretical solutions or numerical experiments contingent on exotic matter, torsion or energy-condition assumptions; no observation establishes our Universe was born inside a black hole [17].

## 4. Evaluation harness for project outputs

| Local output | Candidate observable | Data/likelihood | Main systematics | Initial feasibility |
|---|---|---|---|---|
| H(a), distances, age | CMB acoustic scale, BAO distance ratios, SN distances | Planck compressed/full likelihood; official DESI BAO covariance; SN covariance | sound horizon, calibration, curvature, model priors | High for reproducing published summaries; independent likelihood implementation needs tests. |
| Linear growth/P(k) | CMB lensing, RSD, galaxy clustering, weak lensing | CLASS/CAMB and survey likelihoods; emulator where appropriate | nonlinear/baryonic corrections, bias, covariance | Medium; compare linear range first. |
| Halo mass function / clustering | SDSS/DESI clustering, cluster abundances, lensing | catalog selection and mass-observable relation | halo definition, completeness, neutrinos, baryon effects | Medium with faithful mock survey/selection; avoid direct catalog histogram equivalence. |
| Galaxy demographics | UV/optical stellar mass, luminosity functions, size/color/SFR | SDSS, DES, JADES, TNG/EAGLE public catalogs | IMF, SED fitting, dust, completeness, calibration | Medium for model comparison; high-z masses very uncertain. |
| Early galaxies | Spectroscopic redshift, UV LF, line ratios, size | JADES/MoM official products | small area, cosmic variance, SED/IMF, nebular emission, lensing | Feasible for forward models only with selection and measurement simulation. |
| Clusters | X-ray temperature, SZ, lensing mass/concentration | XLSSC 122 and samples | hydrostatic bias, projection, lens model, selection | One-object case study only; population constraints require sample. |
| Galaxy spin | handedness counts/dipole | public annotated images + independent labels | mirror bias, orientation, footprint, multiple-testing, classification | Feasible as reproducibility study, not cosmological constraint absent robust independent signal. |
| BBN | D/H, He, Li abundances | PDG/primary abundance papers and nuclear rates | chemical evolution, stellar depletion, line models, rates | Separate ODE research module, not present particle simulation. |

## 5. Recommended evidence discipline

Every record should include raw product/version, direct observable, derived quantities and assumed model separately; likelihood/covariance; selection function; errors (statistical and systematic); publication status/date; sample size/area/redshift; alternative analyses; and whether the local simulator predicts the same observable. Use publication date rather than only preprint date. Do not reverse-engineer cosmology from one dramatic source or compare model-derived stellar mass as though it were a spectrum measurement.

## 6. Sources

1. Planck Collaboration VI (2020), [A&A 641 A6](https://doi.org/10.1051/0004-6361/201833910).
2. DESI Collaboration (2025), [JCAP 02 021 / arXiv:2404.03002](https://arxiv.org/abs/2404.03002).
3. DESI DR2 Results II (2025), [PRD 112 083515](https://doi.org/10.1103/tr6y-kpc6), official [DR2 papers](https://data.desi.lbl.gov/doc/papers/dr2/).
4. Lozano Torres (2026), “Dynamical dark energy from DESI DR2 and DES Year 6 BAO, supernovae, and cosmic chronometers,” [MNRAS stag1607](https://doi.org/10.1093/mnras/stag1607); DES Collaboration, [Y6 cosmology papers](https://www.darkenergysurvey.org/des-y6-cosmology-results-papers/).
5. DES Collaboration Y3 (2022), [PRD 105 023520](https://doi.org/10.1103/PhysRevD.105.023520).
6. [DES Y6 official papers](https://www.darkenergysurvey.org/des-y6-cosmology-results-papers/), current page consulted 2026-12-16.
7. PDG 2024, [Big Bang Nucleosynthesis review](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-bbang-nucleosynthesis.pdf).
8. [SDSS data release publication index](https://www.sdss.org/science/publications/data-release-publications/).
9. [DESI data docs](https://data.desi.lbl.gov/doc/), including published DR2 chains and stated data-release status.
10. [JADES MAST official page](https://archive.stsci.edu/hlsp/jades), DR4 page last updated 2026-10-12.
11. Naidu et al. 2026, [Open Journal of Astrophysics 9, 156033](https://doi.org/10.33232/001c.156033), MoM-z14.
12. Mantz et al. 2018, [A&A 620 A2](https://doi.org/10.1051/0004-6361/201630096), XLSSC 122 X-ray/SZ.
13. Finner et al. 2025, [ApJL 994 L35](https://doi.org/10.3847/2041-8213/ae1d80), XLSSC 122 lensing.
14. Kokorev et al. 2026, [ApJ 1004](https://doi.org/10.3847/1538-4357/ae4ed7), GLIMPSE-17775.
15. Shamir 2024, [PASA 41 e038](https://doi.org/10.1017/pasa.2024.20); Shamir 2025, [MNRAS 538](https://doi.org/10.1093/mnras/staf292); Patel & Desmond 2024, [MNRAS 534, 1553](https://doi.org/10.1093/mnras/stae2158); Stiskalek & Desmond 2024, [RNAAS 8, 281](https://doi.org/10.3847/2515-5172/ad8fb1); Shamir response [arXiv:2411.08723](https://arxiv.org/abs/2411.08723) is a preprint rebuttal.
16. Gorton & Green 2024, [SciPost Phys. 17, 032](https://scipost.org/SciPostPhys.17.2.032).
17. Corman, East & Ripley 2022, [JCAP 09 063](https://doi.org/10.1088/1475-7516/2022/09/063); Popławski 2016, [ApJ 832, 96](https://doi.org/10.3847/0004-637X/832/2/96).
