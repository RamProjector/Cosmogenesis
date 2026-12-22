# COSMOGENESIS Research Documentation Quality Audit

**Audit date:** 2026-12-16 (Asia/Manila)  
**Scope:** Independent documentation QA of the nine COSMOGENESIS research documents listed below. Not an architecture redesign. No production physics, cosmological constants, solver defaults, active Milestone 1 implementation, or M1 evidence were changed.  
**Status:** Targeted audit completed; this is not a line-by-line peer review of every cited paper or a full numerical re-derivation. Ratings are bounded by the checks recorded here.

## Executive findings

The set is unusually strong in communicating conditional inference, numerical tradeoffs, model calibration, and maturity limits. Its highest-priority defect was a convention ambiguity in the Physics Reference's expanding-background Vlasov–Poisson equation: the displayed flat-space phase-space advection omitted scale-factor terms, while the adjacent Newtonian equation was comoving. Corrected the equation to canonical specific momentum and the potential convention documented in the Rust comoving solver. This is a documentation correction, not a code or science change.

Other important items for correction/guardrails: distinguish the peer-reviewed MoM-z14 paper from initial preprint publication dates; avoid describing AbacusSummit as solely a count of unique particles (suite total is reported as roughly 60 trillion particles); keep exact comparison scope for MUSIC vs MUSIC2-monofonIC; and do not treat GLIMPSE-17775/MoM-BH*-1 interpretations or seed mechanisms as direct measurements. Search and source checks confirm several references and status claims but do not constitute a comprehensive citation-by-citation audit.

**Disposition:** retain the nine-document architecture. Make targeted corrections and adopt the attached evidence registers. No roadmap phase is authorized by this audit; existing roadmap gates are sensible, but cost estimates are not validated by this review and require owner-level resource estimates before commitment.

## Documents reviewed

1. `COSMOGENESIS_SCIENTIFIC_FOUNDATION.md`
2. `COSMOGENESIS_PHYSICS_REFERENCE.md`
3. `COSMOGENESIS_NUMERICAL_METHODS.md`
4. `COSMOGENESIS_RESEARCH_CODE_COMPARISON.md`
5. `COSMOGENESIS_OBSERVATIONAL_CONSTRAINTS.md`
6. `COSMOGENESIS_OPEN_SCIENCE.md`
7. `COSMOGENESIS_IMPLEMENTATION_GAP_ANALYSIS.md`
8. `COSMOGENESIS_LONG_TERM_ARCHITECTURE_RECOMMENDATION.md`
9. `COSMOGENESIS_RESEARCH_ROADMAP.md`

Review included targeted reads of each file, equation/source inspection, selected primary/publisher/official source checks, and Rust source path inspection. Because the prior combined read was truncated and individual line-by-line review was not completed, mark this an independent **targeted quality audit**, not exhaustive verification.

## Research-quality assessment

| Area | Result | Evidence / limitation |
|---|---|---|
| Cosmological status language | Pass with watch item | Foundation correctly labels Planck values conditional on base ΛCDM and DESI evolving-DE preferences as combination-dependent, not discovery. Verified Planck VI and DESI DR2 Results II records. |
| JWST claims | Pass with nuanced interpretation | MoM-z14 spectrum/redshift vs derived SFR/density separated; XLSSC 122 lens-model concentration treated as inference; GLIMPSE-17775 and MoM-BH*-1 interpretations appropriately caveated. Ensure citation/version metadata complete. |
| Contested spin result | Pass | Includes opposing studies and annotation/systematic caveats; image handedness is not a direct measurement of 3D angular momentum. |
| Numerical methods | Strong overview; not a benchmark study | Tradeoffs are appropriately problem-dependent. No same-IC benchmark dataset/results produced by this audit. |
| Research-code comparisons | Strong descriptive baseline; needs per-version/licence record for reuse | Correctly distinguishes simulation codes from data releases/research programs in major cases; no recommendation to vendor a dependency is made. Do not infer current license or integration compatibility from paper descriptions. |
| Equations | One material correction made; rest targeted only | Friedmann, growth and comoving-gravity conventions spot-checked. See equation report; no blanket proof of all equations or units. |
| Implementation claims | Paths identifiable; evidence maturity must be explicit | Source tree confirms candidate modules. Tests and runtime routes need assertions at claim level; implementation matrix records evidence status, not feature completeness. |
| Roadmap | Gate logic sound; cost/prerequisites insufficiently auditable | Existing stop/proceed criteria are useful. Work-hour, compute/storage, dependency, data-access and acceptance-test estimates should be treated as TBD until independently costed. |

## Observational claim dispositions

| Claim/object | What is directly observed/reported | What remains inference or caveat | Audit disposition |
|---|---|---|---|
| Planck 2018 | CMB data and likelihood constraints | Ωm, H0, σ8 conditional on cosmological model, dataset and priors | Keep explicit base-ΛCDM conditional label. |
| DESI DR2 evolving dark energy | BAO measurements; fit comparisons | Significance depends on CMB/SN combination, covariance, calibration, parametrization and Bayesian penalty | Keep “suggestive/combination-dependent”; no discovery framing. |
| MoM-z14 | NIRSpec/prism break and reported UV-line detections; zspec 14.44 | UV luminosity, number density, SFR-history interpretation and tension depend on selection, sample and modeling | Peer-reviewed OJAp publication verified (DOI below); retain distinction between spectral evidence and inferred astrophysics. |
| XLSSC 122 | Strong-lensing imaging/arcs; z=1.98 cluster context | NFW concentration 6.3±0.5 for inner 100 kpc is lens/model/profile inference for one cluster; selection and mass-model systematics matter | Do not generalize to cosmological falsification. |
| Galaxy spin handedness | Image classifications/count statistics | Classifier, mirroring, footprint, selection, multiplicity; not direct angular momentum vectors | State disputed status and include null reanalysis. |
| GLIMPSE-17775 | JWST spectrum, reported z≈3.501 and many identified lines | Dense cocoon/accreting BH, mass and Eddington ratio follow model/line-transfer interpretation; nickname is not literal BH star | Retain clear measurement/inference distinction. |
| MoM-BH*-1 | JWST spectral features/redshift reported by paper | Embedded/enshrouded BH explanation and mass are model-dependent | Do not present as uniquely established source identity. |
| Heavy black-hole seeds/LRDs | No direct observation of seed formation | Direct-collapse, stellar-dynamical and other scenarios are competing theoretical/simulation pathways | Cite as hypotheses/models; Nature 2026 simulation is not observational proof. |

## Roadmap QA / acceptance gates

Keep the existing staged sequence and stop/revise/proceed logic. Before any phase is approved, add or confirm: (1) prerequisites with named source/API/data versions; (2) person-hours and compute/storage estimates with uncertainty; (3) concrete scientific deliverable; (4) executable acceptance tests with tolerances and reference data; (5) held-out validation separate from calibration; (6) rollback/no-change criterion; (7) license/dependency review if importing software or data. This audit does not supply reliable cost estimates. Do not elevate future capabilities into current implementation claims.
