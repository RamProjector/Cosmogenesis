# COSMOGENESIS Evidence-Backed Research Roadmap

**Research roadmap only.** This phase does not change physical equations, cosmological constants, solver defaults, production configurations or scientific source code. It does not undo active Milestone 1. Tasks below become implementation only through later explicit approval and standard validation.

## 1. Decision rules

- Every phase starts with a scientific question, target observable, acceptance metric, sources/data, owner and resource estimate.
- Use external established tools when their validated scope matches; do not reimplement without a demonstrated need.
- Separate numerical verification, physical-model validation and observational inference.
- Preserve EPS vs particle-lineage vs resolved pathways; do not fabricate data or upgrade provenance.
- No benchmark claim without comparable workload and accuracy.

## 2. Staged sequence

| Stage | Work product / questions | Evidence and acceptance gate | Cost / risk |
|---|---|---|---|
| **R0: Research baseline and source audit** (current) | Nine-document collection; exact source paths/claims; citation ledger; no code/config changes. | All nine docs; line-level audit; contradictions/status/date labels; workspace status checked. | Low compute; researcher time, citation/version risk. |
| **R1: Reproducibility & provenance** | Identify run manifests, equation/unit conventions, seed/phase, cadence, catalog definitions; list gaps and schema proposal. | Re-run reference commands on unchanged config; metadata completeness audit on one representative run; no physics diffs. | Low-to-medium; storage/I/O and migration risk later. |
| **R2: External numerical reference suite** | Pin independent background/growth, transfer/P(k), distance and small-N force references (CLASS/CAMB, analytic limits/direct gravity). | Automated fixtures with version/cosmology/precision; residual-by-scale reports; no default change. | Low; library/data licensing and convention mismatch. |
| **R3: Observational feasibility pilot** | Reproduce one published BAO/cosmology summary from public data and covariance; separately analyze one local structure statistic. | Independently reproduce within declared likelihood/sampling tolerance; selection, covariance, parameter assumptions recorded. | Medium CPU; high statistical-systematic risk. |
| **R4: Structure and identity validation** | Evaluate FoF definition, snapshot cadence, overlap lineage/dropouts, ambiguous graphs and center definitions on controlled and public fixtures. | Injected merger/split/temporary-dropout cases; particle truth; catalog definition sensitivity; no fabricated continuous tracks. | Medium; algorithmic interpretation risk. |
| **R5: SAM pathway evaluation** | Sensitivity/degeneracy analysis for existing Path A and EPS pathways, calibration/held-out observable strategy. | Publish parameter ensemble and mass/baryon/metal budget audit; label calibrated vs held-out outputs. Do not assert galaxy realism from bookkeeping alone. | Medium-to-high due model choices. |
| **R6: External catalog/solver interoperability** | Read-only import adapters for a single well-scoped public dataset (e.g., TNG or Abacus) and common conventions; compare common statistics. | Checksummed fixture, unit/schema round-trip, no source data misattribution; matched-volume/resolution/statistic report. | Medium engineering/storage; data scale and licensing. |
| **R7: Hydro feasibility study (decision gate, not commitment)** | Define one science case unresolved by SAM; compare public hydro simulation and one standard test; estimate HPC, data, validation and collaborators. | Written go/no-go. If proceeding, prototype isolated research implementation or use an external code; require standard shock/mixing/convergence tests and independent review. | High; major numerical/scientific scope risk. |
| **R8: Early-galaxy forward model (optional)** | Test MoM/JADES-like UV luminosity/spectra against selection and measurement pipeline, retaining mass/IMF/SED uncertainties. | Mock observable distributions and selection completeness; compare with published likelihood/catalog; report sample variance and alternatives. | High analysis effort; model/data uncertainty. |
| **R9: New physics alternatives (optional, independent)** | Only after baseline likelihood harness: one well-defined parameterized alternative at a time (w0-wa, neutrino or dark matter variant). | Public likelihood, priors, posterior predictive checks, complexity/evidence analysis and independent reproduction. Never promote from visual output. | High inference expertise; prior/model dependence. |

## 3. Recommended priority order

1. Complete this source-based research set and verify current project status without overwriting M1 or untracked evidence.
2. Reproducible reference outputs and unit/provenance contracts; these improve every future scientific result at relatively low compute cost.
3. A narrow observational-likelihood pilot using official public products before any additional physics breadth.
4. Catalog identity and center/cadence validation; these directly determine whether Path A claims are supportable.
5. Sensitivity/held-out checks for SAM recipes.
6. Evaluate external-code interoperability before contemplating a new hydro engine.
7. Defer full GR, radiation-MHD, explicit star-by-star galaxy populations, PBH formation and planet/biology end-to-end until a specific data-discriminated question and resources exist.

## 4. Explicit non-goals until separately justified

- No inflation/quantum-gravity “simulation from t=0”.
- No automatic 2LPT, w(a), cosmological constant, transfer-function, timestep or solver-default change as part of documentation.
- No promotion of EPS trees to particle lineage or the converse.
- No hydro/feedback claims from `OperatorKind` placeholders.
- No synthetic galaxies/satellites/mergers/orbits to fill missing observational data.
- No AI-generated/new-physics mechanisms used as scientific model input absent peer-reviewed derivation and an observable discriminator.
- No promise of flagship/HPC code scale from local CPU measurements.

## 5. Review cadence and stopping criteria

At each stage gate, state “proceed,” “revise,” or “stop” with evidence and exact resource estimate. Stop a branch if validation is not met, observable is not identifiable, required data are inaccessible, error is dominated by unconstrained model form, or the work duplicates a mature external capability without an advantage. Reassess literature and official release status at the start of any later phase; fast-changing DESI/JWST conclusions need current-source checks.
