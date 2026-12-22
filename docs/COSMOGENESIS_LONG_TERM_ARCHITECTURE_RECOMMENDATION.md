# COSMOGENESIS Long-Term Architecture Recommendation

**Decision posture:** preserve the current Rust project and active Milestone 1; do not undertake a framework or language rewrite. This document recommends research architecture and contracts only. No production scientific code/config/equation changes are part of this phase.

## 1. Recommendation in brief

Keep COSMOGENESIS as a **provenance-first scientific orchestration and analysis platform** with a bounded, well-tested Newtonian structure solver and explicitly labeled semi-analytic domain models. Do not target a monolithic “Big Bang-to-life, first-principles” calculation. Do not compete with established HPC codes by recreating all their solvers on a small local CPU. Instead:

1. Preserve existing Rust crates and inspectable data contracts.
2. Strengthen reference outputs, dimensional/convergence tests and observational reproducibility.
3. Keep analytic/approximate modules but version their assumptions and calibration sets.
4. Let specialized external codes handle regimes where they are scientifically mature; exchange data through documented adapters/import formats.
5. Add new physical solvers only for a defined scientific question, after a controlled prototype demonstrates a validation gap that cannot be met by existing tools.

## 2. Layered architecture and dependency direction

```
A. Scientific metadata: units, frames, model/provenance IDs, uncertainty, references
B. Background & linear theory: FLRW, growth, external CLASS/CAMB fixtures
C. Initial conditions: spectrum/transfer/LPT/seed and resolution provenance
D. Dynamics: gravity; later optional solver interface for separately validated hydro
E. Structure analysis: FoF/SO/subhalos, cross-snapshot particle identity, statistics
F. Model layer: distinct EPS SAM / particle-lineage SAM / stellar / planetary variants
G. Observable layer: selection, light cones, mock measurements, survey likelihoods
H. Persistence & orchestration: schema, checkpoints, run manifests, adapters
I. Viewer: presentation only; cannot create or modify scientific state
```

Core contracts should be acyclic. Physics components depend on declared state interfaces, not viewer or report types. The viewer consumes immutable, versioned exports. External solver adapters must record source code/version, native settings, conversion transforms, and returned-field fidelity.

## 3. Data and provenance contracts (design recommendation)

For each run: immutable manifest with canonical input config hash, code revision, dependency/tool versions, compiler/build flags, RNG/seed/phase policy, input dataset checksums/license, solver and numerical tolerances, units/frame/velocity convention, output cadence and hardware. For each field/object, attach origin class: measured input, solver-calculated, derived catalog, calibrated model, statistical sample, imported external product, unavailable. Preserve derivation graph and uncertainty/source links.

Model pathways remain type-distinct in data and UI: `statistical_eps_sam`, `particle_lineage_sam`, `resolved_nbody`, `hydro_simulation`, `external_catalog`, `presentation_only`. Never auto-merge by matching names or approximate positions. Path A labels are a strong model for provenance and should be preserved.

## 4. Scientific interfaces

- **Cosmology context:** parameter set, species, equation of state, units and validity domain; immutable per run.
- **State/time:** explicit cosmic time/scale factor, sample/event cadence, integrator state and dense-output capability flag. Absence of dense output means no continuous trajectory API.
- **Gravity:** force operator returns acceleration/potential and diagnostics with documented periodic Green's function, softening and residual; solver selection stays explicit.
- **Structure catalog:** halo definition/center/overdensity/particle IDs and completeness threshold are part of schema, not hidden constants.
- **Lineage:** temporal edges include shared particle counts/fractions/merit, ambiguity/branching, skipped snapshots and algorithm version. A separate galaxy-identity bridge requires actual model-specific rules and uncertainty; halo merger is not galaxy merger.
- **Subgrid model:** reservoir state, parameters, calibration/training observables and held-out tests are explicit. Make EPS and particle-driven host histories separate implementations.
- **Observable:** instrument/filter, redshift selection, mask/completeness, noise, measurement pipeline and covariance. Compare predictions in observable space rather than raw latent simulation quantities.

## 5. External solver and data interoperability

Prefer one-way, reproducible adapters initially: read CLASS/CAMB transfer outputs; compare against pinned reference spectra; ingest GADGET/AREPO/SWIFT/RAMSES/ENZO/IllustrisTNG/EAGLE/Abacus products; export halo/galaxy histories to analysis formats. Use established formats (HDF5/Gadget snapshots, ASDF where applicable, FITS catalogs, common halo/merger-tree conventions) only with explicit unit conversions. Do not build a bespoke binary stack before an identified need. Keep adapters optional and tested on small public fixtures.

For local algorithm research, use external direct-summation truth sets on small N, standard hydro test suites if a hydro prototype is ever approved, CAMB/CLASS spectra fixtures, and public reference catalogs. The adapter should never imply the imported external output was generated by the project.

## 6. Scalability policy

Current workspace can support a serious small-scale research and reproducibility platform. Flagship simulations require HPC storage, parallel IO, MPI/GPU strategy, workflow scheduling, analysis/covariance production and collaboration-level verification. Do not promise trillion-particle scale based on asymptotic algorithm names. Any scalability claim must include weak/strong scaling curves at fixed error, representative clustering, memory/communication/IO and output cost.

If a future HPC simulation is required, evaluate external code selection or a separately scoped solver study first. Language choice is secondary to numerical tests, domain expertise, maintained code, validation and researcher support.

## 7. Governance and change control

Scientific changes require: hypothesis/change request; reference equations/conventions; source papers; baseline output checksums; isolated research branch/config; independent review; tests and convergence; new calibration/data provenance; migration and release note. No defaults change because a preprint or one dataset “looks better.” Research flags should be explicitly experimental; stable defaults require evidence and user-visible release notes.

Maintain separate ledgers: (a) scientific model validity, (b) numerical verification, (c) software reliability, (d) observational validation, (e) product/UI semantics. A pass in one ledger cannot substitute for another.
