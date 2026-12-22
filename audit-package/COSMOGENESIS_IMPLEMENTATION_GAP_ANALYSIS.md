# COSMOGENESIS Implementation Gap Analysis

**Audit date:** 2026-12-16. Source-verified against the checked-out Rust workspace; this is documentation only. No scientific source, equations, constants, defaults, or production configuration were modified in this research phase. Milestone 1 changes and evidence are preserved.

## 1. Evidence and maturity definitions

Audit evidence uses current source and project docs; existing tests/validation corroborate execution but do not independently validate physical truth. Labels:

- **Working numerical component:** implementation and targeted tests exist for stated bounded task.
- **Approximate/model:** explicit closure/parameterization, not resolved first-principles physics.
- **Partial:** core path exists with important scope/accuracy omissions.
- **Not implemented:** no executable solver/module for claimed physics.
- **Unverified for science:** code may run, but no sufficient external validation/convergence evidence.

## 2. Actual scientific execution path

1. `cosmogenesis-initial-conditions/src/zeldovich3d.rs::generate_gaussian_zeldovich_3d` builds a Hermitian Gaussian field from analytic Eisenstein–Hu 1998 transfer and σ8 normalization, then **1LPT/Zel'dovich only**, and outputs peculiar velocity or canonical comoving momentum. Source comments explicitly document combined-matter transfer, no baryon/CDM relative velocity and 1LPT limitation.
2. `cosmogenesis-gravity` provides isolated direct O(N²), periodic Ewald, 3D FFT PM and hybrid P³M; comoving state stores canonical p=a v_pec, and drift/kick integrals are supplied by cosmology. This is a bounded Newtonian weak-field solver family, not full GR.
3. `cosmogenesis-engine` executes KDK and operator scheduler. `OperatorKind::Hydro` exists as an extension point but does not supply a gas solver; `operators.rs` documents empty scheduler/run-loop no-op and Hydro operator no-op. Do not report hydrodynamics, cooling, chemistry or feedback as currently simulated simply because the enum categories exist.
4. `cosmogenesis-structure/src/fof.rs` is a per-snapshot FoF finder with membership IDs, periodic handling and binding-related calculation. `lineage.rs` now constructs deterministic particle-overlap links/events between compatible catalogs; it uses actual shared ParticleIds, and explicitly is not continuous trajectory interpolation. Full time resolution is only the supplied snapshots.
5. The legacy `cosmogenesis-universe` EPS operator route is separate from Path A. Path A in `path_a.rs` evolves single central semi-analytic galaxy reservoirs over measured FoF lineage samples. It consumes halo mass growth and a configured baryon fraction; it does not resolve gas, satellites, galaxy mergers, stellar dynamics, or continuous positions. It records FoF COM with explicit host-centre-tracking-approximation provenance and sampled-state semantics. It is still a SAM, not a resolved hydrodynamic galaxy. Galaxy mergers are not inferred from halo merger edges.
6. Viewer `app.rs/server.rs/scene.rs/www/app.html` loads saved Path A history and exposes `/api/trajectory?category=galaxy&id=...`; only saved states are returned, interpolation is none, and rendering is presentation. Preserve the existing Milestone 1 browser evidence and its incompleteness status.
7. Stars, planets and geology crates contain specialized parameterized/SAM modules; they are not fully causally connected resolved outcomes of the particle-resolved universe. The existing limitations document explicitly calls much of this an approximate multi-scale chain.

## 3. Capability matrix

| Domain | Current state | Maturity | Gap / honest claim |
|---|---|---|---|
| FLRW background and distances | `cosmogenesis-cosmology` background integrals, distances, growth | Working component; bounded reference cosmology | Verify all outputs against independent reference and model-specific likelihood; does not make constants observations. |
| Linear transfer / IC | Analytic EH98; σ8; Gaussian 3D; 1LPT; phase-matched seed option | Partial | Not CAMB/CLASS Boltzmann transfer; no 2LPT, separate baryon/CDM modes or transfer uncertainty chain. |
| Periodic gravity | Ewald, PM, P³M; KDK; Layzer–Irvine diagnostic | Working numerical components | Force residual/convergence and target-N performance must be reported; no TreePM/FMM/Barnes-Hut in the audited module. |
| Relativity | Homogeneous FLRW background plus Newtonian sub-horizon dynamics | Not full GR/NR | No evolving metric, constraint solve, relativistic sources, black-hole spacetime or gravitational waves. |
| Recombination/thermal history | Existing Peebles-era hydrogen/Compton treatment per limits docs | Approximate | Does not claim HyRec/CosmoRec-level 0.1% precision, complete helium/radiative transfer, or BBN network. |
| BBN | composition/reference accounting | Not a dynamical nuclear network | No time-integrated reaction network or abundance likelihood. |
| Gas hydro/MHD/radiation | Operator enum scaffolding only | Not implemented | No SPH, FV mesh, AMR hydro, MHD or radiation transport. |
| FoF / structure | Deterministic snapshot catalog, plus M1 lineage | Working bounded analysis | FoF mass/COM are algorithm-defined; no general subhalo finder, potential-minimum estimator guarantee, or dense-output physical trajectories. |
| Halo history | Particle-overlap lineage between actual catalog memberships | Working sampled identity relation | Cadence can miss events; merger/fragmentation graph ambiguity remains explicit; does not imply galaxy merger. |
| Galaxy formation | Single-zone semi-analytic evolution; Path A uses measured lineage host samples | Approximate model, causally anchored | No resolved baryonic fluid; subgrid recipes and host mass-growth assumptions; no satellites/mergers/orbits. Legacy EPS remains a separate statistical pathway. |
| Stellar evolution | Parametric stellar/population modules | Approximate | Not 1D stellar-structure solver or star-by-star cosmological population. |
| Planet formation | Semi-analytic disk/formation and orbital modules | Approximate | No resolved protoplanetary radiation-MHD disk or unique formation route. |
| Planet interior/geology | Layered/1D parameterized models | Approximate | Inputs and thermal/geochemical histories uncertain; no Earth-calibrated full evolution claim. |
| Observational inference | Data export and analysis tools exist | Partial/not a validated likelihood suite | No demonstrated end-to-end survey forward model, covariance likelihood or posterior inference against current datasets. |
| Visualization | CPU rasterizer/viewer and inspectable saved samples | Working presentation | Not physical continuous evolution; procedural assets are not scientific evidence. |

## 4. Source-specific audit notes

- **Cosmology/initial conditions:** the 3D IC docstring is unusually explicit and useful: it states variance convention, displacement formula, velocity convention, and known 1LPT limitation. Do not relabel analytic EH98 as a Boltzmann calculation.
- **Gravity conventions:** `cosmogenesis-gravity/src/lib.rs` declares p=a vpec=a² xdot. It has Ewald/PM/P³M dynamic dispatch. This is the key place for any future independent dimensional derivation and no-double-Hubble audit.
- **Halo and galaxy bridge:** `lineage.rs` uses intersections of actual member IDs; `path_a.rs` constructs `HostHalo` records from actual measured halo mass/redshift/proper virial-radius proxy and computes SAM increments. Its own serialized pathway and `position_provenance` are explicit. The FoF center remains mass-weighted COM; never silently upgrade to potential minimum.
- **Time sampling:** per-snapshot catalog lineage and viewer state history do not imply integration between outputs. Galaxy evolution is stepped between available samples using time/mass increments; when saved output is shown, it is an actual model state at that cadence.
- **Scientific calibrations:** galaxy cooling, Kennicutt–Schmidt star formation, recycling, SN reheating/ejection and SMBH growth in `galaxies/src/evolve.rs` are semi-analytic prescriptions. Exact internal budget closure verifies bookkeeping, not that the prescription is Nature’s unique law.
- **Scheduler:** comments in engine describe canonical ordering and elapsed cadence, but operators’ scientific behavior must be verified individually. A trait/enum is an interface, not a capability.

## 5. Maturity and risk ranking

1. **Highest scientific risk:** conflating EPS trees with particle-derived histories; representing modeled reservoirs/objects as resolved baryons; implying continuous physical trajectory from saved states; treating COM as potential minimum; claiming hydro/feedback absent from code.
2. **High validation risk:** analytic transfer and 1LPT at high precision; force-solver error versus scale; FoF definitions and temporal cadence; SAM calibrations/degeneracies.
3. **High product risk:** no complete observational forward model/likelihood suite, limited resource constraints, large-scale hydro infeasible without HPC and a validation program.
4. **Low engineering risk, valuable early:** source/version provenance, schema/cadence clarity, external reference fixtures, per-observable convergence reports and ingestion of public catalogs.

## 6. What this audit does not certify

This is not an independent derivation or numerical replication of every scientific equation. Existing workspace docs and tests are valuable project evidence, not peer review. Benchmark data are not comparable to external flagship-code claims without same hardware, IC, accuracy target and measurement boundary. Latest M1 completion does not close the full milestone: as recorded, the 13-case galaxy matrix and full acceptance gates remain outstanding. The work here does not alter or supersede M1 evidence.
