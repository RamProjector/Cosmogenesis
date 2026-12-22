# Cross-document consistency and implementation evidence matrix

Audit date 2026-12-16. A source path is a traceable inspection target, not proof of scientific validation. Maturity labels: **implemented surface** = code exists; **scaffold** = API/module exists but incomplete or no-op; **validated** = specific tests/benchmarks demonstrate stated behavior (only where evidence was inspected); **research/plan** = not established in code.

## Cross-document consistency

| Topic | Documents to align | Finding / required wording |
|---|---|---|
| Parameter baselines | Scientific Foundation; Physics Reference; Observational Constraints; Open Science | Maintain distinction among fixed project defaults, Planck model-conditioned inference, and alternative parameter fits. No parameter change from audit. |
| DESI evolving DE | Foundation; Observational Constraints; Open Science; Roadmap | Results depend on dataset combination/model/prior; never summarize as decisive discovery. Pin each paper's publication/status and combination. |
| JWST early sources | Observational Constraints; Open Science; Foundation | Measurements (spectrum/redshift) separated from inferred masses, number densities, source identities and formation scenarios. |
| Spin asymmetry | Observational Constraints; Open Science | Preserve competing positive/null results; image handedness classification is not a direct spin-vector measurement. |
| Comoving gravity | Physics Reference; implementation gap; architecture docs | State p=a² xdot=a vpec and identify potential normalization explicitly; match solver convention. Physics Reference corrected in section 6. |
| Code vs suite vs dataset | Research Code Comparison; Numerical Methods; roadmap | GADGET/AREPO/etc are codes; EAGLE/TNG/Millennium/AbacusSummit are projects/data suites with methods, releases and terms. Avoid single-category “software” language. |
| Capability vs validated result | Implementation Gap; Roadmap; long-term recommendation | “Implemented” must not imply scientifically validated, converged, calibrated, or production-ready. Cite exact test and target. |
| Roadmap readiness | Roadmap; implementation gap; architecture recommendation | Gating is useful, but resource estimates and acceptance evidence must be supplied before authorization. |

## Source-to-implementation evidence matrix

| Capability/document claim | Source path / route | Evidence inspected | Status and limitation |
|---|---|---|---|
| Friedmann background | `crates/cosmogenesis-cosmology/src/friedmann.rs::e_squared`, `dimensionless_hubble`, `hubble_rate` | Formula implementation read; expansion parameterized by current params | Implemented surface. This audit did not run crate tests or compare against CLASS/CAMB reference grids. |
| Linear growth | `crates/cosmogenesis-cosmology/src/growth.rs::growth_rhs`, `integrate_segment` | Riccati equation and fixed-step RK4 in ln(a) inspected | Implemented surface. Not evidence for scale-dependent growth, precision guarantees, or external benchmark. |
| Gaussian 3D IC | `crates/cosmogenesis-initial-conditions/src/zeldovich3d.rs::generate_gaussian_zeldovich_3d`, `transfer.rs` | Identified previously; not rerun here | Implemented 1LPT path per project analysis; transfer/normalization and power-spectrum validation claims need specific tests and tolerance evidence. |
| Comoving state and KDK | `crates/cosmogenesis-gravity/src/comoving.rs`; related `integrator.rs`, `ewald.rs`, `pm.rs`, `pppm.rs` | Convention comments and module paths inspected | Implemented surfaces. No force-convergence, energy-drift or cross-solver accuracy run in this audit. |
| Direct gravity | `crates/cosmogenesis-gravity/src/direct.rs` | Source path confirmed | Reference implementation candidate; no scaling or accuracy benchmark verified. |
| Engine operators | `crates/cosmogenesis-engine/src/operators.rs` | Earlier source scan identified Hydro scaffolding/no-op | Scaffold, not operational hydrodynamics. Do not describe as gas dynamics capability. |
| Halo FoF and lineage | `crates/cosmogenesis-structure/src/fof.rs`, `lineage.rs` | Paths confirmed in prior source listing | Implemented surface; particle-overlap tracking is not a statistical EPS tree or externally validated merger-tree product. |
| Path A galaxy model | `crates/cosmogenesis-universe/src/path_a.rs`, galaxies crate | Earlier analysis: one central semi-analytic galaxy sampled on FoF lineage | Research implementation/simplified model; not resolved hydro or continuous galaxy trajectory. Calibration and held-out validation not established here. |
| Viewer | `crates/cosmogenesis-viewer/src/app.rs`, `server.rs`, `scene.rs`, `www` | Paths confirmed | UI/runtime route exists; no scientific inference claim should be based on visualization alone. |

**Execution/test evidence boundary:** No `cargo test`, end-to-end simulation, benchmark, acceptance suite or scientific validation run was performed for this audit. Consequently, the matrix does not claim tests passed. Before a document calls a feature “validated,” attach the command, commit/build identity, test names, input/reference dataset, metric and tolerance, output artifact path, and known failure modes. Preserve existing M1 report/evidence unchanged.
