# COSMOGENESIS — Universe Formation Master Plan

**Authority:** source-verified planning document, audit date 2026-12-16. This plan does not certify the simulator as a complete universe-formation model. See the companion capability matrix and evidence log. For the adopted descriptive milestone naming policy and workspace cleanup record, see `MILESTONE_NAMING.md` and `WORKSPACE_CLEANUP_AND_NAMING_PROPOSAL.md`. Generated UI review artifacts were removed at user request; legacy data paths remain for compatibility.

## Objective and scope

Evolve a finite, periodic computational volume from a documented finite-redshift initial state. The box is a numerical domain, not the physical edge of the universe. Keep the CPU path valid. The Rust engine owns physical state; browser/native visualization is read-only presentation.

Causal target: cosmological background and primordial perturbation model → initial particle/field state → collisionless structure → gas → cooling/chemistry → star formation and feedback → galaxies and stellar populations → local planetary disks and planetary evolution. Downstream levels are gated by upstream models and provenance; no object is admitted as naturally produced without traceable inputs.

## Verified current execution path

1. `configs/planck_lcdm_box.toml` and `configs/default_universe.toml` supply the flat reference cosmology; the latter explicitly states limitations (massless-neutrino approximation and constant `w=-1`). `cosmogenesis-cosmology` calculates FLRW quantities and growth.
2. `cosmogenesis-initial-conditions/src/transfer.rs` implements Eisenstein–Hu 1998 analytic fits; `zeldovich3d.rs` builds a deterministic Gaussian field and initializes with 1LPT. Source comments explicitly state combined matter transfer and lack of separate baryon/CDM relative velocity.
3. `cosmogenesis-gravity` provides direct, Ewald, PM, P³M, and KDK/comoving paths. These are Newtonian/weak-field numerical models, not full general relativity.
4. `cosmogenesis-engine` advances the simulation. The `Hydro` operator kind is an extension point, not a gas solver. Engine operator comments and `cosmogenesis-universe/src/operators.rs` explicitly describe no-op behavior for the corresponding placeholders.
5. `cosmogenesis-structure/src/fof.rs` makes per-snapshot FoF catalogs. `lineage.rs` links supplied compatible catalogs by overlapping actual particle IDs. The 2026-12-16 release test run passed 19 structure unit tests, 11 FoF tests, and 9 merger-tree tests.
6. `cosmogenesis-universe/src/path_a.rs` evolves central semi-analytic reservoirs at those sampled halo states. On 2026-12-16, the compiled `build_particle_history` example was run on `runs/stage_d/planck16`: 7 catalogs, 40 halo states, 17 links, 3 lineage events, 40 saved Path A states. Inputs were empty at z=20, 10, 5, and 2; first detected FoF halos were at z=1. This is offline post-snapshot processing, not live in-engine galaxy formation.
7. Stars, planetary systems, geology, and observation crates contain useful model components, but the complete causally coupled gas-to-star-to-planet path is not verified. See matrix.

## Scientific representation and provenance policy

Every result must be tagged as one of: **resolved/direct calculation**, **effective/subgrid model**, or **statistical/sampled representation**. `VERIFIED` means only that the narrowly stated code path and relevant tests/workflow passed; it does not mean the model is Nature's unique description or observationally validated. Use `INCONCLUSIVE` when code exists but scientific scope/validation is incomplete. Use `NOT IMPLEMENTED` where there is no functioning model.

## Milestone gates

1. **Inventory/reference integrity (current):** reconcile source, docs, and executable workflow; freeze baseline inputs; label stale docs. Gate: source citations, tests, and one runnable provenance chain.
2. **Cosmology/IC references:** pin CLASS/CAMB version and configuration; measure H(a), D(a), transfer/P(k), mode normalization and residuals. Investigate 2LPT only after reference cases.
3. **Collisionless accuracy/scaling:** matched force comparisons, force-error curves, timestep/softening/box convergence, P(k), halo resolution and cross-power/correlation validation.
4. **Zoom feasibility:** design nested ICs and boundary/long-mode validation before implementation.
5. **Hydro method decision:** literature comparison and CPU/memory estimates, bounded independent prototype, standard tests; no production integration before acceptance.
6. **Gas microphysics → star formation/feedback:** implement only after hydro acceptance; preserve conservation and model tags.
7. **Halo-to-galaxy integration:** keep Path A distinct from EPS, establish host/sample provenance, persistence and held-out population tests.
8. **Black holes/AGN; local planet pathway; observational comparison:** each separate gated milestone.

## Acceptance rule

Do not claim a milestone complete from compilation alone. Require source review, reproducible command, tests with numerical criteria, accuracy/convergence evidence at stated resolution, resource measurement, and truthful UI/export labels. The roadmap and exact checks are in `UNIVERSE_IMPLEMENTATION_ROADMAP.md` and `UNIVERSE_VALIDATION_MATRIX.md`.

## Current next milestone

Priority 0 source inventory, lineage/Path A execution verification, main stale-status reconciliation, and this document set are delivered. Priority 1 now has reproducible EH98-vs-CAMB 2.0.5 P(k) runs on nested 32/257/1,025/4,097/16,385 k grids and a separate CAMB H(z)/growth comparison at 8 redshifts. The sampled P(k) maximum stabilizes at 3.8222% on 4,097 and 16,385 points (not a continuous bound); H residual max is 2.92e-12; radial χ residual max is 6.55e-10 at z>0; growth residual max is 0.08552% at k=0.01 Mpc^-1,z=50. These are reference diagnostics, not acceptance passes. The dense-sampling option preserves default behavior and is runtime-checked. CLASS v3.4.5 was added as an independent reference: at 16,385 k samples max |P_CLASS/P_CAMB−1|=0.13905% and max |P_EH98/P_CLASS−1|=3.8627%. These are sampled diagnostics, no science threshold. Next resolve the CLASS precision sensitivity identified by default-vs-40/140-vs-80/280 runs, complete curved-distance and radiation convention audits, then establish a downstream-use-based tolerance. A targeted no-debug test run now passes the cosmology package (25 unit, 11 FLRW benchmark, 6 thermal-history tests; 0 doc tests). Gravity all-target `cargo check` passes, including a new regression test guarding against solvers that return success without marking fresh accelerations valid; runtime gravity tests are still open. This does not replace the workspace run. Remaining Priority 0 gates are a completed test/format/Clippy run and systematic cross-document sweep; the full workspace test was stopped after over 30 minutes stuck in viewer test linking with near-zero CPU, and the gravity package test separately exceeded 6 minutes in link work before termination. This environment lacks the `cargo fmt`/rustfmt component. Hydrodynamics stays NOT IMPLEMENTED until its method-selection and validation plan is approved. A standalone research gate now compares method-family trade-offs and sets H0–H5 verification prerequisites; the next step is a project-specific resource/engine-contract audit, not a production solver.
