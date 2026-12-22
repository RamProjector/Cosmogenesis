# COSMOGENESIS — Physics Capability Matrix

**Audit:** 2026-12-16. Source paths and test evidence are the basis; statuses apply only to the scoped capability in each row.

| Capability | Status | Source / executable evidence | Representation and limits |
|---|---|---|---|
| FLRW background, expansion, redshift, growth | VERIFIED | `cosmogenesis-cosmology/src/{friedmann,expansion,growth,scale_factor,redshift}.rs`; release tests: cosmology unit 25, FLRW 11 | Verified against analytic identities and project test bands; not a fresh complete CLASS/CAMB residual comparison. |
| Reference flat Planck-style parameter config | VERIFIED | `configs/default_universe.toml`, `configs/planck_lcdm_box.toml`; `parameters::planck_reference_radiation_and_closure` | Config values include H0=67.4 km s⁻¹ Mpc⁻¹ and Ωm=0.315; assumptions include massless radiation species and Λ. Not a full likelihood fit. |
| Analytic EH98 transfer + σ8 normalization | VERIFIED | `initial-conditions/src/transfer.rs`; `planck2018_transfer_function_limits_sound_horizon_and_sigma8` | Empirical fitting formula, not CLASS/CAMB; accuracy outside the documented fit domain is unverified. |
| 3-D deterministic Gaussian IC and Zel'dovich 1LPT | VERIFIED | `initial-conditions/src/{rng,zeldovich3d,ic_diagnostics}.rs`; release tests: IC unit 6, reproducibility 8 | One combined-matter transfer path; no completed 2LPT or species-relative velocity path. |
| 2LPT and nested zoom ICs | NOT IMPLEMENTED | No production 2LPT/zoom generator found in current IC sources | Research design required; MUSIC is a reference, not an imported capability. |
| Newtonian collisionless isolated direct gravity + KDK | VERIFIED | `gravity/src/{direct,integrator,state}.rs`; isolated N-body test 7 | Bounded weak-field Newtonian model; not GR. |
| Periodic Ewald, PM and P³M; comoving KDK | VERIFIED | `gravity/src/{ewald,pm,pppm,comoving,fft3d}.rs`; release tests include Ewald 6 and scalable gravity 3 (1 throughput test ignored) | Selected unit/convergence/regression tests pass; exhaustive force-error, target-scale CPU scaling, and scientific error budget remain INCONCLUSIVE. |
| CPU-only executable path | VERIFIED | Rust solver crates have no mandatory GPU dependency; CLI/viewer build and relevant release tests pass | Browser renderer can use browser graphics, but physical simulation remains Rust-side; native GUI is separate product work. |
| FoF catalog generation | VERIFIED | `structure/src/fof.rs`; 11 release FoF tests | Snapshot-defined FoF groups; group existence does not establish a resolved galaxy. No general subhalo capability asserted. |
| Particle-overlap halo lineage | VERIFIED | `structure/src/lineage.rs`; 19 structure unit tests include lineage invariants/roundtrip | Links actual shared member IDs among supplied compatible snapshots; sparse cadence, merger/fragmentation ambiguity retained; not continuous trajectories. |
| Path A particle-hosted central SAM | VERIFIED | `universe/src/path_a.rs`; 10 universe unit tests; run `cargo run --release -p cosmogenesis-universe --example build_particle_history -- runs/stage_d/planck16 /tmp/cosmogenesis-path-a-audit` | Offline saved-catalog pathway; semi-analytic reservoirs; 40 sampled states from fixture; no resolved gas, satellites, or galaxy mergers. |
| EPS/statistical galaxy pathway | INCONCLUSIVE | Existing EPS/galaxy modules and tests; independent pathway from Path A | Statistical host populations are not measured FoF histories. Must remain separately labeled. |
| Hydrodynamics | NOT IMPLEMENTED | `engine/src/operators.rs` exposes operator scheduling; Hydro kind has no functioning gas solver | No SPH, Godunov FV, moving mesh, AMR, meshless solver, or hydro validation suite. |
| Cooling, chemistry, radiation transport, MHD | NOT IMPLEMENTED | No functional cosmological gas state evolution path identified; see operator scaffolding | No coupled gas microphysics / radiative transfer. Recombination background model is not a gas solver. |
| Star formation and stellar feedback coupled to evolving gas | NOT IMPLEMENTED | `cosmogenesis-galaxies` and `cosmogenesis-stars` model components exist, but no functioning hydro input chain | Component modules are not evidence of resolved star formation. Existing SAM recipes are effective models. |
| Stellar population/track components | INCONCLUSIVE | `cosmogenesis-stars` crate, population/track modules and tests | Effective/tabulated/statistical components; not star-by-star cosmological stellar structure evolution. |
| Black-hole seeds and AGN as causally evolved cosmic objects | NOT IMPLEMENTED | SAM has modeled SMBH reservoir fields; no separate validated seed/accretion/feedback coupling path | Do not interpret SAM BH mass as a solved black-hole spacetime or hydrodynamic AGN model. |
| Planetary disk/formation models | INCONCLUSIVE | `cosmogenesis-planetary/src/{disk,formation,planet,stability}.rs` | Effective local models; no demonstrated causal link from a simulated host star through a resolved disk. |
| Planetary interior/geology | INCONCLUSIVE | `cosmogenesis-geology/src/{interior,differentiation,thermal}.rs` | Model/scaffolding exists; complete evolved geological history not established. |
| BBN nuclear reaction network | NOT IMPLEMENTED | Composition/reference components exist; no time-integrated reaction network identified | Reference abundance accounting is not a BBN simulation. |
| Observation export and viewer | VERIFIED | `cosmogenesis-viewer`, observation adapters; prior browser scene tests | Presentation consumes Rust scene state. Viewer visuals do not create physical objects or advance physics. |
| Full observational likelihood/forward-model suite | NOT IMPLEMENTED | Existing analysis/export, no complete survey selection/covariance likelihood demonstrated | Needs dataset releases, covariance, selection and model-to-observable forward modeling. |

## Freshly run evidence (2026-12-16)

`cargo test --release -p cosmogenesis-cosmology -p cosmogenesis-initial-conditions -p cosmogenesis-gravity -p cosmogenesis-engine`: all non-ignored tests passed; one throughput benchmark remained ignored. `cargo test -p cosmogenesis-structure --release`: 39 tests passed. `cargo test -p cosmogenesis-universe --release`: 19 tests passed. `cargo test -p cosmogenesis-viewer --release --test ui_consistency`: 19 passed. The particle-history example executed against checked-in catalog fixtures and wrote checksummed lineage and Path A outputs. These are execution/regression checks, not external peer review or validation of all regimes.

## Known documentation drift

`docs/MILESTONE_1_BASELINE.md` describes a pre-M1 state without particle-overlap lineage; it is historical and superseded by current `lineage.rs` + tests. `configs/experiments/stage_d/planck32.toml` had comments saying 16³ despite `n_side=32`; this audit corrected the comment only, not model values. Full workspace tests, full cross-code reference comparisons, hydro, and observational likelihood are not certified here.
