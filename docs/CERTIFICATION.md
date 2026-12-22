# Certification — CORE_REQUIREMENTS §9 Acceptance Criteria

**Run 31 (2026-12-18), Stage C CPU-rendering & live-environment pass** (base:
Run 30; adds `cosmogenesis-viz::raster`, `cosmogenesis-viz::procedural`,
`cosmogenesis-viewer`, `tests/viz/cpu_raster.rs` `v22`–`v30`,
`tests/viewer/live_environment.rs` `w1`–`w8`; CPU benchmark
`reports/benchmarks/cpu_renderer_benchmark.md`; inspected diagnostic captures
renders/stage_c/ — local backup only).

**Run 30 (2026-12-18), Stage B observation-data certification pass** (base:
Run 28 Phase 11 + Run 29 Stage A). Each of the ten
§9 acceptance criteria is marked **satisfied (S)** with named test pins that
verify it, or **waived (W)** with the explicit reason. Every claim is scoped
to the verified models and regimes listed here and in `VALIDATION.md` /
`LIMITATIONS.md`. Pin names below are actual test names in `tests/`.

Suite legend: `cosmology/` = `c1`–`c11`, `eds_*`, `recombination_*`,
`zeldovich_*`, `matter_budget_*`, `compton_*`, `stage_b_*`;
`gravity/` = `g1`–`g13`; `structure/` = `s1`–`s11`; `matter/` = `mt1`–`mt9`;
`stellar_evolution` = `p6a`–`p6n`; `galaxies` = `p7a`–`p7l`;
`planetary_system/` = `p8a`–`p8h`; `universe/` = `u1`–`u10e`;
`storage/observation` = `o1`–`o7`; `viz/` = `v1`–`v21`;
`integration/engine_workflow.rs` = `i4*`, `g11*`,
`r4`/`r5*`, `ic_to_gravity_*`, `explicit_particles_*`, `comoving_snapshot_*`;
`validation/reference_suite.rs` = `val1`–`val5`; `ics/` = CLI schema/action
suites. All green at Run 31 (290 passing, 0 failing, 1 pre-existing ignored).
Interactive rendering additions (`v22`–`v30` CPU rasterizer pins, `w1`–`w8` live
environment pins) are historical acceptance evidence for the directive; the live
viewer itself is **not** certified under criterion 10 — the certified claim
covers the observation data path and the deterministic SVG reference
renderer, with the CPU rasterizer/determinism covered by `v22`–`v30`.

| # | §9 criterion (CORE_REQUIREMENTS wording) | Verdict | Named verification |
| --- | --- | --- | --- |
| 1 | The universe starts from configurable initial conditions | **S** | `val2` (four reference configs as class contracts), `val5` (IC-snapshot resume), `explicit_particles_kepler_units_and_guards`, `init_and_inspect_cli_workflow`, `validate_and_query_default_universe`, `r5_rejects_version_checksum_and_corruption`, `rejects_invalid_configs_with_nonzero_exit`, full `tests/ics/` typed schema/action suites |
| 2 | Its expansion follows the configured cosmological model | **S** | `c1_scale_factor_and_redshift_invertibility`, `c2_friedmann_identity_and_omega_sum`, `c3_radiation_dominated_exact`, `c4_einstein_de_sitter_exact`, `c5_flat_lambda_matter_exact`, `c6_de_sitter_exact`, `c7_milne_and_closed_matter_exact`, `c8_equality_epochs`, `c9_inverse_scale_factor_and_lookback_consistency`, `c10_planck_2018_reference_age`, `u9c_accept_restart_is_bitwise_across_epoch_boundaries`, `u1_physical_model_config_is_frozen_and_refuses_deviations` (constants immutable mid-run) |
| 3 | Matter evolves according to implemented physical equations | **S** | `g1`–`g13` (forces, third law, Kepler orbits, Ewald symmetry, free-fall arrival, Zel'dovich, Layzer–Irvine bookkeeping, time reversibility), `g5_leapfrog_second_order_convergence` + `val1` (measured order 2.00), `eds_drift_and_kick_factors_match_analytic_formulas`, `matter_budget_conserves_and_reproduces_omegas_from_planck_box`, `compton_temperature_locks_then_cools_adiabatically`, `p6a`–`p6d`, `p6j`–`p6m` (stellar mass/lifetime/remnant yields), `p7f_cooling_and_flow_regimes` |
| 4 | Structures develop from simulated processes | **S** | `mt1`–`mt9` (merger-tree determinism, per-branch mass conservation, lineage, ledger, Parkinson calibration), `s1`–`s11` (FoF/periodic structure: virial pairs, percolation, cells ≡ brute force, power spectrum), `p4c_engine_detect_halos_emits_reproducible_events`, `p6f`–`p6i` (star formation from Jeans/threshold criteria, IMF), `p7a`–`p7e`, `p7h`–`p7l` (baryon budget, mergers, bulge channels, enrichment budgets), `p8a`–`p8h` (planetary systems from the real chain) |
| 5 | The user can observe the universe at different spatial scales | **S** | `v13_eight_observation_levels_covered`, `v14_octree_lod_is_deterministic_capped_and_refines_when_close`, `v6_observation_levels_and_screen_error`, `v12_camera_and_zoom_are_pure_reads_over_live_simulation`, `v1_camera_cannot_touch_simulation_state`, `v9_camera_purity_over_live_simulation` (camera never affects physics), `u10d_observation_pipeline_end_to_end` (category-level census: particles, FoF halos, MC hosts, galaxies, SF episodes, systems, planets), `v21_unplaced_records_are_listed_never_placed` (unresolved records are listed for inspection, never placed) |
| 6 | The user can advance time by large intervals | **S** | `u5_advance_by_duration_decomposes_without_inflating_the_timestep`, `u6_advance_by_is_bitwise_deterministic_and_decomposable`, `u7_time_jump_refusals_are_structured_and_specific` (jumps computed or refused — never silently skipped), `u9d_accept_large_jumps_match_manual_stepping_bitwise` |
| 7 | Important events are recorded chronologically | **S** | `u2_event_envelope_v2_round_trips_and_parses_v1`, `u3_star_formation_events_are_condition_triggered`, `u4_event_citations_form_causal_chains`, `u9e_event_citation_chains_are_real` (causes precede effects), `p7d_events_only_on_physical_triggers`, `p6n_ia_event_delays_are_deterministic_and_dtd_shaped`, `p4c_engine_detect_halos_emits_reproducible_events`, `val5` (monotone chronology across resume), `u10a_integrated_cli_universe_evolution_chain` (citation continuity + dense history ids across checkpoint/restore) |
| 8 | Snapshots can be saved and restored | **S** | `r4_snapshot_round_trip_and_live_chacha20_1000_draws`, `r5_atomic_write_policies_and_backup_safety`, `r5_rejects_semantic_payload_violations_even_with_valid_checksum`, `comoving_snapshot_resume_is_bit_identical`, `g11_isolated_kepler_resume_50_plus_50_is_bit_identical`, `g11_comoving_fixed_and_adaptive_resume_plus_epoch_transition`, `i4_resume_latest_is_bit_identical`, `i4_checkpoint_rotation_keeps_recent_and_milestones`, `u9f_operator_state_round_trip_is_bitwise`, `val5` (60-step bitwise resume), `u10a_integrated_cli_universe_evolution_chain` (normal CLI checkpoints preserve all subgrid state, event history, and cadence accumulators), `u10c_planet_outcomes_survive_checkpoint_restore_and_match_events` (individual planet outcomes round-trip bitwise; pre-Stage-B states migrate without fabrication), `u10d_observation_pipeline_end_to_end` (checkpoint → restore → continue → export keeps record identity and lineage) |
| 9 | The same initial configuration can reproduce the same results within documented tolerance | **S** | `val4` (sha256 determinism digest `96402a61…753bf4`, identical across in-process and cross-process runs), `u6_advance_by_is_bitwise_deterministic_and_decomposable`, `p7g_bitwise_determinism`, `p6e_deterministic_under_fixed_seed`, `mt1_determinism_and_non_degeneracy`, `v8_bitwise_determinism`, `ic_to_gravity_and_bit_exact_snapshot_resume_round_trip` (bitwise — stronger than any tolerance), `u10a_integrated_cli_universe_evolution_chain` (independent coupled runs identical; split 12+1+6-step history bitwise-equal to an uninterrupted run), `u10b_universe_evolution_config_validation_refusals` (model identity/parameter validation) |
| 10 | The visualization accurately reflects the simulation state | **S** | `v10_every_draw_maps_one_to_one_to_a_real_record` (no invented objects), `v15_draws_match_independent_projection_and_svg_is_deterministic` (pixels == independent re-projection of source records to 1e-9; SVG byte-deterministic with `data-source`/`data-level` provenance), `v11_engine_has_zero_dependency_on_viz`, `v12_camera_and_zoom_are_pure_reads_over_live_simulation`, `v16_domain_boundary_is_wireframe_not_a_covering_circle` (the domain is metadata, never a covering circle), `v17_particles_and_halos_remain_visible`, `v18_camera_movement_does_not_modify_simulation_data`, `v19_same_state_renders_deterministically`, `v20_no_fabricated_background_objects`, `v21_unplaced_records_are_listed_never_placed`, `u10e_observation_export_matches_operator_and_event_data` (exported properties bitwise-match operator state), evolved-checkpoint SVGs at three scales inspected (Run 30; renders/stage_b/ — local backup only) |

## Explicit waivers

| Waiver | Reason |
| --- | --- |
| GPU renderer (instanced points, depth pre-pass, impostors) | Not implemented (LIMITATIONS §15); the **verified** rendering backend is the deterministic SVG/canvas pipeline (`v10`–`v15`). Any GPU path is unverified and outside criterion 10's certified set. |
| `stage_a_lattice`, `planck_lcdm_box` execution-level validation | Shipped as IC fixtures without `[integrator]` by design; verified at initial-conditions level (`val2` IC contract). Executed reference problems are `kepler_two_body` and `first_cosmology`. |
| Detailed stellar-evolution tracks (SSE/BSE, rotating/metallicity grids; LIMITATIONS §9.2) | Criterion 3 certified for the **implemented** zero-metallicity simple stellar model, isothermal collapse, analytic BBN partition and documented yields only. |
| Superseded named upgrades (TreePM, self-consistent F [P08 eq. 5], f_EC two-phase ISM, Fraedrich merge-aggregates, planet orbit phases) | Documented future work (LIMITATIONS / RESEARCH); not part of the current verified model set. Claims above do not cover them. |
| Wall-clock performance guarantees | Throughput is **measured and published** (`VALIDATION.md` Run 28 table) on one machine; no test asserts wall-clock values (timing-flakiness discipline). Criterion 10's performance aspect = honest published measurements, scoped as above. |

## Reproduce

```sh
cargo test --workspace                             # full pin suite
cargo test --test reference_suite -- --nocapture   # convergence/digest tables
cargo bench --bench throughput -p cosmogenesis-engine   # measured steps/s
```

## Structure and resolution certification record (historical)

Claims are supported only where measured: real evolution outputs
(`runs/stage_d/` is a retained legacy path), the science report with per-claim
evidence and verdicts (including the verified field-level IC amplitude with
the discrete-lattice floor correction; see §7 of
`reports/science/structure_resolution_analysis.md`). The UI review session was previously
reported at six resolutions; its generated screenshots, transcripts, and
summary were removed at user request. The optional harness now lives at
`tests/viewer/ui_review_session.py` and writes outputs to `/tmp` by default.
No statistical layer runs inside a particle-only experiment; every halo record
carries its exact detection criteria; unplaced objects are never given invented
positions; 2-particle groups are never called resolved halos; and no
galaxy-scale resolution claim is made at 16³/32³. All other certification
criteria remain in force.
