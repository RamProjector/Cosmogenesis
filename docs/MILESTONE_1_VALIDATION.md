# Milestone 1 validation log (work in progress)

## Prerequisite verification

- Particle IDs: zeldovich3d assigns each `ParticleId` beside its initial particle arrays; engine constructs gravity states with IDs and corresponding particle fields; `ComovingState::to_si` supplies IDs with the evolved arrays; snapshot serialization stores these IDs; `save_snapshot`/`load_snapshot` use the verified envelope; FoF sorts complete `(id, mass, position, peculiar velocity)` records and exports actual member IDs. The initial code trace plus existing snapshot validation supports identity continuity; new lineage code uses those IDs rather than record ordering.
- Seven z catalogs: all `halos_z{0,0.5,1,2,5,10,20}_b02_min10.json` have identical FoF params, 100 Mpc periodic comoving coordinate domain, same universe/config identity and total/active particle counts. Catalogs at other b/min-particle settings must be separate lineage groups. Retained counts ordered z=20,10,5,2,1,0.5,0: 0,0,0,0,5,12,23. Every retained halo has mass, center, peculiar velocity and full membership. Empty catalogs mean no detected halos, not measured zero properties.
- Historical property semantics: only sampled catalog states are physical FoF output. No interpolation is treated as physics.
- Phase G: `docs/VALIDATION.md` is absent. Available audits say s3 is supporting raw-band growth evidence, while cross-power P_cross/r(k) is unimplemented. This is kept outside M1 per roadmap.

## Commands and results

- `cargo test --workspace`: **352 passed, 0 failed, 2 ignored** across 60 result targets (final full run after viewer/history integration).
- `cargo fmt --all --check`: passed.
- `cargo clippy --workspace --all-targets -- -D warnings`: passed.
- `cargo test -p cosmogenesis-structure --lib lineage::tests -- --nocapture`: **9 passed**.
- `cargo test -p cosmogenesis-structure --test fof_halos`: **11 passed**.
- `cargo test -p cosmogenesis-universe path_a::tests -- --nocapture`: **6 passed**.
- `cargo test -p cosmogenesis-viewer path_a_central -- --nocapture`: **1 passed**.
- `cargo test -p cosmogenesis-viewer app_loads_persisted_path_a -- --nocapture`: **1 passed** (saved lineage/history loaded and current galaxies attached).
- Browser Path A smoke (Playwright): selected a persistent Galaxy in the browser, clicked “Load saved samples,” received 3 saved states via `/api/trajectory`, confirmed no interpolation label and zero page errors.
- `cargo test -p cosmogenesis-engine --test engine_workflow g11_isolated_kepler_resume_50_plus_50_is_bit_identical -- --nocapture`: **1 passed**, including explicit ParticleId equality across checkpoint/resume.
- `cargo check -p cosmogenesis-structure`, `cargo check -p cosmogenesis-universe`, `cargo check -p cosmogenesis-viewer`: passed.
- Historical viewer review report: **180/180** interaction checks across 1920×1080, 1366×768, 1280×720, 1024×768, 800×600 and 390×844; 0 page errors were reported at that time. Generated screenshots/transcripts were removed at user request. The retained optional harness is `tests/viewer/ui_review_session.py`; its output defaults to `/tmp/cosmogenesis-ui-review`.
- Seven-catalog compatibility script: parameters, simulation/config identity, particle counts, coordinate frame and box matched; all populated halos had complete membership; counts reported above.
- `cargo run -p cosmogenesis-universe --example milestone1_benchmark --quiet`: succeeded; measurements in `MILESTONE_1_PERFORMANCE.md`.
- `bash scripts/package_arena.sh --validate`: passed; fresh extraction ran `cargo metadata --no-deps` and `cargo check --workspace`, no `.git`; package is 1.66 MB (1,745,805 bytes) / 262 entries and contains the 7 lineage test/benchmark catalogs.

## Closure-session validation (after model-state classification and workflow additions)

**Fresh results in this section supersede older claims only for the commands actually rerun.**

- Checked checked-in catalog files directly: counts z=20,10,5,2,1,0.5,0 are `0,0,0,0,5,12,23` (40 nonempty halo states total). No empty epoch was filled.
- `CARGO_BUILD_JOBS=2 CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target cargo test -p cosmogenesis-universe path_a::tests -- --nocapture`: **8 passed, 0 failed, 0 ignored** (two filtered out). Includes newly added model-state, positive/zero/negative growth, missing redshift/timestamp tests; observed no compiler warning after removing the unused binding and rerunning.
- End-to-end example: `CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target cargo run -p cosmogenesis-universe --example build_particle_history -- runs/stage_d/planck16 /tmp/cosmogenesis-path-a-closure` succeeded; reported 7 input catalogs, counts above, lineage 40 halo states / 17 links / 3 events, 40 Path A sampled states, and wrote both persisted files.
- Viewer CLI: `cargo run -p cosmogenesis-viewer -- --config configs/planck_lcdm_box.toml --from runs/stage_d/planck16/z0.json --halo-lineage /tmp/cosmogenesis-path-a-closure/halo-lineage.json --path-a-galaxies /tmp/cosmogenesis-path-a-closure/path-a-galaxies.json --host 0.0.0.0 --port 8878` started and loaded step 201. `/api/browser` returned HTTP 200 with Galaxy records and `model_state` labels; `/api/trajectory?category=galaxy&id=4503599627370497` returned HTTP 200, three saved states and `none; saved sampled states only`. `/api/scene` returned 404 and is not a supported endpoint. A live preview process is left running at port 8878.
- The orchestration script was invoked once without the cached target-directory environment and stopped during a fresh dependency compile; this attempt is **inconclusive**, not a workflow failure. Its two component commands were separately verified above. A complete script invocation still needs validation with `CARGO_TARGET_DIR=/var/tmp/cosmogenesis-target`.
- The six-resolution browser interaction suite, strict Clippy, and formatter remain **not run after** these latest viewer-observable changes. `cargo fmt --all --check` earlier returned unavailable because the `cargo-fmt` subcommand is absent.
- `cargo test --workspace` after these changes: **in progress** in the `Workspace regression suite` process at the time of this update; record its terminal outcome before sign-off.
- Fresh package extraction of `/home/user/cosmogenesis-arena-resume.zip` plus `cargo metadata --no-deps` passed in the previous resume cycle, but the package predates these closure source edits. Rebuild and freshly validate a new archive before release.

## Remaining before declaring completion

M1 is **not yet complete**. Required before a completion decision: terminal result of current full workspace test; full-suite Clippy/fmt status (install/use formatter only if available without altering lock/dependencies); rerun six-resolution UI checks because viewer-facing record labels changed; run the orchestration script with cached target and capture the result; build and fresh-extraction validate an updated package; update measured performance only if a new benchmark is actually run. Existing M1 functionality and prior evidence are preserved. Unsupported/limited behavior remains sparse sampled host tracking only (no live coupling, high-z detected halos, satellites or continuous physical trajectories).
