# Current State Reconciliation — M0

**Status: IN_PROGRESS.** This is an evidence checkpoint, not M0 acceptance. The authoritative specification requires M0 only; M1 has not begun. The existing extensively dirty worktree has been preserved. No reset, clean, restore, or checkout has been run.

## Workspace and provenance

- Repo `/home/user/cosmogenesis`; branch `main`; HEAD `4291ee5b6672db36a4030e21ba8e5a18ddf8c318`.
- The working tree contains hundreds of pre-existing modified/deleted/untracked entries (372 at the latest count before the M0 continuation edits). `reports/archive.sqlite3` integrity was previously checked: SQLite `integrity_check=ok`; all 141 archived versions decompressed and matched byte counts and SHA-256, zero failures. This says nothing about historical claims being freshly rerun.
- `cargo metadata --no-deps --format-version 1` on the current workspace succeeded and found 16 packages. Old `docs/VERIFIED_CURRENT_STATE.md` and milestone reports have historical HEAD/date references and are not fresh M0 evidence.
- Current M0 artifacts: this report, `docs/M0_DEBUGGING_LOG.md`, and `docs/M0_CHECKPOINT.md`. Do not delete or overwrite unrelated user work.

## M0-01 — script modes, archive policy, and packaging — package construction/extraction **VALIDATED**; extracted compilation/testing **IN_PROGRESS**

Absent working-tree paths `reports/science/run_planck16.sh`, `reports/science/scripts/stage_d_repro.sh`, and `reports/ui/stage_d/session.py` were found tracked as mode `100755` in Git's index. The first has an archived historical report version; the latter two are not current archive paths. None is in either current package script's REQUIRED array. They are historical/deleted worktree artifacts and were not restored. Current archive exporters provide archived science report content into staged packages.

Scripts checked in the current tree have executable mode 0755 and interpreter shebangs. Both packaging scripts' declared REQUIRED paths were checked; all currently exist. A real omission was found in `scripts/package_source.sh`: it said it included scripts but never staged the `scripts/` directory. Fixed by adding `copy_tree_filtered "scripts"` and requiring `scripts/archive_reports.py` and `scripts/package_source.sh`.

Fresh package evidence:

- `scripts/package_source.sh /home/user/cosmogenesis-source-m0.tar.gz` — exit 0; 419 entries; final recorded size 8,832,105 bytes. Extracted to `/home/user/cosmogenesis-source-m0-extract-final2/cosmogenesis-src`; required manifests, source, config, docs, UI harness, report archive, fixtures, and scripts were present; package scripts were 0755; extracted `cargo metadata --no-deps --format-version 1` succeeded with 16 packages.
- `scripts/package_arena.sh /home/user/cosmogenesis-arena-m0.zip` — exit 0; ZIP integrity check `None` (valid); 342 entries; 9,026,595 bytes. Extracted to `/home/user/cosmogenesis-arena-m0-extract/cosmogenesis`; required source/config/docs/assets/report archive/manifest were present; selected scripts preserved mode 100755; extracted `cargo metadata --no-deps --format-version 1` succeeded with 16 packages.
- The source archive was rebuilt after UI harness edits. Neither extracted package had `cargo check` or tests run because the original Cargo build remained active. Evidence/log detail: `docs/M0_DEBUGGING_LOG.md`. These are successful package and workspace-discovery checks, not fresh-extraction compile/test acceptance.
- The source archive's `scripts/` subtree was manually inventoried: 19 files; expected Python/Bash scripts are executable, non-executable helper/requirements files remain 0644, no large files over 5 MB, no secret-like or cache filenames, and only declared `/var/tmp`/`/tmp` paths in `scripts/test_pages.sh`. A whole-package content scan was attempted but timed out reading the network-backed workspace; content-level secret scan is **IN_PROGRESS**, not passed.

## M0-02 — planetary age/luminosity dimensional correction — **IMPLEMENTED_UNVALIDATED**

Inspection confirmed `ProtoplanetaryDisk::from_star(star_mass_msun, star_metallicity_z, star_age_s, ...)`; it derives luminosity internally from those inputs. The active `PlanetaryOperator::advance` path passes `0.0` seconds for the documented zero-age representative host; the regression drives that operator and distinguishes the stored age from an order-unity ZAMS luminosity. This is dimensionally sensible source evidence, but the regression has not yet completed in a fresh execution. A pre-fix controlled reproduction was not run in this continuation.

## M0-03/04 — invalid halo mass — **IMPLEMENTED_UNVALIDATED**

`GalaxyOperator::advance` checks total halo mass is finite and positive; invalid values are explicitly counted and skipped, rather than replaced with the former documented `1.0e10 M☉` fallback. Existing regression checks zero and negative masses, no fabricated host mass or star formation, and a valid-mass control. The implementation condition covers NaN and infinity, but existing inspected regression does not explicitly inject them. Add behavioral coverage after the active controlled Cargo replacement ends, then execute it.

## M0-05 — M-A2 EH98 variance identity and merger-tree integration — **IMPLEMENTED_UNVALIDATED**

Source inspection: `CouplerConfig::resolve_tree_variance` selects EH98 BAO/no-wiggle from `no_wiggle`; constructs fixed-grid, top-hat-filtered, σ8-normalized tabulated S(M) using validated Ωm, Ωb, h, n_s and T_CMB; and records explicit identity plus whether documented reference inputs were used. `UniverseCoupler::new` resolves once, stores identity/model and passes the returned `VarianceModel::Tabulated` into `MergerTreeConfig.variance` for `HaloStructureOperator`. A focused science test independently computes EH98 quadrature and compares the table; the `multi_rate_chain` test checks the coupler retains EH98 variance identity/model. These tests have not yet produced fresh results in this continuation.

Manual dimensional review found density `ρ̄=Ωm·2.775e11·h² M☉ Mpc⁻³`, radius from mass in Mpc, and EH98 k integration in Mpc⁻¹ in code; no concrete defect established by inspection. Need test-level verification. Sample table validation rejects non-finite/non-positive sample masses and variances. Remaining review of checkpoint, invalid parameter propagation and state/render decoupling is incomplete.

## M0-06 — Rust and six-viewport UI evidence — **IN_PROGRESS**

Target sizes in the live harness: 1920×1080, 1366×768, 1280×720, 1024×768, 800×600, and 390×844. Harness interaction coverage includes simulation controls, selection/picking, resize/re-pick identity, disconnect/recovery, simulation-name synchronization, and embed/layout behavior. Corrected actual snapshot default from absent `runs/stage_d/planck16/z0.json` to existing `runs/structure_resolution/planck16/z0.json`. Added per-viewport browser console-error and failed-request transcript fields; `python3 -m py_compile tests/viewer/ui_review_session.py` passed (exit 0). Viewer binary exists at `target/release/cosmogenesis-viewer`; config and snapshot are present.

Initial Chromium install produced an incomplete full Chrome build (Playwright could report `Google Chrome for Testing 153.0.8010.12`, but launch failed with missing V8 startup snapshot and GPU/network service crashes). After confirming no installer remained, installed `chromium-headless-shell` with `python3 -m playwright install chromium-headless-shell` (exit 0; also downloaded FFmpeg); a Playwright smoke probe succeeded (data page title `probe`, body `ok`). The live six-viewport harness is now running as process `cosmogenesis-six-viewport-ui-val-682c0253`, output under `reports/ui/m0-2026-12-22`. At 1920×1080, interaction checks i01–i09 passed; i10 viewport picking failed (`clicked=None selection=None`). The harness has not advanced beyond this area after ~21 min; browser main/renderer processes remain in filesystem `D` wait. Their read counters increased (about 533/760 MB to 1.239/1.621 GB), but no output files beyond the initial screenshot or interaction logs after i10 appeared. The live run is **IN_PROGRESS / POSSIBLY_STALLED after i10**, with one observed selection failure; I/O counter growth does not establish that the test is progressing. No final transcript or remaining viewport results yet. Initial screenshot exists only as visual scene evidence, not interaction proof. Historical UI captures were not restored or recreated.

## Original Cargo execution — result recovery

Original command: `cargo test -p cosmogenesis-universe m0_regressions::planetary_host_age_slot_holds_seconds_not_luminosity -- --nocapture`; it timed out in its tool call during linking. By 07:14 UTC, all original PIDs 143084/143073/143372/143470 had exited. No status/log was recoverable. Their output files were still 79,340,424 and 113,043,636 bytes, mode 0644, `file` reported generic data, and `od` showed zero bytes at file start—unfinished/non-executable link outputs. Thus original run is **UNRECOVERABLE** (cannot establish success/failure or termination reason); no claim of test execution.

Controlled replacement started only after all original PIDs were absent: `CARGO_BUILD_JOBS=1 cargo test -p cosmogenesis-universe --lib m0_regressions::planetary_host_age_slot_holds_seconds_not_luminosity -- --nocapture`, stdout/stderr captured at `/tmp/m0-age-regression.log` via a managed process. At latest status this controlled run was still active during linking of only the library unit-test target; no test result yet. Do not start a second build while managed process `m0-targeted-rust-regression-3d7cc486` is active. Detailed process facts are in `docs/M0_DEBUGGING_LOG.md`.

## Outstanding acceptance work

1. Wait for the current controlled `--lib` age regression and UI process to finish or reach evidence-backed blockers; do not overlap additional build jobs. Investigate linker/browser filesystem waits if they remain stalled.
2. Once Cargo is free, run invalid halo zero/negative/NaN/+infinity regression and EH98 independent quadrature plus `multi_rate_chain` variance wiring tests serially with durable logs and exit codes.
3. Inspect UI transcript/runtime/server logs and investigate i10 selection failure; complete all six viewports with the live harness. Screenshots alone are not interaction proof.
4. Complete package script inventory/security scan and run extracted package build/tests with distinct target directories after active workspace build ends. Metadata/path checks passed, but extracted compilation/testing has not.
5. Finish manual checkpoint/restart, invalid input, and render/physics independence review. Update all three M0 documents with exact outcomes. M0 remains IN_PROGRESS; do not start M1.

## Latest continuation reconciliation — 2026-12-22

- Replacement age regression is no longer active: exited 0, one test passed (`planetary_host_age_slot_holds_seconds_not_luminosity`), nine filtered; exact log `/tmp/m0-age-regression.log`. Original run remains UNRECOVERABLE.
- UI rerun stopped at 1024×768 after EPIPE; it did not finish the six required viewports. i10 viewport picking failed on all reached viewports; further exact failures are recorded in `M0_CHECKPOINT.md` and `M0_DEBUGGING_LOG.md`. Other checks passed but do not offset failed/incomplete acceptance.
- No M1 work authorized. Scientific halo-mass/EH98 regressions, fresh extraction compilation/testing, comprehensive package content scan, focused remaining manual review, and complete six-viewport UI evidence are still outstanding. Preserve dirty workspace.

## Latest reconciliation — 2026-12-22 (picking and scientific work)

A true viewport picking implementation defect was found and fixed: `#view` event coordinates were scaled to its fallback 640×360 backing store while WebGL's active pick framebuffer used 970×720. `endPointer` now maps to `sceneRenderer.metrics()` dimensions. Harness i10 also previously sampled native screenshot pixels and disabled Pointer Lock on a non-interactive overlay canvas; both corrected. Release rebuild exit 0; focused live browser test verified selection of a visible particle. Full six-viewport review remains incomplete: the new attempt was stopped during i25 at the first size, after i10 passed but with i12/i18/i19 failures. Do not label UI validated.

Invalid halo masses now explicitly include zero, negative, NaN, +∞, -∞; targeted behavioral regression exited 0 (1 passed). Correct EH98 quadrature/wiring test invocation is still running after a first invocation mistakenly named a nonexistent target (exit 101, zero tests); managed run identity and exact command are in `M0_DEBUGGING_LOG.md`. Original age test success and original Cargo UNRECOVERABLE status remain unchanged.

EPIPE is separate from picking: browser renderer and viewer server were alive at the time of the stopped run; Node automation reported EPIPE only after process teardown in an earlier attempt. Exact pipe close ordering remains unknown; harness cleanup has been made graceful for owned child/browser lifecycles. Remaining M0 acceptance items remain open; preserve dirty worktree, no M1.

## 2026-12-16 continuation note

EH98 command remains actively linking (Cargo PID 76373; `cc` 204518 → `collect2` 204519 → `ld` 204520 in D-state; ~46m elapsed, no test process/output/status). The earlier wrong-target command exited 101 before executing tests; it is an invocation error. No concurrent Cargo test has been started.

Full archive content/security scan is now complete for source M0 SHA-256 `0619fd785fe64647c5ff55780274caa4bfe209a71edb6f724a63f0c5e2074061` and Arena M0 SHA-256 `969041ef7cdeffacdc2956f1d8a16c91a267e24eaf4bead735e6c24e979903e2`: no credential-pattern matches, suspicious environment/secret/cache paths, or unreviewed executables; path hits are expected docs/repro scripts. Integrity/extraction/metadata had passed previously. Extracted compilation/tests remain pending.

Picking fix and focused i10 selection are confirmed; full UI remains blocked by incomplete 1920×1080 run and failures (i05/i12/i18/i19/i25). Harness was improved for independent check/viewport runs, timestamps, partial transcripts and safe lifecycle; syntax check passed. All M0 acceptance conditions are not satisfied.

EH98 progress: independent quadrature regression passed (1 passed, 0 failed, 2 filtered; max relative deviation 0.000063 at 2.512e14 M_sun, <1% gate). The second leg, merger-tree variance propagation, is still compiling in the same managed process; no test result/final exit yet.

Harness update: viewport/check selection, DPR factor, explicit wall-clock check timeout distinct from Playwright locator timeout, timing metadata, incremental transcript persistence and guaranteed context cleanup are implemented; syntax validation passed. These only improve diagnosis/resumability and do not mark unrun checks passed. EH98 independent quadrature passed; merger-tree propagation integration target remains in compile/link with no result.
