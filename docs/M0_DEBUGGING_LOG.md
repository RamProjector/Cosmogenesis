# M0 Debugging and Execution Log

**Checkpoint:** 2026-12-22; **M0 status: IN_PROGRESS.** No M1 work. Evidence below distinguishes completed checks from active/unknown results.

## Original Cargo run — UNRECOVERABLE

Original command: `cargo test -p cosmogenesis-universe m0_regressions::planetary_host_age_slot_holds_seconds_not_luminosity -- --nocapture`.

At the start of this continuation, PIDs 143084 (Cargo), 143073 (rustc unit harness), 143372 (integration rustc) and 143470 (GNU ld) had all exited. Their original shell/terminal capture was unavailable, so the exit status and final compiler diagnostics could not be recovered. This classification is **UNRECOVERABLE**, not pass/fail.

Artifacts left at `target/debug/deps/cosmogenesis_universe-dad015869127e871` (79,340,424 bytes) and `target/debug/deps/multi_rate_chain-0ea03e6c127c2f5f` (113,043,636 bytes) were mode 0644; `file` classified both as generic data, and `od -An -tx1 -N16` showed all-zero headers. They were incomplete link outputs, not executable test binaries. No assertion output or Cargo exit result was found. Earlier logs recorded linker D-state filesystem waits and increasing read/write counters; these alone did not establish successful compilation. Disk capacity later checked at 20 GB total / 16 GB free, inode use 20,270/10,506,030, so disk/inodes were not exhausted. `/sys/fs/cgroup/memory.events` was unavailable; no OOM-kill count or termination signal could be recovered.

## Controlled replacement test — ACTIVE, no result yet

Only after confirming all original PIDs were gone, started one serial, library-only replacement to avoid integration-test targets:

`CARGO_BUILD_JOBS=1 cargo test -p cosmogenesis-universe --lib m0_regressions::planetary_host_age_slot_holds_seconds_not_luminosity -- --nocapture`

Managed process ID: `m0-targeted-rust-regression-3d7cc486`; Cargo PID 604, rustc PID 1191, linker PID 2171. Output is captured to `/tmp/m0-age-regression.log`. At the latest check (~07:38 UTC) the command had been running ~23 minutes; rustc/linker had not emitted anything beyond `Compiling cosmogenesis-universe`. Linker PID 2171 was in `D` / `folio_wait_bit_common`, ~256 MiB RSS, ~6 seconds CPU. Its `/proc` I/O counters increased from ~1.806 GB to ~2.482 GB read, while writes stayed ~45.6 MB. This demonstrates ongoing reads, not a successful link. Available RAM was ~63 MB and no swap. Latest check (07:45:05 UTC): Cargo/rustc/linker elapsed ~30 min; linker still `D` / `folio_wait_bit_common`, ~256 MiB RSS, ~7 seconds CPU. `/proc/2171/io` now ~3.651 GB read and zero block writes, up from 2.482 GB in the prior sample. Build log still only shows `Compiling cosmogenesis-universe`; test outcome remains pending. Do not launch any other Cargo build until this process exits.

## Browser installation and live UI — active run, partial results

First `python3 -m playwright install chromium` timed out at 180 seconds and left a full Chrome install that could report a version but failed actual launch (missing V8 startup snapshot, repeated GPU/network-service crashes). After verifying no installer remained, ran `python3 -m playwright install chromium-headless-shell` using managed process `playwright-chromium-headless-she-fe5d7800`; it exited 0 and installed Chrome Headless Shell 153.0.8010.12 plus FFmpeg. Smoke probe succeeded:

`PLAYWRIGHT_BROWSERS_PATH=/home/user/.cache/ms-playwright python3 - <<'PY' ... p.chromium.launch(); page.goto('data:text/html,<title>probe</title><body>ok</body>') ...`

Output: `launch_probe probe ok`; exit 0. (Using `channel='chromium'` against the incomplete full Chrome failed; do not use that executable.)

Started the full harness with:

`SESSION_VIEWER=/home/user/cosmogenesis/target/release/cosmogenesis-viewer SESSION_CONFIG=/home/user/cosmogenesis/configs/planck_lcdm_box.toml SESSION_SNAPSHOT=/home/user/cosmogenesis/runs/structure_resolution/planck16/z0.json SESSION_OUT=/home/user/cosmogenesis/reports/ui/m0-2026-12-22 SESSION_BROWSER=/home/user/.cache/ms-playwright SESSION_PORT=8812 python3 /home/user/cosmogenesis/tests/viewer/ui_review_session.py http://127.0.0.1:8812`

Managed process ID `cosmogenesis-six-viewport-ui-val-682c0253`, Python PID 8402, viewer PID 8486, Chromium PID 8430, renderer PID 8521. This process remains active at the latest check (~14.5 min). Output has only reached viewport 1920×1080. Fresh observed checks: i01–i09 passed (initial paused, play/pause, step/keyboard controls, camera movement/rotation/zoom, absolute speed control without sim changes). i10 failed: `clicked=None selection=None`. No later interaction rows or viewport sizes have been observed. At 07:45:05 UTC the process had run ~21 min; there was still no output progress after i10. Python parent remains in epoll; Chrome main/renderer remain in filesystem D wait. Their `/proc` read counters increased from ~533/760 MB to ~1.239/1.621 GB, respectively, while the output directory still contains only the initial screenshot. Treat first viewport as **ACTIVE_BUT_SLOW / POSSIBLY STALLED after i10**, not complete; counters indicate I/O activity but do not prove interaction test progress. `GET /api/state` still worked (1.896 s response, step 204, paused, no selection). Server log reports scene `planck_lcdm_16_100mpc`, step 201, objects placed+unplaced synced (epoch 2), and viewer listening on 127.0.0.1:8812. Initial screenshot was moved to `target/m0-ui-screenshots/reports/ui/m0-2026-12-22/1920x1080/01_initial.png` (see `reports/ui/SNAPSHOT_ASSETS_MOVED.json`); it shows 4096 particles and 23 FoF halos. This is not proof of picking or complete UI correctness.

The browser main and renderer had been in filesystem D-state for several minutes. Read counters rose between samples (browser main 396 MB→533 MB, renderer 573 MB→760 MB); linker read ~1.44 GB→1.81 GB. UI has not progressed beyond i10 despite repeated waits. RAM available ~60 MB/no swap at latest sample. Classify UI **ACTIVE_BUT_SLOW / PARTIAL WITH I10 FAILURE**, not passed. The live process has not been stopped.

## Package audit — completed parts, pending compile/test in extracts

Current source and Arena packages already passed builds, extraction/path checks and Cargo metadata in previous continuation. No redundant package build was repeated here.

Manual inventory of `/home/user/cosmogenesis-source-m0-extract-final2/cosmogenesis-src/scripts` completed: 19 files. Executables are Python/Bash script files expected by names (archive_reports.py, gen_excluded_manifest.py, package_arena.sh, package_source.sh, run_path_a_viewer.sh, store_test_result.py, test_pages.sh, test_results.py); other Python analysis/test scripts and `reference-requirements.txt` are non-executable, as expected. No large files over 5 MB in scripts. Filename/path scan found no `.env`, `.netrc`, `.npmrc`, `.pypirc`, credentials/secrets, private-key, cache, target, node_modules, or venv paths; only `.gitignore` hidden file. Text scan of scripts found only declared temp paths in `scripts/test_pages.sh` (`/var/tmp/cosmogenesis-target`, `/tmp/cosmogenesis-test-pages`); no home-directory paths, tokens, passwords, or API keys. No unintended executable binaries were found in scripts. This is a script/path inventory, not a full arbitrary-content secret scanner across all package text. Full extracted `cargo check` and tests remain pending until no active Cargo build; use distinct target directories for the two package extractions.

## Modified code and known coverage gap

- `scripts/package_source.sh`: M0 addition stages `scripts/`, and requires `scripts/archive_reports.py` and itself. This file also had substantial pre-existing dirty changes relative to HEAD; only the scripts inclusion/required entries were added in this continuation. Fresh final source archive was rebuilt and metadata checked previously.
- `tests/viewer/ui_review_session.py`: corrected snapshot default from absent `runs/stage_d/planck16/z0.json` to current `runs/structure_resolution/planck16/z0.json`; added per-viewport browser console-error and failed-request transcript capture. Python syntax check passed. Live test currently catches a selection failure.
- No Rust source or test files have been modified in this continuation. Existing invalid-mass regression tests zero and negative but not explicit NaN/+infinity; add such cases after the active Cargo process exits.

## Next actions

1. Let controlled Cargo and live UI processes run while measurable progress continues; monitor their states, I/O, output files and errors. Do not overlap further build/browser sessions.
2. Inspect and diagnose i10 selection failure; complete or classify all six viewports based on real interactions and transcript/server/browser output.
3. Once Cargo exits, capture its exact exit/log. Run invalid halo zero/negative/NaN/+infinity coverage, EH98 independent quadrature/normalization, and merger-tree propagation tests serially with durable logs. Then compile/test each extracted package with isolated targets.
4. Complete checkpoint/restart and physics/render independence manual review; update all M0 checkpoint files. M0 remains IN_PROGRESS until acceptance is evidence-backed.

## Continuation result — 2026-12-22

Replacement single-test Cargo run exited 0 after 36m20s compile: `planetary_host_age_slot_holds_seconds_not_luminosity ... ok`, 1 passed, 0 failed, 9 filtered. Log: `/tmp/m0-age-regression.log`; managed ID `m0-targeted-rust-regression-3d7cc486`. Original Cargo attempt remains unrecoverable.

Second UI run `cosmogenesis-six-viewport-ui-rev-b353988f` stopped at 1024×768 after renderer EPIPE. i10 selection failed at every viewport reached. 1920×1080 additionally had i11/i16/i19 timeouts, i12 disabled, i18 inconclusive; 1366×768 had those same failures plus i05 False→False; 1280×720 had i10/i11/i12/i16/i19 failures and i18 inconclusive; 1024×768 had i10/i11/i12 failure before stop. Many independent movement/touch/render/recovery checks did pass, but no full suite. Do not treat screenshots or partial results as acceptance.

## Picking root-cause investigation — 2026-12-22

A focused one-viewport interaction run isolated a genuine WebGL/DPR coordinate defect (not merely test coordinates): the event-receiving `#view` canvas retains 640×360 intrinsic size, while the visible `#viewGpu` WebGL canvas is rendered at the active framebuffer size (970×720 in the 1920×1080 CSS viewport). Both occupy the same CSS rectangle. `endPointer` previously converted CSS coordinates using `canvas.width/height`, then passed those under-scaled coordinates to the WebGL pick ray, whose dimensions are the GPU framebuffer. Confirming diagnostic: renderer metrics reported WebGL2 970×720, but event canvas was 640×360. This is an approximately 0.66×/0.5× coordinate error. Additionally, prior i10 sampled `/api/frame.png` (native/server frame) rather than the active browser-rendered WebGL scene, and disabled Pointer Lock on the first `<canvas>` (`#viewGpu`, which has `pointer-events:none`) rather than the actual event target `#view`; these were separate harness defects that obscured reproducibility.

Fix in `crates/cosmogenesis-viewer/src/www/ui/30-camera-input.js`: normalize the CSS pointer position against the active renderer's `sceneRenderer.metrics().width/height`, falling back to the event canvas size only if unavailable. Center picks under Pointer Lock use those active-renderer dimensions too. Rebuilt release viewer successfully: `CARGO_BUILD_JOBS=1 cargo build -p cosmogenesis-viewer --release`, exit 0, finished 6m22s. Harness now reads the actual presented browser frame to select a visible point, maps using active renderer dimensions, and disables Pointer Lock on `#view` (the actual target). Focused end-to-end test, 1920×1080: 10/11 checks passed; i10 selected a real visible particle (`clicked=(609.4588,254.6625 CSS px; backing 247,148)`), checked `/api/state` selection. This verifies rendered-to-event mapping and selection propagation for one actual WebGL visible object.

The six-viewport run with the fix was started but stopped after 12m35s at 1920×1080 during i25 touch/mouse pan; no complete viewport transcript. At 1920×1080 i10 passed; i12 focus click timed out; i18's project/pick check failed after resize (first pick identity matched target, post-resize result differed); i19 clear-error click timed out. i05 Space check also failed (False→False), while i01–i04, i05 Shift+Space, i06–i11, i13–i17, i19 error/autopause, i20–i24 passed. i21 reported ~59.5 FPS; i22 had zero page errors. Process inspection at stop: Python 31445 and Playwright Node 31454 alive; Chrome renderer PID 31543 in D-state, ~8.6% CPU, Chrome main 5.8% CPU; viewer PID 31508 remained alive. Therefore no evidence the browser/server spontaneously exited. `stop_process` ended this run before completion; the observed earlier Node EPIPE followed forced process teardown, and available evidence indicates the automation transport's peer was closed during stop, not a picking failure. Prior harness killed servers with SIGKILL and did not reliably close browser on fatal exits. Updated harness now owns only its spawned server, sends terminate/waits before kill fallback, closes log handles, and closes browser in `finally`; Python syntax validation passed. EPIPE's exact syscall ordering remains unproven.

Remaining UI blockers: understand i12/i18/i19 interactions, avoid Chromium renderer D-state/hang at i25 without removing assertions, and complete all six sizes. This run is partial, not acceptance.

## Scientific checks update

Added behavioral invalid-mass cases for NaN, +infinity, and -infinity to the existing GalaxyOperator test alongside zero and negative masses; asserts invalid counters, no fabricated host/galaxy/star formation, then a valid-mass control. Focused command `CARGO_BUILD_JOBS=1 cargo test -p cosmogenesis-universe --lib galaxy_invalid_halo_mass_is_never_fabricated -- --nocapture` exited 0: 1 passed, 0 failed, 9 filtered; build/test profile 10m31s.

EH98 test target was initially misidentified (`-p cosmogenesis-universe --test variance_model` exited 101: target absent; no test ran). Correct manifest maps `tests/science/variance_model.rs` to `cosmogenesis-cli` target `variance_model`. Corrected serial command now running as managed process `eh98-quadrature-and-variance-pro-fefef87b`: `cargo test -p cosmogenesis-cli --test variance_model s10_wired_tree_variance_matches_independent_eh98_quadrature -- --nocapture && cargo test -p cosmogenesis-universe --test multi_rate_chain s10_tree_variance_is_eh98_from_validated_cosmology -- --nocapture`. It has spent >23 minutes compiling/linking the CLI test binary, with no test output/result yet. Do not start another build; recover its final status/log first.

## Managed EH98 build status — latest observation (2026-12-16)

Managed process `eh98-quadrature-and-variance-pro-fefef87b` is STILL RUNNING, not yet executing the test. Cargo has been active ~46m46s. `ps` shows Cargo PID 76373, generated test linker chain `cc` 204518 → `collect2` 204519 → `/usr/bin/ld` 204520. Linker is in Linux D state, ~1.3% CPU, 12.9% memory; `/proc/204520/io` sample: read_bytes 103,059,456, write_bytes 0. Cargo log tail remains only `Compiling ... cosmogenesis-cli`; no final executable, test output, or exit status. No other Cargo build/test was started after it. The previous command naming target `variance_model` under package `cosmogenesis-universe` was an invocation error (exit 101, Cargo said no such target; zero tests executed). Correct target belongs to `cosmogenesis-cli`.

## Package content scan — archive/extraction review

Exact M0 archive identities inspected: `cosmogenesis-source-m0.tar.gz` (8,832,105 bytes, SHA-256 `0619fd785fe64647c5ff55780274caa4bfe209a71edb6f724a63f0c5e2074061`, 419 tar entries) and `cosmogenesis-arena-m0.zip` (9,026,595 bytes, SHA-256 `969041ef7cdeffacdc2956f1d8a16c91a267e24eaf4bead735e6c24e979903e2`, 342 entries); ZIP integrity test OK, tar fully readable. Extracted roots: `/home/user/cosmogenesis-source-m0-extract-final2/cosmogenesis-src` (349 files) and `/home/user/cosmogenesis-arena-m0-extract/cosmogenesis` (342 files). Automated full extracted text scan found no credential-pattern matches, suspicious secret/environment/cache/target filenames, or unexpected large files; `reports/archive.sqlite3` (7,200,768 bytes) is the only >5MB file in each root and is an expected report archive. 54 path references to `/home/user/`, `/tmp/`, `/var/tmp/` occur in docs/run reports/scripts; they are references, not secret values. Manual spot scan indicates documentation and reproducibility/test script paths; no credentials or tokens matched. Source extracted executable files are the expected eight scripts plus `tests/viewer/ui_review_session.py`, all mode 0755; Arena ZIP includes all 19 expected `scripts/` entries and retains 0755 on intended executable scripts while helper/reference scripts are 0644. No extra executable binaries were found. This closes the package content/security scan for these exact M0 archives, not extracted builds/tests.

Harness follow-up: added `SESSION_SIZES` viewport selection, `SESSION_PICK_ONLY`, `SESSION_CHECKS` selective check execution, check start/end/duration fields, durable partial transcript writes, and per-viewport context cleanup. `python3 -m py_compile tests/viewer/ui_review_session.py` passed. These are diagnostic/resumption controls only; default check set remains the required suite. Full viewport acceptance remains pending.

## EH98 partial completion — independent quadrature passed

First leg of the managed EH98 command finished successfully after 53m30s build: `cargo test -p cosmogenesis-cli --test variance_model s10_wired_tree_variance_matches_independent_eh98_quadrature -- --nocapture`, exit 0. It ran exactly one test: passed 1, failed 0, 2 filtered; independent quadrature maximum relative deviation `0.000063` at `2.512e14 M_sun` (less than the test's 1% gate). The same shell command then began the merger-tree propagation test. Process remains active and is compiling `cosmogenesis-universe`; the second test has not executed and no final command exit is known.

### Harness instrumentation follow-up

Harness now also accepts `SESSION_DPR` (defaults to 1; screenshot-to-CSS normalization uses the actual screenshot/device scale), `SESSION_CHECKS` for isolated named check execution, and `SESSION_CHECK_TIMEOUT_S` (default 90s) with distinct wall-clock harness vs Playwright action timeout labels. Each result has start/end timestamps/duration and partial transcript is atomically rewritten after each check. Context cleanup runs in outer per-viewport finally. `python3 -m py_compile tests/viewer/ui_review_session.py` passed. These diagnostic boundaries record a timeout as failure; they do not skip/convert an acceptance check.

### Merger-tree propagation test linker update

EH98 quadrature passed as recorded above. The second leg (`cargo test -p cosmogenesis-universe --test multi_rate_chain s10_tree_variance_is_eh98_from_validated_cosmology -- --nocapture`) is still active under the same managed process. At latest process sample Cargo's child `rustc --crate-name multi_rate_chain` PID 231427 has run 20m51; its cc/collect2/ld chain (232663/232664/232665) is linking the integration test. `ld` has ~0.9% CPU, ~14.6% memory. No second-leg test output or final exit status yet. Do not overlap another Cargo build.
