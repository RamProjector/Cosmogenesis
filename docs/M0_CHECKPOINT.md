# COSMOGENESIS M0 checkpoint

**Status: IN_PROGRESS. Do not begin M1.**

Repository `/home/user/cosmogenesis`, branch `main`, HEAD `4291ee5b6672db36a4030e21ba8e5a18ddf8c318`. Existing extensive dirty state preserved; no reset/clean/restore/discard.

## Current validation state (2026-12-22)

- **Original Cargo run: UNRECOVERABLE.** Original PIDs 143084/143073/143372/143470 are gone. No exit status/log survived. Their output files have mode 0644, generic `data` file type, and zero-byte headers, so no completed executable/test result. Disk space and inode availability are ample; termination cause is unknown.
- **Replacement Cargo test: ACTIVE.** Library-only age regression is still in link phase; latest ~07:45 UTC observation: Cargo PID 604, rustc 1191, GNU ld 2171; linker D-state filesystem wait, read counter ~3.65 GB and no block writes. Captured log `/tmp/m0-age-regression.log` still only says `Compiling cosmogenesis-universe`; no test result yet.
- **Controlled age test: ACTIVE.** Started only after original process tree ended: `CARGO_BUILD_JOBS=1 cargo test -p cosmogenesis-universe --lib m0_regressions::planetary_host_age_slot_holds_seconds_not_luminosity -- --nocapture`. Managed process `m0-targeted-rust-regression-3d7cc486` writes `/tmp/m0-age-regression.log`. It is still linking; no test result yet. Do not launch another Cargo command until it exits.
- **Chromium:** initial full Chrome download was incomplete and failed launch; installed `chromium-headless-shell` successfully. `p.chromium.launch()` smoke probe passed (`probe`, `ok`).
- **Live UI run: ACTIVE, PARTIAL.** Managed process `cosmogenesis-six-viewport-ui-val-682c0253`; evidence root `reports/ui/m0-2026-12-22`. At 1920×1080, i01–i09 passed (simulation controls, camera movement/rotation/zoom, speed control preserving sim state), i10 viewport picking failed (`clicked=None selection=None`). No later output for ~21 min; browser main/renderer remain in filesystem waits, with increasing read counters but no interaction evidence beyond i10. Server GET state succeeded (~1.9 s). Only initial screenshot exists; no further viewport results yet. UI status is POSSIBLY_STALLED after i10, not validated. Browser/renderer and Cargo linker show filesystem I/O waits; available memory was ~60 MB, no swap. Do not claim UI pass or stop without investigating progress.
- **Packaging:** existing fresh archives/extractions/metadata checks remain valid. New-script inventory/security filename/path checks passed: 19 scripts, expected scripts executable, no suspicious credential/cache paths or large assets; only temporary paths in `scripts/test_pages.sh`. Full arbitrary-content secret scanning and extracted package compile/tests remain outstanding.
- M0 source/test status: planetary fix, invalid halo rejection, and M-A2 wiring remain **IMPLEMENTED_UNVALIDATED**. Explicit NaN/+infinity regression cases are absent and must be added after active Cargo ends.

## Next executable sequence

1. Continue observing the active controlled Cargo run and UI process with resource/I/O evidence; collect final logs and exit statuses. Do not start another build.
2. Diagnose i10 picking and continue all six viewports if the current harness progresses; inspect actual transcripts/runtime/browser/server output.
3. When Cargo is free, add non-finite halo-mass coverage and run planetary, halo, EH98 quadrature, and merger-tree integration tests serially.
4. Compile/test both extracted packages with distinct target directories after active workspace compilation ends.
5. Finish checkpoint/restart and render/physics separation manual review. Update reconciliation, debugging log, and this checkpoint with exact evidence.

Full details: `docs/CURRENT_STATE_RECONCILIATION.md` and `docs/M0_DEBUGGING_LOG.md`.

## Continuation update — 2026-12-22

- Controlled serial age regression process `m0-targeted-rust-regression-3d7cc486` has exited 0. `/tmp/m0-age-regression.log`: compiled `cosmogenesis-universe` in 36m20s; `operators::m0_regressions::planetary_host_age_slot_holds_seconds_not_luminosity ... ok`; 1 passed, 0 failed, 9 filtered. Original Cargo run remains UNRECOVERABLE.
- Second UI process `cosmogenesis-six-viewport-ui-rev-b353988f` has been stopped after reaching 1024×768 and renderer load produced EPIPE. At 1920×1080, i10 still failed selection; i11 timeout, i12 disabled, i16 timeout, and i19 post-error clear timeout; i18 inconclusive. At 1366×768, i05 failed (False→False) and the same i10/i11/i12/i16/i19 failures occurred. At 1280×720, i01–i04, i05, i06–i09 passed; same i10/i11/i12/i16/i19 failure and i18 inconclusive. At 1024×768, i01–i09 passed and i10/i11/i12 failed before stop. Several other interactions passed, including approach/release, unplaced empty state, render FPS/aspect, zero page errors, touch gestures, and connection recovery. This is NOT a complete six-viewport acceptance run.
- M0 remains IN_PROGRESS. Remaining: resolve picking/UI harness and timeout failures; finish three other viewport sizes; run fresh extraction tests and scientific regressions (halo invalid masses and EH98 wiring); complete package content scan/manual review; reconcile all acceptance evidence.

## Latest M0 update — 2026-12-22: picking investigation and scientific tests

Root cause established: active WebGL framebuffer dimensions differed from the event canvas backing size (WebGL 970×720 vs event canvas 640×360 at 1920×1080 CSS viewport); event handling scaled by the latter but the renderer pick ray interpreted coordinates in the former. Fixed coordinate conversion to renderer metrics in `ui/30-camera-input.js`. Separate harness defects also identified: i10 sampled native `/api/frame.png` rather than browser-rendered pixels and disabled pointer lock on non-interactive `#viewGpu` instead of target `#view`. Focused live run using rebuilt release viewer confirmed i10 selects a visible particle. Release build exit 0 (6m22s); focused review 10/11 passed, i10 pass.

Full six-viewport run remains incomplete: stopped at 1920×1080 i25 after >12m. i12/i18/i19 failures and i05 Space false→false recorded in `M0_DEBUGGING_LOG.md`; i10 passed. No six viewport acceptance. Previous EPIPE was observed in Playwright Node after forced process teardown, while browser renderer was in D-state and viewer alive; exact pipe-close ordering unresolved. UI harness cleanup now terminates only its owned server gracefully and closes browser in finally.

Expanded invalid-mass test covers zero, negative, NaN, and both infinities behaviorally; command passed 1/1 after 10m31s compile. EH98 command now correctly targets `cosmogenesis-cli` test target (the earlier wrong target invocation exited 101 without running any test); managed corrected run is still compiling. Original planetary-age regression remains preserved at `/tmp/m0-age-regression.log` (1 passed).

M0 remains IN_PROGRESS; do not begin M1. Extracted-package compile/tests, complete content/security scan, full six-viewport live review, remaining manual review, and final EH98/propagation results still outstanding.

## Current status update — 2026-12-16

- EH98 test command is **still linking**, no test result yet. Process `eh98-quadrature-and-variance-pro-fefef87b`: Cargo PID 76373, `cc`→`collect2`→`ld` (PID 204520) chain; linker D-state, zero writes in sampled `/proc` IO, log still at `Compiling cosmogenesis-cli`; ~46m elapsed. No overlapping build launched. The earlier invalid target name invocation was an invocation error with exit 101 and zero tests, not a scientific test failure.
- Package content scan completed for M0 source tar.gz SHA-256 `0619fd785fe64647c5ff55780274caa4bfe209a71edb6f724a63f0c5e2074061` and Arena ZIP SHA-256 `969041ef7cdeffacdc2956f1d8a16c91a267e24eaf4bead735e6c24e979903e2`. ZIP integrity OK; 419 tar entries readable; extracted roots 349/342 files. No credential-pattern hits or suspicious paths; expected scripts and modes checked. Details in `M0_DEBUGGING_LOG.md`. Fresh-extraction builds/tests still pending.
- UI harness now supports viewport selection/selective checks, timestamps, partial transcripts, and context cleanup; Python compile passed. These do not constitute UI acceptance. Last complete attempt was stopped at i25 on first viewport; i10 passed; i12, i18, i19, and i05 failures remain. Focused selection result remains valid evidence.
- Invalid halo test including 0, negative, NaN, ±infinity passed 1/1. Planetary-age test remains 1/1 from earlier preserved log. No EH98 result yet.

M0 stays IN_PROGRESS. Do not start M1.

EH98 first-leg result now known: independent quadrature test passed 1/1; max relative deviation 0.000063 at 2.512e14 M_sun, under 1% threshold. The serial managed command is still running its second leg (`multi_rate_chain` merger-tree propagation test); process `eh98-quadrature-and-variance-pro-fefef87b` has no final exit status yet. Do not overlap another build.

Harness now supports `SESSION_DPR`, `SESSION_CHECKS`, and per-check wall-clock timeout `SESSION_CHECK_TIMEOUT_S`; timestamps and partial transcripts persist, and viewport contexts close in finally. Python syntax check passed. Latest merger-tree variance integration test is compiling/linking; rustc PID 231427 and linker 232665 have not emitted test results. Do not overlap builds.
