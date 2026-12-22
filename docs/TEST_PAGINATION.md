# Paginated workspace testing

Use the package-page runner when a complete workspace test run is inconvenient or has a long compile/link phase:

```sh
scripts/test_pages.sh list
scripts/test_pages.sh 1     # core and matter
scripts/test_pages.sh 2     # cosmology, initial conditions, storage
scripts/test_pages.sh 3     # gravity
scripts/test_pages.sh 4     # structure and engine
scripts/test_pages.sh 5     # stars, galaxies, planetary science, geology
scripts/test_pages.sh 6     # universe except long u9c-u9f regressions
scripts/test_pages.sh 7     # universe u9c restart regression only
scripts/test_pages.sh 8     # universe u9d large-step regression only
scripts/test_pages.sh 9     # universe u9e event-citation regression only
scripts/test_pages.sh 10    # universe u9f checkpoint regression only
scripts/test_pages.sh 11    # visualization
scripts/test_pages.sh 12    # viewer
scripts/test_pages.sh 13    # CLI
scripts/test_pages.sh 14    # workspace doctests
scripts/test_pages.sh all  # all pages, sequentially
```

Each package page runs `cargo test --locked --tests -p PACKAGE`, which executes library/binary unit tests and registered integration tests without compiling examples or benchmarks as incidental Cargo targets. Page 14 separately runs `cargo test --locked --doc --workspace`. The universe integration tests u9c–u9f each have their own page because u9c and u9d were still running after 60 seconds, while a combined run that also included u9e/u9f did not finish within a 90-second observation window. The remaining universe unit tests plus five shorter integration cases pass separately in about 48 seconds. A failure stops that page immediately. Each package result is stored transactionally in `reports/archive.sqlite3`. The runner temporarily writes a compressed console log under `reports/tests/logs/`, syncs it into the archive, then removes the on-disk duplicate; the archived log can be restored with `archive_reports.py extract`. The indexed records include run ID, package/page, command, commit and dirty-tree flag, duration, test counts, compressed-log size and SHA-256. The runner refreshes the report-content archive on exit (including after a test failure). Query recent results with `python3 scripts/test_results.py`; use `--run RUN_ID` to filter. List/search/extract archived report files with `python3 scripts/archive_reports.py {list|search|extract}`; resync manually with `python3 scripts/archive_reports.py sync`. `CARGO_TARGET_DIR` defaults to `/var/tmp/cosmogenesis-target` to avoid the known slow-linking behavior when Cargo's target tree is on the workspace filesystem. `CARGO_BUILD_JOBS` defaults to 2. Override either with environment variables when appropriate. The runner does not use `--release`, does not include ignored tests, and does not assert that a subset is equivalent to a complete workspace pass.

A page passing is **partial validation only**. After the pages pass, run `scripts/test_pages.sh all` (or the equivalent full workspace command) for a complete result. If the full run is still too costly, report the exact pages/packages completed and the remaining ones; never sum separate historical test counts as a current full-suite result.

## Current paginated run notes

The first two package batches (pages 1–4 in the current grouping) passed in separate package runs. The four non-universe packages in page 5 (stars, galaxies, planetary, geology) passed; universe integration regressions u9c/u9d remained active beyond the observation window, so the process was stopped rather than counted as a pass. Page 6 now passes the universe library tests and the five shorter multi-rate tests (four long cases are filtered to their own pages). The visualization/viewer/CLI batch also passed, including a viewer test correction: `/api/scene` is referenced by the assembled controller JavaScript, not the HTML shell, so the assertion now checks `APP_JS`. Workspace doc-tests passed on page 14. The four isolated universe regression pages and one complete sequential `all` run remain outstanding.

## Test discovery

The root `Cargo.toml` is a virtual workspace, but member manifests explicitly declare integration test targets whose source files live under the root `tests/` tree. Running each package with `cargo test -p PACKAGE` includes those package-owned targets. The test-page runner covers workspace package tests, including those explicit root-level test paths. Confirm future test files are registered in an appropriate package manifest; a source file merely placed under root `tests/` is not automatically discovered by a virtual workspace.
