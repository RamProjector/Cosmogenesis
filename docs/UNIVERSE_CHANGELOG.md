# COSMOGENESIS — Universe Formation Changelog

## 2026-12-16 — Workspace cleanup, UI artifact removal, and descriptive milestone policy

- Full cleanup update: the entire generated `reports/ui/` tree was removed at user request (120 PNGs = 12.75 MiB; transcripts, summaries, fixture JSONs, and logs also removed). The 34 KiB Playwright review harness was moved to `tests/viewer/ui_review_session.py`; it now writes by default to `/tmp/cosmogenesis-ui-review`, outside the persistent workspace. Packaging scripts include the harness from `tests/` and no longer expect or copy `reports/ui/` outputs. Docs now say historical UI metrics were reported at the time but are not independently backed by retained screenshots/transcripts.
- Adopted descriptive milestone names in current human-facing summaries. `docs/MILESTONE_NAMING.md` defines scopes and distinguishes scientific validation from application validation. Alphabetic stage labels are retired as current taxonomy; old run/config/test identifiers remain compatibility data. README capability table and current roadmap headings no longer use alphabetic labels. Renamed user-facing report/scripts to `reports/science/structure_resolution_analysis.md`, `reports/benchmarks/cpu_renderer_benchmark.md`, `reports/science/run_resolution_batch.sh`, and `reports/science/scripts/reproduce_structure_validation.sh`; engineering report filenames now use descriptive titles. Packaging scripts now require descriptive paths. Historical run directories and test targets were not renamed.
- Rebuilt current packages from the cleaned source: `dist/cosmogenesis-arena.zip` (1.84 MB, 310 entries; integrity check passed) and `dist/cosmogenesis-source.tar.gz` (1.64 MB, 370 entries; no screenshots or `.git`). Both package scripts pass `bash -n`; the packaged Arena archive contains `tests/viewer/ui_review_session.py` and no `reports/ui/` tree.
- Added `scripts/build_reference_run_catalog.py` and generated `reports/reference/eh98_camb/REFERENCE_RUN_CATALOG.csv` (14 run records). It consolidates navigational summaries/provenance hashes while retaining all raw per-run JSON/CSV evidence. The five multi-megabyte IC JSONs gzip 82–85% smaller, but remain uncompressed because current readers expect `.json` paths.
- Workspace size reduction: `target/` is about 3.9 GB but excluded from snapshot accounting. The 29 MB pinned CLASS checkout was relocated outside the persistent tree to ephemeral `/tmp`; the regenerable Cargo registry cache was removed (Cargo.lock/manifests unchanged). Removing those and `reports/ui/` reduced the measured `/home/user` snapshot candidate from about 147.38 MiB to 80.65 MiB (about 66.73 MiB / 69.98 MB decimal). No project source or raw cosmology evidence was removed. Future Cargo builds may redownload dependencies; future CLASS source-verified runs must reclone the pinned checkout.
- Remaining duplicate-package audit: 13 `audit-package/` Markdown files match canonical docs exactly; two root ZIP copies match files under snapshot-excluded `dist/` byte-for-byte, so root copies were retained to preserve persistent deliverables. Eight old timing files are empty; not removed because they are historical evidence markers.
- Chronology check found repository claims dated 2026-12-17 through 2026-12-19 although the authoritative session date is 2026-12-16. Dates were not silently rewritten; release chronology still requires evidence-based reconciliation.

## 2026-12-16 — CLASS v3.4.5 build, comparison and source-level debugging

- Restored pinned CLASS source into `.tmp/class-v3.4.5` and verified the commit and wrapper hash. The strict curvature diagnostic rerun now records verified provenance; the prior caveat is superseded. The maximum identity residual remains 2.046e-12 Mpc. Artifact checksums were refreshed.
- Manual gravity integrator review found `step_kdk_comoving` trusted `PeriodicGravitySolver::evaluate` to set `accelerations_valid` after a successful return. It now checks validity after both the initial (priming) force evaluation and the post-drift evaluation, preventing stale/uninitialized force arrays from being consumed when a faulty solver violates its trait contract. Added a regression integration test with a mock that succeeds on priming then omits validity on the next evaluation. `cargo check -p cosmogenesis-gravity --all-targets --locked` passes, compiling the change and test; the runtime test is not claimed because gravity test linking has repeatedly stalled and was stopped by policy.

- Added an optional pinned-source curved-distance identity checker and archived open/flat/closed trial results at four redshifts. The FLRW `D_M=S_k(chi)`, `D_A=D_M/(1+z)` identity residual is 2.05e-12 Mpc maximum across 12 samples. Re-cloned upstream v3.4.5 to `.tmp/class-v3.4.5`, verified the pinned commit, re-established the installed `direct_url.json` source path, and reran the strict checker successfully; source wrapper SHA-256 is recorded in metadata. Not an acceptance test.
- Changed validation build strategy: `CARGO_PROFILE_TEST_DEBUG=0 cargo test -p cosmogenesis-cosmology --locked` completed successfully (25 unit, 11 FLRW benchmark, 6 thermal-history tests; doc-tests 0). This is a targeted package pass only. A similar gravity package test exceeded 6 minutes in linker work; its low-CPU orphaned linker was terminated, and no gravity result is claimed.
- Added pure-function tests for the curvature helper (flat limit, open/closed sign, small-curvature limit). Combined these with adapter CSV tests: all 6 Python tests pass; relevant scripts compile; artifact SHA256 verification and `git diff --check` pass. Curved CLASS artifact itself was generated using the installed v3.4.5 wrapper, but because the referenced scratch source tree is absent the source revision remains explicitly unverified in its metadata. No formatter or broad workspace pass claimed.

- User-directed test triage: stopped the workspace test after it had run for over 30 minutes while compiling/linking `tests/viewer/live_environment.rs`; observed rustc/ld waiting with near-zero CPU and no test summary. A follow-up narrower cosmology package test was also stopped after the 180-second command limit while first compiling/linking tests; its orphaned linker was terminated. No test result is claimed. `cargo fmt --all -- --check` could not run because `cargo-fmt`/rustfmt is not installed in this environment. Avoid repeating a broad debug-profile link run without changing strategy (e.g. serial targeted tests or reduced debug info).
- Fixed stale roadmap wording that said the CLASS Python binding was absent, and updated the master-plan gate status to record the stopped test and unavailable formatter.
- Rechecked the hydro research-only reference tooling: `hydro_sod_exact.py --self-test` passes and the N=128 cell-average fixture still agrees with independent SciPy quadrature to max absolute 1.332e-15. This validates reference generation only; no solver exists and the hydro gate remains open.

- Built official CLASS v3.4.5 from pinned tag commit `9c8c7f6fa9db61d82859cd381b62ecfd360eb554`; package compilation, upstream Planck-2018 smoke test, matched σ8, and 257/1,025/4,097/16,385-sample comparisons completed. Optional adapter `scripts/compare_class_eh98.py` requires the exact source checkout, checks parameters/grid alignment, uses CLASS direct linear P(k) output, and saves CAMB-vs-CLASS plus EH98-vs-CLASS curves.
- Refined sampled maximum |P_EH98/P_CLASS−1|: 3.8234% at 257, 3.8626% at 1,025/4,097, and 3.8627% at 16,385. Max |P_CLASS/P_CAMB−1| is 0.13905% at 16,385. These remain finite-grid comparisons, not acceptance thresholds.
- Source audit corrected two wrapper API hazards: use `pk_output='linear'` (rather than relying on get_pk_all defaults), and the built v3.4.5 `Class.H0` property returned H/c despite a km/s/Mpc docstring, so the adapter validates H0 with `get_current_derived_parameters(['H0'])` and Hubble(0)×c. `comoving_distance` source returns `index_bg_conf_distance` although online docs name it D_M; curved transverse distance remains a distinct future check.
- Compared CLASS fast and direct interpolation on a 17-point subset; default max delta 0.03106% at k=2. Stress settings 40/140 and 80/280 reduced this internal interpolation discrepancy. Direct P(k) still changes up to 0.00230% between 40/140 and 80/280, so precision convergence is not declared. Outputs and hashes are archived separately.
- Manual tests: bad source checkout, deliberately shifted CAMB k grid, and mismatched echoed cosmology all reject cleanly; CLI help works. Hydro remains NOT IMPLEMENTED; full workspace Cargo tests remain unresolved in this continuation.
- Continued adapter review: validate installed `classy` provenance against the pinned local source checkout via `direct_url.json`; reject output/input path collisions and outputs inside the source tree; reject malformed CSV headers/short rows and non-finite/non-positive CAMB growth and CLASS observables; defer writing the P(k) output until CLI extraction also succeeds. Added three focused CSV validation unit tests. These guardrails were verified by a fresh 16,385-point rerun with unchanged displayed residuals (0.13905% CLASS/CAMB; 3.8627% EH98/CLASS); syntax, `git diff --check`, and focused tests pass. The full Cargo workspace test remains running without a summary; no pass is claimed.


## 2026-12-16 — CLASS v3.4.5 research update and source API audit

- Replaced obsolete planned PyPI pin 3.3.4.0 with official CLASS v3.4.5 tag, commit `9c8c7f6fa9db61d82859cd381b62ecfd360eb554`. Source-based pip build is running; no smoke-test or comparison result yet. The first direct class-code.net pip attempt was halted because TLS hostname verification failed; did not disable verification.
- Read the pinned v3.4.5 Python source. Confirmed `sigma8` is a property evaluated at z=0 and R=8/h Mpc; `get_pk_all` defaults to nonlinear behavior unless explicitly requested, so adapter must set `pk_output='linear'` and `output='mPk'`.
- Current wrapper docs and source disagree on `comoving_distance` semantics. The v3.4.5 source returns `index_bg_conf_distance`, while `angular_distance` separately applies curvature; plan now records the discrepancy and requires source/API verification before labeling radial versus transverse distance.
- Reconfirmed class cosmology mapping should use `Neff` rather than deprecated `N_eff`; Hubble is H/c in Mpc^-1, so multiply by c to compare with km/s/Mpc.


## 2026-12-16 — Sod cell-average independent verification

- Manual review clarified the fixture's `cell averages` are computed by 8-point Gauss-Legendre quadrature over the exact self-similar solution, not symbolic integration; docs and CLI help were corrected to avoid overclaiming exact integration.
- Added `scripts/verify_sod_cell_averages.py` using optional SciPy adaptive quadrature with all shock/contact/fan fronts split. It confirms the 128-cell fixture within 1.332e-15 maximum absolute state-average difference and checks contiguous cell-grid metadata; a mutated gap fixture was rejected. The first ad hoc cross-check omitted the right-shock split (showing a larger 1.071e-11 discrepancy); the maintained verifier corrected the front list and passed.
- Pinned optional SciPy 1.17.1 for this independent verifier in reference-only requirements. No COSMOGENESIS runtime dependency added.

## 2026-12-16 — CAMB radial-distance cross-check and manual review

- Extended `compare_background_growth_camb.py` to parse the project's radial comoving distance and compare it with CAMB at z>0. One-config max relative residual is 6.55082e-10; z=0 is blank because both distances vanish. Explicitly distinguish radial χ from curvature-dependent transverse distance. H and growth results remain unchanged.
- Manual verifier review: moved optional SciPy import until after argparse so `--help` works without SciPy; tolerance now rejects NaN/inf as well as non-positive values. Script compilation and fixture check passed.
- Manual review of `compare_eh98_camb.py` found malformed diagnostics could raise raw conversion exceptions and non-finite config values could evade equality checks. Added explicit type/finite/range guards; a valid CAMB 257-row run and a deliberately malformed spectrum test passed the expected success/rejection paths.
- CLASS Python binding (`classy`) is not installed in this environment; no CLASS result is claimed. Added `reports/reference/eh98_camb/CLASS_REFERENCE_PLAN.md` with a pinning, convention, amplitude matching, precision-sensitivity and acceptance-neutral comparison protocol.

## 2026-12-16 — EH98/CAMB k-grid refinement and long-run checks

- Extended the EH98/CAMB log-k comparison to 1,025, 4,097 and 16,385 samples (in addition to 32 and 257). Max sampled absolute residuals: 3.821509%, 3.822175%, and 3.822175%, respectively; nested 4,097/16,385 grids hit the same maximum at k=0.06286365719 Mpc^-1. This supports a stable sampled extremum on this grid family, not a continuous upper bound or acceptance pass. Mean/RMS values and the full CSVs are archived in `reports/reference/eh98_camb/`; all artifacts are indexed by `SHA256SUMS.txt`.
- All grids preserve the same IC realization summary. The new 16,385 row table is within the CLI's bounded maximum and completed quickly; no change to production physics.

## 2026-12-16 — CAMB background/growth check and manual review

- Added `scripts/compare_background_growth_camb.py` and archived 8-redshift H(z)/growth comparison artifacts. On the pinned Planck-style config, max relative H residual is 2.92e-12; max growth residual at k=0.01 Mpc^-1 is 0.08552% at z=50. CSV records CAMB scale dependence across k={0.001,0.01,0.1}; same run/output paths were byte-reproducible. No tolerance/acceptance threshold; CLASS and wider redshift/k coverage remain open.
- Added detailed interpretation and reproduction instructions in `reports/reference/eh98_camb/BACKGROUND_GROWTH.md`.

## 2026-12-16 — Manual provenance review and IC comparison hardening

- Manual review found the CAMB comparison metadata's generic transfer label could misidentify an EH98 no-wiggle run, and matching only n_side/ns/sigma8 was insufficient to catch a changed cosmology/config. IC diagnostics now echo transfer-model and explicit cosmological parameters; comparison verifies these against the TOML config and rejects malformed/unsorted spectrum rows. Release build and both 32/257 sample comparisons passed after regeneration.
- Confirmed deterministic CLI diagnostics by byte-comparing a repeated 257-sample export. Deliberate Ωb and transfer-model mismatch fixtures were rejected before outputs were written. A temporary no-wiggle config emitted `eh98_no_wiggle` and traversed the comparator successfully. Malformed TOML now produces a concise input error rather than a traceback; CAMB P(k) outputs are also checked for finite positive values and expected shape.
- Manual Sod-reference review identified the missing vacuum-Riemann guard. The exact solver now rejects divergent states with no positive-pressure star solution; its built-in vacuum rejection check passes.

## 2026-12-16 — Sod analytic reference tooling and denser IC comparison path

- Added `scripts/hydro_sod_exact.py`, a dependency-free exact ideal-gas Sod Riemann reference generator, plus `reports/reference/hydro/README.md` and 1001-point primitive / N=128 cell-averaged fixtures. The cell-average mode splits Gauss quadrature at wave fronts and checks integrated mass, total energy, and net pressure impulse (momentum). Self-tests pass across shock/rarefaction patterns. This is not a hydro solver or solver-validation pass.
- Added optional `--spectrum-samples` to CLI `ic-diagnostics`; release build succeeded. Default 32-point output matched archived spectrum/realization summary, range guard rejects 1, and a 257-point output passed count, monotonicity, endpoints and unchanged-realization checks.
- Repeated CAMB 2.0.5 comparison on the 257-point grid: max absolute relative EH98/CAMB residual 3.7884%, mean absolute 1.3079%, RMS 1.4833%; sampled maximum is larger than the sparse-grid 3.5228%, confirming 32 points did not bound the between-sample peak. Separate CSV/metadata/diagnostic artifacts preserve both runs. No acceptance threshold or production change.
- Hardened comparison input provenance by requiring the diagnostics path echo match the requested config path and matching n_side, n_s and sigma8; negative path-mismatch test passed.

## 2026-12-16 — Hydrodynamics research gate expanded

- Added `docs/HYDRO_METHOD_SELECTION_AND_VALIDATION_GATE.md` after a repository source scan confirmed no spatial gas solver; existing SAM reservoirs are explicitly distinguished from hydro.
- Documented SPH, Godunov finite volume, moving mesh, AMR and meshless finite-volume trade-offs, with source references and cautions about code-/problem-specific results.
- Added source-backed engine/snapshot contracts, candidate comoving continuity/Euler equations (explicitly flagged for convention derivation), an 80-byte/element hypothetical raw-state memory floor (not peak RSS), and gated H0–H5 verification progression.
- Ran `git diff --check` over edited science docs and structural checks on the gate; passed. No runtime implementation or physics change; hydro remains NOT IMPLEMENTED.
- Started background process `workspace-test-suite-27634bbe` with `CARGO_BUILD_JOBS=2 cargo test --workspace --locked`. It is still linking large test targets; no pass/fail result yet. Continue monitoring this process rather than launching a duplicate.
- Added `cosmogenesis ic-diagnostics --spectrum-samples N` (default remains 32; bounds 2..=1,000,000) to export log-spaced transfer/P(k) reference samples. A release CLI rebuild and runtime checks have since passed; the dense 257-point comparison is archived separately below.
- `cargo fmt --all -- --check` could not run because this environment has no `cargo-fmt`/`rustfmt` component.

## 2026-12-16 — Priority 1 EH98/CAMB reference comparison

- Added optional `scripts/compare_eh98_camb.py` and exact reference-only requirement `scripts/reference-requirements.txt` (`camb==2.0.5`); no runtime Rust dependency added.
- Generated the target spectrum using the compiled Rust CLI's `ic-diagnostics` on `configs/experiments/stage_d/planck32.toml` and compared it with linear CAMB P(k), matching H0, baryon/CDM densities, massless Neff=3.046, Tcmb, ns and sigma8 in physical Mpc units.
- On 32 sampled k values from 1e-4 to 2 Mpc^-1, measured max absolute EH98/CAMB residual 3.5228%, mean absolute 1.2935%, RMS 1.4852%. Same command rerun produced byte-identical CSV and metadata.
- This is an INCONCLUSIVE comparison result, not a pass criterion and not proof CAMB is observational truth. CLASS, denser sampling, growth/background comparisons, and tolerance rationale remain open.

## 2026-12-16 — Priority 0 source inventory and evidence refresh

- Verified current source presence for `cosmogenesis-structure/src/lineage.rs` and `cosmogenesis-universe/src/path_a.rs`; ran relevant release suites and the actual compiled catalog→lineage→Path A example.
- Fresh release evidence: 200 tests passed across selected cosmology, IC, gravity, engine, structure, universe and viewer targets; one gravity throughput test remained ignored. This is not a workspace-wide test result.
- Executed `build_particle_history` on `runs/stage_d/planck16`: 7 catalog epochs; 40 halo states; 17 overlap links; 3 lineage events; 40 sampled central-SAM states. Early fixture catalogs z=20,10,5,2 are empty, detections begin at z=1. This confirms offline post-snapshot operation, not live lineage integration.
- Confirmed hydro operator is scaffolding/no-op; no production gas solver or coupled cooling/chemistry path is claimed.
- Added the ten requested `UNIVERSE_*.md` planning, inventory, research, causal, resolution, validation, observational, open-question and roadmap deliverables.
- Corrected only stale comments in `configs/experiments/stage_d/planck32.toml`: source already specified `n_side=32`; comment and description said 16³. No physics parameter was changed.
- Recomputed the resolution-audit density conversion from the declared SI constants. The previous `DOMAIN_AND_RESOLUTION_AUDIT.md` entry gave `rho_m0=1.612e10 M_sun/Mpc^3`, inconsistent with its own SI density and particle-mass table. Correct value is `3.97146420968e10 M_sun/Mpc^3`; the table particle masses already corresponded to the corrected value.
- The first `cargo run` validation attempt timed out during first-time dependency compilation. After the incremental `cargo build --release -p cosmogenesis-cli` completed, `target/release/cosmogenesis validate configs/experiments/stage_d/planck32.toml` succeeded; CLI validation succeeded for the 100 Mpc config and reported N=32,768 particles.
- No production physics, numerical method, constants, or model parameters were modified in this audit.

## Evidence limits

The targeted suites establish selected code contracts and numerical regression cases. No full workspace test, fresh CLASS/CAMB cross-code comparison, hydro validation, full observational likelihood, or complete Milestone 1 acceptance has been run as part of this entry. See `UNIVERSE_VALIDATION_MATRIX.md`.

## 2026-12-21 — Reports tree index and path cleanup

- Rewrote `reports/README.md` to document the directories that actually exist, their evidence roles, and preservation rules. Clarified that accuracy-report logs are created on demand, while `latest.md` is only the most recently generated snapshot.
- Paired the renderer benchmark filenames under `reports/benchmarks/` as `cpu_renderer_benchmark.md` and `cpu_renderer_benchmark.json`; renamed the resolution-batch timing evidence to `reports/science/resolution_batch_timing.txt` and updated its writer and documentation references.
- Reconciled stale documentation/source references to absent `reports/renders/` and `reports/research/` trees: historical capture claims are now explicitly historical/not retained, and spatial/rendering research comments point to the consolidated `docs/RESEARCH.md`.
- No scientific measurements or reference datasets were removed or relocated. The eight zero-byte timing markers remain pending a separate decision; the reference, performance, science, engineering, and rendering evidence directories remain intact.

## 2026-12-21 — Unified compressed report archive

- Extended `reports/archive.sqlite3` to store both paginated test-run records and versioned snapshots of every current file under `reports/` (excluding the archive database itself and SQLite sidecars to avoid recursion).
- Added `scripts/archive_reports.py` for incremental sync, listing, text search and exact extraction by path/hash. Updated test runs trigger a report-archive sync at exit; prior file versions are retained by SHA-256.
- Archived 108 current report files across 109 file versions; compressed report payloads occupy 6,956,837 bytes versus 36,262,466 bytes of source data (19.2%). Database size is about 6.8 MiB. Hydro README extraction matched its source byte-for-byte.
- Preserved and imported the one-record JSONL test-result pilot. The database currently contains three doctest-page execution records; historical narrative counts elsewhere remain historical source documents, not newly verified test-run records.
- Follow-up log inventory found 19 uncatalogued temporary Cargo test logs under `/tmp/cosmogenesis-test-pages/` (56,929 bytes). Archived gzip copies under `reports/tests/legacy-logs/` (20,128 bytes) and captured checksums, source paths, test-summary counts, and completion uncertainty in `manifest.json`. These are imported as legacy report artifacts only—not as verified test-run database rows—because they lack reliable run grouping/exit status; the universe log is explicitly incomplete. Synced these artifacts into `reports/archive.sqlite3`.
- Continued the log sweep: the only other `/tmp` log was an old pdfTeX build log from the external CLASS checkout (`class.log`, 9,769 bytes, dated 2016). Archived a compressed copy and source/meaning manifest under `reports/reference/eh98_camb/legacy-logs/`; it is explicitly not represented as current project validation. Workspace scan found no loose `.log`, `.out`, `.err`, or UI transcript files outside the organized reports tree.

## 2026-12-21 — Database-only report working tree

- User authorized removing report/log source copies after archiving. `reports/` now contains only `archive.sqlite3` and its restore/index README. All previously archived report assets remain addressable; archive sync now retains snapshots for missing source paths instead of deleting their current pointers.
- Added whole-tree archive export. The source and Arena package builders now include the SQLite archive and restore the 21-file science subtree required by package consumers. Rebuilt packages after cleanup: source 8.36 MB and Arena 8.58 MB, both inside the 15 MB budget with integrity checks passing.
- Moved the accuracy-report generator to `scripts/generate_accuracy_report.py`. Moved two science text fixtures from reports to `tests/fixtures/science/`, updated their test paths, and verified `stage_d_science` 8/8. Test-page logs are captured in SQLite and their duplicate filesystem copies are removed after sync.
- Final tree snapshot contains 133 current archived report paths across 141 preserved file versions; zlib payloads total 6,998,612 bytes for 36,332,687 source bytes (19.3%, before SQLite overhead). `reports/archive.sqlite3` excludes itself from its own archive.
- Paginated doctest page 14 passed after correcting its dispatch index; a preceding failed dispatch remains recorded as a failed attempt and is not counted as a test failure in the Rust suite.
