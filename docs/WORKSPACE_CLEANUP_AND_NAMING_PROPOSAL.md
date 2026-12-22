# Workspace cleanup, evidence consolidation, and milestone naming proposal

**Status:** cleanup audit with two cache/storage actions. No project source, raw scientific evidence, generated release package, or locked dependency declaration was deleted or renamed. The temporary pinned upstream CLASS checkout was relocated to ephemeral `/tmp`; the regenerable Cargo registry cache was removed from the persistent workspace. Both are reconstructible, but Cargo may need to redownload dependencies and CLASS must be recloned/rebuilt for future source-verified reruns.

## Adopted milestone naming policy

Alphabetic stage labels are retired as **current human-facing milestone names**. Use descriptive capability names instead:

| Descriptive name | Scope |
|---|---|
| Lattice and baseline cosmology | Minimal particle initialization and background/cosmology setup |
| Cosmological initial conditions and collisionless dynamics | 3D ICs, gravity, halo finding, and power diagnostics |
| Interactive CPU-rendered viewer | Visualization and live application interaction |
| Structure formation and resolution validation | Evolved structure, resolution limits, scientific controls, and evidence-backed claims |
| Application hardening and distribution | Packaging, recovery, usability, and release checks |

Do not conflate application validation with scientific validation. Current science plans use descriptive work-package names and explicit priorities/gates, not an A–E sequence. Old alphabetic terms remain only as quoted historical titles or stable machine/path identifiers (`stage_a`, `stage_d`, etc.) so fixtures, snapshots, configs, package scripts, and old evidence remain readable. Do not rename persisted path IDs without a versioned migration and compatibility readers. The ten-work-package scientific roadmap remains the authority for research order and acceptance gates.

## Research-data consolidation

A derived compact index has been implemented at `reports/reference/eh98_camb/REFERENCE_RUN_CATALOG.csv`, reproducible with `scripts/build_reference_run_catalog.py`. It catalogs 14 comparison/geometry runs, metadata hashes, summary residuals, and pointers to the original CSV curves/background tables. It intentionally excludes the five large IC diagnostic JSONs as run rows because they are input artifacts; their paths and digests remain in each run's provenance JSON. No data was merged destructively.

Do not collapse the per-run JSON records into one replacement file: they carry run-specific input hashes, CLASS parameters, conventions, grid metadata, and distinct caveats. The index is for navigation and comparison; the original per-run JSON and numerical curves remain canonical raw evidence.

The five IC diagnostic JSON files are about 5.8–7.3 MB each and gzip to about 0.88–1.34 MB (roughly 82–85% smaller), but active scripts expect readable `.json` files. Safest future option: publish a separately checksummed compressed archive for transport/storage while keeping the working JSONs available, or add transparently tested gzip-aware readers before replacing any active artifact. No compressed duplicates were added in this cleanup audit.

## File inventory and cleanup candidates (not deleted)

| Item | Observed state | Recommendation |
|---|---|---|
| `target/` | About 3.9 GB of Cargo build output, including debug incremental/link artifacts and release binaries | Regenerable; left untouched to preserve costly compilation and current runnable binaries. It is excluded from the workspace snapshot. |
| Cargo registry cache (`/home/user/.cargo/registry`) | About 34 MB allocated cache of downloaded crate sources/index/archives; dependency versions remain pinned in `Cargo.lock` | Removed from the persistent workspace. Cargo can reconstruct it from `Cargo.lock` when network access is available; future builds may need to redownload dependencies. No manifest/lockfile or project source changed. |
| Pinned CLASS v3.4.5 source checkout | About 29 MB; exact expected commit and wrapper hash verified; used by strict research checkers | Relocated to `/tmp/class-v3.4.5` (outside the persistent snapshot) to reduce workspace size. This scratch path is ephemeral; clone tag v3.4.5 / commit `9c8c7f6fa9db61d82859cd381b62ecfd360eb554` again when needed. No project source was removed. |
| `audit-package/*.md` and matching `docs/COSMOGENESIS_*.md` | All 13 package copies compared byte-identical to canonical docs | Keep package as distributable snapshot for now; if package is regenerated deterministically from `docs/`, the duplicate source directory can be omitted from future checkouts. Do not delete either copy until package provenance is checked. |
| Root and `dist/` archives | Root `COSMOGENESIS_CPU_RENDERER_AUDIT_PACKAGE.zip` is byte-identical to its `dist/` copy; root `COSMOGENESIS_STAGE_E_SOURCE_PACKAGE.zip` is byte-identical to its `dist/` copy. `dist/cosmogenesis-arena.zip`, root completion package, and research-QA package are not matched by those pairs. | Remove duplicate root copies only after confirming `dist/` is the canonical delivery location and checking every archive's manifest. No deletion now. |
| `reports/ui/` generated UI evidence | 120 PNGs (12.75 MiB), 16 JSON files (~0.18 MiB), one 34 KiB Playwright harness, logs/README. | Per user request, entire `reports/ui/` tree was removed; the 34 KiB harness was moved to `tests/viewer/ui_review_session.py`, now defaulting outputs to `/tmp/cosmogenesis-ui-review`. The 120 captures and generated transcripts/summaries/fixtures were removed. Package scripts were updated to include the harness from `tests/` and no longer package generated UI artifacts. |
| `reports/science/planck16_*_time.txt` | Eight zero-byte timing files were identified by prior audit; `planck16_timing.txt` and `resolution_batch_timing.txt` contain timing evidence | Treat as empty/failed capture markers. Archive a manifest entry first; ask before removal. |
| `scripts/__pycache__/` | Python bytecode cache, excluded from source package intent | Safe low-value cleanup candidate; remove only on explicit cleanup approval or during a controlled package-clean step. |

Workspace-root snapshot candidates were about 147.38 MiB before cleanup; after relocating the CLASS checkout, removing the Cargo registry cache, and removing generated UI review artifacts, they are about 80.65 MiB (a measured reduction of 66.73 MiB, approximately 69.98 MB decimal). This count covers `/home/user`, not only the project directory, and excludes system-excluded cache/build directories. `target/` uses about 3.9 GB on the live filesystem but is excluded from workspace snapshots. Reported root and `dist/` ZIP duplicates total roughly 2.1 MB; root copies remain untouched because `dist/` itself is excluded from snapshots and the root copies may be the persistent deliverables.

## Chronology and changelog integrity issue

The active session date is 2026-12-16, but repository text includes claimed events dated 2026-12-17, 2026-12-18, and 2026-12-19 (for example, the current README completion banners, `docs/PHASE_0_REPORT.md`, `docs/PERFORMANCE_AUDIT.md`, `docs/VERIFIED_CURRENT_STATE.md`, and the recent `docs/VALIDATION.md` entries). These dates are future-dated relative to this audit. I did not silently rewrite dates or certify those claims: source file timestamps are not reliable proof of when a run occurred, and bulk date editing would corrupt provenance. Before a public “official” release, reconcile each affected log against repository commit history and command/artifact evidence; either correct its date from verifiable evidence or explicitly mark the report as a future-dated imported record pending verification.

## Change-log and “official code” policy

- Current verified source changes remain in the working tree: the comoving KDK acceleration-validity guard and regression-test source, plus the source-verified curved-distance checker and compact catalog generator.
- `docs/UNIVERSE_CHANGELOG.md` records the latest research/code edits and explicit test limitations; keep it as the cosmology/research thread log.
- The repository also has milestone-, engineering-, and application-specific changelogs/reports. Do not mechanically concatenate them: each serves a different audience and contains evidence with different authority. Add a top-level release index pointing to these logs and identify which one is authoritative for source changes, test results, and scientific evidence.
- “Official” should mean source-controlled and reproducibly tested, not simply a downloadable archive or copied research package. Before a release label: review the exact diff, pass focused tests, run formatter/Clippy where available, update provenance/checksums, and label remaining acceptance gates plainly.

## Approval needed before the next destructive cleanup

1. May I remove `target/` and `scripts/__pycache__/` (rebuildable, but costly/temporary evidence respectively)?
2. Should future releases retain byte-identical root ZIP copies, or use only `dist/` as the canonical archive location?
3. Approve **Structure and Resolution Validation (SRV)** as the display title while retaining `stage_d` identifiers, or provide a preferred title?
