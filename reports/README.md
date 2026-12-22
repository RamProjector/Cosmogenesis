# Reports and research evidence

The report documents and evidence files are stored in `archive.sqlite3`; this checkout intentionally keeps only the archive database and this index. Paths below describe the archived layout, not guaranteed on-disk directories. The archive is not the canonical home for design documentation; current plans and methods live under `docs/`. Restore a file with `python3 scripts/archive_reports.py extract reports/PATH --output DEST`, or restore the archived tree with `python3 scripts/archive_reports.py export --prefix reports/ --output DEST`.

## Directory map

| Path | Contents and handling |
|---|---|
| `benchmarks/` | Archived renderer benchmark files: paired Markdown interpretation and machine-readable JSON. Restore them from `archive.sqlite3` when needed. |
| `engineering/` | Application and viewer engineering reports, including historical validation snapshots. Historical counts are not fresh test results. |
| `performance/` | Performance analysis (`BASELINE.md`, `SCALING.md`, `MEMORY.md`, `OPTIMIZATION_HISTORY.md`) and raw per-run records under `machine/`. Treat machine JSON as evidence; do not hand-edit measured values. |
| `reference/eh98_camb/` | Pinned cosmology/reference-code comparison plans, run catalog, CSV/JSON outputs, metadata and checksums. Preserve source data and checksum relationships. The isolated `legacy-logs/` subdirectory holds an old upstream CLASS documentation-build log, not simulation/test evidence. |
| `reference/hydro/` | Analytic Sod reference fixtures and their usage/limitations. These are not solver-validation results. |
| `rendering/` | Renderer implementation, audit, and historical completion/validation reports. The current benchmark is in `benchmarks/`. |
| `science/` | Archived structure-formation run evidence, controls, timing records and reproduction scripts. Their source files are compressed in the database; restore them when direct filesystem access is needed. The eight zero-byte `planck16_*_time.txt` markers are retained as historical artifacts, not interpreted as measurements. |
| `science/scripts/` | Reproduction helpers for the science evidence above. |
| `tests/` | Archived paginated test logs, imported legacy logs/manifest, and the preserved one-record JSONL pilot. Test summaries are indexed in `archive.sqlite3`; query them with `python3 scripts/test_results.py`. Keep test outcomes distinct from research evidence and retain commit/dirty-tree metadata. |

At the root, `archive.sqlite3` is the searchable, compressed archive for the reports tree (the database file itself is excluded from its own archive). `python3 scripts/archive_reports.py sync` snapshots new/changed report files and preserves older file versions by path and SHA-256; `list`, `search`, and `extract` subcommands inspect and restore archived content. Missing source copies remain retrievable; they are not dropped from the archive. The paginated test runner refreshes the archive when a page exits. The archive currently stores about 7.0 MB of compressed report payloads versus about 36.3 MB of source bytes; SQLite index/metadata overhead is additional.

`scripts/generate_accuracy_report.py` produces a new accuracy report, creates `reports/logs/` on demand, and mirrors the newest generated report to `reports/latest.md`. `latest.md` means **most recently generated**, not necessarily recently rerun; check its timestamp and validation scope before citing it. After generation, run `python3 scripts/archive_reports.py sync` to store the new report in the database.

## Evidence rules

- Keep machine-readable measurements beside their human-readable interpretation where they are a pair.
- Retain inputs, outputs, metadata and checksums for pinned reference runs together.
- Label historical reports as historical; never promote old test counts or screenshots to current verification.
- Keep ephemeral UI review outputs outside this tree (`/tmp/cosmogenesis-ui-review` by default). The former persistent `reports/ui/` tree was removed at user request.
- Do not create empty placeholder subdirectories for absent `research/` or `renders/` collections. Older documents may mention those paths historically; verify whether any artifacts actually exist before treating them as current.

## Accuracy report generator

```sh
python3 scripts/generate_accuracy_report.py               # run reference suite and throughput benchmark
python3 scripts/generate_accuracy_report.py --skip-suite  # reuse benchmark + static ledger only
python3 scripts/generate_accuracy_report.py --skip-bench  # reference suite only
```

The generator runs `reference_suite` and the release throughput benchmark, extracts measured convergence/stability/reproducibility values, and combines them with the static accuracy ledger and scope statements. Wall-clock measurements are published values, not pass criteria. Running it updates `latest.md` and adds a timestamped file under `logs/`; do not run it just to refresh layout documentation.
