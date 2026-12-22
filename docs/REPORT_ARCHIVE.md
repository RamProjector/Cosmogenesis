# Archived report files

The durable report store is `reports/archive.sqlite3`. The working tree keeps the database and `reports/README.md`; report documents, measurements, old logs and generated outputs are stored as compressed, content-addressed SQLite records. Historical report paths in other documentation identify entries in that archive and may not exist as ordinary files until restored.

## Restore and inspect

```sh
# Restore one file
python3 scripts/archive_reports.py extract reports/reference/hydro/README.md --output /tmp/hydro-README.md

# Restore the full archived reports/ hierarchy beneath a destination
python3 scripts/archive_reports.py export --prefix reports/ --output /tmp/cosmogenesis-restore

# List archive paths; search text; refresh snapshots after creating new reports
python3 scripts/archive_reports.py list --prefix reports/reference/
python3 scripts/archive_reports.py search 'CLASS v3.4.5'
python3 scripts/archive_reports.py sync
```

`export` preserves paths under the chosen destination. It does not include the archive database inside its own exported tree. The archive keeps prior versions by file path and SHA-256; missing local source copies are retained rather than treated as deleted records. The database excludes itself and SQLite sidecars from content snapshots.

Test-run metadata is queryable with `python3 scripts/test_results.py`. A compressed log referenced by a test row can be restored with `archive_reports.py extract` using its `reports/tests/logs/...` archive path.

## Build and regeneration behavior

Source and Arena package builders include `reports/archive.sqlite3` and restore the science report subtree they require into the staged package. Tests that need fixed science text fixtures use `tests/fixtures/science/`, not live report paths. Report-generating tools may recreate selected `reports/` directories as outputs; run `archive_reports.py sync` to record those outputs, then remove their local copies if database-only storage is desired.

This archive is a versioned copy of report files, not proof that historical test claims were freshly rerun. Legacy logs with missing exit status/run identity are tagged as uncertain and are not counted as verified test results.
