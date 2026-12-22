#!/usr/bin/env python3
"""Compress a Cargo test log and store its indexed result in SQLite."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import shutil
import sqlite3
import subprocess
from datetime import datetime, timezone
from pathlib import Path

RESULT_RE = re.compile(
    r"test result: (?:ok|FAILED)\.\s+(\d+) passed;\s+(\d+) failed;\s+(\d+) ignored;\s+(\d+) measured;\s+(\d+) filtered out"
)

SCHEMA = """
CREATE TABLE IF NOT EXISTS test_results (
  id INTEGER PRIMARY KEY,
  run_id TEXT NOT NULL,
  timestamp_utc TEXT NOT NULL,
  git_head TEXT,
  working_tree_dirty INTEGER,
  page INTEGER NOT NULL,
  label TEXT NOT NULL,
  status TEXT NOT NULL CHECK(status IN ('passed','failed')),
  exit_code INTEGER NOT NULL,
  elapsed_ms INTEGER NOT NULL,
  command TEXT NOT NULL,
  tests_passed INTEGER NOT NULL DEFAULT 0,
  tests_failed INTEGER NOT NULL DEFAULT 0,
  tests_ignored INTEGER NOT NULL DEFAULT 0,
  tests_measured INTEGER NOT NULL DEFAULT 0,
  tests_filtered INTEGER NOT NULL DEFAULT 0,
  log_gzip TEXT NOT NULL,
  log_bytes INTEGER NOT NULL,
  log_gzip_bytes INTEGER NOT NULL,
  log_sha256 TEXT NOT NULL,
  UNIQUE(run_id, page, label)
);
CREATE INDEX IF NOT EXISTS idx_test_results_run_page ON test_results(run_id, page);
CREATE INDEX IF NOT EXISTS idx_test_results_status_time ON test_results(status, timestamp_utc);
CREATE TABLE IF NOT EXISTS metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL);
"""


def insert_record(db: sqlite3.Connection, row: dict) -> None:
    tests = row.get("tests", {})
    db.execute(
        """INSERT OR IGNORE INTO test_results
        (run_id,timestamp_utc,git_head,working_tree_dirty,page,label,status,exit_code,
         elapsed_ms,command,tests_passed,tests_failed,tests_ignored,tests_measured,
         tests_filtered,log_gzip,log_bytes,log_gzip_bytes,log_sha256)
        VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
        (row["run_id"], row["timestamp_utc"], row.get("git_head"),
         None if row.get("working_tree_dirty") is None else int(row["working_tree_dirty"]),
         row["page"], row["label"], row["status"], row["exit_code"], row["elapsed_ms"],
         row["command"], tests.get("passed", 0), tests.get("failed", 0),
         tests.get("ignored", 0), tests.get("measured", 0), tests.get("filtered_out", 0),
         row["log_gzip"], row["log_bytes"], row["log_gzip_bytes"], row["log_sha256"]),
    )


def migrate_jsonl_once(db: sqlite3.Connection, legacy: Path) -> int:
    if db.execute("SELECT 1 FROM metadata WHERE key='jsonl_import_v1'").fetchone():
        return 0
    imported = 0
    if legacy.is_file():
        for line in legacy.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            row = json.loads(line)
            before = db.total_changes
            insert_record(db, row)
            imported += int(db.total_changes > before)
    db.execute("INSERT OR REPLACE INTO metadata(key,value) VALUES('jsonl_import_v1',?)", (str(imported),))
    return imported


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--log", required=True, type=Path)
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--page", required=True, type=int)
    ap.add_argument("--label", required=True)
    ap.add_argument("--status", choices=("passed", "failed"), required=True)
    ap.add_argument("--exit-code", required=True, type=int)
    ap.add_argument("--elapsed-ms", required=True, type=int)
    ap.add_argument("--command", required=True)
    ap.add_argument("--results-dir", type=Path, default=Path("reports/tests"))
    args = ap.parse_args()

    args.results_dir.mkdir(parents=True, exist_ok=True)
    log_dir = args.results_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", args.label).strip("_")[:90] or "test"
    archive = log_dir / f"{args.run_id}-page{args.page:02d}-{slug}.log.gz"
    with args.log.open("rb") as source, archive.open("wb") as destination:
        with gzip.GzipFile(filename="", mode="wb", fileobj=destination, mtime=0) as compressed:
            shutil.copyfileobj(source, compressed)

    text = args.log.read_text(errors="replace")
    counts = [0, 0, 0, 0, 0]
    for match in RESULT_RE.finditer(text):
        counts = [a + int(b) for a, b in zip(counts, match.groups())]
    head = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True)
    tree = subprocess.run(["git", "status", "--porcelain"], capture_output=True, text=True)
    archive_name = str(archive)
    try:
        archive_name = archive.resolve().relative_to(Path.cwd().resolve()).as_posix()
    except ValueError:
        pass
    row = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "run_id": args.run_id,
        "git_head": head.stdout.strip() if head.returncode == 0 else None,
        "working_tree_dirty": bool(tree.stdout.strip()) if tree.returncode == 0 else None,
        "page": args.page,
        "label": args.label,
        "status": args.status,
        "exit_code": args.exit_code,
        "elapsed_ms": args.elapsed_ms,
        "command": args.command,
        "tests": {"passed": counts[0], "failed": counts[1], "ignored": counts[2],
                  "measured": counts[3], "filtered_out": counts[4]},
        "log_gzip": archive_name,
        "log_bytes": args.log.stat().st_size,
        "log_gzip_bytes": archive.stat().st_size,
        "log_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
    }
    db_path = args.results_dir.parent / "archive.sqlite3"
    with sqlite3.connect(db_path) as db:
        db.executescript(SCHEMA)
        migrated = migrate_jsonl_once(db, args.results_dir / "results.legacy.jsonl")
        insert_record(db, row)
    print(f"result database: {db_path} ({migrated} legacy record(s) imported)")
    print(f"compressed log: {archive} ({archive.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
