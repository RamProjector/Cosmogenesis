#!/usr/bin/env python3
"""Query the local paginated-test SQLite results database."""
from __future__ import annotations

import argparse
import sqlite3
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--db", type=Path, default=Path("reports/archive.sqlite3"))
    ap.add_argument("--run", help="filter to a run ID")
    ap.add_argument("--limit", type=int, default=30)
    args = ap.parse_args()
    if not args.db.is_file():
        ap.error(f"database not found: {args.db}")
    query = """SELECT run_id,page,label,status,elapsed_ms,tests_passed,tests_failed,
                      tests_ignored,tests_filtered,log_gzip
               FROM test_results"""
    params: list[object] = []
    if args.run:
        query += " WHERE run_id=?"
        params.append(args.run)
    query += " ORDER BY id DESC LIMIT ?"
    params.append(max(1, args.limit))
    with sqlite3.connect(args.db) as db:
        rows = db.execute(query, params).fetchall()
    if not rows:
        print("No matching test results.")
        return 0
    print("RUN_ID | PAGE | STATUS | ELAPSED | PASS/FAIL/IGN | LABEL | LOG")
    for run_id, page, label, status, elapsed, passed, failed, ignored, filtered, log in rows:
        log_path = Path(log)
        log_display = log if log_path.is_file() else f"archived:{log}"
        print(f"{run_id} | {page} | {status} | {elapsed/1000:.2f}s | "
              f"{passed}/{failed}/{ignored} (+{filtered} filtered) | {label} | {log_display}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
