#!/usr/bin/env python3
"""Snapshot, search, list, and extract report files in reports/archive.sqlite3."""
from __future__ import annotations

import argparse
import hashlib
import sqlite3
import zlib
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"
DB_DEFAULT = REPORTS / "archive.sqlite3"

SCHEMA = """
CREATE TABLE IF NOT EXISTS report_versions (
  path TEXT NOT NULL,
  sha256 TEXT NOT NULL,
  captured_utc TEXT NOT NULL,
  source_mtime_ns INTEGER NOT NULL,
  source_bytes INTEGER NOT NULL,
  codec TEXT NOT NULL DEFAULT 'zlib-9',
  content BLOB NOT NULL,
  PRIMARY KEY(path, sha256)
);
CREATE TABLE IF NOT EXISTS report_current (
  path TEXT PRIMARY KEY,
  sha256 TEXT NOT NULL,
  FOREIGN KEY(path,sha256) REFERENCES report_versions(path,sha256)
);
CREATE INDEX IF NOT EXISTS idx_report_current_hash ON report_current(sha256);
"""


def connect(db_path: Path) -> sqlite3.Connection:
    db_path.parent.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(db_path, timeout=30)
    db.execute("PRAGMA foreign_keys=ON")
    db.execute("PRAGMA busy_timeout=30000")
    db.executescript(SCHEMA)
    return db


def sync(db_path: Path) -> None:
    candidates = []
    for p in REPORTS.rglob("*"):
        if not p.is_file() or p.resolve() == db_path.resolve():
            continue
        if p.name.endswith(("-wal", "-shm", "-journal")):
            continue
        candidates.append(p)
    captured = datetime.now(timezone.utc).isoformat(timespec="seconds")
    saved = unchanged = 0
    with connect(db_path) as db:
        present = set()
        for p in sorted(candidates):
            rel = p.relative_to(ROOT).as_posix()
            present.add(rel)
            raw = p.read_bytes()
            digest = hashlib.sha256(raw).hexdigest()
            compressed = zlib.compress(raw, level=9)
            stat = p.stat()
            exists = db.execute(
                "SELECT 1 FROM report_versions WHERE path=? AND sha256=?", (rel, digest)
            ).fetchone()
            if not exists:
                db.execute(
                    "INSERT INTO report_versions(path,sha256,captured_utc,source_mtime_ns,source_bytes,codec,content) "
                    "VALUES(?,?,?,?,?,'zlib-9',?)",
                    (rel, digest, captured, stat.st_mtime_ns, len(raw), compressed),
                )
                saved += 1
            else:
                unchanged += 1
            db.execute(
                "INSERT INTO report_current(path,sha256) VALUES(?,?) "
                "ON CONFLICT(path) DO UPDATE SET sha256=excluded.sha256",
                (rel, digest),
            )
        current_paths = {r[0] for r in db.execute("SELECT path FROM report_current")}
        missing_sources = current_paths - present
        # Missing originals remain addressable as the last archived snapshot.
        # This is deliberate: the database is the durable report store.
    with sqlite3.connect(db_path) as db:
        blobs = db.execute("SELECT COALESCE(SUM(length(content)),0) FROM report_versions").fetchone()[0]
        original = db.execute("SELECT COALESCE(SUM(source_bytes),0) FROM report_versions").fetchone()[0]
        versions = db.execute("SELECT COUNT(*) FROM report_versions").fetchone()[0]
    print(f"snapshot updated: {saved} new/changed, {unchanged} unchanged, {len(missing_sources)} source file(s) absent but retained")
    print(f"versions: {versions}; stored report payloads: {blobs:,} / {original:,} bytes ({blobs/max(original,1):.1%})")
    print(f"database: {db_path}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--db", type=Path, default=DB_DEFAULT)
    sub = ap.add_subparsers(dest="action", required=True)
    sub.add_parser("sync", help="snapshot current reports and preserve prior versions")
    ls = sub.add_parser("list", help="list current archived files")
    ls.add_argument("--prefix", default="", help="filter by path prefix")
    search = sub.add_parser("search", help="search current UTF-8 report contents")
    search.add_argument("term")
    extract = sub.add_parser("extract", help="restore one archived version")
    extract.add_argument("path")
    extract.add_argument("--output", required=True, type=Path)
    extract.add_argument("--sha256", help="select an older version by hash prefix")
    export = sub.add_parser("export", help="restore all current archived files under a path prefix")
    export.add_argument("--prefix", default="reports/", help="archive path prefix (default: reports/)")
    export.add_argument("--output", required=True, type=Path, help="destination root, preserving archived paths")
    args = ap.parse_args()

    if args.action == "sync":
        sync(args.db)
        return 0
    if not args.db.is_file():
        ap.error(f"database not found: {args.db}; run `python3 scripts/archive_reports.py sync` first")
    with connect(args.db) as db:
        if args.action == "list":
            rows = db.execute(
                "SELECT v.path,v.sha256,v.source_bytes,length(v.content),v.captured_utc "
                "FROM report_current c JOIN report_versions v USING(path,sha256) "
                "WHERE v.path LIKE ? ORDER BY v.path", (args.prefix + "%",)
            )
            for path, digest, size, packed, stamp in rows:
                print(f"{path}\t{size}\t{packed}\t{digest}\t{stamp}")
        elif args.action == "search":
            needle = args.term.casefold()
            rows = db.execute(
                "SELECT v.path,v.content FROM report_current c JOIN report_versions v USING(path,sha256) "
                "ORDER BY v.path"
            )
            for path, packed in rows:
                try:
                    text = zlib.decompress(packed).decode("utf-8").casefold()
                except (UnicodeDecodeError, zlib.error):
                    continue
                if needle in text:
                    print(path)
        elif args.action == "export":
            prefix = args.prefix.rstrip("/") + "/"
            rows = db.execute(
                "SELECT v.path,v.content FROM report_current c JOIN report_versions v USING(path,sha256) "
                "WHERE v.path LIKE ? ORDER BY v.path", (prefix + "%",)
            )
            count = 0
            for path, packed in rows:
                target = args.output / path
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(zlib.decompress(packed))
                count += 1
            print(f"restored {count} files from {prefix} into {args.output}")
        else:
            if args.sha256:
                row = db.execute(
                    "SELECT content FROM report_versions WHERE path=? AND sha256 LIKE ? ORDER BY captured_utc DESC LIMIT 1",
                    (args.path, args.sha256 + "%"),
                ).fetchone()
            else:
                row = db.execute(
                    "SELECT v.content FROM report_current c JOIN report_versions v USING(path,sha256) WHERE v.path=?",
                    (args.path,),
                ).fetchone()
            if not row:
                ap.error(f"no archived version found for {args.path}")
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_bytes(zlib.decompress(row[0]))
            print(f"restored {args.path} -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
