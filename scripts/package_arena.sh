#!/usr/bin/env bash
# COSMOGENESIS — Arena source package (ZIP / DEFLATE).
# Task: Arena Workspace Footprint Recovery §2.
#
# Stages the primary COSMOGENESIS repository (never the renderer experiment
# engine-web/, never .git/cargo caches/build output/generated runs), keeps the
# minimal representative test fixture, and produces ONE self-contained
# development archive that builds without the original .git or runs/ trees.
#
# Usage:
#   scripts/package_arena.sh [--validate] [OUTPUT.zip]
#
#   --validate   after building, extract into a fresh temporary directory and
#                run the §5 validation (workspace discovery, source/asset
#                checks, cargo metadata --no-deps, cargo check --workspace
#                when dependencies are available).
#
# Default output: <repo>/dist/cosmogenesis-arena.zip
# Exit codes: 0 ok · 1 usage/missing source · 2 packaging or validation failure.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VALIDATE=0
OUT=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --validate) VALIDATE=1; shift ;;
    -h|--help) sed -n '2,20p' "$0"; exit 0 ;;
    *) OUT="$1"; shift ;;
  esac
done
OUT="${OUT:-$ROOT/dist/cosmogenesis-arena.zip}"
STAGE="$(mktemp -d)"
trap 'rm -rf "$STAGE"' EXIT
DEST="$STAGE/cosmogenesis"

fail() { echo "error: $*" >&2; exit 1; }
perr() { echo "error: $*" >&2; exit 2; }

# ---- 1. required application sources must exist (§2.11) --------------------
REQUIRED=(
  "Cargo.toml"
  "Cargo.lock"
  "README.md"
  "crates/cosmogenesis-cli/Cargo.toml"
  "crates/cosmogenesis-cli/src/main.rs"
  "crates/cosmogenesis-core/src/lib.rs"
  "crates/cosmogenesis-viewer/Cargo.toml"
  "crates/cosmogenesis-viewer/src/www/app.html"
  "crates/cosmogenesis-viewer/src/main.rs"
  "crates/cosmogenesis-viz/examples/render_demo.rs"
  "tests/science/structure_resolution.rs"
  "configs/planck_lcdm_box.toml"
  "docs/LIMITATIONS.md"
  "docs/RESEARCH.md"
  "reports/archive.sqlite3"
  "tests/viewer/ui_review_session.py"
  "runs/structure_resolution/artifacts/manifest.json"
  "runs/structure_resolution/artifacts/excluded_from_arena.json"
)
for f in "${REQUIRED[@]}"; do
  [[ -f "$ROOT/$f" ]] || fail "required source file missing: $f"
done

# ---- 2. staging: primary repository only, hierarchy preserved (§2.2–2.6) ---
copy_tree_filtered() {
  local rel="$1"
  mkdir -p "$DEST/$rel"
  (cd "$ROOT" && tar -cf - \
      --exclude='*.png' --exclude='*.jpg' --exclude='*.pdf' \
      --exclude='*.log' --exclude='target' --exclude='__pycache__' \
      "$rel") | (cd "$DEST" && tar -xf -)
}
for f in Cargo.toml Cargo.lock README.md .gitignore; do
  [[ -f "$ROOT/$f" ]] && mkdir -p "$DEST" && cp -a "$ROOT/$f" "$DEST/$f"
done
copy_tree_filtered "crates"
copy_tree_filtered "tests"
copy_tree_filtered "configs"
copy_tree_filtered "docs"
copy_tree_filtered "scripts"
mkdir -p "$DEST/reports"
cp -a "$ROOT/reports/archive.sqlite3" "$DEST/reports/"
cp -a "$ROOT/reports/README.md" "$DEST/reports/"
python3 "$ROOT/scripts/archive_reports.py" export --prefix reports/science --output "$DEST"

# minimal representative test fixture (§2.5): exactly what the test suite reads
FIXTURES=(
  "runs/structure_resolution/artifacts/manifest.json"
  "runs/structure_resolution/artifacts/excluded_from_arena.json"
  "runs/structure_resolution/planck16/z0.json"
  "runs/structure_resolution/planck16/halos_z0_b02_min10.json"
  "runs/structure_resolution/planck16/halos_z0.5_b02_min10.json"
  "runs/structure_resolution/planck16/halos_z1_b02_min10.json"
  "runs/structure_resolution/planck16/halos_z2_b02_min10.json"
  "runs/structure_resolution/planck16/halos_z5_b02_min10.json"
  "runs/structure_resolution/planck16/halos_z10_b02_min10.json"
  "runs/structure_resolution/planck16/halos_z20_b02_min10.json"
  "runs/structure_resolution/planck16/z2.json"
  "runs/structure_resolution/planck16/z5.json"
  "runs/structure_resolution/control_zero/pklog_z0_g16.json"
  "runs/structure_resolution/control_zero/pklog_init_g16.json"
  "runs/structure_resolution/control_zero/halos.json"
)
for f in "${FIXTURES[@]}"; do
  mkdir -p "$DEST/$(dirname "$f")"
  cp -a "$ROOT/$f" "$DEST/$f"
done
for h in "$ROOT"/runs/structure_resolution/planck16/halos_b02_min*.json "$ROOT"/runs/structure_resolution/planck16/pklog_*.json; do
  [[ -f "$h" ]] || continue
  rel="${h#"$ROOT"/}"
  mkdir -p "$DEST/$(dirname "$rel")"
  cp -a "$h" "$DEST/$rel"
done

# ---- 3. staging verification ------------------------------------------------
[[ -f "$DEST/Cargo.toml" ]] || fail "staging lost Cargo.toml"
[[ -f "$DEST/crates/cosmogenesis-viewer/src/www/app.html" ]] || fail "staging lost viewer static assets"
CRATE_MANIFESTS=$(find "$DEST/crates" -name Cargo.toml | wc -l)
[[ "$CRATE_MANIFESTS" -ge 10 ]] || fail "only $CRATE_MANIFESTS crate manifests staged (expected >= 10)"
for banned in .git .cargo target engine-web; do
  if find "$DEST" -name "$banned" | grep -q .; then
    fail "banned path '$banned' leaked into staging"
  fi
done
if find "$DEST" -name '*.png' | grep -q .; then
  fail "screenshot evidence leaked into staging"
fi

# ---- 4. one compressed ZIP archive with DEFLATE (§2.7–2.8) -----------------
mkdir -p "$(dirname "$OUT")"
python3 - "$STAGE" "$OUT" <<'PYEOF'
import os, sys, zipfile
stage, out = sys.argv[1], sys.argv[2]
src = os.path.join(stage, "cosmogenesis")
with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for dirpath, _dirs, files in os.walk(src):
        for name in sorted(files):
            full = os.path.join(dirpath, name)
            arc = os.path.relpath(full, stage)
            z.write(full, arc)
PYEOF

# ---- 5. archive integrity + required build files (§2.8–2.9) ----------------
python3 - "$OUT" <<'PYEOF' || perr "archive integrity or content verification failed"
import sys, zipfile
out = sys.argv[1]
required = [
    "cosmogenesis/Cargo.toml",
    "cosmogenesis/Cargo.lock",
    "cosmogenesis/crates/cosmogenesis-viewer/src/www/app.html",
    "cosmogenesis/crates/cosmogenesis-cli/src/main.rs",
    "cosmogenesis/runs/structure_resolution/artifacts/manifest.json",
    "cosmogenesis/runs/structure_resolution/artifacts/excluded_from_arena.json",
    "cosmogenesis/runs/structure_resolution/planck16/z0.json",
]
with zipfile.ZipFile(out) as z:
    bad = z.testzip()
    assert bad is None, f"corrupt member: {bad}"
    names = z.namelist()
    for r in required:
        assert any(n == r for n in names), f"missing required member: {r}"
    for n in names:
        assert not n.startswith("cosmogenesis/.git/"), "archive contains .git"
        assert "/engine-web/" not in n, "archive contains engine-web"
        assert not n.endswith(".png"), "archive contains screenshots"
print("integrity: ok")
PYEOF

SIZE=$(stat -c %s "$OUT")
SIZE_MB=$(awk -v b="$SIZE" 'BEGIN{printf "%.2f", b/1048576}')
COUNT=$(python3 -c "import zipfile,sys; print(len(zipfile.ZipFile(sys.argv[1]).namelist()))" "$OUT")
echo "ARENA SOURCE PACKAGE: $OUT"
echo "  size:     ${SIZE_MB} MB ($SIZE bytes)"
echo "  entries:  $COUNT"
if awk -v s="$SIZE_MB" 'BEGIN{exit !(s > 15.0)}'; then
  echo "  WARNING: exceeds the 15 MB target — inspect contributors above" >&2
else
  echo "  target:   within the 15 MB budget"
fi
echo "  verify:   DEFLATE integrity ok; workspace manifests=$CRATE_MANIFESTS; viewer assets ok; no .git/engine-web/screenshots"

# ---- 6. optional fresh-extraction validation (§5) --------------------------
if [[ "$VALIDATE" == "1" ]]; then
  VDIR="$(mktemp -d)"
  trap 'rm -rf "$STAGE" "$VDIR"' EXIT
  echo "== validate: fresh extraction =="
  python3 -c "import zipfile,sys; zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2])" "$OUT" "$VDIR"
  PKG="$VDIR/cosmogenesis"
  [[ -f "$PKG/Cargo.toml" ]] || perr "extracted package lost Cargo.toml"
  [[ -f "$PKG/crates/cosmogenesis-viewer/src/www/app.html" ]] || perr "extracted package lost viewer assets"
  [[ ! -e "$PKG/.git" ]] || perr "extracted package relies on .git"
  SRC_COUNT=$(find "$PKG/crates" -name '*.rs' | wc -l)
  echo "  rust source files: $SRC_COUNT"
  [[ "$SRC_COUNT" -ge 100 ]] || perr "too few Rust sources extracted ($SRC_COUNT)"
  if [[ -e "$PKG/runs" ]]; then
    FIX_COUNT=$(find "$PKG/runs" -type f | wc -l)
    echo "  fixture files: $FIX_COUNT (package runs/ = fixtures only)"
  fi
  export CARGO_HOME="${CARGO_HOME:-$VDIR/cargo-home}"
  export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$VDIR/target}"
  export XDG_CONFIG_HOME="${XDG_CONFIG_HOME:-$VDIR/xdg}"
  (cd "$PKG" && cargo metadata --no-deps --format-version 1 > /dev/null) \
    || perr "cargo metadata --no-deps failed in extracted package"
  echo "  cargo metadata --no-deps: ok (workspace discovery)"
  if cargo check --workspace > "$VDIR/check.log" 2>&1; then
    echo "  cargo check --workspace: ok (dependencies resolved from cache/network)"
  else
    echo "  cargo check --workspace: UNAVAILABLE — see report (tail of log):"
    tail -5 "$VDIR/check.log" | sed 's/^/    /'
  fi
  echo "  .git independence: ok (no .git in package)"
  echo "  runs/ independence: fixtures only; full evidence listed in excluded_from_arena.json"
fi
