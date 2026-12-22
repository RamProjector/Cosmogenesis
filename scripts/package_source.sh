#!/usr/bin/env bash
# Stage D Part IV Phase 4.3 — reproducible source packaging.
#
# Builds ONE compressed distributable source archive from the repository
# without touching Git history and without any .git requirement at build time.
#
# Policy (Phase 4.2): the archive contains workspace manifests, Rust source,
# tests, configuration, static viewer assets, scientific documentation,
# compact scientific reports, experiment/reproduction scripts, artifact
# manifests, and the minimal test fixtures the test suite reads. It EXCLUDES
# .git/, cargo caches, target/ and build output, generated runs/ contents,
# external engine-web/, browser profiles/caches, screenshot floods, and
# redundant temporary logs. The excluded files stay in the working tree.
#
# Usage:
#   scripts/package_source.sh [OUTPUT.tar.gz]
#
# Default output: <repo>/dist/cosmogenesis-source.tar.gz
# Exit codes: 0 ok · 1 usage/verification failure · 2 packaging failure.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="${1:-$ROOT/dist/cosmogenesis-source.tar.gz}"
STAGE="$(mktemp -d)"
trap 'rm -rf "$STAGE"' EXIT
DEST="$STAGE/cosmogenesis-src"
mkdir -p "$DEST"

fail() { echo "error: $*" >&2; exit 1; }

# ---- 1. required sources must exist before packaging -----------------------
REQUIRED=(
  "Cargo.toml"
  "Cargo.lock"
  "README.md"
  "crates/cosmogenesis-cli/Cargo.toml"
  "crates/cosmogenesis-cli/src/main.rs"
  "crates/cosmogenesis-viewer/Cargo.toml"
  "crates/cosmogenesis-viewer/src/www/app.html"
  "crates/cosmogenesis-viz/examples/render_demo.rs"
  "docs/LIMITATIONS.md"
  "docs/CERTIFICATION.md"
  "reports/archive.sqlite3"
  "scripts/archive_reports.py"
  "scripts/package_source.sh"
  "tests/viewer/ui_review_session.py"
  "runs/structure_resolution/artifacts/manifest.json"
)
for f in "${REQUIRED[@]}"; do
  [[ -f "$ROOT/$f" ]] || fail "required source file missing: $f"
done

# ---- 2. clean staging copy of the distributable set ------------------------
copy() {
  local src="$ROOT/$1"
  [[ -e "$src" ]] || fail "missing: $1"
  mkdir -p "$DEST/$(dirname "$1")"
  cp -a "$src" "$DEST/$1"
}
copy_tree_filtered() {
  # copy a tree while dropping excluded names (screenshots, logs, caches)
  local rel="$1"
  mkdir -p "$DEST/$rel"
  (cd "$ROOT" && tar -cf - \
      --exclude='*.png' --exclude='*.jpg' --exclude='*.pdf' \
      --exclude='*.log' --exclude='target' --exclude='__pycache__' \
      "$rel") | (cd "$DEST" && tar -xf -)
}

for f in Cargo.toml Cargo.lock README.md .gitignore; do
  [[ -f "$ROOT/$f" ]] && copy "$f"
done

# Rust workspace source + tests + configs + documentation + scripts.
copy_tree_filtered "crates"
copy_tree_filtered "tests"
copy_tree_filtered "configs"
copy_tree_filtered "docs"
copy_tree_filtered "scripts"
mkdir -p "$DEST/reports"
cp -a "$ROOT/reports/archive.sqlite3" "$DEST/reports/"
cp -a "$ROOT/reports/README.md" "$DEST/reports/"
python3 "$ROOT/scripts/archive_reports.py" export --prefix reports/science --output "$DEST"
# Historical visual exports are not currently retained under reports/renders.
# If regenerated later, keep bulky image evidence out of source packages unless
# the package policy is explicitly revised.

# Artifact manifest + minimal test fixtures the test suite actually reads.
mkdir -p "$DEST/runs/structure_resolution/artifacts"
cp -a "$ROOT/runs/structure_resolution/artifacts/manifest.json" "$DEST/runs/structure_resolution/artifacts/"
FIXTURES=(
  "runs/structure_resolution/planck16/z0.json"
  "runs/structure_resolution/planck16/z2.json"
  "runs/structure_resolution/planck16/z5.json"
  "runs/structure_resolution/control_zero/pklog_z0_g16.json"
  "runs/structure_resolution/control_zero/pklog_init_g16.json"
  "runs/structure_resolution/control_zero/halos.json"
)
for f in "${FIXTURES[@]}"; do
  copy "$f"
done
for h in "$ROOT"/runs/structure_resolution/planck16/halos_*.json "$ROOT"/runs/structure_resolution/planck16/pklog_*.json; do
  [[ -f "$h" ]] || continue
  rel="${h#"$ROOT"/}"
  mkdir -p "$DEST/$(dirname "$rel")"
  cp -a "$h" "$DEST/$rel"
done

# ---- 3. verify the staged tree --------------------------------------------
[[ -f "$DEST/Cargo.toml" ]] || fail "staging lost Cargo.toml"
[[ -f "$DEST/crates/cosmogenesis-viewer/src/www/app.html" ]] || fail "staging lost viewer assets"
CRATE_MANIFESTS=$(find "$DEST/crates" -name Cargo.toml | wc -l)
[[ "$CRATE_MANIFESTS" -ge 10 ]] || fail "only $CRATE_MANIFESTS crate manifests staged (expected >= 10)"
if find "$DEST" -name target -type d | grep -q .; then
  fail "build output leaked into staging"
fi
if find "$DEST" -name '*.png' | grep -q .; then
  fail "screenshot evidence leaked into staging"
fi

# ---- 4. one compressed archive --------------------------------------------
mkdir -p "$(dirname "$OUT")"
tar -czf "$OUT" -C "$STAGE" cosmogenesis-src

# ---- 5. verify the archive extracts with required paths --------------------
LIST="$(tar -tzf "$OUT")"
for f in "cosmogenesis-src/Cargo.toml" \
         "cosmogenesis-src/crates/cosmogenesis-viewer/src/www/app.html" \
         "cosmogenesis-src/runs/structure_resolution/artifacts/manifest.json"; do
  grep -qxF "$f" <<<"$LIST" || fail "archive is missing $f"
done
if grep -q 'cosmogenesis-src/.git/' <<<"$LIST"; then
  fail "archive must not contain .git"
fi

SIZE=$(stat -c %s "$OUT")
SIZE_MB=$(awk -v b="$SIZE" 'BEGIN{printf "%.2f", b/1048576}')
COUNT=$(grep -c . <<<"$LIST")
echo "SOURCE ARCHIVE: $OUT"
echo "  size:     ${SIZE_MB} MB ($SIZE bytes)"
echo "  entries:  $COUNT"
if awk -v s="$SIZE_MB" 'BEGIN{exit !(s > 15.0)}'; then
  echo "  WARNING: exceeds the 15 MB target — inspect contributors above" >&2
else
  echo "  target:   within the 15 MB budget"
fi
echo "  verify:   manifests=$CRATE_MANIFESTS, viewer assets present, no .git, no screenshots"
echo "  extract:  tar -xzf $(basename "$OUT") && cd cosmogenesis-src && cargo build"
