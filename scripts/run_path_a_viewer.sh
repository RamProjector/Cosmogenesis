#!/usr/bin/env bash
# Post-snapshot Path A workflow: compatible FoF catalogs -> persisted histories -> viewer.
# This is offline postprocessing; it does not couple galaxy evolution into N-body timesteps.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ $# -lt 4 || $# -gt 5 ]]; then
  echo "usage: $0 <catalog-dir> <output-dir> <universe-config.toml> <matching-current-snapshot.json> [port]" >&2
  exit 2
fi
CATALOG_DIR=$(realpath "$1")
OUTPUT_DIR=$(realpath -m "$2")
CONFIG=$(realpath "$3")
SNAPSHOT=$(realpath "$4")
PORT=${5:-8787}
mkdir -p "$OUTPUT_DIR"
cd "$ROOT"
echo "workflow=post_snapshot_path_a (not live N-body coupling)"
echo "catalog_directory=$CATALOG_DIR"
echo "output_directory=$OUTPUT_DIR"
echo "config=$CONFIG"
echo "viewer_snapshot=$SNAPSHOT"
cargo run -p cosmogenesis-universe --example build_particle_history -- "$CATALOG_DIR" "$OUTPUT_DIR"
LINEAGE="$OUTPUT_DIR/halo-lineage.json"
GALAXIES="$OUTPUT_DIR/path-a-galaxies.json"
echo "viewer_command=cargo run -p cosmogenesis-viewer -- --config $CONFIG --from $SNAPSHOT --halo-lineage $LINEAGE --path-a-galaxies $GALAXIES --port $PORT"
cargo run -p cosmogenesis-viewer -- --config "$CONFIG" --from "$SNAPSHOT" \
  --halo-lineage "$LINEAGE" --path-a-galaxies "$GALAXIES" --port "$PORT"
