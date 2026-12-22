#!/usr/bin/env bash
# Run workspace tests in repeatable package and regression batches.
# Usage: scripts/test_pages.sh {list|1-14|all}
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-2}"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-/var/tmp/cosmogenesis-target}"
RESULT_DIR="$ROOT/reports/tests"
TMP_LOG_DIR="${COSMOGENESIS_TEST_LOG_DIR:-/tmp/cosmogenesis-test-pages}"
RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)-$$"
pages=(
  "cosmogenesis-core cosmogenesis-matter"
  "cosmogenesis-cosmology cosmogenesis-initial-conditions cosmogenesis-storage"
  "cosmogenesis-gravity"
  "cosmogenesis-structure cosmogenesis-engine"
  "cosmogenesis-stars cosmogenesis-galaxies cosmogenesis-planetary cosmogenesis-geology"
  "cosmogenesis-universe" "cosmogenesis-universe" "cosmogenesis-universe" "cosmogenesis-universe" "cosmogenesis-universe"
  "cosmogenesis-viz" "cosmogenesis-viewer" "cosmogenesis-cli" "workspace-doctests"
)
if [[ $# -ne 1 ]]; then echo "usage: $0 {list|1-14|all}" >&2; exit 2; fi
case "$1" in
  list) for i in "${!pages[@]}"; do printf 'Page %d: %s\n' "$((i+1))" "${pages[$i]}"; done; exit 0 ;;
  all) selected=($(seq 0 $((${#pages[@]} - 1)))) ;;
  ''|*[!0-9]*) echo "invalid page: $1 (choose list, 1–14, or all)" >&2; exit 2 ;;
  *) if (( $1 < 1 || $1 > ${#pages[@]} )); then echo "invalid page: $1 (choose list, 1–14, or all)" >&2; exit 2; fi; selected=("$(( $1 - 1 ))") ;;
esac
mkdir -p "$TMP_LOG_DIR"
archive_on_exit() {
  if python3 scripts/archive_reports.py sync; then
    # Keep the SQLite copy as the durable log; remove the on-disk duplicate.
    find "$RESULT_DIR/logs" -maxdepth 1 -type f -name '*.log.gz' -delete 2>/dev/null || true
    rmdir "$RESULT_DIR/logs" "$RESULT_DIR" 2>/dev/null || true
  else
    echo "warning: archive sync failed; compressed page logs were left in place" >&2
  fi
}
trap archive_on_exit EXIT
for i in "${selected[@]}"; do
  page=$((i+1))
  printf '\n=== Test page %d/14 (run %s) ===\n' "$page" "$RUN_ID"
  for package in ${pages[$i]}; do
    label="$package"
    if [[ $i -eq 13 ]]; then
      command=(cargo test --locked --doc --workspace); label="workspace doc-tests"
    else
      command=(cargo test --locked --tests -p "$package")
      case "$i" in
        5) command+=(-- --skip u9c --skip u9d --skip u9e --skip u9f); label="$package (all except separately paginated u9c-u9f)" ;;
        6) command+=(--test multi_rate_chain u9c); label="$package::multi_rate_chain::u9c" ;;
        7) command+=(--test multi_rate_chain u9d); label="$package::multi_rate_chain::u9d" ;;
        8) command+=(--test multi_rate_chain u9e); label="$package::multi_rate_chain::u9e" ;;
        9) command+=(--test multi_rate_chain u9f); label="$package::multi_rate_chain::u9f" ;;
      esac
    fi
    slug="$(printf '%s' "$label" | tr -cs '[:alnum:]_.-' '_' | cut -c1-90)"
    log="$TMP_LOG_DIR/${RUN_ID}-page${page}-${slug}.log"
    printf '\n--- %s ---\n' "$label"
    start_ns=$(date +%s%N)
    if "${command[@]}" >"$log" 2>&1; then rc=0; else rc=$?; fi
    end_ns=$(date +%s%N)
    elapsed_ms=$(( (end_ns - start_ns) / 1000000 ))
    printf -v command_text '%q ' "${command[@]}"
    status=passed; [[ $rc -eq 0 ]] || status=failed
    python3 scripts/store_test_result.py \
      --log "$log" --run-id "$RUN_ID" --page "$page" --label "$label" \
      --status "$status" --exit-code "$rc" --elapsed-ms "$elapsed_ms" \
      --command "$command_text" --results-dir "$RESULT_DIR"
    if [[ $rc -eq 0 ]]; then
      grep -E '^(    Finished|test result:)' "$log" | tail -n 12 || true
      echo "PASS $label (${elapsed_ms} ms)"
    else
      echo "FAIL $label (exit $rc; compressed log is recorded in $RESULT_DIR)" >&2
      tail -n 60 "$log" >&2
      exit "$rc"
    fi
    rm -f "$log"
  done
done
echo "Selected test page(s) passed. Run ID: $RUN_ID; database: $ROOT/reports/archive.sqlite3"
