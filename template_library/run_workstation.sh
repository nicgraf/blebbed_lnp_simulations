#!/bin/bash
# Build the whole template library on one workstation (Linux or macOS): several MATLAB
# workers run side by side, each takes every WORKERS-th particle, then one merge.
#
#   bash template_library/run_workstation.sh [OUT]
#
# OUT defaults to <repo>/lnp_meshes/templates. Optional environment overrides:
#   WORKERS      MATLAB processes at once        [4]
#   THREADS      threads per process             [4]   WORKERS x THREADS <= physical cores
#   MATLAB_BIN   matlab executable               [matlab]
#   NANOBEM_DIR  nanobem24_patched folder        [~/Documents/MATLAB/nanobem24_patched]
#
# Memory: a worker on the largest particles may need ~15-20 GB (estimate), so keep
# WORKERS x 20 GB below the machine's RAM.
# Resumable: run it again with the same OUT and finished particles are skipped
# (WORKERS may change between runs). Don't run two copies on the same OUT at once.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${1:-$REPO/lnp_meshes/templates}"
WORKERS="${WORKERS:-4}"
THREADS="${THREADS:-4}"
MATLAB_BIN="${MATLAB_BIN:-matlab}"
LOGS="$OUT/logs"

command -v "$MATLAB_BIN" >/dev/null || { echo "matlab not found (set MATLAB_BIN to its full path)"; exit 1; }
mkdir -p "$LOGS"
OUT="$(cd "$OUT" && pwd)"
LOGS="$OUT/logs"

echo "repo $REPO"
echo "out  $OUT"
echo "$WORKERS workers x $THREADS threads, logs in $LOGS/worker_*.log"

pids=()
for i in $(seq 1 "$WORKERS"); do
    "$MATLAB_BIN" -batch "addpath(fullfile('$REPO','template_library')); build_template_library('$REPO', '$OUT', $i, $WORKERS, 'Threads', $THREADS)" \
        > "$LOGS/worker_$i.log" 2>&1 &
    pids+=($!)
done

failed=0
for i in "${!pids[@]}"; do
    wait "${pids[$i]}" || { echo "worker $((i+1)) exited with an error, see $LOGS/worker_$((i+1)).log"; failed=1; }
done
echo "workers done; built: $(find "$OUT" -name '*_tmpl.mat' | wc -l | tr -d ' ') particles (1498 when complete)"
[ "$failed" = 0 ] || echo "some workers failed; merging what exists"
ls "$OUT"/failed_task*.txt >/dev/null 2>&1 && echo "particle failures: cat $OUT/failed_task*.txt"

"$MATLAB_BIN" -batch "addpath(fullfile('$REPO','template_library')); merge_template_library('$REPO', '$OUT', fullfile('$OUT','template_library.mat'))" \
    2>&1 | tee "$LOGS/merge.log"
