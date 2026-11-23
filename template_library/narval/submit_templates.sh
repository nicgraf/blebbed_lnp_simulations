#!/bin/bash
# Submit the whole template-library build on Narval: a job array of workers plus a merge
# job that starts when the array is done.
#
#   bash template_library/narval/submit_templates.sh def-yourpi
#
# Optional environment overrides (defaults in brackets):
#   OUT           output folder                     [$SCRATCH/lnp_templates]
#   N_TASKS       array size                        [100]
#   MAX_RUNNING   array tasks running at once       [25]  (= MATLAB licenses in use at once)
#   MATLAB_MODULE module to load                    [matlab/2023b.2]  see: module spider matlab
#   NANOBEM_DIR   nanobem24_patched folder          [$HOME/nanobem24_patched]
#
# Resubmitting with the same OUT and N_TASKS resumes: finished particles are skipped.
set -euo pipefail

ACCOUNT="${1:?usage: submit_templates.sh <account, e.g. def-yourpi>}"
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
OUT="${OUT:-$SCRATCH/lnp_templates}"
N_TASKS="${N_TASKS:-100}"
MAX_RUNNING="${MAX_RUNNING:-25}"
MATLAB_MODULE="${MATLAB_MODULE:-matlab/2023b.2}"
NANOBEM_DIR="${NANOBEM_DIR:-$HOME/nanobem24_patched}"
LOGS="$OUT/logs"

[ -d "$NANOBEM_DIR" ] || { echo "nanobem not found at $NANOBEM_DIR (set NANOBEM_DIR)"; exit 1; }
[ -d "$REPO/lnp_meshes/testing_grid" ] || { echo "no lnp_meshes/testing_grid under $REPO"; exit 1; }
mkdir -p "$OUT" "$LOGS"

EXPORTS="ALL,REPO=$REPO,OUT=$OUT,N_TASKS=$N_TASKS,MATLAB_MODULE=$MATLAB_MODULE,NANOBEM_DIR=$NANOBEM_DIR"

array_id=$(sbatch --parsable --account="$ACCOUNT" \
    --array="1-${N_TASKS}%${MAX_RUNNING}" \
    --output="$LOGS/tmpl_%A_%a.out" \
    --export="$EXPORTS" \
    "$REPO/template_library/narval/templates_array.sh")
echo "template array: job $array_id ($N_TASKS tasks, $MAX_RUNNING at a time)"

merge_id=$(sbatch --parsable --account="$ACCOUNT" \
    --dependency="afterany:${array_id}" \
    --output="$LOGS/merge_%j.out" \
    --export="$EXPORTS" \
    "$REPO/template_library/narval/merge_templates.sh")
echo "merge: job $merge_id (starts after $array_id)"
echo "progress:  ls $OUT/*/ | grep -c _tmpl.mat     (1498 when complete)"
echo "failures:  cat $OUT/failed_task*.txt"
