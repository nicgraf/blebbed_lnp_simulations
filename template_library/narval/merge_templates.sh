#!/bin/bash
# Merge all per-particle templates into one library file. Submitted by
# submit_templates.sh to start after the array finishes (afterany: it also reports
# particles that are still missing).
#SBATCH --job-name=lnp_tmpl_merge
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00

set -euo pipefail
: "${REPO:?}" "${OUT:?}" "${MATLAB_MODULE:?}"

module load "$MATLAB_MODULE"
export MATLAB_PREFDIR="${SLURM_TMPDIR:-/tmp}/matlab_prefs_merge"
mkdir -p "$MATLAB_PREFDIR"

cd "$REPO"
srun matlab -batch "addpath(fullfile('$REPO','template_library')); merge_template_library('$REPO', '$OUT', fullfile('$OUT','template_library.mat'))"
