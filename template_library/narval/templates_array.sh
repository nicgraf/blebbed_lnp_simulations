#!/bin/bash
# One worker of the template-library job array. Submitted by submit_templates.sh, which
# sets --account, --array, --output and exports REPO, OUT, N_TASKS, MATLAB_MODULE,
# NANOBEM_DIR. Each task builds every N_TASKS-th particle; finished ones are skipped, so
# resubmitting the same array resumes.
#SBATCH --job-name=lnp_tmpl
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -euo pipefail
: "${REPO:?}" "${OUT:?}" "${N_TASKS:?}" "${MATLAB_MODULE:?}"

module load "$MATLAB_MODULE"
export MATLAB_PREFDIR="${SLURM_TMPDIR:-/tmp}/matlab_prefs_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$MATLAB_PREFDIR"

cd "$REPO"
srun matlab -batch "addpath(fullfile('$REPO','template_library')); build_template_library('$REPO', '$OUT', ${SLURM_ARRAY_TASK_ID}, ${N_TASKS})"
