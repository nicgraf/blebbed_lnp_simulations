#!/bin/bash
# Short check before the big run: MATLAB loads and gets a license, nanobem is found, and
# the azimuth synthesis matches a direct solve on this machine. Look for two "PASS" lines.
#   sbatch --account=def-yourpi --export=ALL,REPO=$PWD template_library/narval/test_job.sh
#SBATCH --job-name=lnp_tmpl_test
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=lnp_tmpl_test_%j.out

set -euo pipefail
REPO="${REPO:-$PWD}"
MATLAB_MODULE="${MATLAB_MODULE:-matlab/2023b.2}"
export NANOBEM_DIR="${NANOBEM_DIR:-$HOME/nanobem24_patched}"

module load "$MATLAB_MODULE"
export MATLAB_PREFDIR="${SLURM_TMPDIR:-/tmp}/matlab_prefs_test"
mkdir -p "$MATLAB_PREFDIR"

cd "$REPO"
srun matlab -batch "addpath(fullfile('$REPO','template_library')); disp(version); maxNumCompThreads(4); test_neck_fix('$REPO'); test_build_particle_template('$REPO'); test_build_particle_template('$REPO', 'lnp_meshes/testing_grid/blebgrid_12_09_mesh.mat', 135)"
