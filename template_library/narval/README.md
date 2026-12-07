# Template library on Narval

Builds the iSCAT z-stack template for every solved particle (step 1 of the
bleb-detection matcher) as a Slurm job array, then merges them into one file.

## Re-running after the neck fix (Dec 2026)

Bleb templates built before Dec 2026 are wrong: the old `'native'` boundary method gave
the edges along the neck, where three surfaces meet, a single basis function, which made
contrast 1.5-150x off. The default is now `'split'` (core and bleb as two closed bodies
with a 2 nm water gap; see `bem solving/rebuild_bleb_tau.m`). Spheres were not affected.

1. Check the fix on the machine you will use (a few minutes, little memory). From the
   repo folder in MATLAB:
   ```matlab
   addpath('template_library'); test_neck_fix(pwd)
   ```
   It should end with `neck fix: PASS`.
2. Run the same build into the SAME output folder as before. Bleb templates without
   `tau_method = 'split'` are rebuilt in place; the 100 sphere templates are kept. On a
   Windows workstation with 128 GB:
   ```
   powershell -ExecutionPolicy Bypass -File template_library\run_workstation.ps1 -Out <old templates folder> -Workers 2 -Threads 8
   ```
3. Memory: a 78+78 nm bleb took ~20 GB to solve; the largest (11,600 unknowns) likely
   need ~60 GB, so allow 60 GB per worker. Each worker also checks out a MATLAB and a
   Statistics and Machine Learning Toolbox license (nanobem calls `pdist2`).
4. Cost: the split solve has 14% more unknowns at the median (47% max) and its 2 nm gap
   needs finer integration; a 78+78 nm solve took 2.6x as long as before. Expect
   1.4-2.1x the work of the first build.
5. The merge warns about any bleb template still made with the old method.

The `bem_sol` stored in the mesh files is also from the old method; `load_bleb_solution`
now refuses it. `solve_bleb_population` re-solves those files (separate, optional run,
only needed for the visualization scripts).

What gets built, per particle (`build_particle_template.m`):

- The particle is re-solved once for x- and y-polarized light (one factorization).
- 15 × 15 px crop (73.4 nm pixels) centered on the core or sphere, at focus z = −2000:20:2000 nm. These are the same optics and z-scan as `simulation.mlx`.
- Blebs landing at 0° and 45°: 13 azimuths, 0:15:180°, made from the two
  polarization solutions without extra solves (checked against a direct solve to ~1e-7).
  Blebs at 90° and spheres are axially symmetric, so they get azimuth 0 only.

| Set | Particles | Templates |
|---|---|---|
| `testing_grid` (landing 0°) | 466 | 466 × 13 |
| `testing_grid_landing45` | 466 | 466 × 13 |
| `testing_grid_landing90` | 466 | 466 |
| `lnps_bem_solved/spherical_solutions` | 100 | 100 |
| **total** | **1498** | **12 682** (~2.3 GB merged) |

## 1. Upload (from your Mac)

Replace `USER` and `def-yourpi`. Narval asks for your multifactor authentication.

```bash
ssh USER@narval.alliancecan.ca 'mkdir -p ~/projects/def-yourpi/USER/blebbed_lnp_simulations'
```

```bash
cd ~/Documents/GitHub/blebbed_lnp_simulations && rsync -av --relative "bem solving" "mesh creation" visualization template_library lnp_meshes/testing_grid lnp_meshes/testing_grid_landing45 lnp_meshes/testing_grid_landing90 lnp_meshes/lnps_bem_solved/spherical_solutions --exclude '*.mp4' --exclude '*.png' --exclude '.DS_Store' USER@narval.alliancecan.ca:projects/def-yourpi/USER/blebbed_lnp_simulations/
```

```bash
rsync -av ~/Documents/MATLAB/nanobem24_patched USER@narval.alliancecan.ca:
```

That is about 260 MB of meshes plus 5 MB of nanobem. nanobem is plain MATLAB with no compiled
files, so it runs on Linux as is. iso2mesh is not needed because nothing is re-meshed.

## 2. MATLAB on Narval

MATLAB on Alliance clusters runs on **your institution's license**. Follow the Alliance
MATLAB page (docs.alliancecan.ca/wiki/MATLAB) to set up `~/.licenses/matlab.lic` for your
university's license server. Then check which versions exist:

```bash
module spider matlab
```

The scripts default to `matlab/2023b.2`. If that module isn't there, set `MATLAB_MODULE` to
one that is. Every running array task holds one MATLAB license. `MAX_RUNNING` (default 25)
caps that, so lower it if your campus license limits concurrent seats.

## 3. Test (≈10 min)

```bash
cd ~/projects/def-yourpi/$USER/blebbed_lnp_simulations && sbatch --account=def-yourpi --export=ALL,REPO=$PWD template_library/narval/test_job.sh
```

The `lnp_tmpl_test_<jobid>.out` file should show two `PASS` lines. A failure here usually
means the license or MATLAB version, so fix it before submitting the array.

## 4. Run

```bash
cd ~/projects/def-yourpi/$USER/blebbed_lnp_simulations && bash template_library/narval/submit_templates.sh def-yourpi
```

This submits 100 array tasks (4 cores, 32 GB, 12 h each, 25 at a time) plus a merge job that
waits for them.

Expected cost, estimated from a local run: the BEM solve dominates. The largest particle
(6593 elements) took 16 min to solve on 4 threads, plus 1.5 min to render 13 azimuths. Most
particles are far smaller (median about 1 min). The total is roughly 65–100 core-4 hours, so
about 3–5 h of wall time at 25 tasks at a time. The 12 h limit leaves a wide margin for
Narval's slower cores. The largest solves need on the order of 15–20 GB, hence 32 GB.

The output goes to `$SCRATCH/lnp_templates/`:

- `<set>/<particle>_tmpl.mat`, one per particle
- `template_library.mat`, the merged library (`contrast`, `ibg`, `x`, `z_scan`, `index`, `particles`, `missing`, `imaging`)
- `logs/`, plus `failed_task*.txt` if anything failed

To check progress:

```bash
ls $SCRATCH/lnp_templates/*/ | grep -c _tmpl.mat
```

If tasks time out or fail, run the same submit command again. Finished particles are
skipped, and the merge job lists anything still missing.

## 5. Copy back

Scratch is purged after 60 days, so move the library to project space or back to your Mac.

```bash
rsync -av USER@narval.alliancecan.ca:scratch/lnp_templates/template_library.mat ~/Documents/GitHub/blebbed_lnp_simulations/lnp_meshes/
```

## Running locally instead

```matlab
addpath('template_library');
build_template_library(pwd, 'lnp_meshes/templates', 1, 1);
merge_template_library(pwd, 'lnp_meshes/templates', 'lnp_meshes/templates/template_library.mat');
```
