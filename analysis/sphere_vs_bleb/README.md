# Sphere vs. bleb comparison (work in progress)

Goal: find at what core/bleb sizes and landing angles a blebbed LNP's iSCAT z-stack stops
looking like any sphere, and which compact measurements separate them.

**Blocked until the bleb library is re-solved with the neck fix** (`tau_method = 'split'`,
see `bem solving/rebuild_bleb_tau.m`). Every bleb template built before the fix is wrong.

| File | What it does |
|---|---|
| `sphere_render.m` | Solve one sphere (any d, n) and render the interference and scattering terms on a 19x19 grid at quarter-pixel lateral offsets |
| `gen_family.m`, `load_family.m` | Dense sphere family, d 10-256 nm, n 1.38-1.59, saved to `lnp_meshes/sphere_family/` (not in git, ~400 MB) |
| `nearest_sphere.m` | Distance from each bleb stack to the closest sphere over d, n, field scale, lateral and focus offsets |
| `sym_features.m` | Model-free features (zero for any sphere): focus-dependent center walk, odd-part energy, rotated quadrupole |
| `run_fit.m`, `fit_controls.m`, `extract_subset.m` | Drivers; `fit_controls` measures the fit floor with off-grid spheres |
| `validate_spheres.m`, `validate2.m` | Checks of the sphere renderer (library match 2e-7, shift exact, mesh 484 vs 900 verts 0.6%) |
| `diag_*.m`, `diag2.m`, `diag3.m`, `time_split.m` | How the neck bug was found and the fix validated |

The scripts use absolute paths from the Mac they were written on; adjust `root` to run elsewhere.
