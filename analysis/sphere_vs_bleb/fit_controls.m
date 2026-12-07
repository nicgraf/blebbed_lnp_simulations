% Controls: spheres that are NOT on the family grid (diameter, index, lateral and focus
% offsets in between grid points) go through the same fit. Their residual is the fit
% floor: what "identical to a sphere" looks like after discretization.
root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
sys = build_imaging_system(make_imaging_specs());
maxNumCompThreads(8);
fam = load_family(fullfile('/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations', 'lnp_meshes', 'sphere_family'));
opt = struct('zwin', 14:88, 'dzk', -12:12, 'ck', -8:8);
zs = -2000:40:2000;
rng(1);
ctrl = [];
for t = 1:24
    d = 20 + 220 * rand; n = 1.40 + 0.18 * rand; c = 1.6 * rand - 0.8; dz = 300 * rand - 150;
    dirn = 1 + (rand > 0.5);
    o = [0 0]; o(dirn) = c;
    R = sphere_render(d, n, 484, sys, zs - dz, o, 15);   % particle at offset c, focus moved by dz
    out = nearest_sphere(R.I1 + R.I2, dirn, fam, opt);
    ctrl = [ctrl; d n c dz out.D out.Drel out.d out.n out.c_px out.dz_nm]; %#ok<AGROW>
    fprintf('d %.1f n %.3f c %+.2f px dz %+.0f -> D %.3g (rel %.2e), fit d %g n %.2f c %+.2f dz %+.0f\n', ctrl(end, :));
end
save('fit_controls.mat', 'ctrl');
