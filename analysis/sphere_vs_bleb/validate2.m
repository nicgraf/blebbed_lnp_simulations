root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
sys = build_imaging_system(make_imaging_specs());
zs = -2000:100:2000;
rel = @(a, b) norm(a(:) - b(:)) / norm(b(:));
maxNumCompThreads(8);
for o = {[0.75 0], [0 0.75], [0.5 0.25]}
    oo = o{1};
    Ra = sphere_render(150, 1.495, 256, sys, zs, oo, 15);
    Rb = sphere_render(150, 1.495, 256, sys, zs, [0 0], 15, oo * sys.pixel_size_nm);
    fprintf('shift [%.2f %.2f] px: evaluation vs moved mesh rel %.2e\n', oo, rel(Ra.I1 + Ra.I2, Rb.I1 + Rb.I2));
end
S = load(which('trisphere.mat')); fn = fieldnames(S); disp(fn');
R1 = sphere_render(250, 1.495, 484, sys, zs, [0 0], 15);
R2 = sphere_render(250, 1.495, 900, sys, zs, [0 0], 15);
fprintf('d=250: 484 vs 900 rel %.2e (%.1f / %.1f s)\n', rel(R1.I1 + R1.I2, R2.I1 + R2.I2), R1.time_s, R2.time_s);
