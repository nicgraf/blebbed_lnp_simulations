function test_build_particle_template(root, fn_rel, phi_deg)
% TEST_BUILD_PARTICLE_TEMPLATE  Check the x/y-polarization azimuth synthesis in
% build_particle_template against a direct BEM solve of the rotated particle, plus the
% re-solved x-polarized solution against the one saved in the file. Run once on any new
% machine (e.g. on Narval before submitting the array).
%
%   test_build_particle_template()                       % small 45 deg bleb, phi = 60
%   test_build_particle_template(root, 'lnp_meshes/testing_grid_landing45/blebgrid_06_08_mesh.mat', 60)

    if nargin < 1 || isempty(root),   root = fileparts(fileparts(mfilename('fullpath'))); end
    if nargin < 2 || isempty(fn_rel), fn_rel = fullfile('lnp_meshes', 'testing_grid_landing45', 'blebgrid_06_08_mesh.mat'); end
    if nargin < 3 || isempty(phi_deg), phi_deg = 60; end
    setup_template_paths(root);

    sys = build_imaging_system(make_imaging_specs());
    opt = struct('z_scan', -600:300:600, 'npix', 15, 'azimuths_deg', [0 phi_deg]);
    fn  = fullfile(root, fn_rel);

    T = build_particle_template(fn, sys, opt);
    fprintf('%s: %d elements, solve %.1fs, render %.1fs\n', fn_rel, T.nelem, ...
        T.timing.solve_s, T.timing.render_s);
    fprintf('re-solved x-pol vs saved bem_sol: rel diff %.2e\n', T.check.rel_diff_vs_saved_x);

    % direct: rotate the centered mesh by phi, solve with x-polarization only
    M = load(fn, 'mesh'); mesh = M.mesh;
    mesh.node = mesh.node - T.center_shift_nm;
    ph = deg2rad(phi_deg);
    mesh.node = ([cos(ph) -sin(ph) 0; sin(ph) cos(ph) 0; 0 0 1] * mesh.node')';
    tau = rebuild_bleb_tau(mesh, sys.mat_set, sys.idx_water, sys.idx_lipid, sys.idx_aqueous, sys.tau_method);
    sol = stratified.bemsolver(tau, sys.layer, 'order', sys.bem_order) \ sys.einc(tau, 'layer', sys.layer);
    sys2 = sys; sys2.x = T.x;
    far = farfields(sol, sys.lens.dir);
    worst = 0; peak = 0;
    for iz = 1:numel(opt.z_scan)
        c = propagate_iscat_image(sol, opt.z_scan(iz), sys2, far);
        d = double(T.contrast(:, :, iz, 2)) - c;
        worst = max(worst, max(abs(d(:))));
        peak  = max(peak,  max(abs(c(:))));
    end
    fprintf('azimuth %g deg: synthesized vs direct solve, max |diff| = %.3g%% contrast (peak %.3g%%, rel %.2e)\n', ...
        phi_deg, worst, peak, worst / peak);
    d0 = max(abs(T.contrast(:, :, :, 2) - T.contrast(:, :, :, 1)), [], 'all');
    fprintf('(for scale: azimuth 0 vs %g differ by up to %.3g%%)\n', phi_deg, d0);
    if worst / peak < 1e-3
        fprintf('PASS\n');
    else
        fprintf('FAIL -- azimuth synthesis does not match the direct solve\n');
    end
end
