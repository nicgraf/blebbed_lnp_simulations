function results = image_landing_angle_largest(out_dir, cell_name)
% IMAGE_LANDING_ANGLE_LARGEST  iSCAT-image one grid cell (default the largest,
% blebgrid_22_22: d_core = d_bleb = 120 nm) at every simulated landing angle
% (testing_grid = flat/0, testing_grid_landing45, testing_grid_landing90), using the
% same steps and settings as simulation.mlx:
%   - make_imaging_specs / build_imaging_system
%   - propagate_iscat_image at z = 60 nm, displayed
%   - propagate_iscat_zstack over z_scan = -2000:20:2000, 'Display', true
% Each native figure is saved as a PNG in out_dir, plus one side-by-side comparison
% figure where each row shares one color scale so the angles can be compared directly.
%
%   results = image_landing_angle_largest()   % -> lnp_meshes/landing_angle_images/

    root = fileparts(fileparts(mfilename('fullpath')));
    if nargin < 1 || isempty(out_dir),   out_dir = fullfile(root, 'lnp_meshes', 'landing_angle_images'); end
    if nargin < 2 || isempty(cell_name), cell_name = 'blebgrid_22_22'; end
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    % white figure backgrounds even when MATLAB is in dark mode (R2025a+ has themes)
    if ~isMATLABReleaseOlderThan('R2025a')
        s = settings;
        s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light';
    end

    specs  = make_imaging_specs();
    sys    = build_imaging_system(specs);
    z      = 60;                 % nm, as in simulation.mlx
    z_scan = -2000:20:2000;      % nm, as in simulation.mlx

    sets   = {'testing_grid', 'testing_grid_landing45', 'testing_grid_landing90'};
    angles = [0 45 90];
    results = struct([]);

    for k = 1:numel(sets)
        fn = fullfile(root, 'lnp_meshes', sets{k}, [cell_name '_mesh.mat']);
        [particle, sol] = load_bleb_solution(fn, sys);
        tag = sprintf('%s_landing%02d', cell_name, angles(k));
        fprintf('%s: d_core %.1f, d_bleb %.1f, %d elements\n', tag, ...
            particle.params.d_core, particle.params.d_bleb, numel(particle.tau));

        far = farfields(sol, sys.lens.dir);
        [contrast, im, ibg, ax] = propagate_iscat_image(sol, z, sys, far, true);
        title(ax, sprintf('landing %d%s, z = %.0f nm  (\\pm%.2f%%)', angles(k), char(176), z, ...
            max(abs(contrast(:)))));
        exportgraphics(ax.Parent, fullfile(out_dir, [tag '_z60.png']), 'Resolution', 200);

        zs = propagate_iscat_zstack(particle, sol, sys, z_scan, 'Display', true);
        exportgraphics(zs.ax.Parent,      fullfile(out_dir, [tag '_zstack.png']),  'Resolution', 200);
        exportgraphics(zs.mesh_ax.Parent, fullfile(out_dir, [tag '_landing.png']), 'Resolution', 200);

        results(k).landing_deg = angles(k);
        results(k).file        = fn;
        results(k).contrast    = contrast;
        results(k).im          = im;
        results(k).ibg         = ibg;
        results(k).zstack      = rmfield(zs, {'ax', 'mesh_ax'});
        results(k).peak_z60    = max(abs(contrast(:)));
        results(k).peak_zstack = max(abs(zs.contrast(:)));
        close all
    end

    % ---- side-by-side comparison, shared color scale per row ----
    c1 = max([results.peak_z60]);
    c2 = max([results.peak_zstack]);
    f = figure('Position', [100 100 1500 900]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(results)
        a = nexttile(tl, k);
        imagesc(a, sys.x, sys.x, results(k).contrast, [-c1 c1]); axis(a, 'image');
        colormap(a, 'gray'); xlabel(a, 'x (nm)'); ylabel(a, 'y (nm)');
        title(a, sprintf('landing %d%s, z = %d nm (peak %.2f%%)', results(k).landing_deg, ...
            char(176), z, results(k).peak_z60));
        if k == 3, cb = colorbar(a); cb.Label.String = 'iSCAT contrast (%)'; end
    end
    for k = 1:numel(results)
        a = nexttile(tl, 3 + k); Z = results(k).zstack;
        imagesc(a, Z.s, Z.z, Z.contrast, [-c2 c2]); axis(a, 'xy');
        colormap(a, 'gray'); xlabel(a, 's (nm)'); ylabel(a, 'focus z (nm)');
        yline(a, Z.best_z, '--', sprintf('best z = %.0f nm', Z.best_z), 'Color', [0.85 0.33 0.1]);
        title(a, sprintf('landing %d%s z-stack (peak %.2f%%)', results(k).landing_deg, ...
            char(176), results(k).peak_zstack));
        if k == 3, cb = colorbar(a); cb.Label.String = 'iSCAT contrast (%)'; end
    end
    title(tl, sprintf('%s (d_{core} = d_{bleb} = %.0f nm): iSCAT vs landing angle, \\lambda = %g nm', ...
        strrep(cell_name, '_', '\_'), results(1).zstack.params.d_core, specs.lambda));
    exportgraphics(f, fullfile(out_dir, [cell_name '_landing_comparison.png']), 'Resolution', 200);
    close(f);

    save(fullfile(out_dir, [cell_name '_landing_images.mat']), 'results');
    fprintf('saved to %s\n', out_dir);
end
