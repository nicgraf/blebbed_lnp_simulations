function merge_template_library(root, out_root, out_file, varargin)
% MERGE_TEMPLATE_LIBRARY  Collect the per-particle templates written by
% build_template_library into ONE library file for matching, and report anything missing.
%
%   merge_template_library(root, out_root, out_file)
%
% out_file (-v7.3) contains:
%   contrast   npix x npix x nz x Ntemplates   single, iSCAT contrast (%)
%   ibg        npix x npix x nz                reference intensity (identical for all)
%   x, z_scan
%   index      table, one row per template (= one particle at one azimuth):
%                particle, dataset, source, type, label, d_core, d_bleb, d_sphere,
%                landing_deg, azimuth_deg, nelem, xpol_check
%   particles  table, one row per particle (first template row, number of azimuths)
%   missing    cellstr of expected particles with no template (empty when complete)
%   imaging    imaging settings the templates were made with
%
% Same 'Sets' option as build_template_library (used to list what is expected).

    p = inputParser;
    addParameter(p, 'Sets', {fullfile('lnp_meshes', 'testing_grid'), ...
                             fullfile('lnp_meshes', 'testing_grid_landing45'), ...
                             fullfile('lnp_meshes', 'testing_grid_landing90'), ...
                             fullfile('lnp_meshes', 'lnps_bem_solved', 'spherical_solutions')});
    parse(p, varargin{:});
    sets = p.Results.Sets;

    % ---- expected vs found ----
    rows = {}; missing = {};
    for s = 1:numel(sets)
        [~, set_name] = fileparts(sets{s});
        d = dir(fullfile(root, sets{s}, '*_mesh.mat'));
        for k = 1:numel(d)
            t = fullfile(out_root, set_name, [erase(d(k).name, '_mesh.mat') '_tmpl.mat']);
            if exist(t, 'file'), rows{end+1} = t; else, missing{end+1} = fullfile(sets{s}, d(k).name); end %#ok<AGROW>
        end
    end
    fprintf('%d templates found, %d missing\n', numel(rows), numel(missing));
    if isempty(rows), error('merge_template_library:empty', 'No templates under %s.', out_root); end

    % ---- sizes from the first file, then count azimuths to preallocate ----
    S = load(rows{1}, 'T'); T0 = S.T;
    naz = zeros(numel(rows), 1);
    for k = 1:numel(rows)
        S = load(rows{k}, 'T');                        % ~2 MB each; matfile can't index T.field
        naz(k) = numel(S.T.azimuths_deg);
    end
    ntot = sum(naz);
    [n1, n2, nz, ~] = size(T0.contrast);
    fprintf('%d templates x %dx%dx%d -> %.2f GB\n', ntot, n1, n2, nz, ntot * n1 * n2 * nz * 4 / 2^30);
    contrast = zeros(n1, n2, nz, ntot, 'single');

    particle = zeros(ntot, 1); azimuth_deg = zeros(ntot, 1);
    dataset = strings(ntot, 1); source = strings(ntot, 1); type = strings(ntot, 1); label = strings(ntot, 1);
    d_core = nan(ntot, 1); d_bleb = nan(ntot, 1); d_sphere = nan(ntot, 1);
    landing_deg = nan(ntot, 1); nelem = zeros(ntot, 1); xpol_check = nan(ntot, 1);

    j = 0;
    for k = 1:numel(rows)
        S = load(rows{k}, 'T'); T = S.T;
        assert(isequal(size(T.contrast, 1:3), [n1 n2 nz]) && isequal(T.z_scan, T0.z_scan), ...
            'Template %s has a different grid.', rows{k});
        a = numel(T.azimuths_deg);
        idx = j + (1:a);
        contrast(:, :, :, idx) = T.contrast;
        particle(idx) = k;
        azimuth_deg(idx) = T.azimuths_deg;
        [~, sname] = fileparts(fileparts(rows{k}));
        dataset(idx) = sname; source(idx) = T.source; type(idx) = T.type;
        if strcmp(T.type, 'bleb')
            d_core(idx) = T.params.d_core; d_bleb(idx) = T.params.d_bleb; label(idx) = "bleb";
        else
            d_sphere(idx) = T.params.d; label(idx) = T.params.label;
        end
        landing_deg(idx) = T.landing_deg;
        nelem(idx) = T.nelem;
        xpol_check(idx) = T.check.rel_diff_vs_saved_x;
        if strcmp(T.type, 'bleb') && (~isfield(T, 'tau_method') || ~strcmp(T.tau_method, 'split'))
            warning('merge_template_library:oldMethod', ...
                '%s was built with the old neck method (wrong); rebuild it.', rows{k});
        end
        j = j + a;
    end

    index = table(particle, dataset, source, type, label, d_core, d_bleb, d_sphere, ...
                  landing_deg, azimuth_deg, nelem, xpol_check);
    [~, first] = unique(index.particle, 'first');
    particles = index(first, :);
    particles.n_azimuths = naz;
    particles.azimuth_deg = [];

    ibg = T0.ibg; x = T0.x; z_scan = T0.z_scan; imaging = T0.optics; %#ok<NASGU>
    save(out_file, 'contrast', 'ibg', 'x', 'z_scan', 'index', 'particles', 'missing', 'imaging', '-v7.3');
    fprintf('saved %s\n', out_file);
    bad = xpol_check > 1e-4;
    if any(bad)
        fprintf('WARNING: %d templates whose re-solved x-pol differs from the saved bem_sol by > 1e-4:\n', ...
            numel(unique(particle(bad))));
        disp(unique(source(bad)));
    end
    if ~isempty(missing)
        fprintf('missing (rerun the array; finished particles are skipped):\n');
        fprintf('  %s\n', missing{:});
    end
end
