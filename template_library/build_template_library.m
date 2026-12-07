function build_template_library(root, out_root, task_id, n_tasks, varargin)
% BUILD_TEMPLATE_LIBRARY  Build iSCAT z-stack templates (build_particle_template) for
% every solved particle in the library sets, split across n_tasks independent workers
% (a Slurm job array on Narval, or a single local run with task_id = n_tasks = 1).
%
%   build_template_library(root, out_root, task_id, n_tasks)
%   build_template_library(root, out_root, 1, 1, 'Files', {'lnp_meshes/testing_grid/blebgrid_22_22_mesh.mat'})
%
%   root     : repo root (folder that holds lnp_meshes/)
%   out_root : where per-particle templates go: <out_root>/<set>/<name>_tmpl.mat
%   task_id  : 1..n_tasks; this worker takes particles k with mod(k-1, n_tasks) == task_id-1
%              (k over all particles of all sets, sorted), so every particle is built once
%
% Name-value options:
%   'Sets'        relative folders to include, default:
%                   lnp_meshes/testing_grid              (blebs, landing 0)
%                   lnp_meshes/testing_grid_landing45    (blebs, landing 45)
%                   lnp_meshes/testing_grid_landing90    (blebs, landing 90)
%                   lnp_meshes/lnps_bem_solved/spherical_solutions  (spheres)
%   'Files'       explicit list of relative mesh files instead of 'Sets' (for testing)
%   'ZScan'       focus positions (nm), default -2000:20:2000 (as in simulation.mlx)
%   'NPix'        crop size, default 15 (15 x 15 px at 73.4 nm = +-514 nm)
%   'AzimuthsDeg' default 0:15:180 (blebs at landing 0/45; symmetric particles get 0 only)
%   'Threads'     maxNumCompThreads, default $SLURM_CPUS_PER_TASK if set
%
% Resumable: a particle whose _tmpl.mat already exists is skipped, unless it is a bleb
% template made with a different boundary method than sys.tau_method (templates from before
% the neck fix have no tau_method and count as 'native'); those are rebuilt in place.
% A failure is logged to <out_root>/failed_task<id>.txt and the worker moves on.

    p = inputParser;
    addParameter(p, 'Sets', {fullfile('lnp_meshes', 'testing_grid'), ...
                             fullfile('lnp_meshes', 'testing_grid_landing45'), ...
                             fullfile('lnp_meshes', 'testing_grid_landing90'), ...
                             fullfile('lnp_meshes', 'lnps_bem_solved', 'spherical_solutions')});
    addParameter(p, 'Files', {});
    addParameter(p, 'ZScan', -2000:20:2000);
    addParameter(p, 'NPix', 15);
    addParameter(p, 'AzimuthsDeg', 0:15:180);
    addParameter(p, 'Threads', []);
    parse(p, varargin{:});
    o = p.Results;

    if ischar(task_id), task_id = str2double(task_id); end
    if ischar(n_tasks), n_tasks = str2double(n_tasks); end
    threads = o.Threads;
    if isempty(threads), threads = str2double(getenv('SLURM_CPUS_PER_TASK')); end
    if ~isnan(threads) && ~isempty(threads) && threads > 0, maxNumCompThreads(threads); end

    setup_template_paths(root);
    sys = build_imaging_system(make_imaging_specs());
    opt = struct('z_scan', o.ZScan, 'npix', o.NPix, 'azimuths_deg', o.AzimuthsDeg);

    % ---- full particle list, identical on every worker ----
    if isempty(o.Files)
        files = {};
        for s = 1:numel(o.Sets)
            d = dir(fullfile(root, o.Sets{s}, '*_mesh.mat'));
            names = sort({d.name});
            files = [files, fullfile(o.Sets{s}, names)]; %#ok<AGROW>
        end
    else
        files = cellstr(o.Files);
    end
    mine = find(mod((1:numel(files)) - 1, n_tasks) == task_id - 1);
    fprintf('task %d/%d: %d of %d particles, %d threads\n', task_id, n_tasks, numel(mine), ...
        numel(files), maxNumCompThreads);

    failed_log = fullfile(out_root, sprintf('failed_task%03d.txt', task_id));
    for k = mine
        rel = files{k};
        [set_dir, name] = fileparts(rel);
        [~, set_name] = fileparts(set_dir);
        out_dir = fullfile(out_root, set_name);
        out_fn  = fullfile(out_dir, [erase(name, '_mesh') '_tmpl.mat']);
        if exist(out_fn, 'file') && ~stale(out_fn, sys), continue; end
        if ~exist(out_dir, 'dir'), [~, ~] = mkdir(out_dir); end   % quiet if another worker just made it
        try
            T = build_particle_template(fullfile(root, rel), sys, opt);
            T.source = rel;                       % store the path relative to the repo
            tmp = [out_fn '.part'];
            save(tmp, 'T', '-v7.3');
            movefile(tmp, out_fn);                % never leave a half-written template
            fprintf('[%d] %s: %d elements, %d azimuths, solve %.0fs, total %.0fs, x-pol check %.1e\n', ...
                k, rel, T.nelem, numel(T.azimuths_deg), T.timing.solve_s, T.timing.total_s, ...
                T.check.rel_diff_vs_saved_x);
        catch ME
            fprintf(2, '[%d] %s FAILED: %s\n', k, rel, ME.message);
            fid = fopen(failed_log, 'a');
            fprintf(fid, '%s\t%s\n', rel, ME.message);
            fclose(fid);
        end
    end
    fprintf('task %d done\n', task_id);
end

function tf = stale(out_fn, sys)
% true for a bleb template built with another boundary method than sys.tau_method
    S = load(out_fn, 'T'); T = S.T;
    if ~strcmp(T.type, 'bleb'), tf = false; return, end
    m = 'native';
    if isfield(T, 'tau_method'), m = T.tau_method; end
    tf = ~strcmp(m, sys.tau_method);
end
