function build_landing_angle_grids(landing_angles_deg, varargin)
% BUILD_LANDING_ANGLE_GRIDS  Copies of the flat testing_grid bleb size sweep, tilted to
% other landing angles, then BEM-solved. Same 466 particles, same (d_core, d_bleb)
% grid (22x22, 10-120 nm, OverlapFraction 0.6), same meshes -- ONLY the landing angle
% changes.
%
%   build_landing_angle_grids()                          % 45 and 90 deg, mesh + solve
%   build_landing_angle_grids([45 90], 'Solve', false)   % meshes only
%
% Landing angle = elevation of the core->bleb axis ABOVE the substrate plane:
%     0 deg  -> flat on the glass (the existing testing_grid)
%    45 deg  -> bleb raised 45 deg above the core's equator
%    90 deg  -> bleb straight up, sitting on top of the core
%
% How: each flat mesh is rigidly rotated about the y-axis through its core center
% (least-squares sphere fit to the lipid|water surface) so the bleb, which points
% along -x in the flat grid, swings up toward +z by the landing angle. Then the
% particle is shifted in z so its lowest point is again specs.gap above the glass.
% The core keeps the same x,y as in the flat grid. Rotating the existing meshes
% (instead of re-meshing with vol2mesh) means every cell keeps the exact same
% triangles and element count, so the flat and tilted solves differ only by
% orientation.
%
% The rotation equals build_fused_bleb_mesh's own tilt with ThetaTiltDeg = 90 +
% landing angle (phi = 0), up to a lateral shift, so mesh.params.theta_tilt_deg is
% set to that. NOTE: in build_fused_bleb_mesh's convention ThetaTiltDeg = 0 puts the
% bleb BELOW the core (-z) and 180 puts it on top. mesh.params also gets
% landing_angle_deg, tilt_pivot_nm and source_file.
%
% Output: lnp_meshes/testing_grid_landing<NN>/blebgrid_<ic>_<ib>_mesh.mat, the same
% file layout as testing_grid, so all loaders and visualizers work unchanged.
% Resumable: existing meshes are not rewritten, and solve_bleb_population skips
% solved files.

    if nargin < 1 || isempty(landing_angles_deg), landing_angles_deg = [45 90]; end
    p = inputParser;
    addParameter(p, 'Solve', true);
    addParameter(p, 'RootDir', fileparts(fileparts(mfilename('fullpath'))));
    parse(p, varargin{:});
    opt = p.Results;

    add_toolbox_paths(opt.RootDir, opt.Solve);
    specs    = make_imaging_specs();
    flat_dir = fullfile(opt.RootDir, 'lnp_meshes', 'testing_grid');
    files    = dir(fullfile(flat_dir, 'blebgrid_*_mesh.mat'));

    for landing = landing_angles_deg(:).'
        out_dir = fullfile(opt.RootDir, 'lnp_meshes', sprintf('testing_grid_landing%02d', landing));
        if ~exist(out_dir, 'dir'), mkdir(out_dir); end
        fprintf('\n===== landing angle %g deg -> %s (%d particles) =====\n', ...
            landing, out_dir, numel(files));

        for k = 1:numel(files)
            fn_out = fullfile(out_dir, files(k).name);
            if exist(fn_out, 'file'), continue; end
            fn_in = fullfile(flat_dir, files(k).name);
            S = load(fn_in, 'mesh');                    % mesh only, never the flat bem_sol
            mesh = tilt_flat_mesh(S.mesh, landing, specs.gap);
            mesh.params.source_file = fullfile('testing_grid', files(k).name);
            save(fn_out, 'mesh');
        end
        fprintf('meshes ready: %d files\n', numel(dir(fullfile(out_dir, 'blebgrid_*_mesh.mat'))));

        if opt.Solve
            solve_bleb_population(out_dir, specs);
        end
    end
end

function mesh = tilt_flat_mesh(mesh, landing, gap)
    if abs(mesh.params.theta_tilt_deg - 90) > 1e-9 || abs(mesh.params.phi_azimuth_deg) > 1e-9
        error('build_landing_angle_grids:notFlat', ...
            'Expected a flat (theta 90, phi 0) source mesh, got theta %g, phi %g.', ...
            mesh.params.theta_tilt_deg, mesh.params.phi_azimuth_deg);
    end
    c = sphere_center(mesh.node(unique(mesh.f_lipid_out(:)), :));
    a = deg2rad(landing);
    Ry = [cos(a) 0 sin(a); 0 1 0; -sin(a) 0 cos(a)];   % maps bleb dir -x -> [-cos a, 0, sin a]
    node = (Ry * (mesh.node - c)')' + c;
    node(:, 3) = node(:, 3) - min(node(:, 3)) + gap;
    mesh.node = node;
    mesh.params.theta_tilt_deg    = 90 + landing;      % build_fused_bleb_mesh-equivalent tilt
    mesh.params.landing_angle_deg = landing;
    mesh.params.tilt_pivot_nm     = c;
end

function c = sphere_center(P)
    A = [2 * P, ones(size(P, 1), 1)];
    s = A \ sum(P.^2, 2);
    c = s(1:3).';
end

function add_toolbox_paths(root, need_nanobem)
    for d = {'mesh creation', 'bem solving', 'visualization', 'rvt'}
        addpath(fullfile(root, d{1}));
    end
    if need_nanobem && isempty(which('BoundaryEdge'))
        addpath(genpath(fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'nanobem24_patched')));
    end
end
