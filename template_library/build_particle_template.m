function T = build_particle_template(fn, sys, opt)
% BUILD_PARTICLE_TEMPLATE  iSCAT z-stack template(s) for ONE solved particle file (a
% blebbed LNP from build_fused_bleb_mesh / build_landing_angle_grids, or a sphere from
% build_sphere_population), for library matching against measured z-stacks.
%
%   T = build_particle_template(fn, sys, opt)
%
%   fn  : path to a <prefix>_..._mesh.mat file (only `mesh` is used; the particle is
%         re-solved here, see below)
%   sys : build_imaging_system(make_imaging_specs()) -- must be x-polarized, normal incidence
%   opt : struct with fields
%           z_scan       focus positions (nm), e.g. -2000:20:2000
%           npix         crop size (odd), e.g. 15 -> 15x15 px at sys.pixel_size_nm
%           azimuths_deg in-plane rotations to render for asymmetric particles, e.g. 0:15:180
%                        (spheres and 90 deg landing blebs are axially symmetric: 0 only)
%
% Output T (all images single precision, dim 1 = x, dim 2 = y, like propagate_iscat_image):
%   T.contrast     npix x npix x nz x naz   iSCAT contrast (%), (im - ibg)./ibg*100
%   T.ibg          npix x npix x nz         reference-only intensity (same for every particle)
%   T.x, T.z_scan, T.azimuths_deg
%   T.type ('bleb'|'sphere'), T.params (mesh.params), T.source, T.nelem,
%   T.center_shift_nm, T.check (consistency numbers, see below), T.timing
%
% How the azimuths are made (no extra BEM solve per azimuth):
%   The particle is first translated laterally so its core (or sphere) center is at x=y=0
%   -- lateral translation does not change the solution at normal incidence, and it puts
%   the particle in the middle of the crop. It is then solved ONCE for x- AND y-polarized
%   illumination (two right-hand sides, one factorization). Rotating the particle by phi
%   under x-polarized light is the same as the unrotated particle under light polarized at
%   -phi, rigidly rotated: the boundary-element coefficients are
%       e(phi) = cos(phi) * e_x - sin(phi) * e_y     (same for h)
%   on the mesh rotated by phi about z, after mapping the edge numbering (BoundaryEdge
%   renumbers edges when the vertex positions change, see dof_permutation). Checked
%   against a direct solve in test_build_particle_template.m (agrees to ~1e-10).
%
%   The bleb in a flat (0 deg) or 45 deg landing mesh points along -x; mirror symmetry about
%   the x-z plane means azimuths 0..180 cover all orientations (phi and -phi are mirror
%   images in y).
%
% T.check.rel_diff_vs_saved_x : relative difference between this x-polarized solution and
%   the bem_sol saved in the file (should be ~1e-6 or less; a large value means the
%   translation or rebuild changed something).

    t0 = tic;
    M = load(fn, 'mesh', 'bem_sol');
    mesh = M.mesh;
    isBleb = isfield(mesh, 'f_lipid_out');

    % ---- center the particle laterally on its core / sphere ----
    if isBleb
        c = sphere_center(mesh.node(unique(mesh.f_lipid_out(:)), :));
    else
        c = sphere_center(mesh.node);
    end
    shift = [c(1), c(2), 0];
    mesh.node = mesh.node - shift;

    % ---- azimuths: only needed for an asymmetric particle ----
    landing = landing_angle(mesh);
    if isBleb && abs(landing - 90) > 1e-6
        az = opt.azimuths_deg(:).';
    else
        az = 0;
    end

    % ---- one factorization, x- and y-polarized right-hand sides ----
    tau0 = make_tau(mesh, sys, isBleb);
    k0   = sys.k0;
    ex = optics.decompose(k0, [1 0 0], sys.dir);
    ey = optics.decompose(k0, [0 1 0], sys.dir);
    qx = ex(tau0, 'layer', sys.layer);
    qy = ey(tau0, 'layer', sys.layer);
    q  = qx;
    q.e = cat(2, qx.e, qy.e);
    q.h = cat(2, qx.h, qy.h);
    bem = stratified.bemsolver(tau0, sys.layer, 'order', sys.bem_order);
    t1 = tic;
    sol = bem \ q;
    t_solve = toc(t1);
    nx = size(qx.e, 2);
    e_x = sol.e(:, 1:nx);       h_x = sol.h(:, 1:nx);
    e_y = sol.e(:, nx+1:end);   h_y = sol.h(:, nx+1:end);

    % compare with the saved solution only if it was made with the same boundary method
    saved_method = 'native';
    if isfield(M, 'bem_sol') && isfield(M.bem_sol, 'tau_method'), saved_method = M.bem_sol.tau_method; end
    if isBleb, method = sys.tau_method; else, method = 'sphere'; end
    check.rel_diff_vs_saved_x = NaN;
    if isfield(M, 'bem_sol') && numel(M.bem_sol.e) == numel(e_x) && (~isBleb || strcmp(saved_method, method))
        check.rel_diff_vs_saved_x = norm(e_x(:) - M.bem_sol.e(:)) / norm(M.bem_sol.e(:));
    end

    % ---- render the stacks ----
    n  = opt.npix;
    ic = sys.icenter;
    hw = (n - 1) / 2;
    if 2*hw + 1 > numel(sys.x), error('npix larger than sys.npix'); end
    x  = sys.x(ic - hw : ic + hw);
    zs = opt.z_scan(:).';
    nz = numel(zs);
    lens = sys.lens;

    iref = cell(1, nz);
    ibg  = zeros(n, n, nz, 'single');
    for iz = 1:nz
        r = flip(efield(lens, sys.refl, x, x, 'focus', [0, 0, zs(iz)]), 1);
        iref{iz} = r;
        ibg(:, :, iz) = single(real(dot(r, r, 3)));
    end

    contrast = zeros(n, n, nz, numel(az), 'single');
    t2 = tic;
    for ia = 1:numel(az)
        ph = deg2rad(az(ia));
        if ph == 0
            tau  = tau0;
            perm = (1:size(e_x, 1)).';
        else
            m2 = mesh;
            Rz = [cos(ph) -sin(ph) 0; sin(ph) cos(ph) 0; 0 0 1];
            m2.node = (Rz * mesh.node')';
            tau  = make_tau(m2, sys, isBleb);
            perm = dof_permutation(tau0, tau, size(e_x, 1));
        end
        s = stratified.solution(tau, k0, cos(ph) * e_x(perm, :) - sin(ph) * e_y(perm, :), ...
                                         cos(ph) * h_x(perm, :) - sin(ph) * h_y(perm, :));
        s.layer = sys.layer;
        far = farfields(s, lens.dir);
        for iz = 1:nz
            isca = flip(efield(lens, far, x, x, 'focus', [0, 0, zs(iz)]), 1);
            tot  = isca + iref{iz};
            im   = real(dot(tot, tot, 3));
            b    = double(ibg(:, :, iz));
            contrast(:, :, iz, ia) = single((im - b) ./ b * 100);
        end
    end

    T = struct();
    T.contrast        = contrast;
    T.ibg             = ibg;
    T.x               = x;
    T.z_scan          = zs;
    T.azimuths_deg    = az;
    T.type            = ternary(isBleb, 'bleb', 'sphere');
    T.params          = M.mesh.params;
    T.landing_deg     = landing;
    T.source          = fn;
    T.nelem           = numel(tau0);
    T.center_shift_nm = shift;
    T.check           = check;
    T.tau_method      = method;      % 'split' for correct blebs; 'native' templates are wrong
    T.optics          = struct('lambda', sys.lambda, 'NA', sys.NA, 'pol', [1 0 0], ...
                               'pixel_size_nm', sys.pixel_size_nm, 'n_glass', sys.n_glass, ...
                               'n_water', sys.n_water, 'gap', sys.gap);
    T.timing          = struct('solve_s', t_solve, 'render_s', toc(t2), 'total_s', toc(t0));
end

function tau = make_tau(mesh, sys, isBleb)
    if isBleb
        tau = rebuild_bleb_tau(mesh, sys.mat_set, sys.idx_water, sys.idx_lipid, ...
                               sys.idx_aqueous, sys.tau_method);
    else
        switch mesh.params.label
            case 'full',  idx = sys.idx_full;
            case 'empty', idx = sys.idx_empty;
            otherwise, error('build_particle_template:label', 'Unknown sphere label %s.', mesh.params.label);
        end
        tau = rebuild_sphere_tau(mesh, sys.mat_set, idx, sys.idx_water);
    end
end

function perm = dof_permutation(tau0, tau1, ndof)
% BoundaryEdge numbers its edge unknowns from vertex POSITIONS, so rebuilding a rotated
% mesh renumbers them even though elements keep their order. Map through each element's
% local edges: new unknown nu1(i,j) carries old unknown nu0(i,j).
    N0 = vertcat(tau0.nu);  N1 = vertcat(tau1.nu);
    perm = zeros(ndof, 1);
    perm(N1(:)) = N0(:);
    p = unique([N0(:) N1(:)], 'rows');
    if size(p, 1) ~= ndof || any(perm == 0) || numel(unique(p(:, 2))) ~= ndof
        error('build_particle_template:perm', 'Edge numbering of the rotated mesh is not a permutation.');
    end
end

function a = landing_angle(mesh)
    if isfield(mesh.params, 'landing_angle_deg')
        a = mesh.params.landing_angle_deg;
    elseif isfield(mesh.params, 'theta_tilt_deg')
        a = mesh.params.theta_tilt_deg - 90;   % flat grid: theta 90 -> landing 0
    else
        a = NaN;                               % sphere
    end
end

function c = sphere_center(P)
    A = [2 * P, ones(size(P, 1), 1)];
    s = A \ sum(P.^2, 2);
    c = s(1:3).';
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
