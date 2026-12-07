% Independent checks of a few bleb solutions (focus scan at the core center, 15x15 crop).
root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
sys = build_imaging_system(make_imaging_specs());
maxNumCompThreads(4);
zs = -1000:100:1000;
px = sys.pixel_size_nm; x = px * (-7:7);
for nm = ["blebgrid_01_03", "blebgrid_01_04", "blebgrid_01_01", "blebgrid_14_10", "blebgrid_09_09", "blebgrid_01_05"]
    fn = fullfile(root, 'lnp_meshes', 'testing_grid', nm + "_mesh.mat");
    M = load(fn, 'mesh', 'bem_sol'); m = M.mesh;
    cc = sfit(m.node(unique(m.f_lipid_out(:)), :)); cb = sfit(m.node(unique(m.f_aqueous_out(:)), :));
    m.node = m.node - [cc(1) cc(2) 0]; cb = cb - [cc(1) cc(2) 0]; cc = cc - [cc(1) cc(2) 0];
    % (a) saved-style solve, native junctions
    t0 = tic; fprintf("%s start\n", nm);
    Ca = render_mesh(m, sys, sys.n_lipid, sys.n_aqueous, 'native', zs, x);
    % (b) alternative junction handling
    fprintf("  native %.0fs\n", toc(t0));
    Cb = render_mesh(m, sys, sys.n_lipid, sys.n_aqueous, 'merge', zs, x);
    % (c) bleb made invisible (aqueous = water): should look like the core alone
    fprintf("  merge %.0fs\n", toc(t0));
    Cc = render_mesh(m, sys, sys.n_lipid, sys.n_water, 'native', zs, x);
    % (d) two separate spheres, fields added (single scattering; fine for small particles)
    Cd = two_spheres(m.params.d_core, cc, sys.n_lipid, m.params.d_bleb, cb, sys.n_aqueous, sys, zs, x);
    % (e) core sphere alone
    Ce = two_spheres(m.params.d_core, cc, sys.n_lipid, [], [], [], sys, zs, x);
    pk = @(C) max(abs(C(:)));
    fprintf('%s core %.1f bleb %.1f | peak |C| %%: native %.3g  merge %.3g  bleb=water %.3g  | two spheres %.3g  core sphere %.3g\n', ...
        nm, m.params.d_core, m.params.d_bleb, pk(Ca), pk(Cb), pk(Cc), pk(Cd), pk(Ce));
end

function C = render_mesh(m, sys, n_lip, n_aq, method, zs, x)
    mats = [sys.mat_glass, sys.mat_water, Material(n_lip^2, 1), Material(n_aq^2, 1)];
    tau = rebuild_bleb_tau(m, mats, 2, 3, 4, method);
    q = sys.einc(tau, 'layer', sys.layer);
    bem = stratified.bemsolver(tau, sys.layer, 'order', sys.bem_order);
    sol = bem \ q; sol.layer = sys.layer;
    far = farfields(sol, sys.lens.dir);
    C = render_far({far}, sys, zs, x);
end
function C = two_spheres(d1, c1, n1, d2, c2, n2, sys, zs, x)
    fars = {};
    D = {d1, d2}; Cn = {c1, c2}; N = {n1, n2};
    for k = 1:2
        if isempty(D{k}), continue; end
        p = trisphere(484, D{k});
        p.verts = p.verts + Cn{k};
        mats = [sys.mat_glass, sys.mat_water, Material(N{k}^2, 1)];
        tau = BoundaryEdge(mats, particle(p.verts, p.faces), [3, 2]);
        q = sys.einc(tau, 'layer', sys.layer);
        sol = stratified.bemsolver(tau, sys.layer, 'order', sys.bem_order) \ q; sol.layer = sys.layer;
        fars{end+1} = farfields(sol, sys.lens.dir); %#ok<AGROW>
    end
    C = render_far(fars, sys, zs, x);
end
function C = render_far(fars, sys, zs, x)
    C = zeros(numel(x), numel(x), numel(zs));
    for iz = 1:numel(zs)
        r = flip(efield(sys.lens, sys.refl, x, x, 'focus', [0 0 zs(iz)]), 1);
        s = 0;
        for k = 1:numel(fars), s = s + flip(efield(sys.lens, fars{k}, x, x, 'focus', [0 0 zs(iz)]), 1); end
        t = s + r;
        C(:, :, iz) = (real(dot(t, t, 3)) - real(dot(r, r, 3))) ./ real(dot(r, r, 3)) * 100;
    end
end
function c = sfit(P)
    A = [2 * P, ones(size(P, 1), 1)]; b = sum(P.^2, 2);
    s = A \ b; c = s(1:3)';
end
