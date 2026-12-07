% Is it the glass proximity or the mesh? Core surface alone, and everything lifted 30 nm.
root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
sys = build_imaging_system(make_imaging_specs());
maxNumCompThreads(2);
zs = -1000:100:1000; x = sys.pixel_size_nm * (-7:7);
for nm = ["blebgrid_01_03", "blebgrid_09_09"]
    M = load(fullfile(root, 'lnp_meshes', 'testing_grid', nm + "_mesh.mat"), 'mesh'); m = M.mesh;
    cc = sfit(m.node(unique(m.f_lipid_out(:)), :)); cb = sfit(m.node(unique(m.f_aqueous_out(:)), :));
    m.node = m.node - [cc(1) cc(2) 0]; cb = cb - [cc(1) cc(2) 0]; cc = cc - [cc(1) cc(2) 0];
    q = quality(m);
    fprintf('%s: min z %.2f nm, min angle %.1f deg, min area %.3g nm^2, faces %d, dup faces %d\n', nm, min(m.node(:,3)), q.minang, q.minarea, q.nf, q.dup);
    r = zeros(1, 6);
    for lift = [0 30]
        ml = m; ml.node(:, 3) = ml.node(:, 3) + lift;
        r(1) = pk(core_only(ml, sys, zs, x));
        r(2) = pk(full(ml, sys, zs, x));
        r(3) = pk(two(m.params.d_core, cc + [0 0 lift], sys.n_lipid, m.params.d_bleb, cb + [0 0 lift], sys.n_aqueous, sys, zs, x));
        r(4) = pk(two(m.params.d_core, cc + [0 0 lift], sys.n_lipid, [], [], [], sys, zs, x));
        fprintf('  lift %2d nm | core surface only %.3g | full bleb %.3g || two spheres %.3g | core sphere %.3g\n', lift, r(1:4));
    end
end
function v = pk(C), v = max(abs(C(:))); end
function q = quality(m)
    F = double([m.f_lipid_out; m.f_aqueous_out; m.f_interface]); V = m.node;
    a = V(F(:,1),:); b = V(F(:,2),:); c = V(F(:,3),:);
    A = 0.5 * vecnorm(cross(b - a, c - a, 2), 2, 2);
    ang = @(u, v) acosd(max(min(sum(u .* v, 2) ./ (vecnorm(u,2,2) .* vecnorm(v,2,2)), 1), -1));
    mins = min([ang(b - a, c - a), ang(a - b, c - b), ang(a - c, b - c)], [], 2);
    q.minang = min(mins); q.minarea = min(A); q.nf = size(F, 1);
    q.dup = size(F, 1) - size(unique(sort(F, 2), 'rows'), 1);
end
function C = core_only(m, sys, zs, x)
    mats = [sys.mat_glass, sys.mat_water, sys.mat_lipid];
    p = particle(m.node, double([m.f_lipid_out; m.f_interface]));
    tau = BoundaryEdge(mats, p, [3, 2]);
    C = solve_render(tau, sys, zs, x);
end
function C = full(m, sys, zs, x)
    tau = rebuild_bleb_tau(m, sys.mat_set, sys.idx_water, sys.idx_lipid, sys.idx_aqueous, 'native');
    C = solve_render(tau, sys, zs, x);
end
function C = two(d1, c1, n1, d2, c2, n2, sys, zs, x)
    fars = {}; D = {d1, d2}; Cn = {c1, c2}; N = {n1, n2};
    for k = 1:2
        if isempty(D{k}), continue; end
        p = trisphere(484, D{k}); p.verts = p.verts + Cn{k};
        tau = BoundaryEdge([sys.mat_glass, sys.mat_water, Material(N{k}^2, 1)], particle(p.verts, p.faces), [3, 2]);
        fars{end+1} = solve_far(tau, sys); %#ok<AGROW>
    end
    C = render(fars, sys, zs, x);
end
function C = solve_render(tau, sys, zs, x), C = render({solve_far(tau, sys)}, sys, zs, x); end
function far = solve_far(tau, sys)
    q = sys.einc(tau, 'layer', sys.layer);
    sol = stratified.bemsolver(tau, sys.layer, 'order', sys.bem_order) \ q; sol.layer = sys.layer;
    far = farfields(sol, sys.lens.dir);
end
function C = render(fars, sys, zs, x)
    C = zeros(numel(x), numel(x), numel(zs));
    for iz = 1:numel(zs)
        r = flip(efield(sys.lens, sys.refl, x, x, 'focus', [0 0 zs(iz)]), 1); s = 0;
        for k = 1:numel(fars), s = s + flip(efield(sys.lens, fars{k}, x, x, 'focus', [0 0 zs(iz)]), 1); end
        t = s + r; C(:, :, iz) = (real(dot(t, t, 3)) - real(dot(r, r, 3))) ./ real(dot(r, r, 3)) * 100;
    end
end
function c = sfit(P), A = [2 * P, ones(size(P, 1), 1)]; s = A \ sum(P.^2, 2); c = s(1:3)'; end
