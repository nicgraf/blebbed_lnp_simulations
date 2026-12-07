% Candidate fix: core and bleb as two closed bodies with a thin water gap (no triple junction).
root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
sys = build_imaging_system(make_imaging_specs());
maxNumCompThreads(2);
zs = -1000:100:1000; x = sys.pixel_size_nm * (-7:7);
for nm = ["blebgrid_01_03", "blebgrid_09_09", "blebgrid_01_01", "blebgrid_16_12"]
    M = load(fullfile(root, 'lnp_meshes', 'testing_grid', nm + "_mesh.mat"), 'mesh'); m = M.mesh;
    cc = sfit(m.node(unique(m.f_lipid_out(:)), :)); cb = sfit(m.node(unique(m.f_aqueous_out(:)), :));
    m.node = m.node - [cc(1) cc(2) 0]; cb = cb - [cc(1) cc(2) 0]; cc = cc - [cc(1) cc(2) 0];
    u = (cb - cc) / norm(cb - cc);
    s = sprintf('%s core %.1f bleb %.1f |', nm, m.params.d_core, m.params.d_bleb);
    for g = [1 2 4]
        p1 = particle(m.node, double([m.f_lipid_out; m.f_interface]));
        p2 = particle(m.node + g * u, double([m.f_aqueous_out; fliplr(m.f_interface)]));
        tau = BoundaryEdge(sys.mat_set, p1, [sys.idx_lipid, sys.idx_water], p2, [sys.idx_aqueous, sys.idx_water]);
        s = [s sprintf(' gap %d: %.3g', g, pk(render({solve_far(tau, sys)}, sys, zs, x)))]; %#ok<AGROW>
    end
    two_s = pk(render({sph(m.params.d_core, cc, sys.n_lipid, sys), sph(m.params.d_bleb, cb, sys.n_aqueous, sys)}, sys, zs, x));
    nat = pk(render({solve_far(rebuild_bleb_tau(m, sys.mat_set, sys.idx_water, sys.idx_lipid, sys.idx_aqueous, 'native'), sys)}, sys, zs, x));
    fprintf('%s || two spheres %.3g | saved method %.3g\n', s, two_s, nat);
end
function v = pk(C), v = max(abs(C(:))); end
function far = sph(d, c, n, sys)
    p = trisphere(484, d); p.verts = p.verts + c;
    far = solve_far(BoundaryEdge([sys.mat_glass, sys.mat_water, Material(n^2, 1)], particle(p.verts, p.faces), [3, 2]), sys);
end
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
