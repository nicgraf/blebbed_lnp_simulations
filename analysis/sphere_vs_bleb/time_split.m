root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
sys = build_imaging_system(make_imaging_specs());
maxNumCompThreads(4);
d = dir(fullfile(root, 'lnp_meshes', 'testing_grid', 'blebgrid_*_mesh.mat'));
nd = zeros(numel(d), 2);
for k = 1:numel(d)
    M = load(fullfile(d(k).folder, d(k).name), 'mesh'); m = M.mesh;
    nd(k, 1) = ndof(rebuild_bleb_tau(m, sys.mat_set, sys.idx_water, sys.idx_lipid, sys.idx_aqueous, 'native'));
    nd(k, 2) = ndof(split_tau(m, sys));
end
r = nd(:, 2) ./ nd(:, 1);
fprintf('unknowns: native median %d max %d | split median %d max %d | ratio median %.3f max %.3f\n', ...
    median(nd(:,1)), max(nd(:,1)), median(nd(:,2)), max(nd(:,2)), median(r), max(r));
save ndof.mat nd
for nm = ["blebgrid_14_14", "blebgrid_18_18"]
    M = load(fullfile(root, 'lnp_meshes', 'testing_grid', nm + "_mesh.mat"), 'mesh'); m = M.mesh;
    t = zeros(1, 2); n = t;
    taus = {rebuild_bleb_tau(m, sys.mat_set, sys.idx_water, sys.idx_lipid, sys.idx_aqueous, 'native'), split_tau(m, sys)};
    for j = 1:2
        tau = taus{j}; n(j) = ndof(tau);
        ex = optics.decompose(sys.k0, [1 0 0], sys.dir); ey = optics.decompose(sys.k0, [0 1 0], sys.dir);
        qx = ex(tau, 'layer', sys.layer); qy = ey(tau, 'layer', sys.layer);
        q = qx; q.e = cat(2, qx.e, qy.e); q.h = cat(2, qx.h, qy.h);
        t0 = tic; bem = stratified.bemsolver(tau, sys.layer, 'order', sys.bem_order); sol = bem \ q; t(j) = toc(t0); %#ok<NASGU>
    end
    fprintf('%s: native %d unknowns %.0f s | split %d unknowns %.0f s\n', nm, n(1), t(1), n(2), t(2));
end
function n = ndof(tau), n = max(vertcat(tau.nu), [], 'all'); end
function tau = split_tau(m, sys)
    cc = sfit(m.node(unique(m.f_lipid_out(:)), :)); cb = sfit(m.node(unique(m.f_aqueous_out(:)), :));
    u = (cb - cc) / norm(cb - cc);
    p1 = particle(m.node, double([m.f_lipid_out; m.f_interface]));
    p2 = particle(m.node + u, double([m.f_aqueous_out; fliplr(m.f_interface)]));
    tau = BoundaryEdge(sys.mat_set, p1, [sys.idx_lipid, sys.idx_water], p2, [sys.idx_aqueous, sys.idx_water]);
end
function c = sfit(P), A = [2 * P, ones(size(P, 1), 1)]; s = A \ sum(P.^2, 2); c = s(1:3)'; end
