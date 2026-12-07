root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
maxNumCompThreads(2);
load subset.mat B C
% geometry of a few meshes: core center (sphere fit), bleb center (sphere fit), lateral offsets
for s = ["testing_grid", "testing_grid_landing90"]
    for nm = ["blebgrid_20_20", "blebgrid_10_10", "blebgrid_09_09", "blebgrid_22_22"]
        M = load(fullfile(root, 'lnp_meshes', s, nm + "_mesh.mat"), 'mesh'); m = M.mesh;
        cc = sfit(m.node(unique(m.f_lipid_out(:)), :));
        fn = fieldnames(m); fb = fn(startsWith(fn, 'f_') & ~strcmp(fn, 'f_lipid_out'));
        cb = sfit(m.node(unique(m.(fb{1})(:)), :));
        e = edges(m);
        fprintf('%-24s %s: d_core %.1f d_bleb %.1f | core c [%6.1f %6.1f %6.1f] bleb c [%6.1f %6.1f %6.1f] | %d faces, edge min %.2f med %.2f nm | faces fields %s\n', ...
            s, nm, m.params.d_core, m.params.d_bleb, cc, cb, numel(m.f_lipid_out(:,1)) , min(e), median(e), strjoin(fb', ','));
    end
end
% peak |contrast| and total energy over the grid, landing 0 az 0
k0 = find(B.landing_deg == 0 & B.azimuth_deg == 0);
dc = unique(round(B.d_core(k0), 1)); db = unique(round(B.d_bleb(k0), 1));
P = nan(numel(dc), numel(db)); E = P;
for k = k0'
    i = find(abs(dc - B.d_core(k)) < 0.2); j = find(abs(db - B.d_bleb(k)) < 0.2);
    c = C(:, :, :, k); P(i, j) = max(abs(c(:))); E(i, j) = sqrt(mean(c(:).^2));
end
fprintf('\npeak |contrast| %%, rows d_core %s, cols d_bleb (same)\n', mat2str(dc', 3));
disp(round(P));
fprintf('rms contrast %%\n'); disp(round(E, 1));
save diag.mat P E dc db

function c = sfit(P)
    A = [2 * P, ones(size(P, 1), 1)]; b = sum(P.^2, 2);
    s = A \ b; c = s(1:3)';
end
function e = edges(m)
    F = double(m.f_lipid_out); V = m.node;
    e = vecnorm(V(F(:, 1), :) - V(F(:, 2), :), 2, 2);
end
