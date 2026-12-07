% For every flat-grid bleb mesh: do the face normals point the way the BEM material
% assignment assumes? (lipid_out: core -> water, aqueous_out: bleb -> water,
% interface: lipid -> aqueous, i.e. away from the core). Also mesh closedness.
root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
load diag.mat P E dc db
d = dir(fullfile(root, 'lnp_meshes', 'testing_grid', 'blebgrid_*_mesh.mat'));
res = zeros(numel(d), 9);
for k = 1:numel(d)
    M = load(fullfile(d(k).folder, d(k).name), 'mesh'); m = M.mesh;
    V = m.node;
    cc = sfit(V(unique(m.f_lipid_out(:)), :)); cb = sfit(V(unique(m.f_aqueous_out(:)), :));
    w1 = wrongfrac(V, m.f_lipid_out, cc, +1);
    w2 = wrongfrac(V, m.f_aqueous_out, cb, +1);
    w3 = wrongfrac(V, m.f_interface, cc, +1);      % should point away from the core
    % closedness: every edge of (lipid_out + interface) used exactly twice, same for bleb
    o1 = openedges([m.f_lipid_out; m.f_interface]);
    o2 = openedges([m.f_aqueous_out; m.f_interface]);
    i = find(abs(dc - m.params.d_core) < 0.2); j = find(abs(db - m.params.d_bleb) < 0.2);
    res(k, :) = [m.params.d_core, m.params.d_bleb, w1, w2, w3, o1, o2, size(m.f_interface, 1), E(i, j)];
end
T = array2table(res, 'VariableNames', {'d_core','d_bleb','wrong_lipid','wrong_aq','wrong_iface','open_core','open_bleb','n_iface','rms_contrast'});
fprintf('meshes with any wrong-facing normals: lipid %d, aqueous %d, interface %d (of %d)\n', ...
    sum(T.wrong_lipid > 0.01), sum(T.wrong_aq > 0.01), sum(T.wrong_iface > 0.01), height(T));
fprintf('meshes not closed: core %d, bleb %d\n', sum(T.open_core > 0), sum(T.open_bleb > 0));
disp(T(T.d_core < 12, :));
Ts = sortrows(T, 'rms_contrast', 'descend'); disp(Ts(1:12, :));
writetable(T, 'mesh_diag.csv');

function c = sfit(P)
    A = [2 * P, ones(size(P, 1), 1)]; b = sum(P.^2, 2);
    s = A \ b; c = s(1:3)';
end
function w = wrongfrac(V, F, c, sgn)
    F = double(F);
    a = V(F(:, 1), :); b = V(F(:, 2), :); e = V(F(:, 3), :);
    nrm = cross(b - a, e - a, 2);
    ctr = (a + b + e) / 3;
    w = mean(sgn * sum(nrm .* (ctr - c), 2) < 0);
end
function n = openedges(F)
    F = double(F);
    E = sort([F(:, [1 2]); F(:, [2 3]); F(:, [3 1])], 2);
    [~, ~, g] = unique(E, 'rows');
    n = sum(accumarray(g, 1) ~= 2);
end
