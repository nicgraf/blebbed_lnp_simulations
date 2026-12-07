% Full-profile nearest-sphere distance for every bleb (az 0 and 90; landing 90 az 0),
% plus controls: off-grid spheres run through the same fit (fit floor).
maxNumCompThreads(8);
fam = load_family(fullfile('/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations', 'lnp_meshes', 'sphere_family'));
fprintf('family: %d spheres, d %g-%g, n %g-%g\n', numel(fam.d), min(fam.d), max(fam.d), min(fam.n), max(fam.n));
L = load('subset.mat', 'C', 'B');
zsub = 1:2:201;                                   % 40 nm focus grid, same as the family
C = L.C(:, :, zsub, :); B = L.B;
opt = struct('zwin', 14:88, 'dzk', -12:12, 'ck', -8:8);   % compare -1480..1480 nm, dz +-480 nm
res = table();
groups = {B.landing_deg ~= 90 & B.azimuth_deg == 0, 1; ...
          B.landing_deg ~= 90 & B.azimuth_deg == 90, 2; ...
          B.landing_deg == 90, 0};
for g = 1:size(groups, 1)
    k = find(groups{g, 1});
    t0 = tic;
    o = nearest_sphere(C(:, :, :, k), groups{g, 2}, fam, opt);
    fprintf('group %d: %d stacks in %.0f s\n', g, numel(k), toc(t0));
    T = B(k, {'dataset', 'd_core', 'd_bleb', 'landing_deg', 'azimuth_deg'});
    T.D = o.D; T.Drel = o.Drel; T.Bnorm = o.Bnorm; T.D_grid = o.D_grid;
    T.fit_d = o.d; T.fit_n = o.n; T.fit_a = o.a; T.fit_c_px = o.c_px; T.fit_dz_nm = o.dz_nm;
    res = [res; T]; %#ok<AGROW>
end
save('fit_results.mat', 'res', 'opt');
writetable(res, 'fit_results.csv');
fprintf('saved fit_results\n');
