% Pull the templates needed for the full fit (az 0 and 90; landing 90 has az 0 only) into
% one smaller file, and check the image symmetries the fit relies on.
maxNumCompThreads(2);
lib = matfile('../lib/template_library.mat');
idx = lib.index; x = lib.x; z = lib.z_scan;
isb = idx.type == "bleb";
sel = find(isb & (idx.azimuth_deg == 0 | idx.azimuth_deg == 90));
fprintf('%d bleb templates at az 0/90\n', numel(sel));
C = zeros(15, 15, 201, numel(sel), 'single');
% matfile reads are fastest in contiguous blocks
blk = 500; all_c = [];
for s = 1:blk:height(idx)
    e = min(s + blk - 1, height(idx));
    want = sel(sel >= s & sel <= e);
    if isempty(want), continue; end
    A = lib.contrast(:, :, :, s:e);
    C(:, :, :, ismember(sel, want)) = A(:, :, :, want - s + 1);
end
B = idx(sel, :);
sph = find(idx.type ~= "bleb");
S = lib.contrast(:, :, :, min(sph):max(sph)); S = S(:, :, :, sph - min(sph) + 1);
Sidx = idx(sph, :);
save('subset.mat', 'C', 'B', 'S', 'Sidx', 'x', 'z', '-v7.3');

% symmetry checks
rel = @(a, b) norm(a(:) - b(:)) / max(norm(a(:)), eps);
for L = [0 45 90]
    for az = [0 90]
        k = find(B.landing_deg == L & B.azimuth_deg == az & B.d_core > 100 & B.d_bleb > 100, 1);
        if isempty(k), continue; end
        c = C(:, :, :, k);
        e = sum(c.^2, 3); [g1, g2] = ndgrid(-7:7, -7:7);
        fprintf('landing %2d az %2d (core %.0f bleb %.0f): asym dim1 %.3f dim2 %.3f, energy centroid dim1 %+.2f dim2 %+.2f px\n', ...
            L, az, B.d_core(k), B.d_bleb(k), rel(c, flip(c, 1)), rel(c, flip(c, 2)), ...
            sum(e(:).*g1(:))/sum(e(:)), sum(e(:).*g2(:))/sum(e(:)));
    end
end
% contrast scale vs size (landing 0, az 0): peak |contrast| at the template center over z
k0 = B.landing_deg == 0 & B.azimuth_deg == 0;
pk = squeeze(max(abs(C(8, 8, :, k0)), [], 3));
T = table(B.d_core(k0), B.d_bleb(k0), pk, 'VariableNames', {'d_core', 'd_bleb', 'peak'});
for dc = [10 31 52 78 99 120]
    r = T(abs(T.d_core - dc) < 3, :);
    fprintf('d_core %3.0f: peak contrast %% for d_bleb 10/52/120 = %s\n', dc, mat2str(interp1(r.d_bleb, r.peak, [10 52 120], 'nearest', 'extrap'), 3));
end
fprintf('library spheres: d %.0f-%.0f, peak %s\n', min(Sidx.d_sphere), max(Sidx.d_sphere), mat2str(prctile(squeeze(max(abs(S(8,8,:,:)),[],3)), [0 50 100]), 3));
