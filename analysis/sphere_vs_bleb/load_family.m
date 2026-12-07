function fam = load_family(folder)
% Stack every family/s_<d>_<n>.mat into one struct (I1, I2: 19x19x201x7xNs single).
    d = dir(fullfile(folder, 's_*.mat'));
    d = d(~contains({d.name}, 'part'));
    Ns = numel(d);
    zs = -2000:40:2000;                      % common focus grid (early files have 20 nm steps)
    fam.I1 = zeros(19, 19, numel(zs), 7, Ns, 'single'); fam.I2 = fam.I1;
    fam.d = zeros(1, Ns); fam.n = zeros(1, Ns);
    for k = 1:Ns
        S = load(fullfile(folder, d(k).name), 'R'); R = S.R;
        [ok, iz] = ismember(zs, R.z); assert(all(ok), 'focus grid mismatch in %s', d(k).name);
        fam.I1(:, :, :, :, k) = R.I1(:, :, iz, :); fam.I2(:, :, :, :, k) = R.I2(:, :, iz, :);
        fam.d(k) = R.d; fam.n(k) = R.n;
    end
    fam.z = zs; fam.offs_px = R.offs_px;
end
