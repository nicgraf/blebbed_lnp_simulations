function F = sym_features(C, px, zmask)
% Model-free sphere-vs-asymmetric features of iSCAT z-stacks. A centered sphere gives a
% point-symmetric image at every focus, about the same center. Per z slice we find the
% point-symmetry center c(z) (peak of the slice convolved with itself, which sits at 2c),
% then:
%   walk_nm   : energy-weighted RMS wander of c(z) through focus (0 for any sphere)
%   odd_frac  : fraction of slice energy in the part that is odd about c(z) (0 for a sphere)
%   quad_rot  : |off-axis quadrupole| / quadrupole magnitude about c(z): the PSF's long axis
%               leaving the polarization axes (0 for a sphere under x or y polarization)
% C : npix x npix x nz x N (contrast), px : pixel size (nm), zmask : logical nz (z used)
    [n1, n2, nz, N] = size(C);
    if nargin < 3, zmask = true(nz, 1); end
    h = (n1 - 1) / 2;
    [g1, g2] = ndgrid(-h:h, -h:h);
    F.walk_nm = zeros(N, 1); F.odd_frac = zeros(N, 1); F.quad_rot = zeros(N, 1);
    F.c1 = zeros(nz, N); F.c2 = zeros(nz, N); F.w = zeros(nz, N);
    for k = 1:N
        c1 = nan(nz, 1); c2 = c1; w = zeros(nz, 1); odd = 0; tot = 0; qo = 0; qa = 0;
        for iz = find(zmask(:))'
            S = double(C(:, :, iz, k));
            e = sum(S(:).^2);
            if e == 0, continue; end
            A = conv2(S, S);                        % (2n-1)^2, peak at 2c
            [~, ii] = max(A(:)); [i1, i2] = ind2sub(size(A), ii);
            i1 = min(max(i1, 2), 2*n1 - 2); i2 = min(max(i2, 2), 2*n2 - 2);
            s1 = i1 - n1 + para(A(i1-1:i1+1, i2)); s2 = i2 - n2 + para(A(i1, i2-1:i2+1));
            c1(iz) = s1 / 2; c2(iz) = s2 / 2;  w(iz) = e;
            % odd part about c: S(x) vs S(2c - x) by bilinear interpolation (inside only)
            R = interp2(g2, g1, S, s2 - g2, s1 - g1, 'linear', NaN);
            ok = ~isnan(R);
            odd = odd + sum((S(ok) - R(ok)).^2) / 4;  tot = tot + sum(S(ok).^2);
            % quadrupole of S^2 about c
            P = S.^2; d1 = g1 - c1(iz); d2 = g2 - c2(iz);
            qxx = sum(P(:) .* (d1(:).^2 - d2(:).^2)); qxy = sum(P(:) .* 2 .* d1(:) .* d2(:));
            qo = qo + abs(qxy); qa = qa + hypot(qxx, qxy);
        end
        m = w > 0;
        if any(m)
            mc1 = sum(w(m) .* c1(m)) / sum(w(m)); mc2 = sum(w(m) .* c2(m)) / sum(w(m));
            F.walk_nm(k) = px * sqrt(sum(w(m) .* ((c1(m) - mc1).^2 + (c2(m) - mc2).^2)) / sum(w(m)));
        end
        F.odd_frac(k) = odd / max(tot, eps);
        F.quad_rot(k) = qo / max(qa, eps);
        F.c1(:, k) = c1; F.c2(:, k) = c2; F.w(:, k) = w;
    end
end

function d = para(v)
% sub-sample offset of the extremum of three samples
    den = v(1) - 2 * v(2) + v(3);
    if den == 0, d = 0; else, d = 0.5 * (v(1) - v(3)) / den; end
    d = max(min(d, 0.5), -0.5);
end
