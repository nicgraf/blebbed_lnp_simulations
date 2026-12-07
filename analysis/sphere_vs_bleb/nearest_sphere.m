function out = nearest_sphere(Bc, dirn, fam, opt)
% Distance from each stack in Bc (15 x 15 x 201 x Nt) to the closest sphere in the family,
% allowing: sphere diameter and index (family grid), a field scale a (fills the index gaps;
% model a*I1 + a^2*I2), lateral offset c along one image axis (dirn = 1 or 2, or 0 = none)
% in quarter pixels, and a focus offset dz in 20 nm steps.
%   fam.I1, fam.I2 : 19 x 19 x 201 x 7 x Ns (offsets [0 .25 .5 .75] along dim 1, then
%                    [.25 .5 .75] along dim 2), fam.d, fam.n
%   opt.zwin (indices of the stack compared, default 26:176 = -1500..1500 nm)
%   opt.dzk  (focus offsets in z steps, default -25:25), opt.ck (lateral, quarter px, -8:8)
% out.D (L2 residual, contrast %), out.Drel (D / ||b||), best d, n, a, c (px), dz (nm),
%   out.Rmap (best-over-spheres residual^2 on the c x dz grid, for refinement).
    if nargin < 4, opt = struct; end
    zwin = getdef(opt, 'zwin', 26:176);
    dzk  = getdef(opt, 'dzk', -25:25);
    ck   = getdef(opt, 'ck', -8:8);
    if dirn == 0, ck = 0; end
    [~, ~, ~, ~, Ns] = size(fam.I1);
    Nt = size(Bc, 4);
    N  = 15 * 15 * numel(zwin);
    Bm = double(reshape(Bc(:, :, zwin, :), N, Nt));
    bb = sum(Bm.^2, 1);
    Rmap = inf(numel(ck), numel(dzk), Nt);
    best = struct('R', inf(1, Nt), 's', zeros(1, Nt), 'a', zeros(1, Nt), 'ic', zeros(1, Nt), 'iz', zeros(1, Nt));
    for ic = 1:numel(ck)
        [X1, X2] = sphere_at(fam, dirn, ck(ic));          % 15 x 15 x 201 x Ns
        for iz = 1:numel(dzk)
            zz = zwin + dzk(iz);
            A1 = double(reshape(X1(:, :, zz, :), N, Ns));
            A2 = double(reshape(X2(:, :, zz, :), N, Ns));
            G1 = A1' * Bm;  G2 = A2' * Bm;                % Ns x Nt
            a11 = sum(A1.^2, 1)'; a12 = sum(A1 .* A2, 1)'; a22 = sum(A2.^2, 1)';
            a = max(G1 ./ a11, 0);                         % linear start, then Newton
            for it = 1:4
                g = -2*G1 - 4*a.*G2 + 2*a.*a11 + 6*a.^2.*a12 + 4*a.^3.*a22;
                H = -4*G2 + 2*a11 + 12*a.*a12 + 12*a.^2.*a22;
                a = max(a - g ./ max(H, eps), 0);
            end
            R = bb - 2*a.*G1 - 2*a.^2.*G2 + a.^2.*a11 + 2*a.^3.*a12 + a.^4.*a22;
            [Rm, s] = min(R, [], 1);
            Rmap(ic, iz, :) = Rm;
            upd = Rm < best.R;
            best.R(upd) = Rm(upd); best.s(upd) = s(upd);
            best.a(upd) = a(sub2ind([Ns Nt], s(upd), find(upd)));
            best.ic(upd) = ic; best.iz(upd) = iz;
        end
    end
    % parabolic refinement of the minimum over the (c, dz) grid
    Rref = best.R;
    for t = 1:Nt
        M = Rmap(:, :, t); i = best.ic(t); j = best.iz(t);
        r = M(i, j);
        if i > 1 && i < numel(ck), r = r - corr3(M(i-1:i+1, j)); end
        if j > 1 && j < numel(dzk), r = r - corr3(M(i, j-1:j+1)); end
        Rref(t) = max(r, 0);
    end
    out.D_grid = sqrt(max(best.R, 0))';
    out.D = sqrt(Rref)';
    out.Drel = out.D ./ sqrt(bb)';
    out.Bnorm = sqrt(bb)';
    out.d = fam.d(best.s)'; out.n = fam.n(best.s)'; out.a = best.a';
    out.c_px = ck(best.ic)' / 4; out.dz_nm = 20 * dzk(best.iz)';
    out.Rmap = Rmap;
end

function [X1, X2] = sphere_at(fam, dirn, q)
% sphere images on the 15x15 crop with the particle moved by q quarter-pixels along dirn
    if dirn == 0 || q == 0
        X1 = squeeze(fam.I1(3:17, 3:17, :, 1, :)); X2 = squeeze(fam.I2(3:17, 3:17, :, 1, :));
        return
    end
    sgn = sign(q); q = abs(q);
    k = floor(q / 4); f = mod(q, 4);                  % integer pixels + quarter steps
    if f == 0, io = 1; else, io = f + 1 + 3 * (dirn == 2); end
    r = 3:17; cidx = 3:17;
    if dirn == 1, r = r - k; else, cidx = cidx - k; end
    X1 = squeeze(fam.I1(r, cidx, :, io, :)); X2 = squeeze(fam.I2(r, cidx, :, io, :));
    if sgn < 0                                         % mirror: sphere is symmetric
        X1 = flip(X1, dirn); X2 = flip(X2, dirn);
    end
end

function d = corr3(v)
% how far the parabola through 3 samples dips below the middle sample
    den = v(1) - 2 * v(2) + v(3);
    if den <= 0, d = 0; return, end
    d = (v(1) - v(3))^2 / (8 * den);
end

function v = getdef(s, f, d)
    if isfield(s, f), v = s.(f); else, v = d; end
end
