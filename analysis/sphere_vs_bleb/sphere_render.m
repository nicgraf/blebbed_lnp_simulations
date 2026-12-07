function R = sphere_render(d, n_sph, nverts, sys, zs, offs_px, npix, shift_mesh_nm)
% Solve one homogeneous sphere (diameter d, index n_sph, trisphere nverts) on the glass
% with the same optics as the library, and render its iSCAT terms on an npix x npix grid
% for each lateral offset in offs_px (rows [ox oy], in pixels; the particle moves by +o).
%   R.I1  interference term   2 Re(conj(Eref).Esca) / |Eref|^2 * 100   [npix npix nz noff]
%   R.I2  scattering term     |Esca|^2 / |Eref|^2 * 100
% contrast = I1 + I2. Scaling the scattered field by a gives a*I1 + a^2*I2.
% shift_mesh_nm (optional, [dx dy]) moves the mesh itself instead (validation only).
    if nargin < 8, shift_mesh_nm = [0 0]; end
    t0 = tic;
    p = trisphere(nverts, d);
    p.verts(:, 3) = p.verts(:, 3) + 0.5 * d + sys.gap;
    p.verts(:, 1) = p.verts(:, 1) + shift_mesh_nm(1);
    p.verts(:, 2) = p.verts(:, 2) + shift_mesh_nm(2);
    mats = [sys.mat_glass, sys.mat_water, Material(n_sph^2, 1)];
    tau = BoundaryEdge(mats, particle(p.verts, p.faces), [3, 2]);
    q = sys.einc(tau, 'layer', sys.layer);
    bem = stratified.bemsolver(tau, sys.layer, 'order', sys.bem_order);
    sol = bem \ q;
    sol.layer = sys.layer;
    far = farfields(sol, sys.lens.dir);

    px = sys.pixel_size_nm;
    x = px * (-(npix-1)/2 : (npix-1)/2);
    nz = numel(zs); no = size(offs_px, 1);
    R.I1 = zeros(npix, npix, nz, no, 'single');
    R.I2 = R.I1;
    R.ibg = zeros(npix, npix, nz, 'single');
    for iz = 1:nz
        r = flip(efield(sys.lens, sys.refl, x, x, 'focus', [0, 0, zs(iz)]), 1);
        b = real(dot(r, r, 3));
        R.ibg(:, :, iz) = b;
        for io = 1:no
            % the lens (roty 180) inverts x, so moving the particle by +ox means sampling at x + ox
            s = flip(efield(sys.lens, far, x + offs_px(io, 1) * px, x - offs_px(io, 2) * px, ...
                'focus', [0, 0, zs(iz)]), 1);
            R.I1(:, :, iz, io) = 200 * real(dot(r, s, 3)) ./ b;
            R.I2(:, :, iz, io) = 100 * real(dot(s, s, 3)) ./ b;
        end
    end
    R.d = d; R.n = n_sph; R.nverts = nverts; R.x = x; R.z = zs; R.offs_px = offs_px;
    R.nelem = numel(tau); R.time_s = toc(t0);
end
