% Checks for the dense sphere family before generating it.
root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
sys = build_imaging_system(make_imaging_specs());
zs = -2000:20:2000;
lib = matfile('../lib/template_library.mat');
idx = lib.index;
rel = @(a, b) norm(a(:) - b(:)) / norm(b(:));
maxNumCompThreads(8);

% 1) pipeline: reproduce one library sphere (n_full, 144 verts) and compare
k = find(idx.dataset == "spherical_solutions" & abs(idx.d_sphere - 120) < 3, 1);
dlib = idx.d_sphere(k);
R = sphere_render(dlib, sys.n_full, 144, sys, zs, [0 0], 15);
C = lib.contrast(:, :, :, k);
fprintf('1) library sphere d=%.1f: rel diff %.2e   (render %.1f s, %d elements)\n', dlib, rel(R.I1 + R.I2, C), R.time_s, R.nelem);

% 2) evaluation-point shift == moving the mesh
o = [0.75 0];
Ra = sphere_render(150, 1.495, 256, sys, zs(1:10:end), o, 15);
Rb = sphere_render(150, 1.495, 256, sys, zs(1:10:end), [0 0], 15, o * sys.pixel_size_nm);
fprintf('2) shift by evaluation vs moved mesh: rel %.2e\n', rel(Ra.I1 + Ra.I2, Rb.I1 + Rb.I2));
% which image dimension did +x move along? (centroid of |C| summed over z)
A = sum(abs(Ra.I1 + Ra.I2), 3); [g1, g2] = ndgrid(1:15, 1:15);
fprintf('   +x offset moves centroid: dim1 %+.2f px, dim2 %+.2f px\n', sum(A(:).*g1(:))/sum(A(:)) - 8, sum(A(:).*g2(:))/sum(A(:)) - 8);

% 3) mesh convergence at the large end
for d = [100 250]
    Rs = cell(1, 3); nv = [144 256 484];
    for j = 1:3
        Rs{j} = sphere_render(d, 1.495, nv(j), sys, zs(1:5:end), [0 0], 15);
    end
    fprintf('3) d=%d: 144 vs 484 rel %.2e, 256 vs 484 rel %.2e  (times %.1f / %.1f / %.1f s)\n', d, ...
        rel(Rs{1}.I1 + Rs{1}.I2, Rs{3}.I1 + Rs{3}.I2), rel(Rs{2}.I1 + Rs{2}.I2, Rs{3}.I1 + Rs{3}.I2), ...
        Rs{1}.time_s, Rs{2}.time_s, Rs{3}.time_s);
end

% 4) does changing n act as a field scale (a*I1 + a^2*I2)?
for d = [60 150 250]
    Rr = sphere_render(d, 1.495, 256, sys, zs(1:5:end), [0 0], 15);
    for nn = [1.40 1.45 1.55 1.60]
        Rn = sphere_render(d, nn, 256, sys, zs(1:5:end), [0 0], 15);
        Cn = Rn.I1 + Rn.I2;
        f = @(a) sum((Cn(:) - a * Rr.I1(:) - a^2 * Rr.I2(:)).^2);
        a = fminbnd(f, 0, 5);
        fprintf('4) d=%d n=%.2f: best scale a=%.3f, rel residual %.2e\n', d, nn, a, sqrt(f(a)) / norm(Cn(:)));
    end
end

% 5) timing of a full family member: 19x19 grid, 7 offsets, 201 z
offs = [0 0; .25 0; .5 0; .75 0; 0 .25; 0 .5; 0 .75];
Rf = sphere_render(200, 1.495, 256, sys, zs, offs, 19);
fprintf('5) family member d=200: %.1f s\n', Rf.time_s);
