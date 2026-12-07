function test_neck_fix(root)
% TEST_NECK_FIX  Check the bleb boundary method against an independent estimate.
% For small particles a fused core+bleb scatters almost exactly like two separate spheres
% (core: lipid, bleb: aqueous) whose fields add. The 'split' method should land within a
% few percent of that (slightly below: the fused shape has a little less volume); the old
% 'native' method is off by 5-150x on these particles. Prints PASS/FAIL per particle.
%
%   test_neck_fix(root)      % root = repo folder; takes a few minutes, little memory

    if nargin < 1 || isempty(root), root = fileparts(fileparts(mfilename('fullpath'))); end
    setup_template_paths(root);
    sys = build_imaging_system(make_imaging_specs());
    zs = -1000:100:1000;
    x = sys.pixel_size_nm * (-7:7);
    names = ["blebgrid_01_01", "blebgrid_01_03", "blebgrid_09_09"];
    allpass = true;
    for nm = names
        M = load(fullfile(root, 'lnp_meshes', 'testing_grid', nm + "_mesh.mat"), 'mesh'); m = M.mesh;
        cc = sfit(m.node(unique(m.f_lipid_out(:)), :));
        cb = sfit(m.node(unique(m.f_aqueous_out(:)), :));
        sh = [cc(1), cc(2), 0];                       % center the core laterally
        m.node = m.node - sh; cc = cc - sh; cb = cb - sh;
        tau = rebuild_bleb_tau(m, sys.mat_set, sys.idx_water, sys.idx_lipid, sys.idx_aqueous, 'split');
        Cs = render({solve_far(tau, sys)}, sys, zs, x);
        Ct = render({sphere_far(m.params.d_core, cc, sys.n_lipid, sys), ...
                     sphere_far(m.params.d_bleb, cb, sys.n_aqueous, sys)}, sys, zs, x);
        ps = max(abs(Cs(:))); pt = max(abs(Ct(:)));
        ok = ps > 0.8 * pt && ps < 1.05 * pt;
        allpass = allpass && ok;
        fprintf('%s (core %.1f, bleb %.1f nm): split %.3g%%, two spheres %.3g%%, ratio %.2f  %s\n', ...
            nm, m.params.d_core, m.params.d_bleb, ps, pt, ps / pt, ternary(ok, 'PASS', 'FAIL'));
    end
    if allpass, fprintf('neck fix: PASS\n'); else, fprintf('neck fix: FAIL\n'); end
end

function far = sphere_far(d, c, n, sys)
    p = trisphere(484, d);
    p.verts = p.verts + c;
    tau = BoundaryEdge([sys.mat_glass, sys.mat_water, Material(n^2, 1)], particle(p.verts, p.faces), [3, 2]);
    far = solve_far(tau, sys);
end

function far = solve_far(tau, sys)
    q = sys.einc(tau, 'layer', sys.layer);
    sol = stratified.bemsolver(tau, sys.layer, 'order', sys.bem_order) \ q;
    sol.layer = sys.layer;
    far = farfields(sol, sys.lens.dir);
end

function C = render(fars, sys, zs, x)
    C = zeros(numel(x), numel(x), numel(zs));
    for iz = 1:numel(zs)
        f = [0, 0, zs(iz)];
        r = flip(efield(sys.lens, sys.refl, x, x, 'focus', [0 0 zs(iz)]), 1);
        s = 0;
        for k = 1:numel(fars), s = s + flip(efield(sys.lens, fars{k}, x, x, 'focus', f), 1); end
        t = s + r;
        C(:, :, iz) = (real(dot(t, t, 3)) - real(dot(r, r, 3))) ./ real(dot(r, r, 3)) * 100;
    end
end

function c = sfit(P)
    A = [2 * P, ones(size(P, 1), 1)];
    s = A \ sum(P.^2, 2);
    c = s(1:3)';
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
