function tau = rebuild_bleb_tau(mesh, mat_set, idx_water, idx_lipid, idx_aqueous, method, split_gap)
% REBUILD_BLEB_TAU  Turn a lean mesh struct (from build_fused_bleb_mesh) back into the
% boundary `tau` that the BEM solver / stratified.solution need.
%
% method:
%   'split' (default)  : core and bleb as TWO closed bodies (core = lipid_out + interface,
%                        bleb = aqueous_out + interface), the bleb moved split_gap nm
%                        (default 2) along the core->bleb axis so a thin water layer
%                        separates them. No edge is shared by three surfaces, so this is
%                        the method that gives correct solutions (see below).
%   'native'           : ONE call BoundaryEdge(mat, p1, inout1, p2, inout2, p3, inout3).
%                        WRONG for these particles: along the neck three surfaces share
%                        each edge, and nanobem gives such an edge one basis function
%                        that splits the current equally (ShapeEdge init). The result is
%                        spurious charge at the neck and contrast off by 1.5-150x
%                        (e.g. core 10 / bleb 20.5 nm: 59.5% vs 0.375% split vs 0.391%
%                        for two separate spheres). Kept only to read old solutions.
%   'merge'            : same junction problem as 'native' (identical results).
%   'concat'           : plain concatenation. NOT valid for solving; debugging only.
% The split result changes by < 1% between gaps of 1 and 4 nm.
%
% Solving and loading MUST use the same method (it fixes the element/edge order that the
% saved e and h refer to). tau is returned as a ROW array, which is what nanobem's
% own code (e.g. BoundaryElement/touching) expects.

    if nargin < 6 || isempty(method), method = 'split'; end
    if nargin < 7 || isempty(split_gap), split_gap = 2; end

    if strcmp(method, 'split')
        tau = split_bodies(mesh, mat_set, idx_water, idx_lipid, idx_aqueous, split_gap);
        return
    end

    node = mesh.node;
    p_lipid_out   = particle(node, double(mesh.f_lipid_out));
    p_aqueous_out = particle(node, double(mesh.f_aqueous_out));
    p_interface   = particle(node, double(mesh.f_interface));

    io_lipid_out   = [idx_lipid,   idx_water];     % lipid   | water
    io_aqueous_out = [idx_aqueous, idx_water];     % aqueous | water
    io_interface   = [idx_lipid,   idx_aqueous];   % lipid   | aqueous

    switch method
        case 'native'
            tau = BoundaryEdge(mat_set, p_lipid_out, io_lipid_out, ...
                                        p_aqueous_out, io_aqueous_out, ...
                                        p_interface, io_interface);
        case {'merge', 'concat'}
            t1 = BoundaryEdge(mat_set, p_lipid_out,   io_lipid_out);
            t2 = BoundaryEdge(mat_set, p_aqueous_out, io_aqueous_out);
            t3 = BoundaryEdge(mat_set, p_interface,   io_interface);
            tau_all = [t1(:).', t2(:).', t3(:).'];
            if strcmp(method, 'concat')
                tau = tau_all;
            else
                tau = BoundaryEdge(ShapeEdge(tau_all));
                [~, i1] = ismember(vertcat(tau_all.pos), vertcat(tau.pos), 'rows');
                tau = tau(i1);
            end
        otherwise
            error('rebuild_bleb_tau:method', 'Unknown method ''%s''.', method);
    end
    tau = tau(:).';
end

function tau = split_bodies(mesh, mat_set, idx_water, idx_lipid, idx_aqueous, gap)
% Core and bleb as separate closed surfaces, bleb shifted by `gap` along the axis.
    node = mesh.node;
    Fi = double(mesh.f_interface);
    % core -> bleb axis from the interface (its normals point from lipid into aqueous)
    a = node(Fi(:, 1), :); b = node(Fi(:, 2), :); c = node(Fi(:, 3), :);
    u = sum(cross(b - a, c - a, 2), 1);
    u = u / norm(u);
    bnode = node + gap * u;
    % never bring the bleb closer to the glass than the original mesh
    ib = unique([double(mesh.f_aqueous_out(:)); Fi(:)]);
    dz = min(node(:, 3)) - min(bnode(ib, 3));
    if dz > 0, bnode(:, 3) = bnode(:, 3) + dz; end
    p_core = particle(node,  double([mesh.f_lipid_out; Fi]));            % normals out of the core
    p_bleb = particle(bnode, double([mesh.f_aqueous_out; fliplr(Fi)]));  % flipped: out of the bleb
    tau = BoundaryEdge(mat_set, p_core, [idx_lipid, idx_water], p_bleb, [idx_aqueous, idx_water]);
    tau = tau(:).';
end
