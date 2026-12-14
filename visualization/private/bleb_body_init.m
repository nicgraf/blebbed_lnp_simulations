function b = bleb_body_init(meshFile, R0, softness, smoothLevels)
% BLEB_BODY_INIT  Soft-body state for one blebbed LNP mesh (used by simulate_bleb_drop and
% simulate_bleb_snow). The returned body is centred at the origin and rotated by R0; move it
% by adding to b.x. Physics runs on the original mesh nodes; b.Srend maps them to a
% Loop-subdivided outer surface for rendering (b.fCoreR / b.fBlebR).

    S = load(meshFile);
    m = S.mesh;
    X0 = double(m.node);
    fL = double(m.f_lipid_out);  fA = double(m.f_aqueous_out);  fI = double(m.f_interface);
    fCore = [fL; fI];                 % closed, outward-oriented lipid core
    fBleb = [fA; fI(:, [1 3 2])];     % closed aqueous bleb (interface flipped)
    nN = size(X0, 1);

    % render surface: outer faces (core = 1, bleb = 2), Loop-subdivided as a fixed linear map
    % Xrender = Srend * x, with the core/bleb seam kept as a crease so the neck stays defined
    fOut = [fL; fA];
    lab = [ones(size(fL, 1), 1); 2 * ones(size(fA, 1), 1)];
    Srend = speye(nN);
    for lev = 1:smoothLevels
        [Sl, fOut, lab] = loopSubdivide(fOut, lab, size(Srend, 1));
        Srend = Sl * Srend;
    end

    X0 = (X0 - mean(X0, 1)) * R0';
    D = max(max(X0) - min(X0));
    E = unique(sort([fBleb(:, [1 2]); fBleb(:, [2 3]); fBleb(:, [3 1])], 2), 'rows');

    b = struct();
    b.params = m.params;
    b.X0 = X0;
    b.x = X0;
    b.v = zeros(nN, 3);
    b.nN = nN;
    b.D = D;
    b.fCore = fCore;
    b.fBleb = fBleb;
    b.coreIdx = unique(fCore(:));
    b.E = E;
    b.L0 = vecnorm(X0(E(:, 1), :) - X0(E(:, 2), :), 2, 2);
    b.edgeCount = accumarray(E(:), 1, [nN 1]);
    b.Vcore0 = meshVolume(X0, fCore);
    b.Vbleb0 = meshVolume(X0, fBleb);
    b.Srend = Srend;
    b.fCoreR = fOut(lab == 1, :);
    b.fBlebR = fOut(lab == 2, :);
    b.kEdge = 0.6 * (1 - softness) + 0.02;        % per substep
    b.kMemory = 0.02 * (1 - softness) + 0.002;
    b.kVol = 0.4;
    b.kCore = 0.9;
    b.adhRange = 0.06 * D;
end

function [S, Fn, labn] = loopSubdivide(F, lab, n)
% One level of Loop subdivision as a sparse matrix S ((n + nEdges) x n): new = S * old.
% Edges that are boundary/non-manifold or separate two labels are treated as creases.
    m = size(F, 1);
    Eall = [F(:, [1 2]); F(:, [2 3]); F(:, [3 1])];
    opp  = [F(:, 3); F(:, 1); F(:, 2)];
    labE = [lab; lab; lab];
    [E, ~, ic] = unique(sort(Eall, 2), 'rows');
    nE = size(E, 1);
    nF = accumarray(ic, 1, [nE 1]);
    labMin = accumarray(ic, labE, [nE 1], @min);
    labMax = accumarray(ic, labE, [nE 1], @max);
    crease = nF ~= 2 | labMin ~= labMax;

    % edge (odd) vertices
    w = 3/8 * ~crease + 1/2 * crease;
    I = [(1:nE)'; (1:nE)'];  J = [E(:, 1); E(:, 2)];  Vv = [w; w];
    sm = ~crease(ic);
    I = [I; ic(sm)];  J = [J; opp(sm)];  Vv = [Vv; repmat(1/8, nnz(sm), 1)];
    Se = sparse(I, J, Vv, nE, n);

    % old (even) vertices
    deg = accumarray(E(:), 1, [n 1]);
    cdeg = accumarray(reshape(E(crease, :), [], 1), 1, [n 1]);
    beta = 3 ./ (8 * max(deg, 1));  beta(deg == 3) = 3/16;
    interior = deg > 0 & cdeg == 0;
    creaseV = cdeg == 2;
    Ei = [E; E(:, [2 1])];  ci = [crease; crease];
    keepI = interior(Ei(:, 1));
    keepC = creaseV(Ei(:, 1)) & ci;
    I = [Ei(keepI, 1); Ei(keepC, 1)];  J = [Ei(keepI, 2); Ei(keepC, 2)];
    Vv = [beta(Ei(keepI, 1)); repmat(1/8, nnz(keepC), 1)];
    selfW = ones(n, 1);
    selfW(interior) = 1 - deg(interior) .* beta(interior);
    selfW(creaseV) = 3/4;
    So = sparse([I; (1:n)'], [J; (1:n)'], [Vv; selfW], n, n);
    S = [So; Se];

    % 1 -> 4 faces
    eid = reshape(ic, m, 3) + n;   % edge vertex ids for (12, 23, 31)
    a = F(:, 1); b = F(:, 2); c = F(:, 3);
    ab = eid(:, 1); bc = eid(:, 2); ca = eid(:, 3);
    Fn = [a ab ca; ab b bc; ca bc c; ab bc ca];
    labn = [lab; lab; lab; lab];
end

function V = meshVolume(x, F)
    V = sum(dot(x(F(:, 1), :), cross(x(F(:, 2), :), x(F(:, 3), :), 2), 2)) / 6;
end
