function b = bleb_body_step(b, dt, adhesion, friction)
% BLEB_BODY_STEP  One PBD substep for a body from bleb_body_init. External forces (gravity,
% drag) are applied by the caller to b.v before calling this.
    xPrev = b.x;
    x = b.x + b.v * dt;
    nN = b.nN;  E = b.E;

    % membrane springs (Jacobi, averaged per node)
    d = x(E(:, 1), :) - x(E(:, 2), :);
    len = max(vecnorm(d, 2, 2), 1e-9);
    corr = b.kEdge * 0.5 * ((len - b.L0) ./ len) .* d;
    dx = zeros(nN, 3);
    for c = 1:3
        dx(:, c) = accumarray(E(:, 1), -corr(:, c), [nN 1]) + accumarray(E(:, 2), corr(:, c), [nN 1]);
    end
    x = x + 1.5 * dx ./ max(b.edgeCount, 1);

    % volume (pressure) constraints
    x = volumeStep(x, b.fBleb, b.Vbleb0, b.kVol);
    x = volumeStep(x, b.fCore, b.Vcore0, b.kVol);

    % shape memory: whole particle (weak, gives jelly wobble) then core (near rigid)
    x = shapeMatch(x, b.X0, 1:nN, b.kMemory);
    x = shapeMatch(x, b.X0, b.coreIdx, b.kCore);

    % glass: no penetration, friction, adhesion
    near = x(:, 3) < b.adhRange;
    x(near, 3) = x(near, 3) - adhesion * x(near, 3);
    x(x(:, 3) < 0, 3) = 0;
    x(near, 1:2) = xPrev(near, 1:2) + (1 - friction) * (x(near, 1:2) - xPrev(near, 1:2));

    b.v = (x - xPrev) / dt;
    b.x = x;
end

function x = volumeStep(x, F, V0, k)
    n = size(x, 1);
    a = x(F(:, 1), :); b = x(F(:, 2), :); c = x(F(:, 3), :);
    V = sum(dot(a, cross(b, c, 2), 2)) / 6;
    G = zeros(n, 3);
    ga = cross(b, c, 2) / 6; gb = cross(c, a, 2) / 6; gc = cross(a, b, 2) / 6;
    for j = 1:3
        G(:, j) = accumarray(F(:, 1), ga(:, j), [n 1]) + accumarray(F(:, 2), gb(:, j), [n 1]) ...
            + accumarray(F(:, 3), gc(:, j), [n 1]);
    end
    lam = -(V - V0) / max(sum(G(:).^2), eps);
    x = x + k * lam * G;
end

function x = shapeMatch(x, X0, idx, k)
    q = X0(idx, :) - mean(X0(idx, :), 1);
    c = mean(x(idx, :), 1);
    pp = x(idx, :) - c;
    [U, ~, W] = svd(pp' * q);
    R = U * diag([1 1 det(U * W')]) * W';
    goal = q * R' + c;
    x(idx, :) = x(idx, :) + k * (goal - x(idx, :));
end
