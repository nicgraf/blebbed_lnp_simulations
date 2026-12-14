function outFile = simulate_bleb_snow(outFile, varargin)
% SIMULATE_BLEB_SNOW  "Snowing blebs": several blebbed LNP meshes of different core/bleb
% sizes drift down onto a glass slide, tumbling and swaying like snowflakes, then land and
% squash. Locked-off camera. Same cartoon soft-body physics as simulate_bleb_drop (shared
% helpers in visualization/private), so it is a fun video, not a physical model.
%
%   simulate_bleb_snow('bleb_snow.mp4')
%   simulate_bleb_snow('bleb_snow_4k.mp4', 'Resolution', [1920 1080], 'NumParticles', 14, 'Seed', 3)
%
% Name-value options:
%   'NumParticles' : default 10
%   'MeshDir'      : folder of blebgrid_CC_BB_mesh.mat files (default lnp_meshes/testing_grid)
%   'CoreRange'    : range of core size indices to draw from (default [4 12])
%   'BlebRange'    : range of bleb size indices to draw from (default [8 18])
%   'Seed'         : random seed -> which meshes, where they land, when they fall (default 1)
%   'Duration'     : seconds (default 12)
%   'FrameRate'    : default 30
%   'FallSpeed'    : drift speed as a multiple of the mean particle size per second (default 3)
%   'Adhesion', 'BlebSoftness', 'Friction' : as in simulate_bleb_drop
%   'View'         : fixed camera [az el] (default [30 14])
%   'Resolution'   : [w h] (default [1280 720]; doubled on a Retina Mac)
%   'Caption'      : on-screen text (default none)
%   'Smooth'       : render-only Loop subdivision levels (default 2)

    here = fileparts(mfilename('fullpath'));
    p = inputParser;
    addParameter(p, 'NumParticles', 10);
    addParameter(p, 'MeshDir', fullfile(here, '..', 'lnp_meshes', 'testing_grid'));
    addParameter(p, 'CoreRange', [4 12]);
    addParameter(p, 'BlebRange', [8 18]);
    addParameter(p, 'Seed', 1);
    addParameter(p, 'Duration', 12);
    addParameter(p, 'FrameRate', 30);
    addParameter(p, 'FallSpeed', 3);
    addParameter(p, 'Adhesion', 0.25);
    addParameter(p, 'BlebSoftness', 0.8);
    addParameter(p, 'Friction', 0.6);
    addParameter(p, 'View', [30 14]);
    addParameter(p, 'Resolution', [1280 720]);
    addParameter(p, 'Caption', '');
    addParameter(p, 'Smooth', 2);
    parse(p, varargin{:});
    o = p.Results;
    rng(o.Seed);
    N = o.NumParticles;

    % ---------------- particles: random sizes and orientations ----------------
    bodies = cell(N, 1);
    for i = 1:N
        ci = randi(o.CoreRange);
        bi = randi(o.BlebRange);
        f = fullfile(o.MeshDir, sprintf('blebgrid_%02d_%02d_mesh.mat', ci, bi));
        bodies{i} = bleb_body_init(f, randomRotation(), o.BlebSoftness, o.Smooth);
    end
    Ds = cellfun(@(b) b.D, bodies);
    Dm = mean(Ds);

    % landing field sized so N particles fit without landing on each other
    Lf = max(4.5 * Dm, 0.75 * sqrt(N) * Dm);
    vFall = o.FallSpeed * Dm;
    swayAmp = 0.35 * Dm;

    % landing spots: rejection sampling with spacing for size + squash + sway
    xy = zeros(N, 2);
    for i = 1:N
        for tries = 1:5000
            cand = (2 * rand(1, 2) - 1) * (Lf - 0.7 * Ds(i));
            gap = vecnorm(xy(1:i-1, :) - cand, 2, 2) - 0.65 * (Ds(1:i-1) + Ds(i)) - 2 * swayAmp;
            if all(gap > 0), break; end
        end
        xy(i, :) = cand;
    end

    % staggered start heights: everyone falls at vFall, so a higher start = later landing
    % landing times spread evenly (with jitter) over the video; the first one starts just
    % above the top of frame
    zTop = 1.9 * Lf;
    t0 = zTop / vFall;
    t1 = max(0.8 * o.Duration, t0 + 1);
    tLand = linspace(t0, t1, N)' + (rand(N, 1) - 0.5) * 0.6 * (t1 - t0) / max(N - 1, 1);
    tLand = max(tLand(randperm(N)), t0);
    zStart = vFall * tLand;
    swayPhase = 2 * pi * rand(N, 2);
    swayFreq = 0.8 + 0.6 * rand(N, 1);
    landed = false(N, 1);
    for i = 1:N
        b = bodies{i};
        b.x(:, 1:2) = b.x(:, 1:2) + xy(i, :);
        b.x(:, 3) = b.x(:, 3) - min(b.x(:, 3)) + zStart(i);
        spin = randn(1, 3);  spin = (0.6 + 0.8 * rand) * spin / norm(spin);
        b.v = cross(repmat(spin, b.nN, 1), b.x - mean(b.x, 1), 2);
        b.v(:, 3) = b.v(:, 3) - vFall;
        bodies{i} = b;
    end

    % ---------------- scene ----------------
    fps = o.FrameRate;
    nFrames = round(o.Duration * fps);
    nSub = 20;
    dt = 1 / fps / nSub;
    gLand = 3 * Dm;          % gravity once on the glass (presses it down while it spreads)
    damp = 0.4;
    airRate = 3;             % 1/s, how fast the falling body relaxes to its drift velocity

    [fig, ax] = bleb_scene('figure', o.Resolution);
    cleanupObj = onCleanup(@() close(fig));
    span = 1.35 * Lf;
    axis(ax, [-span span -span span -0.1*Dm max(zStart) + 2*Dm]);
    bleb_scene('glass', ax, span, 0.12 * Dm);
    h = cell(N, 1);
    for i = 1:N
        h{i} = bleb_scene('body', ax, bodies{i});
    end
    bleb_scene('lights', ax);
    bleb_scene('caption', fig, o.Caption, o.Resolution);
    bleb_scene('camera', ax, [0 0 0.55 * Lf], o.View(1), o.View(2), 3.9 * Lf);

    vw = VideoWriter(outFile, 'MPEG-4');
    vw.FrameRate = fps;
    vw.Quality = 95;
    open(vw);

    t = 0;
    for fr = 1:nFrames
        for s = 1:nSub
            t = t + dt;
            for i = 1:N
                b = bodies{i};
                if ~landed(i) && min(b.x(:, 3)) < 2 * b.adhRange
                    landed(i) = true;
                end
                if landed(i)
                    b.v(:, 3) = b.v(:, 3) - gLand * dt;
                    b.v = b.v * (1 - damp * dt);
                else
                    % snowflake drift: mean velocity relaxes to a slow fall plus a gentle swirl
                    w = swayFreq(i);
                    vTarget = [swayAmp * w * cos(w * t + swayPhase(i, 1)), ...
                               swayAmp * w * sin(w * t + swayPhase(i, 2)), -vFall];
                    b.v = b.v + min(1, airRate * dt) * (vTarget - mean(b.v, 1));
                end
                bodies{i} = bleb_body_step(b, dt, o.Adhesion, o.Friction);
            end
        end
        for i = 1:N
            bleb_scene('update', h{i}, bodies{i});
        end
        drawnow;
        writeVideo(vw, getframe(fig));
    end
    close(vw);
    fprintf('wrote %s (%d frames, %d particles)\n', outFile, nFrames, N);
end

function R = randomRotation()
    [Q, Rq] = qr(randn(3));
    R = Q * diag(sign(diag(Rq)));
    if det(R) < 0, R(:, 1) = -R(:, 1); end
end
