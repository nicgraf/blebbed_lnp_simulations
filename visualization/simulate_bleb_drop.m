function outFile = simulate_bleb_drop(meshFile, outFile, varargin)
% SIMULATE_BLEB_DROP  Cartoon soft-body animation of a blebbed LNP mesh falling onto a glass
% slide, landing, and squashing/spreading on the surface. Made for fun (holiday video), NOT a
% physical model: units are nm for geometry but time, gravity and stiffness are tuned to look
% good, not taken from real LNP mechanics.
%
%   simulate_bleb_drop('lnp_meshes/testing_grid/blebgrid_12_12_mesh.mat', 'bleb_drop.mp4')
%   simulate_bleb_drop(meshFile, 'out.mp4', 'Adhesion', 0.3, 'BlebSoftness', 0.9)
%
% Physics: position-based dynamics (PBD) on the surface mesh nodes.
%   - lipid core (f_lipid_out + f_interface) is held near-rigid by shape matching
%   - aqueous bleb (f_aqueous_out + flipped f_interface) is a soft membrane: edge springs +
%     a volume (pressure) constraint + a weak shape memory, so it wobbles and squashes
%   - glass at z = 0 with friction, plus a short-range adhesion that pulls touching nodes
%     flat onto the slide (this is what makes it spread out after landing)
%
% Name-value options:
%   'DropHeight'    : start height of the lowest point, in particle diameters (default 1.0)
%   'StartRotation' : initial [rx ry rz] rotation in degrees (default [30 -20 0])
%   'Spin'          : initial angular velocity [wx wy wz] in rad/s (default [0.8 -0.5 0.3])
%   'Duration'      : seconds of video (default 6)
%   'FrameRate'     : default 30
%   'Adhesion'      : 0..1 pull of touching nodes onto the glass per substep (default 0.25)
%   'BlebSoftness'  : 0..1, higher = squishier bleb (default 0.8)
%   'Friction'      : 0..1 (default 0.6)
%   'Camera'        : 'track' (default) follows the particle down and dollies in;
%                     'static' is a locked-off shot framed on the glass -- pair it with a
%                     larger 'DropHeight' (e.g. 2.5) so the particle falls in from above frame
%   'Orbit'         : degrees the camera orbits over the video (default 60)
%   'View'          : starting [az el] (default [30 14])
%   'Resolution'    : [w h] pixels (default [1280 720])
%   'Caption'       : on-screen text ('' to hide)
%   'Smooth'        : Loop-subdivision levels applied to the outer surface for rendering only
%                     (physics still runs on the original mesh). 0 = raw mesh, default 2

    p = inputParser;
    addParameter(p, 'DropHeight', 1.0);
    addParameter(p, 'StartRotation', [30 -20 0]);
    addParameter(p, 'Spin', [0.8 -0.5 0.3]);
    addParameter(p, 'Duration', 6);
    addParameter(p, 'FrameRate', 30);
    addParameter(p, 'Adhesion', 0.25);
    addParameter(p, 'BlebSoftness', 0.8);
    addParameter(p, 'Friction', 0.6);
    addParameter(p, 'Camera', 'track');
    addParameter(p, 'Orbit', 60);
    addParameter(p, 'View', [30 14]);
    addParameter(p, 'Resolution', [1280 720]);
    addParameter(p, 'Caption', []);
    addParameter(p, 'Smooth', 2);
    parse(p, varargin{:});
    o = p.Results;

    % ---------------- body ----------------
    R0 = rotz(o.StartRotation(3)) * roty(o.StartRotation(2)) * rotx(o.StartRotation(1));
    b = bleb_body_init(meshFile, R0, o.BlebSoftness, o.Smooth);
    D = b.D;
    H = o.DropHeight * D;
    b.x(:, 3) = b.x(:, 3) - min(b.x(:, 3)) + H;
    b.v = cross(repmat(o.Spin, b.nN, 1), b.x - mean(b.x, 1), 2);

    % ---------------- time stepping ----------------
    fps = o.FrameRate;
    nFrames = round(o.Duration * fps);
    nSub = 20;
    dt = 1 / fps / nSub;
    tFall = 1.3;                          % seconds to hit the glass
    g = 2 * H / tFall^2;
    damp = 0.4;                           % 1/s

    % ---------------- figure ----------------
    [fig, ax] = bleb_scene('figure', o.Resolution);
    cleanupObj = onCleanup(@() close(fig));
    span = 4 * D;
    axis(ax, [-span span -span span -0.15*D H + 1.1*D]);
    bleb_scene('glass', ax, span, 0.12 * D);
    h = bleb_scene('body', ax, b);
    bleb_scene('lights', ax);
    camTarget = [0 0 mean(b.x(:, 3))];

    cap = o.Caption;
    if isempty(cap) && ~ischar(cap)
        cap = sprintf('blebbed LNP: %.0f nm lipid core + %.0f nm aqueous bleb', ...
            b.params.d_core, b.params.d_bleb);
    end
    bleb_scene('caption', fig, cap, o.Resolution);

    vw = VideoWriter(outFile, 'MPEG-4');
    vw.FrameRate = fps;
    vw.Quality = 95;
    open(vw);

    for fr = 1:nFrames
        for s = 1:nSub
            b.v(:, 3) = b.v(:, 3) - g * dt;
            b.v = b.v * (1 - damp * dt);
            b = bleb_body_step(b, dt, o.Adhesion, o.Friction);
        end

        bleb_scene('update', h, b);
        if strcmpi(o.Camera, 'static')
            % locked-off shot framed on the landing spot
            camTarget = [0 0 0.55 * D];
            az = o.View(1);  el = o.View(2);  dist = 3.6 * D;
        else
            % follows the particle down, then slowly dollies in while orbiting
            tt = (fr - 1) / max(nFrames - 1, 1);
            aim = [mean(b.x(:, 1:2), 1), max(mean(b.x(:, 3)), 0.45 * D)];
            camTarget = camTarget + 0.15 * (aim - camTarget);
            az = o.View(1) + o.Orbit * tt;
            el = o.View(2) + 8 * tt;
            dist = D * (4.2 - 1.4 * tt^2);
        end
        bleb_scene('camera', ax, camTarget, az, el, dist);
        drawnow;
        writeVideo(vw, getframe(fig));
    end
    close(vw);
    fprintf('wrote %s (%d frames)\n', outFile, nFrames);
end

function R = rotx(a), R = [1 0 0; 0 cosd(a) -sind(a); 0 sind(a) cosd(a)]; end
function R = roty(a), R = [cosd(a) 0 sind(a); 0 1 0; -sind(a) 0 cosd(a)]; end
function R = rotz(a), R = [cosd(a) -sind(a) 0; sind(a) cosd(a) 0; 0 0 1]; end
