function varargout = bleb_scene(action, varargin)
% BLEB_SCENE  Shared drawing pieces for simulate_bleb_drop / simulate_bleb_snow.
%   [fig, ax] = bleb_scene('figure', resolution)
%   bleb_scene('glass', ax, halfWidth, thickness)
%   h = bleb_scene('body', ax, b)            -> struct with .bleb .core .shadow patch handles
%   bleb_scene('update', h, b)               -> push b.x into the patches and shadow
%   bleb_scene('lights', ax)
%   bleb_scene('caption', fig, text, resolution)
%   bleb_scene('camera', ax, target, az, el, dist)
    switch action
        case 'figure'
            res = varargin{1};
            fig = figure('Color', [0.07 0.08 0.11], 'Visible', 'off', ...
                'Position', [50 50 res], 'Renderer', 'opengl');
            ax = axes(fig, 'Position', [0 0 1 1], 'Color', 'none');
            hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
            varargout = {fig, ax};

        case 'glass'
            [ax, L, gt] = varargin{:};
            gz = -gt;
            gxv = [-L L L -L];  gyv = [-L -L L L];
            patch(ax, gxv, gyv, [0 0 0 0], [0.55 0.78 0.90], 'FaceAlpha', 0.35, ...
                'EdgeColor', [0.8 0.95 1], 'LineWidth', 1);
            patch(ax, gxv, gyv, gz*[1 1 1 1], [0.35 0.55 0.70], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
            for k = 1:4
                k2 = mod(k, 4) + 1;
                patch(ax, [gxv(k) gxv(k2) gxv(k2) gxv(k)], [gyv(k) gyv(k2) gyv(k2) gyv(k)], ...
                    [0 0 gz gz], [0.55 0.78 0.90], 'FaceAlpha', 0.3, 'EdgeColor', [0.8 0.95 1]);
            end

        case 'body'
            [ax, b] = varargin{:};
            h.shadow = patch(ax, nan, nan, nan, 'k', 'FaceAlpha', 0.4, 'EdgeColor', 'none');
            xr = b.Srend * b.x;
            h.bleb = patch(ax, 'Faces', b.fBlebR, 'Vertices', xr, 'FaceColor', [0.30 0.60 0.90], ...
                'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.35, ...
                'DiffuseStrength', 0.7, 'SpecularStrength', 0.6, 'SpecularExponent', 20);
            h.core = patch(ax, 'Faces', b.fCoreR, 'Vertices', xr, 'FaceColor', [0.95 0.70 0.20], ...
                'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.35, ...
                'DiffuseStrength', 0.7, 'SpecularStrength', 0.5, 'SpecularExponent', 15);
            varargout = {h};

        case 'update'
            [h, b] = varargin{:};
            x = b.x;  D = b.D;
            xr = b.Srend * x;
            h.bleb.Vertices = xr;
            h.core.Vertices = xr;
            k = convhull(x(:, 1), x(:, 2));
            ht = min(x(:, 3));
            sz = 1 + 0.5 * ht / D;
            cxy = mean(x(k, 1:2), 1);
            h.shadow.XData = cxy(1) + sz * (x(k, 1) - cxy(1));
            h.shadow.YData = cxy(2) + sz * (x(k, 2) - cxy(2));
            h.shadow.ZData = 0.002 * D * ones(numel(k), 1);
            h.shadow.FaceAlpha = 0.55 * exp(-1.2 * ht / D);

        case 'lights'
            ax = varargin{1};
            axis(ax, 'vis3d');
            camproj(ax, 'perspective');
            camva(ax, 30);
            light(ax, 'Position', [1 -1 2], 'Style', 'infinite');
            light(ax, 'Position', [-1 1 0.5], 'Style', 'infinite', 'Color', [0.35 0.4 0.5]);

        case 'caption'
            [fig, cap, res] = varargin{:};
            if ~isempty(cap)
                annotation(fig, 'textbox', [0.02 0.02 0.96 0.06], 'String', cap, ...
                    'Color', [0.85 0.88 0.92], 'EdgeColor', 'none', 'FontSize', 14 * res(2) / 720, ...
                    'HorizontalAlignment', 'left', 'Interpreter', 'none');
            end

        case 'camera'
            [ax, target, az, el, dist] = varargin{:};
            camtarget(ax, target);
            campos(ax, target + dist * [cosd(el)*cosd(az - 90), cosd(el)*sind(az - 90), sind(el)]);
            camup(ax, [0 0 1]);
    end
end
