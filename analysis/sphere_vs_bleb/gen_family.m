function gen_family(task, ntask)
% Dense sphere family for the sphere-vs-bleb comparison. Each sphere -> family/s_<d>_<n>.mat
root = '/Users/ngraf/Documents/GitHub/blebbed_lnp_simulations';
addpath(fullfile(root, 'template_library')); setup_template_paths(root);
sys = build_imaging_system(make_imaging_specs());
maxNumCompThreads(2);
zs = -2000:40:2000;
offs = [0 0; .25 0; .5 0; .75 0; 0 .25; 0 .5; 0 .75];
list = zeros(0, 2);
for d = 10:6:94,   for n = [1.40 1.48 1.56], list(end+1, :) = [d n]; end, end %#ok<AGROW>
for d = 100:6:256, for n = 1.38:0.03:1.59,       list(end+1, :) = [d n]; end, end %#ok<AGROW>
% largest first so the slow ones don't end up last on one worker
[~, o] = sort(list(:, 1), 'descend'); list = list(o, :);
out = fullfile(root, 'lnp_meshes', 'sphere_family'); if ~exist(out, 'dir'), mkdir(out); end
for k = task:ntask:size(list, 1)
    fn = fullfile(out, sprintf('s_%03d_%.2f.mat', list(k, 1), list(k, 2)));
    if exist(fn, 'file'), continue; end
    R = sphere_render(list(k, 1), list(k, 2), 484, sys, zs, offs, 19);
    save([fn '.part.mat'], 'R'); movefile([fn '.part.mat'], fn);
    fprintf('%d/%d d=%d n=%.2f %.1fs\n', k, size(list, 1), list(k, 1), list(k, 2), R.time_s);
end
end
