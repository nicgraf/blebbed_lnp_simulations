function setup_template_paths(root, nanobem_dir)
% SETUP_TEMPLATE_PATHS  Put the repo folders and nanobem on the MATLAB path.
%   nanobem_dir defaults to $NANOBEM_DIR, then ~/Documents/MATLAB/nanobem24_patched.

    if nargin < 2 || isempty(nanobem_dir)
        nanobem_dir = getenv('NANOBEM_DIR');
        if isempty(nanobem_dir)
            nanobem_dir = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'nanobem24_patched');
        end
    end
    if isempty(which('BoundaryEdge'))
        if ~exist(nanobem_dir, 'dir')
            error('setup_template_paths:nanobem', 'nanobem not found at %s (set NANOBEM_DIR).', nanobem_dir);
        end
        addpath(genpath(nanobem_dir));
    end
    for d = {'mesh creation', 'bem solving', 'visualization', 'template_library'}
        addpath(fullfile(root, d{1}));
    end
end
