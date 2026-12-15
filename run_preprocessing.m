%RUN_PREPROCESSING  Build the simple-beam model and hand it to the solver.
%  Values marked TEAM DECISION must be agreed on and logged in Docs/decisions.md.

clear; clc;
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'src')));

stlFile = fullfile(root, 'Geometry', 'Simple_Beam.STL');   % or Modified_Beam.STL

mat  = struct('E', 200e3, 'nu', 0.3);   % TEAM DECISION: material (placeholder: steel, MPa)
opts = struct( ...
    'Hmax',      100, ...               % element size in mm (vary for mesh convergence)
    'quadratic',     'linear', ...          % TEAM DECISION with Zach: 'linear' (tet4) or 'quadratic' (tet10)
    'units',     'N-mm-MPa', ...        % TEAM DECISION: 'N-mm-MPa' or 'N-m-Pa' (then E in Pa, pressure 68e6)
    'pressure',  68, ...                % 68 MPa on the top face
    'fixedAxis', 1, 'fixedSide', 'min', ...   % wall at x = 0
    'loadAxis',  2, 'loadSide',  'max');      % top face y = 1000 mm

model = preprocess(stlFile, mat, opts);
checkModel(model);
plotModel(model);

save(fullfile(root, 'model_simple_beam.mat'), 'model');   % hand-off file for the solver
