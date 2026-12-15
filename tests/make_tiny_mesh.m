%MAKE_TINY_MESH  Build tests/tiny_mesh.mat: a 1x1x1 cube of 6 tets in the exact
%  model format, so the solver and post-processing can be developed before the
%  real mesher is finished.
%
%  Fixed face: x = 0.  Loaded face: y = 1, pressure p = 1 (pushes in -y).
%  Units: N-mm-MPa, E = 200e3 MPa, nu = 0.3 (placeholder steel).

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src', 'preprocessing'));
addpath(here);

[nodes, elems] = meshBox(1, 1, 1, 1, 1, 1, 'linear');
mat  = struct('E', 200e3, 'nu', 0.3);
opts = struct('units', 'N-mm-MPa', 'pressure', 1, ...
              'fixedAxis', 1, 'fixedSide', 'min', 'loadAxis', 2, 'loadSide', 'max');
model = buildModel(nodes, elems, mat, opts);
checkModel(model);
save(fullfile(here, 'tiny_mesh.mat'), 'model');
fprintf('Saved %s\n', fullfile(here, 'tiny_mesh.mat'));
