%RUN_MODIFIED_BEAM  Pre-process, check, and solve the Modified_Beam (tapered spar, 4 holes).
%
%  HOW TO USE (MATLAB current folder = repo root):
%    >> run_modified_beam
%
%  Differences from the simple beam (see Docs/decisions.md):
%    - The top surface is tapered/curved (y = 1000 at the wall down to ~175 at
%      the tip), so there is no flat face at y = 1000. The load is applied with
%      loadSelect = 'surface': the connected top surface facing +y (normals
%      within 60 deg of +y). The 4 hole surfaces are not connected to it.
%    - Pressure acts normal to the sloped surface, so the load has a small
%      x-component (it pushes the beam toward the wall) as well as -y.
%    - No closed-form beam answer: the checks are equilibrium checks.
%  Saves model_modified_beam.mat and results_modified_beam.mat (do not commit).

clear; clc; close all;
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'src')));

stlFile = fullfile(root, 'Geometry', 'Modified_Beam.STL');
mat  = struct('E', 200e3, 'nu', 0.3);       % same as the simple beam
opts = struct( ...
    'Hmax',       100, ...                   % mm; holes are 450 mm dia, ~14 elements around each
    'order',      'quadratic', ...           % tet10
    'units',      'N-mm-MPa', ...
    'pressure',   68, ...                    % MPa on the top surface
    'fixedAxis',  1, 'fixedSide', 'min', ... % wall at x = 0
    'loadAxis',   2, 'loadSide',  'max', ... % top surface (+y side)
    'loadSelect', 'surface', ...             % curved/tapered top, not a flat plane
    'loadMinCos', 0.5);                      % faces within 60 deg of +y

% ---------- pre-process ----------
model = preprocess(stlFile, mat, opts);
okModel = checkModel(model);
plotModel(model);
save(fullfile(root, 'model_modified_beam.mat'), 'model');
if ~okModel, error('checkModel failed: fix the model before solving.'); end

X  = model.nodes;
Ld = X(model.load.nodes, :);
fprintf('\nLoaded surface: x from %.0f to %.0f mm, lowest loaded node y = %.0f mm\n', ...
    min(Ld(:,1)), max(Ld(:,1)), min(Ld(:,2)));
fprintf('Projected loaded area %.4e mm^2  (b * loaded length = %.4e)\n', ...
    model.load.projArea, (max(X(:,3)) - min(X(:,3))) * (max(Ld(:,1)) - min(Ld(:,1))));

% ---------- mid-side node check ----------
pairs = [1 2; 2 3; 3 1; 1 4; 2 4; 3 4]; err = 0;
for k = 1:6
    mid = (X(model.elems(:,pairs(k,1)),:) + X(model.elems(:,pairs(k,2)),:)) / 2;
    err = max(err, max(max(abs(X(model.elems(:,4+k),:) - mid))));
end
fprintf('Max mid-side node error: %.2e mm (should be ~0)\n', err);

% ---------- solve ----------
fprintf('\nSolving %d DOFs...\n', 3*size(X,1));
tic; results = solveTet10(model); tSolve = toc;
fprintf('Solve time: %.1f s\n', tSolve);
u = results.u;
if isfield(results, 'R'), R = results.R; else, R = results.K * u - model.f; end

% ---------- equilibrium ----------
fx = model.f(1:3:end); fy = model.f(2:3:end); fz = model.f(3:3:end);
Fapp = [sum(fx) sum(fy) sum(fz)];
fixed = model.bc.fixedNodes;
Rsum = [sum(R(3*fixed-2)) sum(R(3*fixed-1)) sum(R(3*fixed))];
fprintf('\nApplied load  [%.4e %.4e %.4e] N\n', Fapp);
fprintf('Wall reaction [%.4e %.4e %.4e] N\n', Rsum);
fprintf('Force balance error: %.2e (should be ~0)\n', norm(Rsum + Fapp) / norm(Fapp));

% moment about the z-axis through (0, yc): applied loads vs wall reactions
yc   = mean(X(fixed, 2));
Mapp = sum(X(:,1) .* fy - (X(:,2) - yc) .* fx);
Rx = R(3*fixed-2); Ry = R(3*fixed-1);
Mrea = sum(X(fixed,1) .* Ry - (X(fixed,2) - yc) .* Rx);
fprintf('Moment about wall: applied %.4e, reaction %.4e N*mm, balance error %.2e (should be ~0)\n', ...
    Mapp, Mrea, abs(Mapp + Mrea) / abs(Mapp));

% ---------- deflection ----------
[uyMin, iMin] = min(u(2:3:end));
fprintf('\nMax deflection: %.1f mm at x = %.0f, y = %.0f\n', abs(uyMin), X(iMin,1), X(iMin,2));

results = rmfield(results, 'K');
save(fullfile(root, 'results_modified_beam.mat'), 'results', 'model', 'tSolve');
fprintf('Saved model_modified_beam.mat and results_modified_beam.mat\n');
