%CHECK_SIMPLE_BEAM  Solve the real Simple_Beam model and check it.
%
%  HOW TO USE (MATLAB current folder = repo root):
%    1. >> run_preprocessing      (builds and saves model_simple_beam.mat)
%    2. >> check_simple_beam      (this file: loads the model, solves, checks)
%
%  Checks:
%    A. tet10 mid-side nodes sit at edge midpoints on MATLAB's mesh
%    B. load is centered on the top face (centroid x = L/2, z = b/2)
%    C. reactions balance the applied load (force and wall moment)
%    D. max deflection vs. beam theory (Euler-Bernoulli and Timoshenko)
%  Saves the solution to results_simple_beam.mat for post-processing.

clear; clc;
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'src')));

modelFile = fullfile(root, 'model_simple_beam.mat');
if ~exist(modelFile, 'file')
    error('model_simple_beam.mat not found. Run run_preprocessing first.');
end
load(modelFile, 'model');

X  = model.nodes;
nP = 0; nF = 0;
fprintf('--- check_simple_beam: %d nodes, %d %s elements, %d DOFs ---\n\n', ...
    size(X,1), size(model.elems,1), model.elemType, 3*size(X,1));

% geometry from the mesh bounding box (x = length, y = height, z = width)
L = max(X(:,1)) - min(X(:,1));
h = max(X(:,2)) - min(X(:,2));
b = max(X(:,3)) - min(X(:,3));
p = model.load.pressure;

% ---------- A. mid-side node order ----------
pairs = [1 2; 2 3; 3 1; 1 4; 2 4; 3 4];
err = 0;
for k = 1:6
    mid = (X(model.elems(:,pairs(k,1)),:) + X(model.elems(:,pairs(k,2)),:)) / 2;
    err = max(err, max(max(abs(X(model.elems(:,4+k),:) - mid))));
end
ok = err < 1e-6 * L;
[nP, nF] = tally(ok, nP, nF);
show(ok, 'A. mid-side nodes at edge midpoints', sprintf('max error = %.2e mm', err));

% ---------- B. load centroid ----------
fy = model.f(2:3:end);
cx = sum(fy .* X(:,1)) / sum(fy);
cz = sum(fy .* X(:,3)) / sum(fy);
ok = abs(cx - (min(X(:,1)) + L/2)) < 0.01*L && abs(cz - (min(X(:,3)) + b/2)) < 0.01*b;
[nP, nF] = tally(ok, nP, nF);
show(ok, 'B. load centered on top face', ...
    sprintf('centroid x = %.1f (expect %.1f), z = %.2f (expect %.2f)', ...
    cx, min(X(:,1)) + L/2, cz, min(X(:,3)) + b/2));

% ---------- solve ----------
fprintf('\nSolving...\n');
tic; results = solveTet10(model); tSolve = toc;
fprintf('Solve time: %.1f s\n\n', tSolve);
u = results.u;
if isfield(results, 'R'), R = results.R; else, R = results.K * u - model.f; end

% ---------- C. equilibrium ----------
fixed = model.bc.fixedNodes;
Rx = R(3*fixed - 2); Ry = R(3*fixed - 1); Rz = R(3*fixed);
F  = p * b * L;                         % total applied load, N
ok = abs(sum(Ry) - F) < 1e-6 * F && abs(sum(Rx)) < 1e-6 * F && abs(sum(Rz)) < 1e-6 * F;
[nP, nF] = tally(ok, nP, nF);
show(ok, 'C1. wall reactions balance the load', ...
    sprintf('sum R = [%.3e  %.3e  %.3e] N, expect [0  %.3e  0]', sum(Rx), sum(Ry), sum(Rz), F));

w     = p * b;                          % line load, N/mm
Mexp  = w * L^2 / 2;                    % wall moment, N*mm
yc    = mean(X(fixed, 2));
Mwall = abs(sum((X(fixed,2) - yc) .* Rx));   % tension-compression couple at the wall
ok = abs(Mwall - Mexp) < 1e-3 * Mexp;
[nP, nF] = tally(ok, nP, nF);
show(ok, 'C2. wall moment = w L^2 / 2', ...
    sprintf('FE %.4e N*mm, expect %.4e N*mm (ratio %.4f)', Mwall, Mexp, Mwall/Mexp));

% ---------- D. deflection vs beam theory ----------
E = model.mat.E; nu = model.mat.nu; G = E / (2*(1 + nu));
I = b * h^3 / 12; A = b * h; kappa = 5/6;
dEB = w * L^4 / (8 * E * I);
dT  = dEB + w * L^2 / (2 * kappa * G * A);
[uyMin, iMin] = min(u(2:3:end));
ratio = abs(uyMin) / dT;
ok = ratio > 0.90 && ratio < 1.01;
[nP, nF] = tally(ok, nP, nF);
show(ok, 'D. max deflection vs beam theory', sprintf( ...
    'FE %.1f mm at x = %.0f | E-B %.1f | Timoshenko %.1f | FE/Timo = %.3f', ...
    abs(uyMin), X(iMin,1), dEB, dT, ratio));
fprintf('     (FE should be slightly BELOW Timoshenko and rise toward it as Hmax shrinks)\n');

fprintf('\n%d passed, %d failed\n', nP, nF);

results = rmfield(results, 'K');        % K is huge; don't save it
save(fullfile(root, 'results_simple_beam.mat'), 'results', 'model', 'tSolve');
fprintf('Saved results_simple_beam.mat\n');

% ---------- helpers ----------
function [nP, nF] = tally(ok, nP, nF)
if ok, nP = nP + 1; else, nF = nF + 1; end
end

function show(ok, name, msg)
if ok, tag = ' ok '; else, tag = 'FAIL'; end
fprintf('[%s] %s\n       %s\n', tag, name, msg);
end
