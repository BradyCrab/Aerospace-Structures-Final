%MESH_CONVERGENCE  Mesh convergence study for the Simple_Beam model.
%
%  HOW TO USE (MATLAB current folder = repo root):
%    >> mesh_convergence
%
%  For each element size in Hmax_list it meshes the STL, solves with
%  solveTet10, and records nodes, DOFs, max deflection and solve time.
%  Outputs (in the repo root):
%    convergence_simple_beam.csv   table for the report
%    convergence_simple_beam.png   deflection vs. DOFs plot
%
%  Run time and memory grow fast as Hmax shrinks (DOFs ~ 1/Hmax^3).
%  Watch Task Manager; add 50 to the list only if 70 ran comfortably.

clear; clc; close all;
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'src')));

Hmax_list = [200 150 100 70];            % mm. Add 50 only if 70 was OK.

stlFile = fullfile(root, 'Geometry', 'Simple_Beam.STL');
mat  = struct('E', 200e3, 'nu', 0.3);    % keep identical to run_preprocessing.m
opts = struct('order', 'quadratic', 'units', 'N-mm-MPa', 'pressure', 68, ...
              'fixedAxis', 1, 'fixedSide', 'min', 'loadAxis', 2, 'loadSide', 'max');

n = numel(Hmax_list);
nNodes = zeros(n,1); nElems = zeros(n,1); nDofs = zeros(n,1);
defl = zeros(n,1); tMesh = zeros(n,1); tSolve = zeros(n,1);

for i = 1:n
    opts.Hmax = Hmax_list(i);
    fprintf('Hmax = %g mm: meshing... ', opts.Hmax);
    tic; model = preprocess(stlFile, mat, opts); tMesh(i) = toc;
    nNodes(i) = size(model.nodes, 1);
    nElems(i) = size(model.elems, 1);
    nDofs(i)  = 3 * nNodes(i);
    fprintf('%d nodes, %d DOFs. Solving... ', nNodes(i), nDofs(i));

    tic; results = solveTet10(model); tSolve(i) = toc;
    defl(i) = abs(min(results.u(2:3:end)));
    fprintf('max deflection %.2f mm (%.1f s)\n', defl(i), tSolve(i));
    clear results model                  % free memory before the next run
end

% beam theory, same numbers as check_simple_beam.m
L = 10000; h = 1000; b = 150; p = opts.pressure;
E = mat.E; nu = mat.nu; G = E / (2*(1 + nu));
w = p * b; I = b * h^3 / 12; A = b * h; kappa = 5/6;
dEB = w * L^4 / (8 * E * I);
dT  = dEB + w * L^2 / (2 * kappa * G * A);

% percent change from the previous (coarser) mesh
change = [NaN; 100 * abs(diff(defl)) ./ defl(2:end)];

% ---------- print table ----------
fprintf('\n Hmax   nodes   elems     DOFs   deflection   FE/Timo   change vs prev   solve s\n');
for i = 1:n
    fprintf('%5g %7d %7d %8d %10.2f %9.4f %12.3f %% %9.1f\n', Hmax_list(i), nNodes(i), ...
        nElems(i), nDofs(i), defl(i), defl(i)/dT, change(i), tSolve(i));
end
fprintf('Beam theory: E-B %.1f mm, Timoshenko %.1f mm\n', dEB, dT);

% ---------- save table ----------
fid = fopen(fullfile(root, 'convergence_simple_beam.csv'), 'w');
fprintf(fid, 'Hmax_mm,nodes,elements,DOFs,max_deflection_mm,FE_over_Timoshenko,change_pct,mesh_s,solve_s\n');
for i = 1:n
    fprintf(fid, '%g,%d,%d,%d,%.4f,%.5f,%.4f,%.2f,%.2f\n', Hmax_list(i), nNodes(i), nElems(i), ...
        nDofs(i), defl(i), defl(i)/dT, change(i), tMesh(i), tSolve(i));
end
fclose(fid);

% ---------- plot ----------
figure('Color', 'w');
semilogx(nDofs, defl, 'o-', 'LineWidth', 1.5); hold on;
semilogx(nDofs([1 end]), [dT dT], '--', 'LineWidth', 1.2);
semilogx(nDofs([1 end]), [dEB dEB], ':', 'LineWidth', 1.2);
for i = 1:n
    text(nDofs(i), defl(i), sprintf('  H=%g', Hmax_list(i)), 'VerticalAlignment', 'top');
end
grid on; xlabel('Degrees of freedom'); ylabel('Max deflection (mm)');
ylim([dEB - 10, dT + 10]);
legend('FE (tet10)', 'Timoshenko', 'Euler-Bernoulli', 'Location', 'east');
title('Simple beam: mesh convergence of tip deflection');
saveas(gcf, fullfile(root, 'convergence_simple_beam.png'));

fprintf('\nSaved convergence_simple_beam.csv and convergence_simple_beam.png\n');
