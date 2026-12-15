%VERIFYPOSTPROCESSING  Formal verification & validation suite for Alvaro's role.
%  Runs:
%    1. Global Equilibrium Check
%    2. 3D Tet10 Patch Test (distorted interior nodes under uniform uniaxial stress)
%    3. Hand-Calculation Comparison (Euler-Bernoulli & Timoshenko beam theory)
%    4. Mesh-Convergence Study + Convergence Plot for the Final Report

clear; clc; close all;

% Ensure all project folders are on the MATLAB path
here = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(here, '..')));
addpath(genpath(pwd));

fprintf('=================================================================\n');
fprintf('   MEGN 453 - POST-PROCESSING & VERIFICATION SUITE (ALVARO)\n');
fprintf('=================================================================\n\n');

mat = struct('E', 200e3, 'nu', 0.3); % Steel: E = 200,000 MPa, nu = 0.3

%% ------------------------------------------------------------------------
%  CHECK 1 & 2: 3D PATCH TEST (Distorted Tet10 mesh under uniform tension)
%  ------------------------------------------------------------------------
fprintf('--- 1 & 2. PATCH TEST & EQUILIBRIUM (Uniaxial Tension) ---\n');
L_p = 100; H_p = 50; W_p = 50; % mm
[n_p, e_p] = meshBox(L_p, H_p, W_p, 2, 2, 2, 'quadratic');

% Perturb strictly interior nodes slightly so elements are non-uniform/distorted
tol = 1e-6;
isInterior = n_p(:,1) > tol & n_p(:,1) < L_p - tol & ...
             n_p(:,2) > tol & n_p(:,2) < H_p - tol & ...
             n_p(:,3) > tol & n_p(:,3) < W_p - tol;
rng(42);
n_p(isInterior, :) = n_p(isInterior, :) + 1.5 * (rand(sum(isInterior), 3) - 0.5);

% Recompute mid-side nodes so edges stay straight (valid subparametric mapping)
pairs = [1 2; 2 3; 1 3; 1 4; 2 4; 3 4];
for k = 1:6
    n_p(e_p(:, 4+k), :) = 0.5 * (n_p(e_p(:, pairs(k,1)), :) + n_p(e_p(:, pairs(k,2)), :));
end

% Apply uniform tension sigma_xx = 100 MPa on x = L_p face (pressure = -100 MPa)
% Use minimal constraints (Roller on x=0, plus 3 DOFs to prevent rigid body motion)
opts_patch = struct('units', 'N-mm-MPa', 'pressure', -100, ...
                    'fixedAxis', 1, 'fixedSide', 'min', ...
                    'loadAxis', 1, 'loadSide', 'max');
model_patch = buildModel(n_p, e_p, mat, opts_patch);

% Allow Poisson contraction on x=0 face: fix ux=0 on all x=0 nodes,
% and pin one corner (0,0,0) in uy,uz and one edge node (0,H,0) in uz
x0_nodes = find(abs(n_p(:,1)) < tol);
c000 = find(abs(n_p(:,1)) < tol & abs(n_p(:,2)) < tol & abs(n_p(:,3)) < tol, 1);
c0H0 = find(abs(n_p(:,1)) < tol & abs(n_p(:,2) - H_p) < tol & abs(n_p(:,3)) < tol, 1);
model_patch.bc.fixedDofs = unique([3*x0_nodes - 2; 3*c000 - 1; 3*c000; 3*c0H0]);

res_patch = solveTet10(model_patch);
post_patch = postprocess(model_patch, res_patch);

sxx_err = max(abs(post_patch.stress(:,1) - 100));
other_err = max(max(abs(post_patch.stress(:,2:6))));
vm_err = max(abs(post_patch.vonMises - 100));
eq_err = norm(post_patch.totalReaction + [sum(model_patch.f(1:3:end)), ...
              sum(model_patch.f(2:3:end)), sum(model_patch.f(3:3:end))]);

fprintf('  Target uniform stress: sxx = 100.000 MPa, all other components = 0 MPa\n');
fprintf('  Max error in sxx:      %.3e MPa\n', sxx_err);
fprintf('  Max error in syy..txz: %.3e MPa\n', other_err);
fprintf('  Max error in VonMises: %.3e MPa\n', vm_err);
fprintf('  Global Equilibrium ||R + F||: %.3e N\n', eq_err);
if sxx_err < 1e-9 && other_err < 1e-9 && eq_err < 1e-6
    fprintf('  [PASS] Patch test & global equilibrium verified to machine precision!\n\n');
else
    fprintf('  [WARN] Check patch test tolerances.\n\n');
end

%% ------------------------------------------------------------------------
%  CHECK 3 & 4: BEAM HAND-CALCULATION & MESH CONVERGENCE STUDY
%  ------------------------------------------------------------------------
fprintf('--- 3 & 4. CANTILEVER BEAM HAND-CALCULATION & CONVERGENCE STUDY ---\n');
L = 10000; H = 1000; W = 150; p = 68; % mm, MPa
w = p * W;                            % 10,200 N/mm
I = W * H^3 / 12;                     % 1.25e10 mm^4
G = mat.E / (2 * (1 + mat.nu));       % Shear modulus (MPa)
kappa = 5/6;                          % Rectangular shear correction factor

% Analytical hand calculations
F_exact    = p * L * W;                                     % 1.02e8 N
delta_EB   = (w * L^4) / (8 * mat.E * I);                   % 5100.0 mm
delta_Tim  = delta_EB + (w * L^2) / (2 * kappa * G * W * H);% 5153.04 mm
M_max      = (w * L^2) / 2;                                 % 5.1e11 N*mm
sigma_hand = (M_max * (H / 2)) / I;                         % 20400.0 MPa

fprintf('  Hand Calculations (Analytical Reference):\n');
fprintf('    Total Applied Load (Fy):    %.4e N\n', F_exact);
fprintf('    Tip Deflection (Euler-B):   %.2f mm\n', delta_EB);
fprintf('    Tip Deflection (Timoshenko):%.2f mm\n', delta_Tim);
fprintf('    Max Bending Stress (My/I):  %.2f MPa\n\n', sigma_hand);

% Mesh refinement levels: [nx, ny, nz]
meshLevels = [10, 2, 1; ...
              20, 4, 1; ...
              30, 6, 2; ...
              40, 8, 2];

nLevels = size(meshLevels, 1);
numElems = zeros(nLevels, 1);
numDofs  = zeros(nLevels, 1);
feDefl   = zeros(nLevels, 1);
feStress = zeros(nLevels, 1);
feVM     = zeros(nLevels, 1);
errDefl  = zeros(nLevels, 1);
errStress= zeros(nLevels, 1);

fprintf('  %-8s | %-8s | %-11s | %-10s | %-12s | %-10s | %-10s\n', ...
    'Elements', 'DOFs', 'Defl (mm)', 'Err Tim(%)', 'Max sxx(MPa)', 'Err sxx(%)', 'Eq. Err(N)');
fprintf('  %s\n', repmat('-', 1, 82));

for k = 1:nLevels
    nx = meshLevels(k, 1); ny = meshLevels(k, 2); nz = meshLevels(k, 3);
    [nb, eb] = meshBox(L, H, W, nx, ny, nz, 'quadratic');
    mb = buildModel(nb, eb, mat, struct('pressure', p));
    rb = solveTet10(mb);
    pb = postprocess(mb, rb);

    numElems(k) = size(eb, 1);
    numDofs(k)  = numel(rb.u);
    feDefl(k)   = pb.maxDeflection;
    % Max nodal bending stress |sxx| near the root (x = 0)
    feStress(k) = max(abs(pb.nodalStress(:, 1)));
    feVM(k)     = max(pb.nodalVonMises);

    errDefl(k)   = 100 * abs(feDefl(k) - delta_Tim) / delta_Tim;
    errStress(k) = 100 * abs(feStress(k) - sigma_hand) / sigma_hand;
    eqBeamErr    = abs(pb.totalReaction(2) - F_exact);

    fprintf('  %-8d | %-8d | %-11.2f | %-9.3f%% | %-12.1f | %-9.3f%% | %.2e\n', ...
        numElems(k), numDofs(k), feDefl(k), errDefl(k), feStress(k), errStress(k), eqBeamErr);
end

%% ------------------------------------------------------------------------
%  CONVERGENCE PLOTS (Ready to export for your Final Report)
%  ------------------------------------------------------------------------
figure('Name', 'Mesh Convergence Study', 'Color', 'w', 'Position', [150 150 1100 450]);

subplot(1, 2, 1);
plot(numDofs, feDefl, 'bo-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b'); hold on;
yline(delta_Tim, 'r--', 'LineWidth', 1.8, 'Label', sprintf('Timoshenko (%.1f mm)', delta_Tim));
yline(delta_EB, 'k:', 'LineWidth', 1.5, 'Label', sprintf('Euler-Bernoulli (%.1f mm)', delta_EB));
grid on;
xlabel('Degrees of Freedom (DOFs)');
ylabel('Max Tip Deflection (mm)');
title('Tip Deflection Mesh Convergence');
legend('FE Tet10 Solver', 'Timoshenko Theory', 'Euler-Bernoulli Theory', 'Location', 'southeast');

subplot(1, 2, 2);
plot(numDofs, feStress, 'gs-', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'g'); hold on;
yline(sigma_hand, 'r--', 'LineWidth', 1.8, 'Label', sprintf('Beam Theory My/I (%.0f MPa)', sigma_hand));
grid on;
xlabel('Degrees of Freedom (DOFs)');
ylabel('Max Root Normal Stress |\sigma_{xx}| (MPa)');
title('Bending Stress Mesh Convergence');
legend('FE Tet10 Solver (Nodal)', 'Analytical My/I', 'Location', 'southeast');