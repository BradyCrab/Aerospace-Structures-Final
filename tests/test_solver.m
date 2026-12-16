%TEST_SOLVER  Step-by-step checks of preprocess + solveTet10 working together.
%  Run from the repo root:  >> run('tests/test_solver.m')
%  Uses the box mesher in tests/, so it does not need the PDE Toolbox.

here = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(here, '..', 'src')));
addpath(here);

E = 200e3; nu = 0.3; G = E/(2*(1+nu));        % placeholder steel, N-mm-MPa
mat = struct('E', E, 'nu', nu);
nPass = 0; nFail = 0;

% ---------- one small model used by tests 1-4: unit cube, 2x2x2 cells ----------
[n, e] = meshBox(1, 1, 1, 2, 2, 2, 'quadratic');
model = buildModel(n, e, mat, struct('pressure', 1));
res = solveTet10(model);
K = res.K; N = size(n, 1); V = 1;
x = n(:, 1); y = n(:, 2); z = n(:, 3);
field = @(ux, uy, uz) reshape([ux.'; uy.'; uz.'], [], 1);

% 1. Mid-side nodes sit at edge midpoints (node order agreed between Brady and Zach)
pairs = [1 2; 2 3; 3 1; 1 4; 2 4; 3 4]; err = 0;
for k = 1:6
    mid = (n(e(:, pairs(k,1)), :) + n(e(:, pairs(k,2)), :)) / 2;
    err = max(err, max(max(abs(n(e(:, 4+k), :) - mid))));
end
ok = err < 1e-12; nPass = nPass + ok; nFail = nFail + ~ok;
reportCheck('1. tet10 node order: mid-side nodes at edge midpoints', ok, sprintf('max error %.2e', err));

% 2. Rigid-body motion gives zero force (K * u_rigid = 0) -> kinematics
rig = [field(ones(N,1), 0*x, 0*x), field(0*x, ones(N,1), 0*x), field(0*x, 0*x, ones(N,1)), ...
       field(-y, x, 0*x), field(0*x, -z, y), field(z, 0*x, -x)];
r = max(max(abs(K * rig))) / max(abs(K(:)));
ok = r < 1e-10; nPass = nPass + ok; nFail = nFail + ~ok;
reportCheck('2. rigid translations and rotations cause no force', ok, sprintf('max |K u_rigid| / max|K| = %.2e', r));

% 3. Exact strain energy for uniform strain fields -> constitutive law
g = 1e-3;
tests3 = { ...
  'uniaxial (with Poisson contraction)', field(g*x, -nu*g*y, -nu*g*z), 0.5*E*g^2*V; ...
  'simple shear  ux = g*y',              field(g*y, 0*x, 0*x),         0.5*G*g^2*V; ...
  'simple shear  uy = g*z',              field(0*x, g*z, 0*x),         0.5*G*g^2*V; ...
  'hydrostatic   u = g*(x,y,z)',         field(g*x, g*y, g*z),         0.5*3*E/(1-2*nu)*g^2*V};
for k = 1:size(tests3, 1)
    U = 0.5 * tests3{k,2}.' * K * tests3{k,2};
    ok = abs(U/tests3{k,3} - 1) < 1e-9; nPass = nPass + ok; nFail = nFail + ~ok;
    reportCheck(['3. energy, ' tests3{k,1}], ok, sprintf('FE/exact = %.6f', U/tests3{k,3}));
end

% 4. Equilibrium: reactions balance the applied load, fixed DOFs do not move
R = K * res.u - res.f;
sumR = [sum(R(1:3:end)), sum(R(2:3:end)), sum(R(3:3:end))];
sumF = [sum(res.f(1:3:end)), sum(res.f(2:3:end)), sum(res.f(3:3:end))];
free = setdiff((1:3*N).', model.bc.fixedDofs);
ok = norm(sumR + sumF) < 1e-8*norm(sumF) && max(abs(res.u(model.bc.fixedDofs))) == 0 ...
     && max(abs(R(free))) < 1e-8*norm(sumF);
nPass = nPass + ok; nFail = nFail + ~ok;
reportCheck('4. reactions = -applied load, u = 0 at supports, no force at free nodes', ok, ...
    sprintf('sum R = [%.3g %.3g %.3g], sum f = [%.3g %.3g %.3g]', sumR, sumF));

% 5. Beam theory: tip deflection of the 10 m cantilever converges as the mesh refines
L = 10000; H = 1000; W = 150; p = 68;
w = p*W; I = W*H^3/12;
dEB = w*L^4/(8*E*I);                          % Euler-Bernoulli
dTim = dEB + w*L^2/(2*(5/6)*G*W*H);           % + Timoshenko shear term
fprintf('\n5. Cantilever tip deflection (beam theory: E-B %.0f mm, Timoshenko %.0f mm)\n', dEB, dTim);
for nx = [10 20 40]
    [nb, eb] = meshBox(L, H, W, nx, nx/5, 1, 'quadratic');
    mb = buildModel(nb, eb, mat, struct('pressure', p));
    rb = solveTet10(mb);
    tip = find(abs(nb(:,1) - L) < 1e-6);
    v = -mean(rb.u(3*tip - 1));
    fprintf('   %4d elements: tip deflection %.1f mm  (FE / Timoshenko = %.3f)\n', size(eb,1), v, v/dTim);
end
fprintf('   -> should approach ~1.00 from below as elements get smaller\n');

fprintf('\n%d passed, %d failed (tests 1-4)\n', nPass, nFail);

