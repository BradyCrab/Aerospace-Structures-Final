%TEST_PREPROCESSING  Checks on the pre-processing code that do not need the PDE Toolbox.
%  Run from anywhere:  >> run('tests/test_preprocessing.m')

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src', 'preprocessing'));
addpath(here);
mat = struct('E', 200e3, 'nu', 0.3);
opts = struct('units', 'N-mm-MPa', 'pressure', 68, ...
              'fixedAxis', 1, 'fixedSide', 'min', 'loadAxis', 2, 'loadSide', 'max');
L = 10000; H = 1000; W = 150;            % beam size in mm (from the STL)
nPass = 0; nFail = 0;

for order = {'linear', 'quadratic'}
    [nodes, elems] = meshBox(L, H, W, 20, 4, 2, order{1});
    model = buildModel(nodes, elems, mat, opts);
    ok = checkModel(model, false);

    % expected values for this exact box
    F_expect = -68 * L * W;                                  % N, in -y
    Fy = sum(model.f(2:3:end));
    nFixedExpect = sum(abs(nodes(:,1)) < 1e-9);
    t = { ...
      'checkModel passes',                        ok; ...
      'total load = -p * L * W',                  abs(Fy - F_expect) < 1e-6 * abs(F_expect); ...
      'no load in x or z',                        abs(sum(model.f(1:3:end))) + abs(sum(model.f(3:3:end))) < 1e-6; ...
      'loaded area = L * W',                      abs(model.load.area - L*W) < 1e-6 * L * W; ...
      'all x = 0 nodes fixed',                    numel(model.bc.fixedNodes) == nFixedExpect; ...
      'fixed DOFs = 3 x fixed nodes',             numel(model.bc.fixedDofs) == 3 * nFixedExpect; ...
      'loaded nodes all on top face',             all(abs(nodes(model.load.nodes, 2) - H) < 1e-9); ...
      'f has length 3N',                          numel(model.f) == 3 * size(nodes, 1)};
    if strcmp(order{1}, 'quadratic')
        corners = unique(elems(:, 1:4));
        t(end+1, :) = {'tet10: no load on corner nodes', all(~ismember(model.load.nodes, corners))};
    end
    for i = 1:size(t, 1)
        if t{i, 2}, nPass = nPass + 1; s = ' ok '; else, nFail = nFail + 1; s = 'FAIL'; end
        fprintf('[%s] %-6s %s\n', s, order{1}(1:6), t{i, 1});
    end
end
fprintf('\n%d passed, %d failed\n', nPass, nFail);
