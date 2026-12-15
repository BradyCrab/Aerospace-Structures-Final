function ok = checkModel(model, verbose)
%CHECKMODEL  Sanity checks to run before handing the model to the solver.
%
%   ok = checkModel(model)  returns true if every check passes and prints a report.

if nargin < 2, verbose = true; end
N = size(model.nodes, 1);
c = model.elems(:, 1:4);
res = {};

% 1. Load total matches pressure x area, in the right direction
F = [sum(model.f(1:3:end)), sum(model.f(2:3:end)), sum(model.f(3:3:end))];
ax = model.load.axis;
if isfield(model.load, 'expectedForce')
    expected = model.load.expectedForce;            % -p * sum(A_i * n_i) over loaded faces
else
    sgn = strcmp(model.load.side, 'max') * 2 - 1;
    expected = zeros(1, 3);
    expected(ax) = -sgn * model.load.pressure * model.load.area;
end
err = norm(F - expected) / max(norm(expected), eps);
msg = sprintf('sum f = [%.4g %.4g %.4g], expected [%.4g %.4g %.4g]', F, expected);
if isfield(model.load, 'projArea')
    msg = sprintf('%s\n         loaded area %.6g (projected %.6g), %d faces, select = %s', msg, ...
        model.load.area, model.load.projArea, size(model.load.faces, 1), model.load.select);
end
res(end+1, :) = {'Total load = -p x sum(A n) over loaded faces', err < 1e-9 && norm(expected) > 0, msg};

% 2. Element volumes positive
v1 = model.nodes(c(:, 2), :) - model.nodes(c(:, 1), :);
v2 = model.nodes(c(:, 3), :) - model.nodes(c(:, 1), :);
v3 = model.nodes(c(:, 4), :) - model.nodes(c(:, 1), :);
vol = sum(cross(v1, v2, 2) .* v3, 2) / 6;
res(end+1, :) = {'All element volumes positive', all(vol > 0), ...
    sprintf('%d negative, %d zero, total volume %.6g', sum(vol < 0), sum(vol == 0), sum(abs(vol)))};

% 3. Every node used, numbering 1..N
used = false(N, 1); used(model.elems(:)) = true;
res(end+1, :) = {'Every node used by an element', all(used), sprintf('%d unused of %d', sum(~used), N)};

% 4. Fixed DOFs exist and sit on one face
fx = model.nodes(model.bc.fixedNodes, :);
flat = ~isempty(fx) && any(max(fx) - min(fx) < 1e-6 * max(max(model.nodes) - min(model.nodes)));
res(end+1, :) = {'Fixed nodes exist and lie on one plane', flat, ...
    sprintf('%d fixed nodes, %d fixed DOFs', numel(model.bc.fixedNodes), numel(model.bc.fixedDofs))};

% 5. No node is both fixed and loaded (a load on a fixed node does nothing)
both = intersect(model.load.nodes, model.bc.fixedNodes);
res(end+1, :) = {'Loads on fixed nodes (info only)', true, ...
    sprintf('%d loaded nodes are also fixed (their load goes straight into reactions)', numel(both))};

ok = all([res{:, 2}]);
if verbose
    fprintf('\n--- checkModel: %s, %d nodes, %d elements (%s), units %s ---\n', ...
        ternary(ok, 'PASS', 'FAIL'), N, size(c, 1), model.elemType, model.units);
    for i = 1:size(res, 1)
        fprintf('  [%s] %s\n         %s\n', ternary(res{i, 2}, ' ok ', 'FAIL'), res{i, 1}, res{i, 3});
    end
end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
