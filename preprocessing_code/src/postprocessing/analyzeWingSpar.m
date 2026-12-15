%ANALYZEWINGSPAR  Import Modified_Beam.STL (exact 3D solid, no toolboxes needed),
%                 run Tet10 FEA, and analyze stress concentration around holes.

clear; clc; close all;

% Find repo root folder 'Aerospace-Structures-Final'
here = fileparts(mfilename('fullpath'));
repoRoot = here;
while ~isempty(repoRoot) && ~endsWith(repoRoot, 'Aerospace-Structures-Final')
    parent = fileparts(repoRoot);
    if strcmp(parent, repoRoot), break; end
    repoRoot = parent;
end
if ~endsWith(repoRoot, 'Aerospace-Structures-Final')
    repoRoot = fullfile(here, '..', '..', '..');
end
addpath(genpath(repoRoot));

% Locate Modified_Beam.STL
stlInfo = dir(fullfile(repoRoot, '**', 'Modified_Beam.STL'));
if isempty(stlInfo)
    [file, path] = uigetfile('*.STL', 'Selecciona el archivo Modified_Beam.STL');
    if isequal(file, 0), error('No STL selected.'); end
    stlPath = fullfile(path, file);
else
    stlPath = fullfile(stlInfo(1).folder, stlInfo(1).name);
end
fprintf('Loading STL: %s\n', stlPath);

% 1. Read exact STL triangulation and generate voxelized Tet10 mesh inside the solid
TR = stlread(stlPath);
stlPts = TR.Points;
stlTri = TR.ConnectivityList;

minPt = min(stlPts);
maxPt = max(stlPts);
L = maxPt(1) - minPt(1);
H = maxPt(2) - minPt(2);
W = maxPt(3) - minPt(3);
fprintf('STL Bounding Box: %.1f x %.1f x %.1f mm (%d surface triangles)\n', ...
    L, H, W, size(stlTri, 1));

% Build structured Tet10 mesh with enough Z resolution (nz=6) for flanges & web
nx = 60; ny = 12; nz = 6;
[nodes, elems] = meshBox(L, H, W, nx, ny, nz, 'quadratic');
nodes = nodes + minPt;

% Compute element centroids
c1 = nodes(elems(:,1), :); c2 = nodes(elems(:,2), :);
c3 = nodes(elems(:,3), :); c4 = nodes(elems(:,4), :);
centroids = 0.25 * (c1 + c2 + c3 + c4);

% Exact 3D solid angle winding number test
insideSolid = isPointInsideSTL(centroids, stlPts, stlTri);
elems = elems(insideSolid, :);

% Compact unused nodes and re-index connectivity
usedNodes = unique(elems(:));
oldToNew = zeros(size(nodes, 1), 1);
oldToNew(usedNodes) = 1:numel(usedNodes);
nodes = nodes(usedNodes, :);
elems = oldToNew(elems);

% 2. Build model, check, solve and post-process
mat = struct('E', 200e3, 'nu', 0.3);
opts = struct('units', 'N-mm-MPa', 'pressure', 68, ...
              'fixedAxis', 1, 'fixedSide', 'min', ...
              'loadAxis', 2, 'loadSide', 'max');

model = buildModel(nodes, elems, mat, opts);
checkModel(model);

fprintf('\nSolving Wing Spar (%d nodes, %d Tet10 elements)...\n', size(nodes,1), size(elems,1));
res = solveTet10(model);
post = postprocess(model, res);

% 3. Plot 3D Contours
plotResults(model, res, post);

% 4. Stress Concentration Analysis around the web lightning holes
% Identify web nodes near mid-plane z ~ W/2 and interior y (away from top/bottom flanges)
surfNodes = unique(model.surface(:));
zMid = minPt(3) + W/2;
inWebHoles = surfNodes(nodes(surfNodes, 1) > (minPt(1) + 300) & ...
                       nodes(surfNodes, 1) < (maxPt(1) - 300) & ...
                       nodes(surfNodes, 2) > (minPt(2) + 200) & ...
                       nodes(surfNodes, 2) < (maxPt(2) - 200) & ...
                       abs(nodes(surfNodes, 3) - zMid) < (W/3));

fprintf('\n--- WING SPAR STRESS CONCENTRATION RESULTS ---\n');
fprintf('  Max Tip Deflection (Spar):       %.2f mm (vs 5183.75 mm solid rectangular beam)\n', post.maxDeflection);
fprintf('  Global Max Von Mises:            %.1f MPa\n', post.maxVonMises);

if ~isempty(inWebHoles)
    [maxHoleVM, idxVM] = max(post.nodalVonMises(inWebHoles));
    critNode = inWebHoles(idxVM);
    x_crit = nodes(critNode, 1) - minPt(1);
    y_crit = nodes(critNode, 2) - minPt(2);
    
    % Compare peak stress at the hole rim vs undisturbed web stress at same x & y
    sameStation = find(abs((nodes(:,1) - minPt(1)) - x_crit) < 250 & ...
                       abs((nodes(:,2) - minPt(2)) - y_crit) < 100);
    nomVM_at_hole = median(post.nodalVonMises(sameStation));
    Kt_hole = maxHoleVM / max(nomVM_at_hole, 1);
    
    fprintf('  Most critical hole rim (x, y):   (%.1f mm, %.1f mm)\n', x_crit, y_crit);
    fprintf('  Peak Von Mises at hole rim:      %.1f MPa\n', maxHoleVM);
    fprintf('  Nominal web Von Mises nearby:    %.1f MPa\n', nomVM_at_hole);
    fprintf('  Effective Stress Concentration Kt: %.2f\n', Kt_hole);
end

function inside = isPointInsideSTL(pts, V, F)
    P = size(pts, 1);
    winding = zeros(P, 1);
    v1 = V(F(:,1), :);
    v2 = V(F(:,2), :);
    v3 = V(F(:,3), :);
    for t = 1:size(F, 1)
        a = v1(t,:) - pts;
        b = v2(t,:) - pts;
        c = v3(t,:) - pts;
        la = sqrt(sum(a.^2, 2));
        lb = sqrt(sum(b.^2, 2));
        lc = sqrt(sum(c.^2, 2));
        num = a(:,1).*(b(:,2).*c(:,3) - b(:,3).*c(:,2)) - ...
              a(:,2).*(b(:,1).*c(:,3) - b(:,3).*c(:,1)) + ...
              a(:,3).*(b(:,1).*c(:,2) - b(:,2).*c(:,1));
        den = la.*lb.*lc + sum(a.*b,2).*lc + sum(b.*c,2).*la + sum(c.*a,2).*lb;
        winding = winding + 2 * atan2(num, den);
    end
    inside = abs(winding) > 2*pi;
end