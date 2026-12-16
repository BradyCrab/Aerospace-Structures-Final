function model = buildModel(nodes, elems, mat, opts)
%BUILDMODEL  Mesh arrays + material + BC/load spec -> model struct for the solver.
%
%   model = buildModel(nodes, elems, mat, opts)   (opts as in preprocess.m)
%
%   model.nodes        N x 3   node coordinates
%   model.elems        E x 4 / E x 10   connectivity (1-based node numbers)
%   model.elemType     'tet4' or 'tet10'
%   model.mat          .E, .nu
%   model.bc.fixedNodes  nodes on the fixed face
%   model.bc.fixedDofs   global DOFs held at u = 0
%   model.f            3N x 1 global force vector
%   model.units        unit system string
%   model.load         .pressure .area .faces .nodes (for checks/plots)
%   model.surface      boundary triangles (corner nodes), for plotting
%
%   DOF numbering: node i -> DOFs [3i-2, 3i-1, 3i] = [ux, uy, uz].

if ~isfield(opts, 'units'),     opts.units = 'N-mm-MPa'; end
if ~isfield(opts, 'pressure'),  error('buildModel:pressure', 'opts.pressure is required.'); end
if ~isfield(opts, 'fixedAxis'), opts.fixedAxis = 1;     end
if ~isfield(opts, 'fixedSide'), opts.fixedSide = 'min'; end
if ~isfield(opts, 'loadAxis'),  opts.loadAxis  = 2;     end
if ~isfield(opts, 'loadSide'),  opts.loadSide  = 'max'; end
if ~isfield(opts, 'loadSelect'), opts.loadSelect = 'plane'; end   % 'plane' or 'surface'
if ~isfield(opts, 'loadMinCos'), opts.loadMinCos = 0.5;     end   % 'surface': faces within 60 deg of loadAxis
if ~isfield(mat, 'E') || ~isfield(mat, 'nu')
    error('buildModel:mat', 'mat must have fields E and nu.');
end

switch size(elems, 2)
    case 4,  elemType = 'tet4';
    case 10, elemType = 'tet10';
    otherwise, error('buildModel:elems', 'elems must have 4 or 10 columns.');
end

% tet4: make every element positively oriented (det J > 0) for the solver
if strcmp(elemType, 'tet4')
    a1 = nodes(elems(:,2),:) - nodes(elems(:,1),:);
    a2 = nodes(elems(:,3),:) - nodes(elems(:,1),:);
    a3 = nodes(elems(:,4),:) - nodes(elems(:,1),:);
    neg = sum(cross(a1, a2, 2) .* a3, 2) < 0;
    elems(neg, [3 4]) = elems(neg, [4 3]);
end

span = max(nodes) - min(nodes);
if isfield(opts, 'tol'), tol = opts.tol; else, tol = 1e-6 * max(span); end

% ---- fixed support: every node on the chosen face, all 3 directions ----
xf = nodes(:, opts.fixedAxis);
fixedNodes = find(abs(xf - sideValue(xf, opts.fixedSide)) < tol);
fixedDofs  = sort([3*fixedNodes - 2; 3*fixedNodes - 1; 3*fixedNodes]);

% ---- loaded face ----
%   'plane'   : boundary triangles lying on the plane loadAxis = min/max
%               (flat top face, e.g. Simple_Beam)
%   'surface' : the connected outer surface that faces the load direction,
%               found by growing outward from the highest face across
%               neighbouring faces whose normal is within acos(loadMinCos)
%               of the load axis (curved/tapered top, e.g. Modified_Beam).
%               Hole surfaces are not connected to it, so they are skipped.
[faces, owner, opp] = boundaryFaces(elems);
[faces, nOut, area] = orientFaces(nodes, faces, opp);
outward = strcmp(opts.loadSide, 'max') * 2 - 1;     % +1 for max side, -1 for min

switch opts.loadSelect
    case 'plane'
        c      = nodes(:, opts.loadAxis);
        target = sideValue(c, opts.loadSide);
        cf     = c(faces);                         % F x 3 coordinates
        if size(faces, 1) == 1, cf = cf(:).'; end
        onPlane = all(abs(cf - target) < tol, 2);
        facing  = nOut(:, opts.loadAxis) * outward > 0.99;
        sel     = find(onPlane & facing);
    case 'surface'
        sel = connectedSurface(nodes, faces, nOut, opts.loadAxis, outward, opts.loadMinCos);
    otherwise
        error('buildModel:loadSelect', 'opts.loadSelect must be ''plane'' or ''surface''.');
end
if isempty(sel)
    error('buildModel:noLoadFace', 'No boundary faces found for the load (loadSelect = %s).', opts.loadSelect);
end

[f, loadedNodes] = pressureLoad(nodes, elems, faces(sel, :), owner(sel), ...
                                nOut(sel, :), area(sel), opts.pressure);

% ---- pack ----
model.nodes          = nodes;
model.elems          = elems;
model.elemType       = elemType;
model.mat            = mat;
model.bc.fixedNodes  = fixedNodes;
model.bc.fixedDofs   = fixedDofs;
model.f              = f;
model.units          = opts.units;
model.load.pressure  = opts.pressure;
model.load.axis      = opts.loadAxis;
model.load.side      = opts.loadSide;
model.load.area      = sum(area(sel));                          % true surface area
model.load.projArea  = outward * sum(area(sel) .* nOut(sel, opts.loadAxis));   % projected on loadAxis
model.load.expectedForce = -opts.pressure * sum(area(sel) .* nOut(sel, :), 1); % = sum of nodal loads
model.load.select    = opts.loadSelect;
model.load.faces     = faces(sel, :);
model.load.nodes     = loadedNodes;
model.surface        = faces;
end

function sel = connectedSurface(nodes, faces, nOut, ax, sgn, minCos)
F    = size(faces, 1);
cand = sgn * nOut(:, ax) > minCos;                  % faces pointing roughly along the load axis
cen  = (nodes(faces(:,1), ax) + nodes(faces(:,2), ax) + nodes(faces(:,3), ax)) / 3;
score = sgn * cen; score(~cand) = -Inf;
[best, seed] = max(score);                          % highest candidate face = start
if ~isfinite(best), sel = []; return; end

% faces that share an edge are neighbours
Ed  = sort([faces(:, [1 2]); faces(:, [2 3]); faces(:, [3 1])], 2);
fid = repmat((1:F).', 3, 1);
[~, ~, ic] = unique(Ed, 'rows');
[ics, ord] = sort(ic); fs = fid(ord);
k = find(ics(1:end-1) == ics(2:end));
A = sparse([fs(k); fs(k+1)], [fs(k+1); fs(k)], true, F, F);

inSel = false(F, 1); inSel(seed) = true; frontier = seed;
while ~isempty(frontier)
    nb = find(any(A(:, frontier), 2) & cand & ~inSel);
    inSel(nb) = true;
    frontier = nb;
end
sel = find(inSel);
end

function v = sideValue(x, side)
if strcmp(side, 'min'), v = min(x); else, v = max(x); end
end
