function [nodes, elems] = meshBox(L, H, W, nx, ny, nz, order)
%MESHBOX  Structured tet mesh of a box [0,L]x[0,H]x[0,W] (test helper).
%
%   Lets the pre-processing code be tested without the PDE Toolbox, and gives
%   a mesh with exactly known geometry. Each hex cell is split into 6 tets.
%   order = 'linear' (tet4, default) or 'quadratic' (tet10, mid-side nodes added).

if nargin < 7, order = 'linear'; end
[X, Y, Z] = ndgrid(linspace(0, L, nx+1), linspace(0, H, ny+1), linspace(0, W, nz+1));
nodes = [X(:), Y(:), Z(:)];
id = @(i, j, k) i + (j-1)*(nx+1) + (k-1)*(nx+1)*(ny+1);

elems = zeros(6*nx*ny*nz, 4); e = 0;
for k = 1:nz, for j = 1:ny, for i = 1:nx
    v000 = id(i,j,k);   v100 = id(i+1,j,k);   v010 = id(i,j+1,k);   v110 = id(i+1,j+1,k);
    v001 = id(i,j,k+1); v101 = id(i+1,j,k+1); v011 = id(i,j+1,k+1); v111 = id(i+1,j+1,k+1);
    T = [v000 v100 v110 v111; v000 v100 v101 v111; v000 v010 v110 v111;
         v000 v010 v011 v111; v000 v001 v101 v111; v000 v001 v011 v111];
    elems(e+1:e+6, :) = T; e = e + 6;
end, end, end

% make every tet positively oriented
a = nodes(elems(:,2),:) - nodes(elems(:,1),:);
b = nodes(elems(:,3),:) - nodes(elems(:,1),:);
c = nodes(elems(:,4),:) - nodes(elems(:,1),:);
neg = sum(cross(a, b, 2) .* c, 2) < 0;
elems(neg, [3 4]) = elems(neg, [4 3]);

if strcmp(order, 'quadratic')
    % mid-side nodes, MATLAB-style order: [1 2 3 4 | 12 23 13 14 24 34]
    pairs = [1 2; 2 3; 1 3; 1 4; 2 4; 3 4];
    E = size(elems, 1);
    edges = zeros(6*E, 2);
    for p = 1:6, edges((p-1)*E+1:p*E, :) = elems(:, pairs(p, :)); end
    [ue, ~, ic] = unique(sort(edges, 2), 'rows');
    N0 = size(nodes, 1);
    nodes = [nodes; (nodes(ue(:,1),:) + nodes(ue(:,2),:)) / 2];
    elems = [elems, reshape(N0 + ic, E, 6)];
end
end
