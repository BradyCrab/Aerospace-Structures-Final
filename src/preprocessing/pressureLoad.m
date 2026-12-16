function [f, loadedNodes] = pressureLoad(nodes, elems, faces, owner, nOut, area, p)
%PRESSURELOAD  Uniform pressure on boundary triangles -> global nodal force vector.
%
%   Pressure p > 0 pushes INTO the surface, so the force on each triangle is
%   F = -p * A * n_out.
%
%   tet4  (3-node triangle): each corner gets F/3.
%   tet10 (6-node triangle): corners get 0, each mid-side node gets F/3.
%   (These are the consistent nodal loads for uniform pressure on a flat triangle.)

N = size(nodes, 1);
f = zeros(3*N, 1);
isQuad = size(elems, 2) == 10;
loaded = false(N, 1);

for k = 1:size(faces, 1)
    Fk = -p * area(k) * nOut(k, :);              % total force on this triangle
    if ~isQuad
        tgt = faces(k, :);
    else
        tgt = midsideNodes(nodes, elems(owner(k), 5:10), faces(k, :));
    end
    for a = tgt
        f(3*a-2:3*a) = f(3*a-2:3*a) + Fk.' / 3;
        loaded(a) = true;
    end
end
loadedNodes = find(loaded);
end

function m = midsideNodes(nodes, mids, tri)
% Mid-side node of each triangle edge = the element mid-side node closest to
% the edge midpoint (independent of MATLAB's tet10 numbering).
edges = tri([1 2; 2 3; 3 1]);
m = zeros(1, 3);
for e = 1:3
    mp = (nodes(edges(e, 1), :) + nodes(edges(e, 2), :)) / 2;
    d  = sum((nodes(mids, :) - mp).^2, 2);
    [~, i] = min(d);
    m(e) = mids(i);
end
end
