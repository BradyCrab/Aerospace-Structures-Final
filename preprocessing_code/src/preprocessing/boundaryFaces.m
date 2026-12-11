function [faces, owner, oppNode] = boundaryFaces(elems)
%BOUNDARYFACES  Triangles on the outer surface of a tet mesh.
%
%   A tet face is on the boundary if no other element shares it.
%   faces   : F x 3 corner node numbers (orientation not yet fixed)
%   owner   : F x 1 element each face belongs to
%   oppNode : F x 1 corner node of that element NOT on the face
%             (used by orientFaces to make normals point outward)

c = elems(:, 1:4);                       % corners only (works for tet4 and tet10)
E = size(c, 1);
F = [c(:, [2 3 4]); c(:, [1 3 4]); c(:, [1 2 4]); c(:, [1 2 3])];  % face k is opposite corner k
opp   = [c(:, 1); c(:, 2); c(:, 3); c(:, 4)];
elemId = repmat((1:E).', 4, 1);

[~, ~, ic] = unique(sort(F, 2), 'rows');
counts = accumarray(ic, 1);
isB    = counts(ic) == 1;

faces   = F(isB, :);
owner   = elemId(isB);
oppNode = opp(isB);
end
