function [faces, nOut, area] = orientFaces(nodes, faces, oppNode)
%ORIENTFACES  Flip boundary triangles so their normals point out of the body.
%
%   nOut : F x 3 unit outward normals,  area : F x 1 triangle areas

p1 = nodes(faces(:, 1), :);
p2 = nodes(faces(:, 2), :);
p3 = nodes(faces(:, 3), :);
nr = cross(p2 - p1, p3 - p1, 2);                % length = 2 x area
toOpp = nodes(oppNode, :) - (p1 + p2 + p3) / 3;  % points INTO the element
flip  = sum(nr .* toOpp, 2) > 0;
faces(flip, [2 3]) = faces(flip, [3 2]);
nr(flip, :) = -nr(flip, :);

len  = sqrt(sum(nr.^2, 2));
area = len / 2;
nOut = nr ./ len;
end
