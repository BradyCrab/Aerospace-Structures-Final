function [nodes, elems] = meshSTL(stlFile, Hmax, order)
%MESHSTL  Import an STL and mesh it with tetrahedra (PDE Toolbox).
%
%   [nodes, elems] = meshSTL(stlFile, Hmax, order)
%   nodes : N x 3 coordinates (same length unit as the STL, i.e. mm)
%   elems : E x 4 (order = 'linear') or E x 10 (order = 'quadratic')
%
%   tet10 node order follows MATLAB's convention: 4 corners, then mid-side
%   nodes. buildModel/pressureLoad find mid-side nodes by position, so they
%   do not depend on that order, but the solver's shape functions DO.
%   Check MATLAB's "Mesh Data" documentation before coding tet10.

if ~exist(stlFile, 'file')
    error('meshSTL:missing', 'STL file not found: %s', stlFile);
end
pdem = createpde();                 % used only as a geometry/mesh container
importGeometry(pdem, stlFile);
msh  = generateMesh(pdem, 'Hmax', Hmax, 'GeometricOrder', order);

nodes = msh.Nodes.';                % PDE Toolbox stores 3 x N
elems = double(msh.Elements.');     % and 4 x E / 10 x E
end
