function model = preprocess(stlFile, mat, opts)
%PREPROCESS  STL file -> ready-to-solve FE model (mesh, material, BCs, loads).
%
%   model = preprocess(stlFile, mat, opts)
%
%   stlFile : path to the STL (coordinates in the STL are millimetres)
%   mat     : struct with .E and .nu, in the SAME unit system as opts.units
%   opts    : struct (all optional, defaults in parentheses)
%       .Hmax       max element size, in mm (100)
%       .order      'linear' -> tet4, 'quadratic' -> tet10 ('linear')
%       .units      'N-mm-MPa' or 'N-m-Pa' ('N-mm-MPa')
%       .pressure   load pressure in the chosen units (68 for N-mm-MPa)
%       .fixedAxis  axis of the fixed face: 1=x 2=y 3=z (1)
%       .fixedSide  'min' or 'max' side of that axis ('min')  -> wall at x = 0
%       .loadAxis   axis of the loaded face (2)
%       .loadSide   'min' or 'max' ('max')                   -> top face y = H
%
%   Output fields are documented in buildModel.m.
%   Requires MATLAB's Partial Differential Equation Toolbox for meshing.

if nargin < 3, opts = struct(); end
if ~isfield(opts, 'Hmax'),  opts.Hmax  = 100;        end
if ~isfield(opts, 'order'), opts.order = 'linear';   end
if ~isfield(opts, 'units'), opts.units = 'N-mm-MPa'; end

[nodes, elems] = meshSTL(stlFile, opts.Hmax, opts.order);   % always mm here

switch opts.units
    case 'N-mm-MPa'
        % STL is already in mm: nothing to convert
    case 'N-m-Pa'
        nodes = nodes * 1e-3;                                % mm -> m
    otherwise
        error('preprocess:units', 'Unknown unit system "%s".', opts.units);
end

model = buildModel(nodes, elems, mat, opts);
model.source = stlFile;
end
