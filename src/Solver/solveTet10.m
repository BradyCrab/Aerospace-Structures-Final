function results = solveTet10(model)
%SOLVETET10 Linear elastic finite element solver for quadratic tetrahedra.
%   RESULTS = SOLVETET10(MODEL) solves K*u = f for a 3-D Tet10 mesh.
%   MODEL must contain nodes (N-by-3), elems (E-by-10), elemType ('tet10'),
%   mat.E (MPa), mat.nu, bc.fixedDofs, f (3N-by-1, N), and units
%   ('N-mm-MPa'). The returned RESULTS contains u, sparse K, and f.
%
%   Node order in each element is vertices [1 2 3 4], followed by midside
%   nodes [12 23 31 14 24 34]. Natural coordinates are r=L2, s=L3, t=L4.
%   Stiffness is integrated with the symmetric 11-point degree-four rule
%   on the reference tetrahedron. Its weights sum to 1/6, the reference
%   tetrahedron volume. The rule is exact through degree four for
%   polynomial integrands; a curved mapping can make the transformed
%   stiffness integrand rational, so quadrature is then an approximation.

    validateModel(model);

    nodeCount = size(model.nodes, 1);
    elementCount = size(model.elems, 1);
    dofCount = 3 * nodeCount;
    youngsModulus = model.mat.E;
    poissonRatio = model.mat.nu;
    elasticity = isotropicElasticity(youngsModulus, poissonRatio);
    [quadraturePoints, quadratureWeights] = tetrahedronQuadrature();

    % Each element contributes 30-by-30 = 900 entries to sparse assembly.
    tripletRows = zeros(900 * elementCount, 1);
    tripletColumns = zeros(900 * elementCount, 1);
    tripletValues = zeros(900 * elementCount, 1);
    cursor = 0;

    for elementIndex = 1:elementCount
        nodeIds = model.elems(elementIndex, :);
        elementCoordinates = model.nodes(nodeIds, :);
        elementDofs = reshape([3 * nodeIds - 2; 3 * nodeIds - 1; 3 * nodeIds], [], 1);
        elementStiffness = tet10ElementStiffness( ...
            elementCoordinates, elasticity, quadraturePoints, ...
            quadratureWeights, elementIndex);

        [localRows, localColumns] = ndgrid(elementDofs, elementDofs);
        entryRange = cursor + (1:900);
        tripletRows(entryRange) = localRows(:);
        tripletColumns(entryRange) = localColumns(:);
        tripletValues(entryRange) = elementStiffness(:);
        cursor = cursor + 900;
    end

    % MATLAB sparse sums repeated (row,column) entries from shared nodes.
    globalStiffness = sparse(tripletRows, tripletColumns, tripletValues, ...
        dofCount, dofCount);
    force = model.f(:);
    fixedDofs = unique(model.bc.fixedDofs(:));
    freeDofs = setdiff((1:dofCount).', fixedDofs);
    displacement = zeros(dofCount, 1);

    % Homogeneous prescribed displacements leave K_ff*u_f = f_f.
    if ~isempty(freeDofs)
        displacement(freeDofs) = globalStiffness(freeDofs, freeDofs) \ force(freeDofs);
    end

    results.u = displacement;
    results.K = globalStiffness;
    results.f = force;
    results.R = globalStiffness * displacement - force;   % support reactions
end

function validateModel(model)
%VALIDATEMODEL Check the agreed input interface and physically valid values.
    if ~isstruct(model) || ~isscalar(model)
        error('solveTet10:InvalidModel', 'model must be a scalar structure.');
    end
    requiredFields = {'nodes', 'elems', 'elemType', 'mat', 'bc', 'f', 'units'};
    for k = 1:numel(requiredFields)
        if ~isfield(model, requiredFields{k})
            error('solveTet10:MissingField', 'model.%s is required.', requiredFields{k});
        end
    end
    if ~isnumeric(model.nodes) || ~isreal(model.nodes) || size(model.nodes, 2) ~= 3 || ...
            isempty(model.nodes) || any(~isfinite(model.nodes(:)))
        error('solveTet10:InvalidNodes', 'model.nodes must be a nonempty finite N-by-3 numeric array.');
    end
    nodeCount = size(model.nodes, 1);
    if ~isnumeric(model.elems) || ~isreal(model.elems) || size(model.elems, 2) ~= 10 || ...
            isempty(model.elems) || any(~isfinite(model.elems(:))) || ...
            any(model.elems(:) ~= fix(model.elems(:))) || ...
            any(model.elems(:) < 1) || any(model.elems(:) > nodeCount)
        error('solveTet10:InvalidElements', ...
            'model.elems must be a nonempty E-by-10 matrix of valid integer node indices.');
    end
    if any(arrayfun(@(row) numel(unique(model.elems(row, :))) ~= 10, ...
            (1:size(model.elems, 1)).'))
        error('solveTet10:RepeatedElementNode', 'Each Tet10 element must reference 10 distinct nodes.');
    end
    if ~(ischar(model.elemType) || (isstring(model.elemType) && isscalar(model.elemType))) || ...
            ~strcmpi(string(model.elemType), "tet10")
        error('solveTet10:InvalidElementType', 'model.elemType must be ''tet10''.');
    end
    if ~isstruct(model.mat) || ~isscalar(model.mat) || ...
            ~isfield(model.mat, 'E') || ~isfield(model.mat, 'nu')
        error('solveTet10:InvalidMaterial', 'model.mat must contain scalar fields E and nu.');
    end
    E = model.mat.E;
    nu = model.mat.nu;
    if ~isnumeric(E) || ~isreal(E) || ~isscalar(E) || ~isfinite(E) || E <= 0
        error('solveTet10:InvalidYoungsModulus', 'model.mat.E must be a finite positive scalar in MPa.');
    end
    if ~isnumeric(nu) || ~isreal(nu) || ~isscalar(nu) || ~isfinite(nu) || nu <= -1 || nu >= 0.5
        error('solveTet10:InvalidPoissonRatio', 'model.mat.nu must satisfy -1 < nu < 0.5.');
    end
    if ~isstruct(model.bc) || ~isscalar(model.bc) || ~isfield(model.bc, 'fixedDofs')
        error('solveTet10:InvalidBoundaryConditions', 'model.bc.fixedDofs is required.');
    end
    fixedDofs = model.bc.fixedDofs;
    dofCount = 3 * nodeCount;
    if ~isnumeric(fixedDofs) || ~isreal(fixedDofs) || ...
            any(~isfinite(fixedDofs(:))) || any(fixedDofs(:) ~= fix(fixedDofs(:))) || ...
            any(fixedDofs(:) < 1) || any(fixedDofs(:) > dofCount)
        error('solveTet10:InvalidFixedDofs', ...
            'model.bc.fixedDofs must contain integer global DOFs from 1 through 3N.');
    end
    if ~isnumeric(model.f) || ~isreal(model.f) || numel(model.f) ~= dofCount || ...
            any(~isfinite(model.f(:)))
        error('solveTet10:InvalidForce', 'model.f must be a finite real vector with 3N entries.');
    end
    if ~(ischar(model.units) || (isstring(model.units) && isscalar(model.units))) || ...
            ~strcmpi(string(model.units), "N-mm-MPa")
        error('solveTet10:InvalidUnits', 'model.units must be ''N-mm-MPa''.');
    end
end

function [shapeFunctions, naturalDerivatives] = tet10ShapeFunctions(r, s, t)
%TET10SHAPEFUNCTIONS Evaluate quadratic barycentric functions and derivatives.
    barycentric = [1 - r - s - t, r, s, t];
    barycentricDerivatives = [-1 -1 -1; 1 0 0; 0 1 0; 0 0 1];
    shapeFunctions = zeros(10, 1);
    naturalDerivatives = zeros(10, 3);

    for vertex = 1:4
        L = barycentric(vertex);
        dL = barycentricDerivatives(vertex, :);
        shapeFunctions(vertex) = L * (2 * L - 1);
        naturalDerivatives(vertex, :) = (4 * L - 1) * dL;
    end

    edgeVertices = [1 2; 2 3; 3 1; 1 4; 2 4; 3 4];
    for edge = 1:6
        first = edgeVertices(edge, 1);
        second = edgeVertices(edge, 2);
        L1 = barycentric(first);
        L2 = barycentric(second);
        dL1 = barycentricDerivatives(first, :);
        dL2 = barycentricDerivatives(second, :);
        shapeFunctions(4 + edge) = 4 * L1 * L2;
        naturalDerivatives(4 + edge, :) = 4 * (L1 * dL2 + L2 * dL1);
    end
end

function elasticity = isotropicElasticity(E, nu)
%ISOTROPICELASTICITY Build D for tensor shear strain ordering xx,yy,zz,xy,yz,xz.
    shearModulus = E / (2 * (1 + nu));
    lameLambda = E * nu / ((1 + nu) * (1 - 2 * nu));
    elasticity = zeros(6, 6);
    elasticity(1:3, 1:3) = lameLambda;
    elasticity(1, 1) = elasticity(1, 1) + 2 * shearModulus;
    elasticity(2, 2) = elasticity(2, 2) + 2 * shearModulus;
    elasticity(3, 3) = elasticity(3, 3) + 2 * shearModulus;
    % Since epsilon_xy etc. are half engineering shear, tau=2*G*epsilon.
    elasticity(4, 4) = 2 * shearModulus;
    elasticity(5, 5) = 2 * shearModulus;
    elasticity(6, 6) = 2 * shearModulus;
end

function [points, weights] = tetrahedronQuadrature()
%TETRAHEDRONQUADRATURE Symmetric 11-point degree-four tetrahedron rule.
% Points are barycentric coordinates [L1 L2 L3 L4]; the reference volume is 1/6.
    a = 0.7857142857142857;
    b = 0.07142857142857143;
    c = 0.3994035761667992;
    d = 0.1005964238332008;
    points = zeros(11, 3); % columns store r=L2, s=L3, t=L4
    barycentricPoints = zeros(11, 4);
    barycentricPoints(1, :) = 0.25;
    for i = 1:4
        barycentricPoints(1 + i, :) = b;
        barycentricPoints(1 + i, i) = a;
    end
    pairs = [1 2; 1 3; 1 4; 2 3; 2 4; 3 4];
    for i = 1:6
        barycentricPoints(5 + i, :) = d;
        barycentricPoints(5 + i, pairs(i, :)) = c;
    end
    points = barycentricPoints(:, 2:4);
    weights = [-0.0131555555555556; ...
        repmat(0.00762222222222222, 4, 1); ...
        repmat(0.0248888888888889, 6, 1)];
end

function elementStiffness = tet10ElementStiffness(coordinates, elasticity, points, weights, elementIndex)
%TET10ELEMENTSTIFFNESS Integrate B'*D*B times the physical volume Jacobian.
    elementStiffness = zeros(30, 30);
    for pointIndex = 1:numel(weights)
        [~, naturalDerivatives] = tet10ShapeFunctions(points(pointIndex, 1), ...
            points(pointIndex, 2), points(pointIndex, 3));
        % J maps natural-coordinate increments to physical-coordinate increments.
        jacobian = coordinates.' * naturalDerivatives;
        determinant = det(jacobian);
        if ~isfinite(determinant) || determinant <= 0
            error('solveTet10:InvalidJacobian', ...
                'Element %d has nonpositive or nonfinite det(J) at integration point %d (det(J)=%g). Check its node ordering and geometry.', ...
                elementIndex, pointIndex, determinant);
        end
        % For row-wise gradients, grad_x(N) = grad_nat(N) / J.
        globalDerivatives = naturalDerivatives / jacobian;
        strainDisplacement = tet10BMatrix(globalDerivatives);
        % Tensor shear: sigma:eps = ... + 2*(sxy*exy + syz*eyz + sxz*exz),
        % so the shear rows carry a weight of 2 in the virtual work.
        energyWeight = diag([1 1 1 2 2 2]);
        elementStiffness = elementStiffness + ...
            (strainDisplacement.' * energyWeight * elasticity * strainDisplacement) * ...
            (weights(pointIndex) * determinant);
    end
end

function B = tet10BMatrix(gradients)
%TET10BMATRIX Map 30 nodal displacements to [exx eyy ezz exy eyz exz].
% Shear rows include 1/2 because the strain vector stores tensor shear.
    B = zeros(6, 30);
    for node = 1:10
        x = gradients(node, 1);
        y = gradients(node, 2);
        z = gradients(node, 3);
        columns = 3 * node - 2 : 3 * node;
        B(:, columns) = [x 0 0; 0 y 0; 0 0 z; ...
            0.5 * y 0.5 * x 0; 0 0.5 * z 0.5 * y; ...
            0.5 * z 0 0.5 * x];
    end
end
