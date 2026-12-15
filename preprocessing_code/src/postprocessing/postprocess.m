function post = postprocess(model, results)
%POSTPROCESS  Recover strains, stresses, von Mises stress, and reactions for Tet10.
%
%   post = postprocess(model, results)
%
%   Inputs:
%     model   : struct from buildModel (nodes, elems, mat, bc, f, surface)
%     results : struct from solveTet10 (u, K, f)
%
%   Outputs (struct 'post'):
%     .strain         (E x 6) element centroid strains [exx eyy ezz exy eyz exz]
%     .stress         (E x 6) element centroid stresses [sxx syy szz txy tyz txz] (MPa)
%     .vonMises       (E x 1) element centroid von Mises stress (MPa)
%     .nodalVonMises  (N x 1) nodal averaged von Mises stress (MPa) for plotting
%     .nodalStress    (N x 6) nodal averaged stress tensor (MPa)
%     .reactions      (3N x 1) global reaction force vector R = K*u - f (N)
%     .totalReaction  (1 x 3) sum of reactions at fixed DOFs [Rx, Ry, Rz] (N)
%     .maxDeflection  scalar, max downward deflection (-uy) in mm
%     .maxVonMises    scalar, max element von Mises stress in MPa

    nodes = model.nodes;
    elems = model.elems;
    u = results.u;
    N = size(nodes, 1);
    E_count = size(elems, 1);

    % 1. Constitutive matrix D (tensor shear strain convention, matching solveTet10)
    D = buildElasticityMatrix(model.mat.E, model.mat.nu);

    % 2. Evaluate strain and stress at the centroid of each Tet10 element
    %    Centroid in barycentric coordinates: L1 = L2 = L3 = L4 = 0.25 -> r=s=t=0.25
    [~, dN_nat] = tet10ShapeDerivatives(0.25, 0.25, 0.25);

    strain = zeros(E_count, 6);
    stress = zeros(E_count, 6);
    vonMises = zeros(E_count, 1);

    nodalStressSum = zeros(N, 6);
    nodalCount = zeros(N, 1);

    for e = 1:E_count
        nodeIds = elems(e, :);
        coords = nodes(nodeIds, :);
        dofs = reshape([3*nodeIds - 2; 3*nodeIds - 1; 3*nodeIds], [], 1);
        ue = u(dofs);

        % Jacobian and global derivatives
        J = coords.' * dN_nat;
        dN_global = dN_nat / J;
        B = buildBMatrix(dN_global);

        % Strain and stress at centroid
        eps_e = (B * ue).';
        sig_e = (D * eps_e.').';

        strain(e, :) = eps_e;
        stress(e, :) = sig_e;

        % Von Mises stress (sig_e uses physical shear stresses txy, tyz, txz)
        sxx = sig_e(1); syy = sig_e(2); szz = sig_e(3);
        txy = sig_e(4); tyz = sig_e(5); txz = sig_e(6);
        vm = sqrt(0.5 * ((sxx - syy)^2 + (syy - szz)^2 + (szz - sxx)^2 + ...
                         6 * (txy^2 + tyz^2 + txz^2)));
        vonMises(e) = vm;

        % Accumulate for nodal averaging (across all 10 nodes of the element)
        nodalStressSum(nodeIds, :) = nodalStressSum(nodeIds, :) + repmat(sig_e, 10, 1);
        nodalCount(nodeIds) = nodalCount(nodeIds) + 1;
    end

    % 3. Nodal averaged stresses and nodal von Mises
    nodalCount(nodalCount == 0) = 1;
    nodalStress = nodalStressSum ./ nodalCount;
    nodalVonMises = sqrt(0.5 * ((nodalStress(:,1) - nodalStress(:,2)).^2 + ...
                                (nodalStress(:,2) - nodalStress(:,3)).^2 + ...
                                (nodalStress(:,3) - nodalStress(:,1)).^2 + ...
                                6 * (nodalStress(:,4).^2 + nodalStress(:,5).^2 + nodalStress(:,6).^2)));

    % 4. Reactions and summary metrics
    reactions = results.K * u - results.f;
    fixedDofs = model.bc.fixedDofs;
    R_fixed = zeros(3*N, 1);
    R_fixed(fixedDofs) = reactions(fixedDofs);
    totalReaction = [sum(R_fixed(1:3:end)), sum(R_fixed(2:3:end)), sum(R_fixed(3:3:end))];

    uy = u(2:3:end);
    maxDeflection = max(-uy);
    maxVonMises = max(vonMises);

    % Pack output struct
    post.strain = strain;
    post.stress = stress;
    post.vonMises = vonMises;
    post.nodalVonMises = nodalVonMises;
    post.nodalStress = nodalStress;
    post.reactions = reactions;
    post.totalReaction = totalReaction;
    post.maxDeflection = maxDeflection;
    post.maxVonMises = maxVonMises;
end

function D = buildElasticityMatrix(E, nu)
    G = E / (2 * (1 + nu));
    lambda = E * nu / ((1 + nu) * (1 - 2 * nu));
    D = zeros(6, 6);
    D(1:3, 1:3) = lambda;
    D(1, 1) = D(1, 1) + 2 * G;
    D(2, 2) = D(2, 2) + 2 * G;
    D(3, 3) = D(3, 3) + 2 * G;
    D(4, 4) = 2 * G;
    D(5, 5) = 2 * G;
    D(6, 6) = 2 * G;
end

function [N, dN] = tet10ShapeDerivatives(r, s, t)
    L = [1 - r - s - t, r, s, t];
    dL = [-1 -1 -1; 1 0 0; 0 1 0; 0 0 1];
    N = zeros(10, 1);
    dN = zeros(10, 3);
    for v = 1:4
        N(v) = L(v) * (2 * L(v) - 1);
        dN(v, :) = (4 * L(v) - 1) * dL(v, :);
    end
    edges = [1 2; 2 3; 3 1; 1 4; 2 4; 3 4];
    for e = 1:6
        i = edges(e, 1); j = edges(e, 2);
        N(4 + e) = 4 * L(i) * L(j);
        dN(4 + e, :) = 4 * (L(i) * dL(j, :) + L(j) * dL(i, :));
    end
end

function B = buildBMatrix(gradN)
    B = zeros(6, 30);
    for node = 1:10
        gx = gradN(node, 1);
        gy = gradN(node, 2);
        gz = gradN(node, 3);
        cols = 3*node - 2 : 3*node;
        B(:, cols) = [gx 0 0; 0 gy 0; 0 0 gz; ...
                      0.5*gy 0.5*gx 0; 0 0.5*gz 0.5*gy; 0.5*gz 0 0.5*gx];
    end
end