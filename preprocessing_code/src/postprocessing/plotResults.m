function plotResults(model, results, post, scaleFactor)
%PLOTRESULTS  3D contour plots of deformed beam/spar: Von Mises, sigma_xx, and uy.
%
%   plotResults(model, results, post)
%   plotResults(model, results, post, scaleFactor)

    if nargin < 4 || isempty(scaleFactor)
        % Auto-scale deformation to ~10% of beam length so bending is clearly visible
        span = max(model.nodes) - min(model.nodes);
        maxDisp = max(abs(results.u));
        if maxDisp > 0
            scaleFactor = 0.10 * max(span) / maxDisp;
        else
            scaleFactor = 1;
        end
    end

    N = size(model.nodes, 1);
    uMat = reshape(results.u, 3, N).';
    deformedNodes = model.nodes + scaleFactor * uMat;
    surfFaces = model.surface;

    figure('Name', 'FE Post-Processing Results', 'Color', 'w', 'Position', [100 100 1200 750]);

    % 1. Von Mises Stress (MPa)
    subplot(2, 2, 1);
    trisurf(surfFaces, deformedNodes(:,1), deformedNodes(:,2), deformedNodes(:,3), ...
        post.nodalVonMises, 'EdgeColor', 'none', 'FaceColor', 'interp');
    colormap(gca, 'jet'); colorbar;
    axis equal; grid on; view(3);
    title(sprintf('Von Mises Stress (MPa) [Scale: %.2fx]', scaleFactor));
    xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');

    % 2. Normal Bending Stress sigma_xx (MPa)
    subplot(2, 2, 2);
    trisurf(surfFaces, deformedNodes(:,1), deformedNodes(:,2), deformedNodes(:,3), ...
        post.nodalStress(:,1), 'EdgeColor', 'none', 'FaceColor', 'interp');
    colormap(gca, 'jet'); colorbar;
    axis equal; grid on; view(3);
    title('Normal Stress \sigma_{xx} (MPa)');
    xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');

    % 3. Vertical Displacement uy (mm)
    subplot(2, 2, 3);
    trisurf(surfFaces, deformedNodes(:,1), deformedNodes(:,2), deformedNodes(:,3), ...
        uMat(:,2), 'EdgeColor', 'none', 'FaceColor', 'interp');
    colormap(gca, 'jet'); colorbar;
    axis equal; grid on; view(3);
    title(sprintf('Vertical Displacement u_y (mm) [Max: %.1f mm]', post.maxDeflection));
    xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');

    % 4. Undeformed Wireframe vs Deformed Shape
    subplot(2, 2, 4);
    hold on;
    trisurf(surfFaces, model.nodes(:,1), model.nodes(:,2), model.nodes(:,3), ...
        'FaceColor', 'none', 'EdgeColor', [0.7 0.7 0.7]);
    trisurf(surfFaces, deformedNodes(:,1), deformedNodes(:,2), deformedNodes(:,3), ...
        post.nodalVonMises, 'EdgeColor', 'k', 'EdgeAlpha', 0.15, 'FaceColor', 'interp');
    colormap(gca, 'jet'); colorbar;
    axis equal; grid on; view(3);
    title('Undeformed (Gray) vs Deformed Mesh');
    xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
    hold off;
end