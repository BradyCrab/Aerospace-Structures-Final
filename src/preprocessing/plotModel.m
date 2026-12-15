function plotModel(model)
%PLOTMODEL  Show the mesh surface with fixed nodes (red) and loaded nodes (blue).

figure; hold on;
trisurf(model.surface, model.nodes(:, 1), model.nodes(:, 2), model.nodes(:, 3), ...
    'FaceColor', [0.85 0.88 0.95], 'EdgeColor', [0.4 0.4 0.5], 'FaceAlpha', 0.6);
fx = model.nodes(model.bc.fixedNodes, :);
ld = model.nodes(model.load.nodes, :);
plot3(fx(:, 1), fx(:, 2), fx(:, 3), 'r.', 'MarkerSize', 14);
plot3(ld(:, 1), ld(:, 2), ld(:, 3), 'b.', 'MarkerSize', 10);
axis equal; grid on; view(3);
xlabel('x'); ylabel('y'); zlabel('z');
title(sprintf('%d nodes, %d %s elements  (red = fixed, blue = loaded)', ...
    size(model.nodes, 1), size(model.elems, 1), model.elemType));
legend({'surface', 'fixed nodes', 'loaded nodes'}, 'Location', 'best');
hold off;
end
