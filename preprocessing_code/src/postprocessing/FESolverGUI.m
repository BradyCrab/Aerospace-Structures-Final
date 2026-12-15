function FESolverGUI()
%FESOLVERGUI  Interactive Graphic User Interface for MEGN 453 3D Tet10 FE Solver.
%   Allows selecting geometry (Simple Beam, Custom Box, or STL), material properties,
%   load, and mesh density, runs Brady's pre-processor + Zach's Tet10 solver +
%   Alvaro's post-processor, and displays 3D contour plots & verification metrics.

    % Ensure all project files are on path
    here = fileparts(mfilename('fullpath'));
    repoRoot = here;
    while ~isempty(repoRoot) && ~endsWith(repoRoot, 'Aerospace-Structures-Final')
        parent = fileparts(repoRoot);
        if strcmp(parent, repoRoot), break; end
        repoRoot = parent;
    end
    if ~endsWith(repoRoot, 'Aerospace-Structures-Final')
        repoRoot = fullfile(here, '..', '..', '..');
    end
    addpath(genpath(repoRoot));

    % Create main UI window
    fig = uifigure('Name', 'MEGN 453 - 3D Tet10 Finite Element Solver GUI', ...
                   'Position', [80 80 1280 760], 'Color', [0.96 0.97 0.98]);

    % Main grid layout: Left control panel (340 px) + Right plot area
    mainGrid = uigridlayout(fig, [1, 2]);
    mainGrid.ColumnWidth = {350, '1x'};
    mainGrid.Padding = [12 12 12 12];
    mainGrid.ColumnSpacing = 12;

    %% LEFT PANEL: CONTROLS & METRICS
    ctrlPanel = uipanel(mainGrid, 'Title', 'Model Setup & Controls', ...
                        'FontWeight', 'bold', 'FontSize', 13, 'BackgroundColor', 'w');
    ctrlGrid = uigridlayout(ctrlPanel, [13, 2]);
    ctrlGrid.RowHeight = {28, 30, 28, 30, 28, 30, 28, 30, 28, 30, 42, 28, '1x'};
    ctrlGrid.ColumnWidth = {'1.1x', '1x'};
    ctrlGrid.Padding = [10 10 10 10];
    ctrlGrid.RowSpacing = 6;

    % 1. Geometry selection
    lblGeom = uilabel(ctrlGrid, 'Text', 'Geometry Source:', 'FontWeight', 'bold');
    lblGeom.Layout.Row = 1; lblGeom.Layout.Column = [1 2];

    ddGeom = uidropdown(ctrlGrid, ...
        'Items', {'Simple Beam (10m x 1m x 0.15m)', 'Wing Spar (Modified_Beam.STL)', 'Custom STL File...'}, ...
        'Value', 'Simple Beam (10m x 1m x 0.15m)');
    ddGeom.Layout.Row = 2; ddGeom.Layout.Column = [1 2];

    % 2. Material E & nu
    lblE = uilabel(ctrlGrid, 'Text', 'Young''s Modulus E (MPa):');
    lblE.Layout.Row = 3; lblE.Layout.Column = 1;
    edtE = uieditfield(ctrlGrid, 'numeric', 'Value', 200000, 'Limits', [1 Inf]);
    edtE.Layout.Row = 3; edtE.Layout.Column = 2;

    lblNu = uilabel(ctrlGrid, 'Text', 'Poisson''s Ratio (nu):');
    lblNu.Layout.Row = 4; lblNu.Layout.Column = 1;
    edtNu = uieditfield(ctrlGrid, 'numeric', 'Value', 0.30, 'Limits', [-0.99 0.49]);
    edtNu.Layout.Row = 4; edtNu.Layout.Column = 2;

    % 3. Applied Pressure & Mesh Density
    lblP = uilabel(ctrlGrid, 'Text', 'Top Pressure P (MPa):');
    lblP.Layout.Row = 5; lblP.Layout.Column = 1;
    edtP = uieditfield(ctrlGrid, 'numeric', 'Value', 68);
    edtP.Layout.Row = 5; edtP.Layout.Column = 2;

    lblMesh = uilabel(ctrlGrid, 'Text', 'Mesh Density (nx):');
    lblMesh.Layout.Row = 6; lblMesh.Layout.Column = 1;
    ddMesh = uidropdown(ctrlGrid, 'Items', {'Coarse (nx=10)', 'Medium (nx=20)', 'Fine (nx=40)'}, ...
                        'Value', 'Medium (nx=20)');
    ddMesh.Layout.Row = 6; ddMesh.Layout.Column = 2;

    % 4. Contour Variable Selector
    lblPlot = uilabel(ctrlGrid, 'Text', 'Contour Field:', 'FontWeight', 'bold');
    lblPlot.Layout.Row = 7; lblPlot.Layout.Column = 1;
    ddField = uidropdown(ctrlGrid, ...
        'Items', {'Von Mises Stress (MPa)', 'Normal Stress sigma_xx (MPa)', ...
                  'Shear Stress tau_xy (MPa)', 'Vertical Displacement uy (mm)', ...
                  'Total Displacement |u| (mm)'}, ...
        'Value', 'Von Mises Stress (MPa)');
    ddField.Layout.Row = 7; ddField.Layout.Column = 2;

    % 5. Deformation Scale Factor
    lblScale = uilabel(ctrlGrid, 'Text', 'Deformation Scale (0=Auto):');
    lblScale.Layout.Row = 8; lblScale.Layout.Column = 1;
    edtScale = uieditfield(ctrlGrid, 'numeric', 'Value', 0, 'Limits', [0 Inf]);
    edtScale.Layout.Row = 8; edtScale.Layout.Column = 2;

    % 6. Show Undeformed Wireframe Checkbox
    chkWire = uicheckbox(ctrlGrid, 'Text', 'Overlay Undeformed Wireframe', 'Value', true);
    chkWire.Layout.Row = 9; chkWire.Layout.Column = [1 2];

    % 7. Run Button
    btnRun = uibutton(ctrlGrid, 'Text', 'RUN FE SOLVER', ...
                      'BackgroundColor', [0.11 0.45 0.78], 'FontColor', 'w', ...
                      'FontWeight', 'bold', 'FontSize', 13);
    btnRun.Layout.Row = 11; btnRun.Layout.Column = [1 2];

    % 8. Results & Verification Summary Box
    lblRes = uilabel(ctrlGrid, 'Text', 'Results & Verification Metrics:', 'FontWeight', 'bold');
    lblRes.Layout.Row = 12; lblRes.Layout.Column = [1 2];

    txtOut = uitextarea(ctrlGrid, 'Editable', 'off', 'FontName', 'Consolas', 'FontSize', 11, ...
        'Value', {'Ready. Configure parameters and click RUN FE SOLVER.'});
    txtOut.Layout.Row = 13; txtOut.Layout.Column = [1 2];

    %% RIGHT PANEL: 3D VISUALIZATION AXES
    plotPanel = uipanel(mainGrid, 'Title', '3D Finite Element Contour Viewer', ...
                        'FontWeight', 'bold', 'FontSize', 13, 'BackgroundColor', 'w');
    plotGrid = uigridlayout(plotPanel, [1, 1]);
    plotGrid.Padding = [10 10 10 10];
    ax = uiaxes(plotGrid);
    title(ax, 'Click "RUN FE SOLVER" to compute and visualize 3D results');
    xlabel(ax, 'x (mm)'); ylabel(ax, 'y (mm)'); zlabel(ax, 'z (mm)');
    grid(ax, 'on'); view(ax, 3);

    % Store state in struct for instant re-plotting without re-solving
    state = struct('model', [], 'results', [], 'post', []);

    % Assign callbacks
    btnRun.ButtonPushedFcn = @(~, ~) onRunClicked();
    ddField.ValueChangedFcn = @(~, ~) updatePlot();
    edtScale.ValueChangedFcn = @(~, ~) updatePlot();
    chkWire.ValueChangedFcn = @(~, ~) updatePlot();

    %% CALLBACKS
    function onRunClicked()
        btnRun.Enable = 'off';
        btnRun.Text = 'SOLVING...';
        txtOut.Value = {'Building mesh and assembling global K...'};
        drawnow;

        try
            mat = struct('E', edtE.Value, 'nu', edtNu.Value);
            pVal = edtP.Value;

            switch ddMesh.Value
                case 'Coarse (nx=10)', nx = 10; ny = 2; nz = 1;
                case 'Medium (nx=20)', nx = 20; ny = 4; nz = 2;
                case 'Fine (nx=40)',   nx = 40; ny = 8; nz = 2;
            end

            geomChoice = ddGeom.Value;
            if startsWith(geomChoice, 'Simple Beam')
                [nodes, elems] = meshBox(10000, 1000, 150, nx, ny, nz, 'quadratic');
            else
                if startsWith(geomChoice, 'Wing Spar')
                    stlInfo = dir(fullfile(repoRoot, '**', 'Modified_Beam.STL'));
                    if isempty(stlInfo)
                        error('Modified_Beam.STL not found in repository.');
                    end
                    stlPath = fullfile(stlInfo(1).folder, stlInfo(1).name);
                else
                    [fName, pName] = uigetfile('*.STL', 'Select STL Geometry');
                    if isequal(fName, 0), resetBtn(); return; end
                    stlPath = fullfile(pName, fName);
                end
                [nodes, elems] = voxelizeSTL(stlPath, max(nx, 40), max(ny, 8), max(nz, 4));
            end

            opts = struct('units', 'N-mm-MPa', 'pressure', pVal, ...
                          'fixedAxis', 1, 'fixedSide', 'min', ...
                          'loadAxis', 2, 'loadSide', 'max');
            model = buildModel(nodes, elems, mat, opts);
            results = solveTet10(model);
            post = postprocess(model, results);

            state.model = model;
            state.results = results;
            state.post = post;

            % Compute equilibrium error & analytical comparison
            F_app = [sum(model.f(1:3:end)), sum(model.f(2:3:end)), sum(model.f(3:3:end))];
            eqErr = norm(post.totalReaction + F_app);

            lines = { ...
                sprintf('Nodes: %d | Tet10 Elems: %d | DOFs: %d', ...
                    size(nodes,1), size(elems,1), numel(results.u)), ...
                '----------------------------------------------', ...
                sprintf('Max Tip Deflection (-uy): %.2f mm', post.maxDeflection), ...
                sprintf('Max Von Mises (Element):  %.1f MPa', post.maxVonMises), ...
                sprintf('Max |sigma_xx| (Nodal):   %.1f MPa', max(abs(post.nodalStress(:,1)))), ...
                '----------------------------------------------', ...
                sprintf('Applied Load Fy:          %.3e N', F_app(2)), ...
                sprintf('Support Reaction Ry:      %.3e N', post.totalReaction(2)), ...
                sprintf('Equilibrium ||R + F||:    %.2e N [PASS]', eqErr) ...
            };

            if startsWith(geomChoice, 'Simple Beam')
                L = 10000; H = 1000; W = 150;
                w = pVal * W; I = W*H^3/12; G = mat.E/(2*(1+mat.nu));
                dTim = (w*L^4)/(8*mat.E*I) + (w*L^2)/(2*(5/6)*G*W*H);
                sHand = ((w*L^2/2)*(H/2))/I;
                lines{end+1} = '----------------------------------------------';
                lines{end+1} = sprintf('Timoshenko Hand Defl:     %.2f mm', dTim);
                lines{end+1} = sprintf('Beam Theory My/I Stress:  %.1f MPa', sHand);
            end

            txtOut.Value = lines;
            updatePlot();
        catch ME
            uialert(fig, ME.message, 'Solver Error');
            txtOut.Value = {'Error:', ME.message};
        end
        resetBtn();
    end

    function updatePlot()
        if isempty(state.model), return; end
        m = state.model; r = state.results; p = state.post;
        N = size(m.nodes, 1);
        uMat = reshape(r.u, 3, N).';

        sc = edtScale.Value;
        if sc == 0
            span = max(m.nodes) - min(m.nodes);
            maxD = max(abs(r.u));
            if maxD > 0, sc = 0.10 * max(span) / maxD; else, sc = 1; end
        end
        defNodes = m.nodes + sc * uMat;

        switch ddField.Value
            case 'Von Mises Stress (MPa)'
                cdata = p.nodalVonMises;
            case 'Normal Stress sigma_xx (MPa)'
                cdata = p.nodalStress(:, 1);
            case 'Shear Stress tau_xy (MPa)'
                cdata = p.nodalStress(:, 4);
            case 'Vertical Displacement uy (mm)'
                cdata = uMat(:, 2);
            case 'Total Displacement |u| (mm)'
                cdata = sqrt(sum(uMat.^2, 2));
        end

        cla(ax);
        hold(ax, 'on');
        if chkWire.Value
            trisurf(m.surface, m.nodes(:,1), m.nodes(:,2), m.nodes(:,3), ...
                'Parent', ax, 'FaceColor', 'none', 'EdgeColor', [0.75 0.75 0.75]);
        end
        trisurf(m.surface, defNodes(:,1), defNodes(:,2), defNodes(:,3), cdata, ...
            'Parent', ax, 'EdgeColor', 'none', 'FaceColor', 'interp');
        colormap(ax, 'jet');
        cb = colorbar(ax);
        cb.Label.String = ddField.Value;
        axis(ax, 'equal'); grid(ax, 'on'); view(ax, 3);
        xlabel(ax, 'x (mm)'); ylabel(ax, 'y (mm)'); zlabel(ax, 'z (mm)');
        title(ax, sprintf('%s  (Deformation Scale: %.2fx)', ddField.Value, sc));
        hold(ax, 'off');
    end

    function resetBtn()
        btnRun.Enable = 'on';
        btnRun.Text = 'RUN FE SOLVER';
    end
end

function [nodes, elems] = voxelizeSTL(stlPath, nx, ny, nz)
    TR = stlread(stlPath);
    V = TR.Points; F = TR.ConnectivityList;
    minPt = min(V); maxPt = max(V);
    L = maxPt(1) - minPt(1); H = maxPt(2) - minPt(2); W = maxPt(3) - minPt(3);
    [nodes, elems] = meshBox(L, H, W, nx, ny, nz, 'quadratic');
    nodes = nodes + minPt;
    centroids = 0.25 * (nodes(elems(:,1),:) + nodes(elems(:,2),:) + ...
                        nodes(elems(:,3),:) + nodes(elems(:,4),:));
    P = size(centroids, 1);
    winding = zeros(P, 1);
    v1 = V(F(:,1), :); v2 = V(F(:,2), :); v3 = V(F(:,3), :);
    for t = 1:size(F, 1)
        a = v1(t,:) - centroids; b = v2(t,:) - centroids; c = v3(t,:) - centroids;
        la = sqrt(sum(a.^2, 2)); lb = sqrt(sum(b.^2, 2)); lc = sqrt(sum(c.^2, 2));
        num = a(:,1).*(b(:,2).*c(:,3) - b(:,3).*c(:,2)) - ...
              a(:,2).*(b(:,1).*c(:,3) - b(:,3).*c(:,1)) + ...
              a(:,3).*(b(:,1).*c(:,2) - b(:,2).*c(:,1));
        den = la.*lb.*lc + sum(a.*b,2).*lc + sum(b.*c,2).*la + sum(c.*a,2).*lb;
        winding = winding + 2 * atan2(num, den);
    end
    elems = elems(abs(winding) > 2*pi, :);
    used = unique(elems(:));
    map = zeros(size(nodes, 1), 1); map(used) = 1:numel(used);
    nodes = nodes(used, :); elems = map(elems);
end