classdef fig_maps
%FIG_MAPS Eta paper, figures: maps on the cortex and in the volume (Figures 7, 8, S1, S2, S4-S10).
%   Static methods, one per step, called as fig_maps.<name>(config, ...); help fig_maps.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function cortex(config, options)
        %CORTEX Figures 7 and S4: cortical R1 of the eight protocols for the five models, on the inflated surface.
        %   fig_maps.cortex(config)
        %   fig_maps.cortex(config, Name, Value)
        %
        %   Draws, for one subject, both inflated hemispheres (FreeSurfer average, merged mesh, seen from the left and
        %   rotated as in Ruijters et al. 2025, Figure 4) in a grid: rows A900-E900 (C900 surface, session 1), A600-C600
        %   (C600 surface, session 2) and the vertex-wise SD over all eight; columns the models M0 (B1+ = 1, eta 0.96),
        %   MB (Sa2RAGE B1+, eta 0.96), MBc (Sa2RAGE B1+, eta 0.84: the best single constant eta for GM and WM together,
        %   Figure 4), M0E (B1+ = 1, eta(R1)) and ME (Sa2RAGE B1+, eta(R1)). R1 at the equi-volume mid-GM depth, 6 mm on
        %   the surface, curvature trend removed (er1.cortex_maps.cortical_surfaces). Medial wall grey. Same window in
        %   every R1 panel and every SD panel. Also writes the median over the cortex of each panel (caption and text
        %   numbers).
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subject'     the subject (default 'sub-02')
        %     'Window'      R1 window [s^-1] (default [0.60 0.85])
        %     'SDWindow'    SD window [s^-1] (default [0 0.05])
        %     'View'        view angles (default [-67 16])
        %     'Name'        file name ('' (default): eta_fig_cortex for sub-02, eta_si_cortex_<sub> otherwise)
        %
        %   Outputs (files)
        %     figures/<Name>.{pdf,png}, results/cortex_<sub>.json
        %
        %   Reads: <out>/cat12/<sub>/[ses-2_C600/]surf/s6.mesh.curvcor.R1EqVol050_<protocol>_<model>.gii
        %   (er1.cortex_maps.cortical_surfaces); CAT12 templates_surfaces (mesh.inflated.freesurfer.gii, lh.mask,
        %   rh.mask).
        %
        %   See also er1.cortex_maps.cortical_surfaces.

        arguments
            config (1, 1) struct           = er1.config.setup()
            options.Subject (1, :) char    = 'sub-02'
            options.Window (1, 2) double   = [0.60 0.85]
            options.SDWindow (1, 2) double = [0 0.05]
            options.View (1, 2) double     = [-67 16]
            options.Name (1, :) char       = ''
        end
        if isempty(options.Name)
            options.Name = 'eta_fig_cortex';
            if ~strcmp(options.Subject, 'sub-02')
                options.Name = ['eta_si_cortex_' options.Subject];
            end
        end
        addpath(config.spm, fullfile(config.spm, 'toolbox', 'CAT'));
        style     = er1.fig.style();
        fwhm      = 6;                                                % surface smoothing of the maps read [mm]
        models    = {'M0', 'MB', 'MBc', 'M0E', 'ME'};
        rowLabels = {{'$B^+_{1,\mathrm{nom}}$', '$\eta_{96}$'}, {'$B^+_{1,\mathrm{corr}}$', '$\eta_{96}$'}, ...
            {'$B^+_{1,\mathrm{corr}}$', '$\eta_{84}$'}, {'$B^+_{1,\mathrm{nom}}$', '$\eta_{R_1}$'}, ...
            {'$B^+_{1,\mathrm{corr}}$', '$\eta_{R_1}$'}};

        % series, one cell each: {kind, surface set (Tag of er1.cortex_maps.cortical_surfaces), protocol, label, key};
        % the SD series is the vertex-wise SD over the R1 series whose numbers are its third entry (1:8: all eight)
        R1Columns = @(tag, protocolNames) cellfun(@(protocolName) ...
            {'R1', tag, protocolName, er1.fig.protocol_label(protocolName), protocolName}, protocolNames, ...
            'UniformOutput', false);
        columns   = [R1Columns('', {'A900', 'B900', 'C900', 'D900', 'E900'}), ...
            R1Columns('ses-2_C600', {'A600', 'B600', 'C600'}), {{'SD', '', 1:8, 'SD, all', 'SDall'}}];

        % surface samples on the average mesh (both hemispheres, left then right), cortex mask of the template
        templateFolder = fullfile(config.spm, 'toolbox', 'CAT', 'templates_surfaces');
        mesh           = gifti(fullfile(templateFolder, 'mesh.inflated.freesurfer.gii'));
        vertices       = double(mesh.vertices);
        faces          = double(mesh.faces);
        nVertices      = size(vertices, 1);
        cortex         = [read_mask(fullfile(templateFolder, 'lh.mask'))
            read_mask(fullfile(templateFolder, 'rh.mask'))];
        isSD           = cellfun(@(column) strcmp(column{1}, 'SD'), columns);
        % surfaceData{model, series}: one value per vertex; the R1 series are read, the SD series computed from them
        surfaceData    = cell(numel(models), numel(columns));
        for i = 1:numel(models)
            for j = find(~isSD)
                surfaceFolder     = fullfile(config.work, 'cat12', options.Subject, columns{j}{2}, 'surf');
                file              = sprintf('s%g.mesh.curvcor.R1EqVol050_%s_%s.gii', fwhm, columns{j}{3}, models{i});
                surface           = gifti(fullfile(surfaceFolder, file));
                surfaceData{i, j} = double(surface.cdata(1:nVertices));
            end
            for j = find(isSD)
                surfaceData{i, j} = std(cell2mat(surfaceData(i, columns{j}{3})), 0, 2);
            end
        end
        colourMap = er1.fig.batlow();                                     % R1 panels
        sdMap     = parula(256);                                          % SD panels, as in the 2D-LUT paper

        % render every panel into an image (medial wall and missing values grey)
        grey         = [0.82 0.82 0.80];
        imageData    = cell(size(surfaceData));
        renderFigure = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 900 700]);
        for k = 1:numel(surfaceData)
            % window and colour map of the panel's series; values outside the window take the end colours
            [~, j]        = ind2sub(size(surfaceData), k);
            displayWindow = options.Window;
            colours       = colourMap;
            if isSD(j)
                displayWindow = options.SDWindow;
                colours       = sdMap;
            end
            values = surfaceData{k};
            scaled = min(max((values - displayWindow(1)) / diff(displayWindow), 0), 1);
            colour = colours(1 + round(scaled * (size(colours, 1) - 1)), :);
            colour(~cortex | ~isfinite(values), :) = repmat(grey, nnz(~cortex | ~isfinite(values)), 1);
            % the inflated mesh with interpolated vertex colours, lit from the camera, printed to an image
            clf(renderFigure);
            axPanel = axes(renderFigure, 'Position', [0 0 1 1]);
            patch(axPanel, 'Vertices', vertices, 'Faces', faces, 'FaceVertexCData', colour, 'FaceColor', 'interp', ...
                'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.45, 'DiffuseStrength', 0.6, ...
                'SpecularStrength', 0.05);
            axis(axPanel, 'equal', 'off');
            view(axPanel, options.View);
            camlight(axPanel, 'headlight');
            imageData{k} = crop_white(print(renderFigure, '-RGBImage', '-r150'));
        end
        close(renderFigure);

        % compose: series in rows, models in columns
        compose_rotated(config, options, imageData, columns, rowLabels, colourMap, sdMap, style);

        % numbers: median over the cortex per panel
        result = struct('subject', options.Subject, 'window', options.Window, 'sdWindow', options.SDWindow);
        for i = 1:numel(models)
            for j = 1:numel(columns)
                values = surfaceData{i, j};
                result.median.(models{i}).(columns{j}{5}) = median(values(cortex & isfinite(values)));
            end
        end
        writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', ...
            sprintf('cortex_%s.json', options.Subject)));
        end

        function volume(config, options)
        %VOLUME Figures 8 and S5-S9: R1 of the protocols for the models in one sagittal slice, and their SD.
        %   fig_maps.volume(config)
        %   fig_maps.volume(config, Name, Value)
        %
        %   The volume counterpart of fig_maps.cortex: rows the protocols of a set and, last, their voxel-wise SD;
        %   columns the models M0 (B1+ = 1, eta 0.96), MB (Sa2RAGE B1+, eta 0.96), MBc (Sa2RAGE B1+, eta 0.84), M0E
        %   (B1+ = 1, eta(R1)) and ME (Sa2RAGE B1+, eta(R1)). One sagittal slice, within GM + WM + CSF of the CAT12
        %   segmentation of the reference ME map, covered by every protocol. R1 panels unsmoothed; the SD row as
        %   er1.cortex_maps.sd_volumes wrote it (each map smoothed 6 mm within the brain first, as the 6 mm on the
        %   surface).
        %
        %   Inputs
        %     config           struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Set'            '900' (default: A-E900 in the C900 grid of session 1) or '600' (A-C600 in the C600 grid
        %                      of session 2)
        %     'Subject'        the subject (default 'sub-02')
        %     'X'              world x of the slice [mm] (default -5; the same X lies at different distances from the
        %                      midline in different subjects)
        %     'MidlineDist'    if given, the sagittal slice whose brain voxels lie at this median signed distance [mm,
        %                      negative = left] from the midsagittal plane fitted to the left/right cortical labels;
        %                      overrides X; -9 matches sub-02 at X = -5 in the 600 grid (default NaN)
        %     'Window'         R1 window [s^-1] (default [0.7 1.6]: WM and deep structures; GM is shown on the surface)
        %     'SDWindow'       SD window [s^-1] (default [0 0.05])
        %     'Name'           file name ('' (default): eta_fig_volume900 for Figure 8, eta_si_volume<Set>[_<sub>]
        %                      otherwise)
        %
        %   Outputs (files)
        %     figures/<Name>.{pdf,png}, results/volume<Set>_<sub>.json (median SD in the brain per model)
        %
        %   Reads: <out>/cat12/<sub>/[ses-2_C600/]vol/R1_<protocol>_<model>.nii (er1.cortex_maps.cortical_surfaces) and
        %   s6SD<Set>CSF_<model>.nii (er1.cortex_maps.sd_volumes).
        %
        %   See also er1.cortex_maps.sd_volumes, fig_maps.cortex.

        arguments
            config (1, 1) struct                                             = er1.config.setup()
            options.Set (1, :) char {mustBeMember(options.Set, {'900', '600'})} = '900'
            options.Subject (1, :) char       = 'sub-02'
            options.X (1, 1) double           = -5
            options.MidlineDist (1, 1) double = NaN
            options.Window (1, 2) double      = [0.7 1.6]
            options.SDWindow (1, 2) double    = [0 0.05]
            options.Name (1, :) char          = ''
        end
        if isempty(options.Name)                                  % Figure 8: 0.9 mm, sub-02; the others supporting
            options.Name = ['eta_si_volume' options.Set];
            if ~strcmp(options.Subject, 'sub-02')
                options.Name = [options.Name '_' options.Subject];
            elseif strcmp(options.Set, '900')
                options.Name = 'eta_fig_volume900';
            end
        end
        addpath(config.spm);
        style = er1.fig.style();

        % protocols, grid (folder), session and reference of the set
        if strcmp(options.Set, '900')
            protocolNames = {'A900', 'B900', 'C900', 'D900', 'E900'};
            volumeFolder  = fullfile(config.work, 'cat12', options.Subject, 'vol');
            session       = 'ses-1';
            acquisition   = 'C900';
        else                                                   % session 2, in its own C600 grid (no reslicing)
            protocolNames = {'A600', 'B600', 'C600'};
            volumeFolder  = fullfile(config.work, 'cat12', options.Subject, 'ses-2_C600', 'vol');
            session       = 'ses-2';
            acquisition   = 'C600';
        end
        models      = {'M0', 'MB', 'MBc', 'M0E', 'ME'};
        modelLabels = {'$B^+_{1,\mathrm{nom}}$, $\eta_{96}$', '$B^+_{1,\mathrm{corr}}$, $\eta_{96}$', ...
            '$B^+_{1,\mathrm{corr}}$, $\eta_{84}$', '$B^+_{1,\mathrm{nom}}$, $\eta_{R_1}$', ...
            '$B^+_{1,\mathrm{corr}}$, $\eta_{R_1}$'};
        sdFile      = @(model) fullfile(volumeFolder, sprintf('s6SD%sCSF_%s.nii', options.Set, model));

        % slice index: at world x = X, or at MidlineDist from the fitted midsagittal plane
        R1Volume         = spm_vol(fullfile(volumeFolder, sprintf('R1_%s_ME.nii', acquisition)));
        worldCoordinates = R1Volume.mat * [(1:R1Volume.dim(1)); ones(3, R1Volume.dim(1))];
        iSlice           = round(interp1(worldCoordinates(1, :), 1:R1Volume.dim(1), options.X));
        if isfinite(options.MidlineDist)
            labels = er1.data.series_file(config, options.Subject, ...
                [session '/' acquisition], 'neuromorphometrics_dseg');
            iSlice = midline_index(R1Volume, labels, options.MidlineDist);
        end

        % brain mask of the slice (the SD maps are NaN outside the covered brain), cropped with a margin of 3 voxels
        sliceOf     = @(fileName) slice_x(fileName, iSlice);
        mask        = isfinite(sliceOf(sdFile(models{end})));
        pad         = 3;
        rowIndex    = find(any(mask, 2));
        rowIndex    = max(rowIndex(1) - pad, 1):min(rowIndex(end) + pad, size(mask, 1));
        columnIndex = find(any(mask, 1));
        columnIndex = max(columnIndex(1) - pad, 1):min(columnIndex(end) + pad, size(mask, 2));
        mask        = mask(rowIndex, columnIndex);

        % slice images: R1 rows in batlow, the SD row in parula; median SD in the brain per model for the JSON
        colourMap = er1.fig.batlow();
        sdMap     = parula(256);
        nRows     = numel(protocolNames) + 1;
        nColumns  = numel(models);
        imageData = cell(nRows, nColumns);
        result    = struct('subject', options.Subject, 'set', options.Set, 'x', options.X, ...
            'midlineDist', options.MidlineDist, 'sliceIndex', iSlice, 'fwhmSD', 6);
        % slice image of every protocol (rows) and model (columns): R1 in Window, SD in SDWindow, white outside
        for i = 1:nColumns
            for j = 1:nRows
                if j <= numel(protocolNames)
                    sliceImage    = sliceOf(fullfile(volumeFolder, ...
                        sprintf('R1_%s_%s.nii', protocolNames{j}, models{i})));
                    displayWindow = options.Window;
                    colours       = colourMap;
                else
                    fileName      = sdFile(models{i});
                    sliceImage    = sliceOf(fileName);
                    displayWindow = options.SDWindow;
                    colours       = sdMap;
                    volumeData    = spm_read_vols(spm_vol(fileName));
                    result.medianSD.(models{i}) = median(volumeData(isfinite(volumeData)));
                end
                % crop, scale into the window and map to colours
                sliceImage = sliceImage(rowIndex, columnIndex);
                scaled     = min(max((sliceImage - displayWindow(1)) / diff(displayWindow), 0), 1);
                scaled(~isfinite(scaled)) = 0;
                rgb                         = reshape(colours(1 + round(scaled(:) * (size(colours, 1) - 1)), :), ...
                    [size(sliceImage) 3]);
                rgb(repmat(~mask, [1 1 3])) = 1;                % white outside the brain
                imageData{j, i}             = rgb;
            end
        end
        % compose: protocols in rows, models in columns (as fig_maps.cortex), SD row set apart by a small gap;
        % layout in cm: label column at the left, model headers at the top, colour bars at the bottom
        figWidth    = style.width.double;
        aspect      = numel(rowIndex) / numel(columnIndex);
        leftCm      = 1.45;
        headCm      = 0.45;
        barCm       = 1.0;
        gapCm       = 0.15;
        cellCm      = (figWidth - leftCm - 0.05) / nColumns;
        imageHeight = cellCm * aspect;
        figHeight   = headCm + imageHeight * nRows + gapCm + barCm;
        fig         = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 figWidth figHeight]);
        rowLabels   = [cellfun(@er1.fig.protocol_label, protocolNames, 'UniformOutput', false), {'SD'}];
        for i = 1:nColumns
            for j = 1:nRows
                % bottom of the panel (the SD row a gap lower)
                y       = figHeight - headCm - j * imageHeight - gapCm * (j == nRows);
                axPanel = axes(fig, 'Units', 'centimeters', ...
                    'Position', [leftCm + (i - 1) * cellCm, y, cellCm, imageHeight]);
                image(axPanel, imageData{j, i});
                axis(axPanel, 'image', 'off');
                if j == 1
                    text(axPanel, 0.5, 1.0, modelLabels{i}, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
                        'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter, ...
                        'FontSize', style.fontSize.base);
                end
                if i == 1
                    text(axPanel, -0.02, 0.5, rowLabels{j}, 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
                        'VerticalAlignment', 'middle', 'Interpreter', style.interpreter, ...
                        'FontSize', style.fontSize.title);
                end
            end
        end
        % colour bars (normalised units): R1 under the first columns, SD to the right (its FWHM goes in the caption)
        left      = leftCm / figWidth;
        cellWidth = cellCm / figWidth;
        er1.fig.colour_bar(fig, [left + 0.25 * cellWidth, 0.55 / figHeight, 2.5 * cellWidth, 0.2 / figHeight], ...
            colourMap, options.Window, '$R_1$ [s$^{-1}$]', style);
        er1.fig.colour_bar(fig, [left + 3.25 * cellWidth, 0.55 / figHeight, 1.5 * cellWidth, 0.2 / figHeight], ...
            sdMap, options.SDWindow, 'SD [s$^{-1}$]', style);
        fprintf('%s: %.1f x %.1f cm\n', options.Name, figWidth, figHeight);
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', options.Name));
        close(fig);
        jsonFile = fullfile(config.work, 'results', sprintf('volume%s_%s.json', options.Set, options.Subject));
        writelines(jsonencode(result, 'PrettyPrint', true), jsonFile);
        end

        function eta_map(config)
        %ETA_MAP Figure S2: voxel-wise effective inversion efficiency from the five 0.9 mm protocols.
        %   fig_maps.eta_map(config)
        %
        %   Draws, for each subject, a sagittal and an axial slice of the reference series (C900): the B1+-corrected ATR
        %   R1 and the raw and the smoothed (5 mm) eta map of er1.eta_spatial.eta_map. No figure title. Also writes the
        %   median [IQR] of the smoothed map in CSF (c3 > 0.95), GM (c1 > 0.9) and WM (c2 > 0.9) of the reference series
        %   (caption numbers).
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_si_eta_map.{pdf,png}, results/eta_map_ses-1.txt
        %
        %   Reads: derivatives desc-etamap{Raw,Smooth5mm} (er1.eta_spatial.eta_map), ATR1DB1c, R1seg c1-c3 of C900.
        %
        %   See also er1.eta_spatial.eta_map.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        style     = er1.fig.style();
        subjects  = {'sub-01', 'sub-02', 'sub-03'};
        protocols = er1.config.protocols(config, 'Session', 'ses-1');
        protocol  = protocols(strcmp({protocols.name}, 'C900'));
        % C900 of session 1 in every subject; viridis for the eta maps
        viridis   = colour_map([68 1 84; 72 40 120; 62 74 137; 49 104 142; 38 130 142; 31 158 137; 53 183 121; ...
            109 205 89; 180 222 44; 253 231 37] / 255);
        % grid: two rows (sagittal, axial) per subject, three columns (R1, raw eta, smoothed eta)
        figWidth  = 0.75 * style.width.double;                     % three columns at the cell size of the former four
        figHeight = 8.0 * 2.54;
        fig       = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 figWidth figHeight]);
        % panel area in normalised units, and the cell of one panel
        left        = 0.065;
        right       = 0.99;
        top         = 0.96;
        bottom      = 0.08;
        cellWidth   = (right - left) / 3;
        cellHeight  = (top - bottom) / 6;
        labels      = {'reference $R_1$', '$\eta$ raw', '$\eta$ smoothed (5 mm)'};
        summaryText = "Smoothed voxel-wise eta (5 mm) from A900-E900, ses-1 (Sa2RAGE B1+): median [IQR] " + ...
            "per tissue (R1 segmentation of C900)";
        for i = 1:3
            subject = subjects{i};
            % reference R1 (model MB) and the raw and smoothed eta maps (er1.eta_spatial.eta_map)
            maps   = struct( ...
                'R1', er1.data.read(er1.data.derivative(config, subject, protocol, 'ATR1DB1c')), ...
                'raw', er1.data.read(er1.data.output_file(config, subject, protocol, 'etamapRaw', ...
                'Suffix', 'etamap')), ...
                'sm', er1.data.read(er1.data.output_file(config, subject, protocol, 'etamapSmooth5mm', ...
                'Suffix', 'etamap')));
            % mid-sagittal slice and an axial slice 20 voxels above the centre
            x0     = floor(size(maps.R1, 1) / 2) + 1;
            z0     = floor(size(maps.R1, 3) / 2) + 21;
            slices = {@(volume) rot90(squeeze(volume(x0, :, :))), @(volume) rot90(volume(:, :, z0))};
            % per row (slice) and column (map): one panel
            for iRow = 1:2
                currentSlice = slices{iRow};
                head         = currentSlice(maps.R1) > 0;
                fitted       = currentSlice(maps.sm) ~= 0;
                keys         = {'R1', 'raw', 'sm'};
                for j = 1:3
                    position = [left + (j - 1) * cellWidth, top - ((i - 1) * 2 + iRow) * cellHeight, ...
                        cellWidth * 0.98, cellHeight * 0.97];
                    axPanel   = axes(fig, 'Units', 'normalized', 'Position', position);
                    % grey R1 in the head; eta only where the smoothed map was fitted, white elsewhere
                    imageData = double(currentSlice(maps.(keys{j})));
                    mask      = head;
                    if j > 1
                        mask = mask & fitted;
                    end
                    switch j
                        case 1
                            colourLimits = [0 1.6];
                            map          = gray(256);
                        otherwise
                            colourLimits = [0.65 1.0];
                            map          = viridis;
                    end
                    scaled = min(max((imageData - colourLimits(1)) / diff(colourLimits), 0), 1);
                    rgb    = ind2rgb(round(1 + 255 * scaled), map);
                    rgb(repmat(~mask, [1 1 3])) = 1;
                    image(axPanel, rgb);
                    axis(axPanel, 'image', 'off');
                    if i == 1 && iRow == 1
                        title(axPanel, labels{j}, 'Interpreter', style.interpreter, ...
                            'FontSize', style.fontSize.title, 'FontWeight', 'normal');
                    end
                    if j == 1 && iRow == 1
                        text(axPanel, -0.06, 0, sprintf('subject %d', i), 'Units', 'normalized', 'Rotation', 90, ...
                            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8, ...
                            'Interpreter', style.interpreter);
                    end
                end
            end
            % median [IQR] of the smoothed eta per tissue, for the text
            tissueProbability = arrayfun(@(n) er1.data.read(er1.data.tissue_file(config, subject, protocol, n)), ...
                1:3, 'UniformOutput', false);
            masks = {tissueProbability{3} > 0.95, tissueProbability{1} > 0.9, tissueProbability{2} > 0.9};
            names = {'CSF', 'GM', 'WM'};
            row   = strings(1, 3);
            for iTissue = 1:3
                tissueValues = double(maps.sm(masks{iTissue} & maps.sm > 0));
                row(iTissue) = sprintf('%s %.3f [%.3f %.3f]', names{iTissue}, median(tissueValues), ...
                    prctile(tissueValues, 25), prctile(tissueValues, 75));
            end
            summaryText(end + 1) = sprintf('%s: %s', subject, strjoin(row, '; ')); %#ok<AGROW>
        end
        % colour bars {window, map, quantity, left edge} and their ticks (numbers and quantity on one baseline)
        bars = {[0 1.6], gray(256), '$R_1$ [s$^{-1}$]', left + 0.5 * cellWidth - 0.09
            [0.65 1.0], viridis, '$\eta$', left + 2 * cellWidth - 0.09};
        ticks = {0:0.2:1.6, {'0', '', '0.4', '', '', '', '', '', '1.6'}
            0.65:0.05:1.0, {'0.65', '', '0.75', '', '', '0.9', '', '1'}};
        for k = 1:2
            er1.fig.colour_bar(fig, [bars{k, 4} 0.045 0.18 0.012], bars{k, 2}, bars{k, 1}, bars{k, 3}, style, ...
                'Ticks', ticks{k, 1}, 'Labels', ticks{k, 2});
        end
        writelines(summaryText, fullfile(config.work, 'results', 'eta_map_ses-1.txt'));
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_si_eta_map'), 'Resolution', 200);
        close(fig);
        fprintf('%s\n', summaryText);
        end

        function b1_source_maps(config, options)
        %B1_SOURCE_MAPS Figure S10: model ME of A-C600 and their SD with the Sa2RAGE and the MP2RAGE-derived B1+.
        %   fig_maps.b1_source_maps(config)
        %   fig_maps.b1_source_maps(config, Name, Value)
        %
        %   Draws the R1 maps of model ME with the B1+ from the Sa2RAGE of session 2 (as the last column of Figures
        %   S7-S9) and with the B1+ fitted from the five 0.9 mm MP2RAGE protocols of session 1 and coregistered to C600
        %   (er1.b1_source.self_b1_600_maps). Columns: sub-01 Sa2RAGE, sub-01 MP2RAGE, sub-02 ..., sub-03 ...; rows
        %   A600, B600, C600 (unsmoothed), preceded by the B1+ map used, and the SD over the three (each map smoothed
        %   within GM + WM + CSF, as er1.cortex_maps.sd_volumes). Slices as Figures S7-S9: sub-02 world x = -5 mm,
        %   sub-01 and sub-03 at median distance -9 mm from the midline.
        %
        %   Inputs
        %     config            struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'        subjects (default all three)
        %     'FWHM'            smoothing of the SD maps [mm] (default 6)
        %     'Window'          R1 window [s^-1] (default [0.7 1.6])
        %     'SDWindow'        SD window [s^-1] (default [0 0.05])
        %     'B1Window'        B1+ window (default [0.6 1.4])
        %     'Name'            file name (default 'eta_si_b1source')
        %     'Sources'         folders under <out>/cat12/<sub>/ of the two sets of maps
        %                       (default {'ses-2_C600', 'ses-2_C600self5'})
        %     'B1Files'         the two B1+ maps, relative to <out>/cat12/<sub>/
        %     'SourceLabels'    column labels (default {'Sa2RAGE', 'MP2RAGE'})
        %
        %   Outputs (files)
        %     figures/<Name>.{pdf,png}
        %
        %   See also er1.b1_source.self_b1_600_maps, fig_maps.volume.

        arguments
            config (1, 1) struct           = er1.config.setup()
            options.Subjects cell          = {'sub-01', 'sub-02', 'sub-03'}
            options.FWHM (1, 1) double     = 6
            options.Window (1, 2) double   = [0.7 1.6]
            options.SDWindow (1, 2) double = [0 0.05]
            options.B1Window (1, 2) double = [0.6 1.4]
            options.Name (1, :) char       = 'eta_si_b1source'
            % cat12/<sub>/<source>/vol
            options.Sources cell = {'ses-2_C600', 'ses-2_C600self5'}
            options.B1Files cell = {'ses-2_C600self5/vol/B1_main_inC600.nii', 'ses-2_C600self5/vol/B1_self5_inC600.nii'}
            options.SourceLabels cell      = {'Sa2RAGE', 'MP2RAGE'}
        end
        addpath(config.spm);
        % three 0.6 mm protocols; rows B1+, R1 of each protocol and their SD; two columns (B1+ sources) per subject
        style         = er1.fig.style();
        protocolNames = {'A600', 'B600', 'C600'};
        sources       = options.Sources;
        sourceLabel   = options.SourceLabels;
        nSubjects     = numel(options.Subjects);
        nRows         = numel(protocolNames) + 2;
        nColumns      = 2 * nSubjects;
        colourMap     = er1.fig.batlow();                          % no pure white (background)
        sdMap         = parula(256);
        B1Map         = gray(256) * 0.9 + 0.05;
        sdName        = sprintf('s%gSD600CSF_ME.nii', options.FWHM);
        imageData     = cell(nRows, nColumns);
        medians       = nan(1, nColumns);
        for iSubject = 1:nSubjects
            subject = options.Subjects{iSubject};
            % slice as in fig_maps.volume: world x = -5 mm for sub-02, else 9 mm left of the midline
            R1Volume   = spm_vol(fullfile(config.work, 'cat12', subject, sources{1}, 'vol', 'R1_C600_ME.nii'));
            if strcmp(subject, 'sub-02')
                worldCoordinates = R1Volume.mat * [(1:R1Volume.dim(1)); ones(3, R1Volume.dim(1))];
                iSlice           = round(interp1(worldCoordinates(1, :), 1:R1Volume.dim(1), -5));
            else
                iSlice = midline_index(R1Volume, er1.data.series_file(config, subject, 'ses-2/C600', ...
                    'neuromorphometrics_dseg'), -9);
            end
            % brain mask of the slice from the SD map, cropped with a margin of 3 voxels
            sliceOf     = @(fileName) slice_x(fileName, iSlice);
            mask        = isfinite(sliceOf(fullfile(config.work, 'cat12', subject, sources{1}, 'vol', sdName)));
            pad         = 3;
            rowIndex    = find(any(mask, 2));
            rowIndex    = max(rowIndex(1) - pad, 1):min(rowIndex(end) + pad, size(mask, 1));
            columnIndex = find(any(mask, 1));
            columnIndex = max(columnIndex(1) - pad, 1):min(columnIndex(end) + pad, size(mask, 2));
            mask        = mask(rowIndex, columnIndex);
            % per B1+ source: the B1+ map, the R1 maps and the SD map as images
            for k = 1:2
                iColumn      = 2 * (iSubject - 1) + k;
                volumeFolder = fullfile(config.work, 'cat12', subject, sources{k}, 'vol');
                for j = 1:nRows
                    if j == 1                                  % B1+ used for the correction, in the C600 grid
                        sliceImage    = sliceOf(fullfile(config.work, 'cat12', subject, options.B1Files{k}));
                        displayWindow = options.B1Window;
                        colours       = B1Map;
                    elseif j < nRows
                        sliceImage    = sliceOf(fullfile(volumeFolder, ...
                            sprintf('R1_%s_ME.nii', protocolNames{j - 1})));
                        displayWindow = options.Window;
                        colours       = colourMap;
                    else
                        fileName      = fullfile(volumeFolder, sdName);
                        sliceImage    = sliceOf(fileName);
                        displayWindow = options.SDWindow;
                        colours       = sdMap;
                        volumeData    = spm_read_vols(spm_vol(fileName));
                        medians(iColumn) = median(volumeData(isfinite(volumeData)));
                    end
                    % crop, scale into the window and map to colours; white outside the brain
                    sliceImage = sliceImage(rowIndex, columnIndex);
                    scaled     = min(max((sliceImage - displayWindow(1)) / diff(displayWindow), 0), 1);
                    scaled(~isfinite(scaled)) = 0;
                    rgb                         = reshape(colours(1 + round(scaled(:) * (size(colours, 1) - 1)), :), ...
                        [size(sliceImage) 3]);
                    rgb(repmat(~mask, [1 1 3])) = 1;
                    imageData{j, iColumn}       = rgb;
                end
            end
        end
        % common panel size: pad every image with white to the largest height and width
        maxHeight = max(cellfun(@(panelImage) size(panelImage, 1), imageData(:)));
        maxWidth  = max(cellfun(@(panelImage) size(panelImage, 2), imageData(:)));
        for iImage = 1:numel(imageData)
            panelImage                   = imageData{iImage};
            [sliceHeight, sliceWidth, ~] = size(panelImage);
            paddedImage                  = ones(maxHeight, maxWidth, 3);
            rowPad                       = floor((maxHeight - sliceHeight) / 2);
            columnPad                    = floor((maxWidth - sliceWidth) / 2);
            paddedImage(rowPad + (1:sliceHeight), columnPad + (1:sliceWidth), :) = panelImage;
            imageData{iImage} = paddedImage;
        end
        % layout in cm: pairs of columns (two sources) per subject, rows B1+, R1 and SD
        figWidth = style.width.double;
        leftCm   = 1.0;
        headCm   = 0.85;
        barCm    = 1.6;
        gapCm    = 0.15;
        pairGap  = 0.2;
        % bar bottom above the figure edge: room for subscripts below the baseline
        barY        = 0.6;
        cellWidth   = (figWidth - leftCm - 0.05 - (nSubjects - 1) * pairGap) / nColumns;
        imageHeight = cellWidth * maxHeight / maxWidth;
        figHeight   = headCm + imageHeight * nRows + 2 * gapCm + barCm;
        fig         = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 figWidth figHeight]);
        rowLabels  = [{'$B_1^+$'}, cellfun(@er1.fig.protocol_label, protocolNames, 'UniformOutput', false), {'SD'}];
        xPositions = @(iColumn) leftCm + (iColumn - 1) * cellWidth + floor((iColumn - 1) / 2) * pairGap;
        for iColumn = 1:nColumns
            for j = 1:nRows
                % bottom of the panel: a gap below the B1+ row and another above the SD row
                y       = figHeight - headCm - j * imageHeight - gapCm * (j > 1) - gapCm * (j == nRows);
                axPanel = axes(fig, 'Units', 'centimeters', ...
                    'Position', [xPositions(iColumn), y, cellWidth, imageHeight]);
                image(axPanel, imageData{j, iColumn});
                axis(axPanel, 'image', 'off');
                % source over the top row (odd columns Sa2RAGE, even MP2RAGE), median under the SD row
                if j == 1
                    text(axPanel, 0.5, 1.0, sourceLabel{2 - mod(iColumn, 2)}, 'Units', 'normalized', ...
                        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                        'Interpreter', style.interpreter, 'FontSize', style.fontSize.base);
                end
                if j == nRows
                    text(axPanel, 0.5, 0.0, sprintf('median %.4f', medians(iColumn)), 'Units', 'normalized', ...
                        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
                        'Interpreter', style.interpreter, 'FontSize', style.fontSize.tick);
                end
                if iColumn == 1
                    text(axPanel, -0.03, 0.5, rowLabels{j}, 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
                        'VerticalAlignment', 'middle', 'Interpreter', style.interpreter, ...
                        'FontSize', style.fontSize.title);
                end
            end
        end
        % subject name over each pair of columns, underlined
        for iSubject = 1:nSubjects
            axPanel = axes(fig, 'Units', 'centimeters', ...
                'Position', [xPositions(2 * iSubject - 1), figHeight - 0.45, 2 * cellWidth, 0.4], ...
                'Visible', 'off');
            text(axPanel, 0.5, 0.5, options.Subjects{iSubject}, 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Interpreter', style.interpreter, ...
                'FontSize', style.fontSize.title);
            line(axPanel, [0.03 0.97], [0.05 0.05], 'Color', 'k', 'LineWidth', 0.5);
            set(axPanel, 'XLim', [0 1], 'YLim', [0 1]);
        end
        % colour bars under the first three pairs: B1+, R1 and SD (the smoothing FWHM goes in the caption)
        cellWidthNormalised = cellWidth / figWidth;
        er1.fig.colour_bar(fig, [xPositions(1) / figWidth + 0.1 * cellWidthNormalised, barY / figHeight, ...
            1.8 * cellWidthNormalised, 0.2 / figHeight], B1Map, options.B1Window, '$B_1^+$', style);
        er1.fig.colour_bar(fig, [xPositions(3) / figWidth + 0.05 * cellWidthNormalised, barY / figHeight, ...
            1.9 * cellWidthNormalised, 0.2 / figHeight], colourMap, options.Window, '$R_1$ [s$^{-1}$]', style);
        er1.fig.colour_bar(fig, [xPositions(5) / figWidth + 0.1 * cellWidthNormalised, barY / figHeight, ...
            1.8 * cellWidthNormalised, 0.2 / figHeight], sdMap, options.SDWindow, 'SD [s$^{-1}$]', style);
        fprintf('%s: %.1f x %.1f cm; median SD %s\n', options.Name, figWidth, figHeight, sprintf('%.4f ', medians));
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', options.Name));
        close(fig);
        end

        function slab_profile(config)
        %SLAB_PROFILE Figure S1: flip-angle scale k along the slab, slab-selective against non-selective excitation.
        %   fig_maps.slab_profile(config)
        %
        %   Draws k(u) of er1.eta_spatial.slab_profile for the three subjects: (a) along the slab (partition,
        %   left-right) axis, (b) along the anterior-posterior axis in the central 40 % of the slab. The excitation is
        %   the colour (slab-selective, ses-0: orange; non-selective, ses-1: black); the subjects are the open symbols
        %   used in all figures; one key in (b). Positions in mm from the FOV centre (slab 172.8 mm, A-P field of view
        %   215.6 mm). Bins where k hits the end of the k grid are not drawn.
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_si_slab_profile.{pdf,png}, results/eta_si_slab_profile.txt
        %
        %   Reads: results/eta_slab_profile_<ses>_<sub>[_AP].json (er1.eta_spatial.slab_profile).
        %
        %   See also er1.eta_spatial.slab_profile.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        style       = er1.fig.style();
        commonStyle = er1.fig.common(style);
        fontSize    = style.fontSize.base;
        hex         = @er1.fig.hex_to_rgb;
        subjects    = {'sub-01', 'sub-02', 'sub-03'};
        % slab-selective pilot (ses-0) and the non-selective session; two axes (results of er1.eta_spatial.slab_profile)
        sessions = struct('ses', {'ses-0', 'ses-1'}, 'label', {'slab-selective', 'non-selective'}, ...
            'col', {hex('#e07b39'), style.ink});
        axesDef = struct('suffix', {'', '_AP'}, 'scale', {172.8, 215.625}, ...
            'title', {'(a) left--right (slab, partition axis)', ...
                '(b) anterior--posterior (central 40\,\% of the slab)'});
        fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 style.width.double 2.5 * 2.54]);
        ax  = commonStyle.row_axes(fig, [1 1], [0.08 0.99 0.17 0.86], 0.06);
        summaryLines = strings(0, 1);
        % per axis: flip-angle scale k against position, per excitation and subject (k at the grid edge left out)
        for k = 1:2
            axPanel = ax(k);
            plot(axPanel, [-110 110], [1 1], '--', 'Color', commonStyle.muted, 'LineWidth', 0.5);
            for session = sessions
                for iSubject = 1:3
                    file = fullfile(config.work, 'results', sprintf('eta_slab_profile_%s_%s%s.json', session.ses, ...
                        subjects{iSubject}, axesDef(k).suffix));
                    if ~isfile(file)
                        continue
                    end
                    profile  = jsondecode(fileread(file));
                    uCentres = 0.5 * (profile.uedges(1:end - 1) + profile.uedges(2:end));
                    uCentres = uCentres(:)';
                    kBest    = profile.kbest(:)';
                    isValid  = isfinite(kBest) & kBest > min(profile.K) + 1e-6 & kBest < max(profile.K) - 1e-6;
                    plot(axPanel, uCentres(isValid) * axesDef(k).scale, kBest(isValid), '-', ...
                        'Color', [session.col 0.45], 'LineWidth', 0.7);
                    plot(axPanel, uCentres(isValid) * axesDef(k).scale, kBest(isValid), ...
                        commonStyle.subMarker{iSubject}, 'Color', session.col, ...
                        'MarkerFaceColor', 'w', 'MarkerSize', 3, 'LineWidth', 0.6);
                    summaryLines(end + 1) = string(sprintf('%s%s %s: ', session.label, axesDef(k).suffix, ...
                        subjects{iSubject})) + ...
                        sprintf('%+.0fmm:%.2f ', [uCentres(isValid) * axesDef(k).scale; kBest(isValid)]); %#ok<AGROW>
                end
            end
            set(axPanel, 'XLim', [-110 110], 'YLim', [0.78 1.10], 'XTick', -100:50:100, 'YTick', 0.8:0.05:1.1);
            % y label on the left panel only
            yLabel = '';
            if k == 1
                yLabel = 'flip-angle scale $k$ relative to Sa2RAGE $B_1^+$';
            end
            commonStyle.labels(axPanel, 'position from FOV centre [mm]', yLabel, '');
            axPanel.XTickLabel = compose('$%d$', axPanel.XTick);
            if k == 2
                axPanel.YTickLabel = {};
            else
                axPanel.YTickLabel = compose('$%.2f$', axPanel.YTick);
            end
            text(axPanel, 0, 1.03, axesDef(k).title, 'Units', 'normalized', 'FontSize', style.fontSize.title, ...
                'Color', style.ink, 'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter);
        end
        % one key, bottom left of (b): excitations (lines in their colours) and subjects
        yKey = [0.855 0.83 0.805];
        for k = 1:2
            plot(ax(2), -102 + [0 12], yKey(k) * [1 1], '-', 'Color', sessions(k).col, 'LineWidth', 1.0);   % line only
            text(ax(2), -86, yKey(k), [sessions(k).label ' excitation'], 'FontSize', fontSize, 'Color', style.ink, ...
                'VerticalAlignment', 'middle', 'Interpreter', style.interpreter);
        end
        for iSubject = 1:3
            plot(ax(2), -102 + (iSubject - 1) * 6, yKey(3), commonStyle.subMarker{iSubject}, ...
                'Color', commonStyle.muted, 'MarkerFaceColor', 'w', 'MarkerSize', 3.5, 'LineWidth', 0.6);
        end
        text(ax(2), -86, yKey(3), 'subject 1--3', 'FontSize', fontSize, 'Color', style.ink, ...
            'VerticalAlignment', 'middle', 'Interpreter', style.interpreter);
        writelines(summaryLines, fullfile(config.work, 'results', 'eta_si_slab_profile.txt'));
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_si_slab_profile'));
        close(fig);
        end

    end
end

% --- local functions ---

function compose_rotated(config, options, imageData, columns, modelLabels, colourMap, sdMap, style)
% grid with the series (and their SDs) in rows and the models in columns; imageData is models x series
% one-line model headers; rows overlap slightly (white made transparent), as the bounding boxes of the inflated
% brains have empty corners
modelLabels = cellfun(@(labelParts) strjoin(labelParts, ', '), modelLabels, 'UniformOutput', false);
nRows       = numel(columns);
nColumns    = size(imageData, 1);
% layout in cm; the row pitch below 1 lets the rows overlap
figWidth    = style.width.double;
aspect      = size(imageData{1}, 1) / size(imageData{1}, 2);
leftCm      = 1.45;
headCm      = 0.45;
barCm       = 1.0;
pitch       = 0.98;                                          % row pitch as a fraction of the panel height
cellCm      = (figWidth - leftCm - 0.05) / nColumns;
imageHeight = cellCm * aspect;
figHeight   = headCm + imageHeight * (1 + (nRows - 1) * pitch) + barCm;
fig         = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 figWidth figHeight]);
% one axes per model (column) and series (row); labels at the top and the left
for i = 1:nColumns
    for j = 1:nRows
        y         = figHeight - headCm - imageHeight - (j - 1) * pitch * imageHeight;
        axPanel   = axes(fig, 'Units', 'centimeters', 'Position', [leftCm + (i - 1) * cellCm, y, cellCm, imageHeight]);
        imageTile = imageData{i, j};
        % near-white pixels transparent, so that the overlapping rows do not hide each other
        image(axPanel, imageTile, 'AlphaData', double(~all(imageTile >= 250, 3)));
        axis(axPanel, 'image', 'off');
        if j == 1
            text(axPanel, 0.5, 1.0, modelLabels{i}, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter, 'FontSize', style.fontSize.base);
        end
        if i == 1
            text(axPanel, -0.02, 0.5, columns{j}{4}, 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
                'VerticalAlignment', 'middle', 'Interpreter', style.interpreter, 'FontSize', style.fontSize.title);
        end
    end
end
% colour bars: R1 under the first columns, SD to the right
left      = leftCm / figWidth;
cellWidth = cellCm / figWidth;
r1_colour_bar(fig, [left + 0.25 * cellWidth, 0.55 / figHeight, 2.5 * cellWidth, 0.2 / figHeight], colourMap, ...
    options.Window, style);
er1.fig.colour_bar(fig, [left + 3.25 * cellWidth, 0.55 / figHeight, 1.5 * cellWidth, 0.2 / figHeight], sdMap, ...
    options.SDWindow, 'SD [s$^{-1}$]', style);
fprintf('%s: %.1f x %.1f cm\n', options.Name, figWidth, figHeight);
er1.fig.save_figure(fig, fullfile(config.work, 'figures', options.Name));
close(fig);
end

function mask = read_mask(fileName)
% Template cortex mask, FreeSurfer curvature format or text (1 = cortex, 0 = medial wall).
try
    mask = cat_io_FreeSurfer('read_surf_data', fileName);
catch
    mask = spm_load(fileName);
end
mask = mask(:) > 0.5;
end

function picture = crop_white(picture)
% crop the white border of a rendered image, keeping a small margin
nonwhite    = any(picture < 250, 3);
rowIndex    = find(any(nonwhite, 2));
columnIndex = find(any(nonwhite, 1));
pad         = 4;
picture     = picture(max(rowIndex(1) - pad, 1):min(rowIndex(end) + pad, end), ...
    max(columnIndex(1) - pad, 1):min(columnIndex(end) + pad, end), :);
end

function iSlice = midline_index(R1Volume, labelFile, midlineDistance)
% Sagittal index whose brain voxels lie at the median signed distance midlineDistance [mm] from the midsagittal
% plane. The plane x = a + b y + c z is fitted to the midpoints between the left and right cortical labels (odd/even
% 100-207) of each (j, k) column of the grid.
labelHeader = spm_vol(labelFile);
assert(isequal(labelHeader.dim, R1Volume.dim), 'label grid differs');
labelVolume      = spm_read_vols(labelHeader);
labelValues      = labelVolume(:);
% world coordinates of every voxel; key numbers the (j, k) columns along x
[i, j, k]        = ndgrid(1:R1Volume.dim(1), 1:R1Volume.dim(2), 1:R1Volume.dim(3));
worldCoordinates = R1Volume.mat(1:3, :) * [i(:) j(:) k(:) ones(numel(i), 1)]';
x                = worldCoordinates(1, :)';
key              = sub2ind(R1Volume.dim(2:3), j(:), k(:));
% per column: the right-most x of the left cortex and the left-most x of the right cortex, where they are close
leftLabel        = ismember(labelValues, 101:2:207);
rightLabel       = ismember(labelValues, 100:2:207);
xLeft            = accumarray(key(leftLabel), x(leftLabel), [prod(R1Volume.dim(2:3)) 1], @max, NaN);
xRight           = accumarray(key(rightLabel), x(rightLabel), [prod(R1Volume.dim(2:3)) 1], @min, NaN);
isValid          = isfinite(xLeft) & isfinite(xRight) & xRight > xLeft & xRight - xLeft < 15;
% least-squares plane through the midpoints of those columns
[jVoxel, kVoxel]  = ind2sub(R1Volume.dim(2:3), find(isValid));
worldJK           = R1Volume.mat(1:3, :) * [ones(numel(jVoxel), 1) jVoxel kVoxel ones(numel(jVoxel), 1)]';
planeCoefficients = [ones(numel(jVoxel), 1) worldJK(2, :)' worldJK(3, :)'] ...
    \ ((xLeft(isValid) + xRight(isValid)) / 2);
% signed distance of every brain voxel from the plane; its median per sagittal slice; the closest slice
brain             = labelValues > 0;
iVoxel            = i(:);
distance          = x - (planeCoefficients(1) + planeCoefficients(2) * worldCoordinates(2, :)' ...
    + planeCoefficients(3) * worldCoordinates(3, :)');
distanceMedian = accumarray(iVoxel(brain), distance(brain), [R1Volume.dim(1) 1], @median, NaN);
[~, iSlice]    = min(abs(distanceMedian - midlineDistance));
end

function map = colour_map(anchors)
% 256-entry colour map interpolated linearly between anchor colours (viridis of matplotlib, approximated).
anchorPositions = linspace(0, 1, size(anchors, 1));
map             = interp1(anchorPositions, anchors, linspace(0, 1, 256));
end

function sliceImage = slice_x(fileName, iSlice)
% sagittal slice iSlice of a volume, rotated for display (anterior right, superior up)
volumeData = spm_read_vols(spm_vol(fileName));
sliceImage = rot90(squeeze(volumeData(iSlice, :, :)));
end

function r1_colour_bar(fig, position, colourMap, displayWindow, style)
% R1 colour bar of the cortex figures: numbers every 0.05 s^-1 and at the ends; the two middle numbers give way to
% the quantity, which is written on the same baseline
tickValues = uniquetol([displayWindow(1), ceil(displayWindow(1) * 20 - 1e-9) / 20:0.05:displayWindow(2) + 1e-9, ...
    displayWindow(2)], 1e-6);
labels = compose('%g', tickValues);
labels(abs(tickValues - mean(displayWindow)) < 0.12 * diff(displayWindow) & tickValues ~= displayWindow(1) ...
    & tickValues ~= displayWindow(2)) = {''};
er1.fig.colour_bar(fig, position, colourMap, displayWindow, '$R_1$ [s$^{-1}$]', style, 'Ticks', tickValues, ...
    'Labels', labels);
end
