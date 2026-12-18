classdef fig_tissue
%FIG_TISSUE Eta paper, figures: regional eta and the proton density of the models (Figures 9, S12).
%   Static methods, one per step, called as fig_tissue.<name>(config, ...); help fig_tissue.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function regions(config)
        %REGIONS Figure 9: regional effective inversion efficiency on atlas regions.
        %   fig_tissue.regions(config)
        %
        %   Draws (a) the regional eta of every Neuromorphometrics region (0.9 mm, three subjects) against its R1 with
        %   eta(R1), coloured by category, with the pooled eta(R1) line; (b) the deviation from the line per category
        %   for both sessions and (c) the median cross-protocol SD per category for M0, MB and ME (0.9 mm), as rotated
        %   dot charts sharing one row per category. The category names, horizontal and in their colours, are the colour
        %   key of (a).
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_fig_regions.{pdf,png}
        %
        %   Reads: results/eta_regions_summary.csv (er1.numbers.regions_analysis), results/eta_line.json.
        %
        %   See also er1.numbers.regions_analysis.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        % style, region summary of er1.numbers.regions_analysis and the pooled eta(R1) line
        style       = er1.fig.style();
        commonStyle = er1.fig.common(style);
        ink         = style.ink;
        fontSize    = style.fontSize.base;
        hex         = @er1.fig.hex_to_rgb;
        regionTable = readtable(fullfile(config.work, 'results', 'eta_regions_summary.csv'), 'TextType', 'string');
        pooledLine  = jsondecode(fileread(fullfile(config.work, 'results', 'eta_line.json'))).pooled;
        % region categories and their colours (categoryColour: category name -> RGB)
        categoryNames   = {'cerebral cortex', 'cerebral WM', 'cerebellar cortex', 'cerebellar WM', 'thalamus', ...
            'caudate', 'putamen', 'pallidum', 'ventral DC', 'other deep GM', 'brainstem'};
        categoryColours = {'#9a9a94', '#c2185b', '#6a3fb5', '#e07b39', '#2a78d6', '#1baf7a', '#b8860b', '#111111', ...
            '#7b5d3a', '#b5b5ae', '#5aa9a0'};
        categoryColour  = containers.Map(categoryNames, cellfun(hex, categoryColours, 'UniformOutput', false));
        subjects        = {'sub-01', 'sub-02', 'sub-03'};
        % three panels side by side: (a) eta against R1, (b) deviation from the line, (c) SD
        fig    = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 style.width.double 2.9 * 2.54]);
        bottom = 0.12;
        top    = 0.72;                                  % room above the axes for the keys
        axLeft = axes(fig, 'Units', 'normalized', 'Position', [0.075 bottom 0.36 top - bottom]);
        hold(axLeft, 'on');
        axMiddle = axes(fig, 'Units', 'normalized', 'Position', [0.60 bottom 0.19 top - bottom]);
        hold(axMiddle, 'on');
        axRight = axes(fig, 'Units', 'normalized', 'Position', [0.815 bottom 0.17 top - bottom]);
        hold(axRight, 'on');
        % the brain regions of session 1 (no whole-tissue rows and no 'other')
        regionRows = regionTable(regionTable.ses == "ses-1" & ~ismember(regionTable.cat, ["tissue", "other"]), :);

        % (a) regions, pallidum on top, cortex small and below (drawing order: cortex, the others, pallidum)
        order = [find(regionRows.cat == "cerebral cortex"); ...
            find(regionRows.cat ~= "cerebral cortex" & regionRows.cat ~= "pallidum"); ...
            find(regionRows.cat == "pallidum")];
        for k = order'
            iSubject   = find(strcmp(subjects, regionRows.sub(k)));
            markerSize = 12;
            if regionRows.cat(k) == "cerebral cortex"
                markerSize = 5;
            end
            scatter(axLeft, regionRows.R1_ME(k), regionRows.eta_reg(k), markerSize, ...
                categoryColour(char(regionRows.cat(k))), commonStyle.subMarker{iSubject}, 'LineWidth', 0.6);
        end
        R1Line = linspace(0.4, 1.4, 10);
        plot(axLeft, R1Line, pooledLine.intercept + pooledLine.slope * R1Line, '-', 'Color', ink, 'LineWidth', 0.9);
        set(axLeft, 'XLim', [0.45 1.3], 'YLim', [0.68 1.06], 'YTick', 0.70:0.05:1.05);
        axLeft.YTickLabel = compose('$%.2f$', axLeft.YTick);
        commonStyle.labels(axLeft, 'regional $R_1$ with $\eta(R_1)$ [s$^{-1}$]', 'regional $\eta$', ...
            'atlas regions, 0.9 mm');
        text(axLeft, 0.02, 0.03, 'colours: region type, as in (b, c)', 'Units', 'normalized', ...
            'FontSize', style.fontSize.tick, 'Color', commonStyle.muted, 'VerticalAlignment', 'bottom', ...
            'Interpreter', style.interpreter);

        % (b) deviation from the line, one row per category: 0.9 mm above, 0.6 mm below the row centre
        nCategories = numel(categoryNames);
        rowY        = -(0:nCategories - 1);
        plot(axMiddle, [0 0], [-nCategories + 0.4 0.6], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6);
        % fixed jitter of the points within a row
        rng('default');                                 % SPM may have switched to the legacy generator
        rng(0);
        % per category: 0.9 mm (circles) above and 0.6 mm (triangles) below the row centre, median as a bar
        for iCategory = 1:nCategories
            for iSession = 1:2
                residuals = regionTable.resid(regionTable.cat == categoryNames{iCategory} ...
                    & regionTable.ses == sprintf('ses-%d', iSession));
                if isempty(residuals)
                    continue
                end
                % y: session 1 0.18 above, session 2 0.18 below the row centre
                y      = rowY(iCategory) + (1.5 - iSession) * 0.36;
                marker = 'o';
                alpha  = 0.6;
                if iSession == 2
                    marker = '^';
                    alpha  = 0.35;
                end
                scatter(axMiddle, residuals, y + (rand(numel(residuals), 1) - 0.5) * 0.2, 5, ...
                    categoryColour(categoryNames{iCategory}), 'filled', marker, ...
                    'MarkerFaceAlpha', alpha, 'MarkerEdgeColor', 'none');
                plot(axMiddle, median(residuals) * [1 1], y + [-0.15 0.15], '-', 'Color', ink, 'LineWidth', 1.0);
            end
            % category name left of the panel, in its colour
            text(axMiddle, -0.112, rowY(iCategory), categoryNames{iCategory}, ...
                'Color', categoryColour(categoryNames{iCategory}), 'FontSize', fontSize, ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Interpreter', style.interpreter, ...
                'Clipping', 'off');
        end
        set(axMiddle, 'XLim', [-0.105 0.09], 'XTick', -0.1:0.05:0.05, 'YLim', [-nCategories + 0.4 0.6], ...
            'YTick', [], 'YColor', 'none');
        axMiddle.XTickLabel = compose('$%.2f$', axMiddle.XTick);
        commonStyle.labels(axMiddle, '$\eta_\mathrm{region} - \eta(R_1)$', '', 'deviation from the line');
        set(axMiddle, 'YTick', [], 'YColor', 'none', 'YGrid', 'off');
        % (c) median cross-protocol SD per category, 0.9 mm, three models on the same row
        % (columns of the region table with the cross-protocol SD of each model)
        sdColumns = {'sd_M0', 'sd_MB', 'sd_ME'};
        sdColours = {hex('#b0b0aa'), hex('#e07b39'), hex('#222222')};
        for iCategory = 1:nCategories
            for iModel = 1:3
                sdValues = regionRows.(sdColumns{iModel})(regionRows.cat == categoryNames{iCategory}) * 1e3;
                if ~isempty(sdValues)
                    scatter(axRight, median(sdValues), rowY(iCategory), 14, sdColours{iModel}, 'filled');
                end
            end
        end
        set(axRight, 'XLim', [0 65], 'XTick', 0:20:60, 'YLim', [-nCategories + 0.4 0.6]);
        axRight.XTickLabel = compose('$%d$', axRight.XTick);
        commonStyle.labels(axRight, 'median SD [$10^{-3}$ s$^{-1}$]', '', 'agreement, 0.9 mm');
        set(axRight, 'YTick', [], 'YColor', 'none', 'YGrid', 'off');
        % keys above the panels, drawn on one overlay in figure units: three key rows at yKey, each key starting at
        % the left edge of its panel (xKey); keyText writes a label right of the symbol at xKey
        axOverlay = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1], 'Visible', 'off', ...
            'XLim', [0 1], 'YLim', [0 1]);
        hold(axOverlay, 'on');
        yKey    = [0.955 0.905 0.855];
        keyText = @(xStart, yPosition, labelText) text(axOverlay, xStart + 0.028, yPosition, labelText, ...
            'FontSize', fontSize, 'Color', ink, 'VerticalAlignment', 'middle', 'Interpreter', style.interpreter);
        % key of (a): the pooled line and the subjects
        xKey = axLeft.Position(1);
        plot(axOverlay, xKey + [0 0.02], yKey(1) * [1 1], '-', 'Color', ink, 'LineWidth', 0.9);
        keyText(xKey, yKey(1), sprintf('$\\eta = %.3f - %.3f\\,\\mathrm{s}\\cdot R_1$', pooledLine.intercept, ...
            -pooledLine.slope));
        for iSubject = 1:3
            plot(axOverlay, xKey + (iSubject - 1) * 0.01, yKey(2), commonStyle.subMarker{iSubject}, 'Color', ink, ...
                'MarkerFaceColor', 'w', 'MarkerSize', 3.2);
        end
        keyText(xKey, yKey(2), 'subject 1--3');
        % key of (b): sessions and the median bar (below the symbols)
        xKey = axMiddle.Position(1);
        plot(axOverlay, xKey + 0.01, yKey(1), 'o', 'Color', [0.4 0.4 0.4], 'MarkerFaceColor', [0.4 0.4 0.4], ...
            'MarkerSize', 3);
        keyText(xKey, yKey(1), '0.9 mm');
        plot(axOverlay, xKey + 0.01, yKey(2), '^', 'Color', [0.7 0.7 0.7], 'MarkerFaceColor', [0.7 0.7 0.7], ...
            'MarkerSize', 3);
        keyText(xKey, yKey(2), '0.6 mm');
        plot(axOverlay, xKey + [0.01 0.01], yKey(3) + [-0.012 0.012], '-', 'Color', ink, 'LineWidth', 1.0);
        keyText(xKey, yKey(3), 'median');
        % key of (c): the three models
        labels = {'$B^+_{1,\mathrm{nom}}$, $\eta_{96}$', '$B^+_{1,\mathrm{corr}}$, $\eta_{96}$', ...
            '$B^+_{1,\mathrm{corr}}$, $\eta_{R_1}$'};
        xKey   = axRight.Position(1);
        for k = 1:3
            plot(axOverlay, xKey + 0.01, yKey(k), 'o', 'Color', sdColours{k}, 'MarkerFaceColor', sdColours{k}, ...
                'MarkerSize', 3.5);
            keyText(xKey, yKey(k), labels{k});
        end
        % panel letters
        letters = {'(a)', '(b)', '(c)'};
        xOffset = [-0.17 -0.62 -0.12];
        axesAll = [axLeft axMiddle axRight];
        for k = 1:3
            text(axesAll(k), xOffset(k), 1.02, letters{k}, 'Units', 'normalized', ...
                'FontSize', style.fontSize.title, 'Color', ink, 'VerticalAlignment', 'bottom', ...
                'Interpreter', style.interpreter);
        end
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_fig_regions'));
        close(fig);
        end

        function pd_models(config)
        %PD_MODELS Figure S12: tissue PD fitted per protocol under the three models.
        %   fig_tissue.pd_models(config)
        %
        %   Draws, rotated (PD along x, one row per model with horizontal labels), WM/GM (left) and CSF/GM (right) of
        %   er1.pd_analyses.pd_models (ses-1) for the models M0, MB and ME; within each row the three subjects one under
        %   the other with their open symbols (o, s, d, as in all figures), one symbol per protocol in the protocol
        %   colour, the range over protocols as a bar, and the SD across protocols (mean of subjects) above. Dashed:
        %   literature values (config/literature.json, Sabati and Maudsley 2013).
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_si_pd_models.{pdf,png}
        %
        %   Reads: results/pd_models_ses-1.json, config/literature.json.
        %
        %   See also er1.pd_analyses.pd_models.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        % style, PD fits of er1.pd_analyses.pd_models (ses-1), protocols and the three models
        style       = er1.fig.style();
        commonStyle = er1.fig.common(style);
        fontSize    = style.fontSize.base;
        pdResults   = jsondecode(fileread(fullfile(config.work, 'results', 'pd_models_ses-1.json')));
        subjects    = {'sub_01', 'sub_02', 'sub_03'};
        names       = {'A900', 'B900', 'C900', 'D900', 'E900'};
        protocols   = er1.config.protocols(config, 'Session', 'ses-1');
        colour      = @(protocolName) er1.fig.hex_to_rgb(protocols(strcmp({protocols.name}, protocolName)).colour);
        % one row per model: {name, the two parts of its label}
        models      = {'M0', {'$B^+_{1,\mathrm{nom}}$', '$\eta_{96}$'}
            'MB', {'$B^+_{1,\mathrm{corr}}$', '$\eta_{96}$'}
            'ME', {'$B^+_{1,\mathrm{corr}}$', '$\eta_{R_1}$'}};
        fig         = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 style.width.double 2.4 * 2.54]);
        ax          = commonStyle.row_axes(fig, [1 1], [0.105 0.985 0.17 0.74], 0.08);
        % literature water content (Sabati and Maudsley 2013): WM/GM and CSF/GM as dashed reference lines;
        % one row per panel: {tissue index in PD (2 WM, 3 CSF), label, literature ratio, alignment}
        waterContent = er1.config.literature(config).sabati2013.water;
        panels       = {
            2, 'WM / GM',  waterContent.WM / waterContent.GM,  'left'
            3, 'CSF / GM', waterContent.CSF / waterContent.GM, 'left'};
        for k = 1:2
            axPanel = ax(k);
            iTissue = panels{k, 1};
            plot(axPanel, panels{k, 3} * [1 1], [-2.4 0.6], '--', 'Color', commonStyle.muted, 'LineWidth', 0.8);
            allValues = [];                                       % all PD ratios of the panel, for the x range
            % per model (row) and subject: the PD ratio of every protocol and its range over the protocols
            for iModel = 1:3
                for iSubject = 1:3
                    y0        = -(iModel - 1) - (iSubject - 2) * 0.16;          % subjects 1-3 top to bottom
                    pdValues  = cellfun(@(protocolName) ...
                        pdResults.([subjects{iSubject} '_' protocolName]).(models{iModel, 1}).PD(iTissue), names);
                    allValues = [allValues pdValues]; %#ok<AGROW>
                    plot(axPanel, [min(pdValues) max(pdValues)], [y0 y0], '-', 'Color', [0.7 0.7 0.7], ...
                        'LineWidth', 1.0);
                    for iProtocol = 1:numel(names)
                        plot(axPanel, pdValues(iProtocol), y0, commonStyle.subMarker{iSubject}, 'MarkerSize', 4.2, ...
                            'MarkerFaceColor', 'w', 'MarkerEdgeColor', colour(names{iProtocol}), 'LineWidth', 0.9);
                    end
                end
            end
            % common x range with the literature value; SD over protocols (mean of subjects) per row
            xLimits = [min([allValues panels{k, 3}]) max([allValues panels{k, 3}])];
            xLimits = xLimits + [-0.08 0.08] * diff(xLimits);
            set(axPanel, 'YLim', [-2.3 0.55], 'XLim', xLimits, 'YTick', -2:0, 'YTickLabel', {});
            for iModel = 1:3
                % SD over the protocols per subject, mean over the subjects
                pdOf = @(subjectName, protocolName) ...
                    pdResults.([subjectName '_' protocolName]).(models{iModel, 1}).PD(iTissue);
                sd   = mean(cellfun(@(subjectName) std(cellfun(@(protocolName) pdOf(subjectName, protocolName), ...
                    names), 1), subjects));
                text(axPanel, xLimits(1) + 0.01 * diff(xLimits), -(iModel - 1) + 0.29, sprintf('SD $%.3f$', sd), ...
                    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontSize', fontSize, ...
                    'Interpreter', style.interpreter);
                if k == 1
                    % model label left of the first panel
                    text(axPanel, xLimits(1) - 0.03 * diff(xLimits), -(iModel - 1), ...
                        [models{iModel, 2}{1} ', ' models{iModel, 2}{2}], ...
                        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'FontSize', fontSize, ...
                        'Interpreter', style.interpreter);
                end
            end
            text(axPanel, panels{k, 3}, 0.6, 'literature', 'FontSize', fontSize, 'Color', commonStyle.muted, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter);
            commonStyle.labels(axPanel, 'PD relative to GM', '', '');
            axPanel.YGrid      = 'off';
            axPanel.YColor     = 'none';
            axPanel.XTickLabel = compose('$%.2f$', axPanel.XTick);
            title(axPanel, sprintf('(%s) fitted PD, %s', 'a' + k - 1, panels{k, 2}), ...
                'Interpreter', style.interpreter, 'FontSize', style.fontSize.title, 'FontWeight', 'normal', ...
                'Color', style.ink);
            axPanel.Title.Units       = 'normalized';
            axPanel.Title.Position(2) = 1.1;
        end
        % key above the panels: protocols, subjects and the range bar
        % (xKey moves right past each label)
        overlay = axes(fig, 'Units', 'normalized', 'Position', [0 0.9 1 0.1], 'Visible', 'off', ...
            'XLim', [0 1], 'YLim', [0 1]);
        hold(overlay, 'on');
        xKey = ax(1).Position(1);
        for iProtocol = 1:numel(names)
            plot(overlay, xKey + 0.005, 0.5, 's', 'MarkerSize', 5, 'MarkerFaceColor', colour(names{iProtocol}), ...
                'MarkerEdgeColor', colour(names{iProtocol}));
            labelHandle = text(overlay, xKey + 0.016, 0.5, er1.fig.protocol_label(names{iProtocol}), ...
                'FontSize', fontSize, 'Interpreter', style.interpreter, 'VerticalAlignment', 'middle', ...
                'Color', style.ink);
            xKey = labelHandle.Extent(1) + labelHandle.Extent(3) + 0.025;
        end
        xKey = xKey + 0.02;
        for iSubject = 1:3
            plot(overlay, xKey + (iSubject - 1) * 0.011, 0.5, commonStyle.subMarker{iSubject}, 'MarkerSize', 4, ...
                'MarkerFaceColor', 'w', 'MarkerEdgeColor', commonStyle.muted);
        end
        labelHandle = text(overlay, xKey + 0.034, 0.5, 'subject 1--3', 'FontSize', fontSize, ...
            'Interpreter', style.interpreter, 'VerticalAlignment', 'middle', 'Color', style.ink);
        xKey = labelHandle.Extent(1) + labelHandle.Extent(3) + 0.045;
        plot(overlay, xKey + [0 0.02], [0.5 0.5], '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.0);
        text(overlay, xKey + 0.028, 0.5, 'range over protocols', 'FontSize', fontSize, ...
            'Interpreter', style.interpreter, 'VerticalAlignment', 'middle', 'Color', style.ink);
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_si_pd_models'));
        close(fig);
        end

    end
end
