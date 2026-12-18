classdef fig_curves
%FIG_CURVES Eta paper, figures: protocols, curves and scatter plots (Figures 1-6, S3, S11).
%   Static methods, one per step, called as fig_curves.<name>(config, ...); help fig_curves.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function protocols(config)
        %PROTOCOLS Figure 1: UNI and ATR transfer curves of the protocols and their sensitivity to eta.
        %   fig_curves.protocols(config)
        %
        %   Draws, for the five 0.9 mm (row 1) and three 0.6 mm (row 2) protocols with eta = 0.96: (a, d) UNI and (b, e)
        %   ATR against R1 (solid B1+ = 1, dotted B1+ = 0.9 and 1.1; circles: UNI folds), (c, f) dR1/deta of the ATR
        %   look-up against the true R1 (B1+ = 1; central difference at eta 0.96 +/- 0.01). Shaded: tissue R1 ranges.
        %   Tissue labels sit above the axes, one legend is shared, and both rows have the same dR1/deta scale; the ATR
        %   wrap below the CSF range is drawn. Look-up tables as in atr.model.lookup_table.
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_fig_protocols.{pdf,png}
        %
        %   Reads: config/protocols.json, results/tissue_r1_ranges.json.
        %
        %   See also atr.model.lookup_table, fig_curves.cross_protocol.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        % settings: eta 0.96, R1 grids of the curves and the look-up, rows (0.9 and 0.6 mm protocols)
        style         = er1.fig.style();
        eta0          = 0.96;
        R1            = (0.02:0.0005:2.0)';
        R1LookupTable = (0.02:0.0002:4)';
        R1True        = (0.15:0.005:2.0)';
        yLimits       = [-0.55 0.62];
        rows          = {{'A900', 'B900', 'C900', 'D900', 'E900'}, 'ses-1', '0.9 mm'
            {'A600', 'B600', 'C600'}, 'ses-2', '0.6 mm'};
        tissueRanges = er1.data.tissue_ranges(config);
        tissueNames  = {'CSF', 'GM', 'WM'};
        % layout: three columns (UNI, ATR, dR1/deta) and two rows
        figWidth  = style.width.double;
        figHeight = 11.6;
        axWidth   = (0.99 - 0.07) / (3 + 2 * 0.25);
        axHeight  = (0.905 - 0.075) / (2 + 0.80);
        axLeft    = 0.07 + (0:2) * axWidth * 1.25;
        axBottom  = [0.905 - axHeight, 0.075];
        fig       = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 figWidth figHeight]);
        panel     = 'abcdef';
        for iRow = 1:2
            % the protocols of this row, in the order of rows{iRow, 1}
            protocolSet = er1.config.protocols(config, 'Session', rows{iRow, 2});
            [~, order]  = ismember(rows{iRow, 1}, {protocolSet.name});
            protocolSet = protocolSet(order);
            ax          = gobjects(1, 3);
            sensitivity = cell(numel(protocolSet), 1);
            % dR1/deta of each protocol: change of the looked-up R1 for eta 0.96 +- 0.01, at the ATR of R1True
            for k = 1:numel(protocolSet)
                protocol = protocolSet(k);
                sequence = protocol_sequence(protocol);
                % signal(R1, eta) at B1+ = 1; lookup(ATR, eta): R1 from a look-up table built at that eta
                signal   = @(R1Value, eta) atr.model.signal(sequence, R1Value, 'Eta', eta);
                lookup   = @(atrValue, eta) apply(atr.model.lookup_table(signal(R1LookupTable, eta), ...
                    R1LookupTable), atrValue);
                signals          = signal(R1True, eta0);
                [~, ~, atrModel] = atr.model.contrasts(signals(:, 1), signals(:, 2));
                sensitivity{k}   = (lookup(atrModel, eta0 + 0.01) - lookup(atrModel, eta0 - 0.01)) / 0.02;
            end
            signalLimits = [0, 1.6];                                 % same scale in both rows
            panelLimits  = {yLimits, yLimits, signalLimits};
            folds        = zeros(0, 2);
            % axes with the tissue ranges shaded and labelled
            for iColumn = 1:3
                axPanel     = axes(fig, 'Units', 'normalized', ...
                    'Position', [axLeft(iColumn) axBottom(iRow) axWidth axHeight]);
                ax(iColumn) = axPanel;
                hold(axPanel, 'on');
                columnLimits = panelLimits{iColumn};
                for iTissue = 1:3
                    tissueRange = tissueRanges.(tissueNames{iTissue});
                    patch(axPanel, tissueRange([1 2 2 1]), columnLimits([1 1 2 2]), ...
                        style.tissue.(tissueNames{iTissue}), 'FaceAlpha', 0.45, ...
                        'EdgeColor', 'none');
                    text(axPanel, mean(tissueRange), columnLimits(2) + 0.015 * diff(columnLimits), ...
                        tissueNames{iTissue}, 'HorizontalAlignment', 'center', ...
                        'VerticalAlignment', 'bottom', 'Clipping', 'off', 'FontSize', style.fontSize.small, ...
                        'Color', [0.35 0.35 0.35], 'Interpreter', style.interpreter);
                end
                % horizontal grid lines drawn as lines behind the curves (as ATR paper Fig. 2), not as axes grid on top
                if iColumn < 3
                    yGrid = [-0.5 -0.25 0.25 0.5];
                else
                    set(axPanel, 'YLim', columnLimits);
                    yGrid = axPanel.YTick(axPanel.YTick > columnLimits(1));
                end
                for yGridValue = yGrid
                    plot(axPanel, [0 2], [yGridValue yGridValue], '-', 'Color', [0.9 0.9 0.9], 'LineWidth', 0.4);
                end
                if iColumn < 3
                    plot(axPanel, [0 2], [0 0], '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
                end
            end
            % transfer curves at B1+ 0.9, 1.1 (dotted) and 1.0 (solid); UNI folds marked; dR1/deta in column 3
            for k = 1:numel(protocolSet)
                protocol = protocolSet(k);
                colour   = er1.fig.hex_to_rgb(protocol.colour);
                for B1 = [0.9 1.1 1.0]
                    signals = atr.model.signal(protocol_sequence(protocol), R1, 'B1', B1, 'Eta', eta0);
                    [uni, ~, atrValue] = atr.model.contrasts(signals(:, 1), signals(:, 2));
                    % break the ATR line where it wraps from +0.5 to -0.5
                    atrValue([false; abs(diff(atrValue)) > 0.5]) = NaN;
                    if B1 == 1
                        lineStyle = '-';
                        lineWidth = 1.1;
                    else
                        lineStyle = ':';
                        lineWidth = 0.6;
                    end
                    plot(ax(1), R1, uni, lineStyle, 'Color', colour, 'LineWidth', lineWidth);
                    plot(ax(2), R1, atrValue, lineStyle, 'Color', colour, 'LineWidth', lineWidth);
                    if B1 == 1
                        turningIndices = er1.util.turning_points(uni);
                        % UNI folds: the R1 where UNI turns (one UNI value, two R1)
                        plot(ax(1), R1(turningIndices), uni(turningIndices), 'o', 'MarkerSize', 3.6, ...
                            'MarkerFaceColor', 'w', 'MarkerEdgeColor', colour, 'LineWidth', 1.0);
                        folds = [folds; R1(turningIndices), repmat(k, numel(turningIndices), 1)]; %#ok<AGROW>
                    end
                end
                plot(ax(3), R1True, sensitivity{k}, '-', 'Color', colour, 'LineWidth', 1.1);
            end
            % axes style, titles and panel letters
            titles = {'UNI', 'ATR', '$\partial R_1/\partial\eta$'};
            for iColumn = 1:3
                axPanel = ax(iColumn);
                set(axPanel, 'XLim', [0 2], 'YLim', panelLimits{iColumn}, 'Box', 'off', 'Layer', 'top', ...
                    'LineWidth', style.axesLineWidth, 'TickDir', 'out', 'TickLength', [0.012 0.012], ...
                    'FontSize', style.fontSize.tick, 'TickLabelInterpreter', style.interpreter, 'XColor', 'k', ...
                    'YColor', 'k', 'XTick', 0:0.5:2, 'YGrid', 'off');
                % top and right spines without mirrored ticks (as ATR Fig. 2)
                er1.fig.draw_frame(axPanel, 'LineWidth', style.axesLineWidth);
                axPanel.XTickLabel = compose('$%.1f$', axPanel.XTick);
                if iColumn < 3
                    axPanel.YTick      = -0.5:0.25:0.5;
                    axPanel.YTickLabel = compose('$%.2f$', axPanel.YTick);
                end
                titleHandle = title(axPanel, sprintf('%s, %s', titles{iColumn}, rows{iRow, 3}), 'FontSize', 8, ...
                    'Interpreter', style.interpreter, 'FontWeight', 'normal');
                titleHandle.Units       = 'normalized';
                titleHandle.Position(2) = 1.09;
                % panel letter: top left, outside the axes
                text(axPanel, -0.17, titleHandle.Position(2), sprintf('(%s)', panel(3 * (iRow - 1) + iColumn)), ...
                    'Units', 'normalized', 'FontSize', 9, 'FontWeight', 'bold', ...
                    'VerticalAlignment', titleHandle.VerticalAlignment, 'HorizontalAlignment', 'left', ...
                    'Interpreter', style.interpreter);
                xlabel(axPanel, '$R_1$ [s$^{-1}$]', 'FontSize', style.fontSize.base, 'Interpreter', style.interpreter);
            end
            ylabel(ax(1), 'contrast value', 'FontSize', style.fontSize.base, 'Interpreter', style.interpreter);
            ylabel(ax(3), '$\partial R_1/\partial\eta$ [s$^{-1}$]', 'FontSize', style.fontSize.base, ...
                'Interpreter', style.interpreter);
            % one legend for both rows, in one line between them: 0.9 and 0.6 mm share colour by letter
            if iRow == 2
                % invisible (NaN) lines give the legend entries: the protocol colours, B1+ 0.9/1.1 and the folds
                legendColours = {'#6a3fb5', '#b8860b', '#c2185b', '#00897b', '#e65100'};
                lineHandles   = gobjects(1, 7);
                for k = 1:5
                    lineHandles(k) = plot(ax(3), NaN, NaN, '-', 'Color', er1.fig.hex_to_rgb(legendColours{k}), ...
                        'LineWidth', 1.1);
                end
                lineHandles(6) = plot(ax(3), NaN, NaN, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.7);
                lineHandles(7) = plot(ax(3), NaN, NaN, 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', 'w', ...
                    'MarkerEdgeColor', [0.3 0.3 0.3]);
                labels = {'A$_{900}$, A$_{600}$', 'B$_{900}$, B$_{600}$', 'C$_{900}$, C$_{600}$', 'D$_{900}$', ...
                    'E$_{900}$', '$B_1^+$ = 0.9, 1.1', 'UNI fold'};
                legendHandle = legend(ax(3), lineHandles, labels, 'Orientation', 'horizontal', 'NumColumns', 7, ...
                    'Box', 'off', 'Interpreter', style.interpreter, 'FontSize', style.fontSize.base, ...
                    'AutoUpdate', 'off');
                legendHandle.ItemTokenSize = [18 10];
                legendHandle.Units         = 'normalized';
                % between the x labels of row 1 and the titles of row 2
                yMiddle                    = (axBottom(1) - 0.075 + axBottom(2) + axHeight + 0.085) / 2;
                legendHandle.Position(1:2) = [0.5 - legendHandle.Position(3) / 2, ...
                    yMiddle - legendHandle.Position(4) / 2];
            end
        end
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_fig_protocols'));
        close(fig);
        end

        function cross_protocol(config, options)
        %CROSS_PROTOCOL Figures 2 (ses-1, 0.9 mm) and 6 (ses-2, 0.6 mm): agreement of the protocols.
        %   fig_curves.cross_protocol(config)
        %   fig_curves.cross_protocol(config, 'Session', session)
        %   fig_curves.cross_protocol(config, 'Session', session, 'Subject', subject)
        %
        %   Rows: the models M0 (B1+ = 1, eta 0.96), MB (Sa2RAGE B1+, eta 0.96) and ME (B1+ and linear eta(R1)). Left:
        %   brain R1 histograms of one subject for every protocol of the session (ses-2: the 0.6 mm protocols from the
        %   noise-matched NLM maps, C900 of that session dashed grey), with the mean over the protocols of that
        %   subject's tissue medians as a dotted line and its value under the axis. Right: CSF, GM and WM medians of
        %   every protocol relative to the mean over protocols, per subject (groups of three), with the cross-protocol
        %   SD in 10^-3 s^-1 (unfiltered maps).
        %
        %   Inputs
        %     config       struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subject'    subject of the histograms (default 'sub-02')
        %     'Session'    'ses-1' (default: Figure 2) or 'ses-2' (Figure 6)
        %
        %   Outputs (files)
        %     figures/eta_fig_crossprot_900.{pdf,png} or eta_fig_crossprot_600.{pdf,png}
        %
        %   Reads: results/eta_numbers.json, results/eta_hist.mat (er1.numbers.eta_numbers).
        %
        %   See also er1.numbers.eta_numbers, er1.fig.style.

        arguments
            config (1, 1) struct                                                            = er1.config.setup()
            options.Session (1, :) char {mustBeMember(options.Session, {'ses-1', 'ses-2'})} = 'ses-1'
            options.Subject (1, :) char                                                     = 'sub-02'
        end
        session = options.Session;

        style      = er1.fig.style();
        ink        = style.ink;
        muted      = er1.fig.hex_to_rgb('#6b6b6b');
        gridColour = er1.fig.hex_to_rgb('#e3e3e0');
        % tissue medians (er1.numbers.eta_numbers) and brain R1 histograms (eta_hist.mat, er1.numbers.eta_numbers)
        numbers    = jsondecode(fileread(fullfile(config.work, 'results', 'eta_numbers.json')));
        histograms = load(fullfile(config.work, 'results', 'eta_hist.mat'));
        centres    = 0.5 * (histograms.edges(1:end - 1) + histograms.edges(2:end));
        binWidth   = histograms.edges(2) - histograms.edges(1);
        sessionKey = strrep(session, '-', '');
        % protocols of the session; at 0.6 mm the NLM-denoised histograms and the C900 repeat (dashed)
        if strcmp(session, 'ses-1')
            names = {'A900', 'B900', 'C900', 'D900', 'E900'};
            nlm   = false;
            file  = 'eta_fig_crossprot_900';
        else
            names = {'A600', 'B600', 'C600', 'C900'};
            nlm   = true;
            file  = 'eta_fig_crossprot_600';
        end
        protocols  = er1.config.protocols(config, 'Session', session);
        protocols  = arrayfun(@(k) protocols(strcmp({protocols.name}, names{k})), 1:numel(names));
        isRepeat   = strcmp(session, 'ses-2') & strcmp(names, 'C900');
        colour     = @(k) er1.fig.hex_to_rgb(protocols(k).colour);
        models     = {'M0', 'MB', 'ME'};
        modelLabel = struct('M0', '$B^+_{1,\mathrm{nom}}$, $\eta_{96}$', ...
            'MB', '$B^+_{1,\mathrm{corr}}$, $\eta_{96}$', 'ME', '$B^+_{1,\mathrm{corr}}$, $\eta_{R_1}$');
        subjects     = {'sub-01', 'sub-02', 'sub-03'};
        subjectField = matlab.lang.makeValidName(options.Subject);
        xLimits      = [0.03 1.6];                     % as ATR paper Fig. 3
        tissueRanges = er1.data.tissue_ranges(config);
        tissueNames  = {'CSF', 'GM', 'WM'};
        % common density scale: the largest histogram value in the plotted R1 range, over all models and protocols
        yMaxAll      = 0;
        for i = 1:numel(models)
            for k = 1:numel(names)
                key = histogram_key(histograms, subjectField, sessionKey, names{k}, models{i}, nlm);
                if isempty(key)
                    continue
                end
                counts  = double(histograms.(key));
                counts  = counts / sum(counts) / binWidth;
                yMaxAll = max(yMaxAll, max(counts(centres >= xLimits(1) & centres <= xLimits(2))));
            end
        end

        % layout: as the matplotlib original (width ratios 1.6 : 1, wspace 0.28, hspace 0.45)
        heightIn   = 1.55 * numel(models) + 0.6;
        figWidth   = style.width.double;
        figHeight  = heightIn * 2.54;
        left       = 0.07;
        right      = 0.985;
        bottom     = 0.1;
        top        = 1 - 0.42 / heightIn;
        nModels    = numel(models);
        cellHeight = (top - bottom) / (nModels + 0.45 * (nModels - 1));
        gapHeight  = 0.45 * cellHeight;
        cellWidth  = (right - left) / (2.5 + 0.55 + 0.14);   % room for the tissue names and the SD column
        gapWidth   = 0.30 * cellWidth;
        widths     = [1.75 1] * cellWidth;
        fig        = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 figWidth figHeight]);
        % one row per model: (a-c) R1 histograms of one subject, (d-f) tissue medians of all subjects
        for i = 1:nModels
            % the two axes of this row; then the density of every protocol, normalised to area 1
            y0      = top - i * cellHeight - (i - 1) * gapHeight;
            axLeft  = axes(fig, 'Units', 'normalized', 'Position', [left y0 widths(1) cellHeight]);
            axRight = axes(fig, 'Units', 'normalized', ...
                'Position', [left + widths(1) + gapWidth y0 widths(2) cellHeight]);
            hold(axLeft, 'on');
            hold(axRight, 'on');
            model = models{i};
            yMax  = 0;
            for k = 1:numel(names)
                key = histogram_key(histograms, subjectField, sessionKey, names{k}, model, nlm);
                if isempty(key)
                    continue
                end
                counts     = double(histograms.(key));
                counts     = counts / sum(counts) / binWidth;
                yMax       = max(yMax, max(counts(centres >= xLimits(1) & centres <= xLimits(2))));
                lineColour = colour(k);
                lineStyle  = '-';
                if isRepeat(k)
                    lineStyle = '--';
                end
                plot(axLeft, centres, counts, lineStyle, 'Color', lineColour, 'LineWidth', 0.9, 'LineJoin', 'round');
            end
            % histogram axes styled as ATR paper Fig. 3: R1 from 0.03 s^-1, tissue ranges shaded,
            % zero line, density ticks, frame (no grey background: in the ATR paper it marks the model of this paper)
            % y range and ticks shared by all rows
            high    = 1.05 * yMaxAll * 1.12;
            yLimits = [-0.06 * high, high];
            yTicks  = er1.fig.nice_ticks(high, 'MaxBins', 4);
            for iTissueRange = 1:3
                tissueRange = tissueRanges.(tissueNames{iTissueRange});
                patch(axLeft, tissueRange([1 2 2 1]), yLimits([1 1 2 2]), style.tissue.(tissueNames{iTissueRange}), ...
                    'FaceAlpha', 0.45, 'EdgeColor', 'none');
                if i == 1
                    % tissue name in the upper right corner of its band
                    text(axLeft, tissueRange(2) - 0.012, yLimits(1) + 0.985 * diff(yLimits), ...
                        tissueNames{iTissueRange}, ...
                        'FontSize', style.fontSize.base, ...
                        'Color', [0.35 0.35 0.35], ...
                        'HorizontalAlignment', 'right', ...
                        'VerticalAlignment', 'top', ...
                        'Interpreter', style.interpreter);
                end
            end
            % tissue mean: the mean over the protocols of this subject's tissue medians in this model, as a dotted
            % line in a dark tissue colour, its value written under the axis
            subjectMedians = numbers.medians.(subjectField).(sessionKey);
            for iTissueRange = 1:3
                tissueName = tissueNames{iTissueRange};
                tissueMean = mean(cellfun(@(protocolName) subjectMedians.(protocolName).(model).(tissueName), names));
                meanColour = 0.55 * style.tissue.(tissueName);
                plot(axLeft, [tissueMean tissueMean], yLimits, ':', 'LineWidth', 1.0, 'Color', meanColour);
                text(axLeft, tissueMean, yLimits(1), sprintf('$%.2f$', tissueMean), ...
                    'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'top', ...
                    'Clipping', 'off', ...
                    'FontSize', style.fontSize.tick, ...
                    'Color', meanColour, ...
                    'Interpreter', style.interpreter);
            end
            plot(axLeft, xLimits, [0 0], '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
            uistack(findobj(axLeft.Children, 'Type', 'patch'), 'bottom');
            set(axLeft, 'XLim', xLimits, 'YLim', yLimits, 'Box', 'off', 'Layer', 'top', 'TickDir', 'out', ...
                'LineWidth', style.axesLineWidth, 'XColor', ink, 'YColor', ink, 'FontSize', style.fontSize.tick, ...
                'TickLabelInterpreter', style.interpreter, 'TickLength', [2.5 2.5] / 148.9, 'YTick', yTicks, ...
                'XTick', [0.5 1.0 1.5]);
            er1.fig.draw_frame(axLeft, 'LineWidth', style.axesLineWidth, 'Colour', ink);
            axLeft.YTickLabel = arrayfun(@(v) sprintf('$%g$', v), yTicks, 'UniformOutput', false);
            axLeft.XTickLabel = {'$0.5$', '$1.0$', '$1.5$'};
            % minor ticks every 0.1 s^-1, drawn by hand below the axis (1.4 pt long, in data units)
            minorLength       = 1.4 / (cellHeight * figHeight / 2.54 * 72) * diff(yLimits);
            for xTick = setdiff(round(0.1:0.1:1.5, 1), [0.5 1.0 1.5])
                plot(axLeft, [xTick xTick], yLimits(1) - [0 minorLength], '-', 'Color', ink, 'LineWidth', 0.4, ...
                    'Clipping', 'off');
            end
            ylabel(axLeft, 'density [s]', 'Interpreter', style.interpreter, 'FontSize', style.fontSize.base, ...
                'Color', ink);
            text(axLeft, -0.075, 1.02, sprintf('(%s)', 'a' + i - 1), 'Units', 'normalized', ...
                'Interpreter', style.interpreter, 'FontSize', style.fontSize.title, 'Color', ink, ...
                'VerticalAlignment', 'bottom');
            title(axLeft, modelLabel.(model), 'Interpreter', style.interpreter, 'FontSize', style.fontSize.title, ...
                'FontWeight', 'normal', 'Color', ink, 'HorizontalAlignment', 'left', 'Units', 'normalized', ...
                'Position', [0 1.02 0]);
            if i == nModels
                xlabel(axLeft, '$R_1$ [s$^{-1}$]', 'Interpreter', style.interpreter, ...
                    'FontSize', style.fontSize.base, 'Color', ink);
            end
            % medians relative to the protocol mean, rotated (Doumont): deviation along x (the R1 direction of the
            % histograms), one row per subject and tissue, labels horizontal; cross-protocol SD at the right
            plot(axRight, [0 0], [-10.8 0.8], '-', 'Color', gridColour, 'LineWidth', 0.6);
            tissues       = {'CSF', 'GM', 'WM'};
            subjectMarker = {'o', 's', 'd'};
            % per tissue and subject: range over the protocols, each protocol's median and the SD [10^-3 s^-1]
            for iTissue = 1:3
                for iSubject = 1:3
                    % row y0: tissues four rows apart, subjects one row apart
                    sessionMedians  = numbers.medians.(matlab.lang.makeValidName(subjects{iSubject})).(sessionKey);
                    protocolMedians = cellfun(@(protocolName) ...
                        sessionMedians.(protocolName).(model).(tissues{iTissue}), names);
                    y0              = -((iTissue - 1) * 4 + (iSubject - 1));
                    plot(axRight, [min(protocolMedians) max(protocolMedians)] - mean(protocolMedians), [y0 y0], ...
                        '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
                    for k = 1:numel(names)
                        % open symbol: subject; colour: protocol (also for the C900 repeat)
                        scatter(axRight, protocolMedians(k) - mean(protocolMedians), y0, 14, colour(k), ...
                            subjectMarker{iSubject}, 'LineWidth', 0.7);
                    end
                    text(axRight, 0.113, y0, sprintf('%.0f', std(protocolMedians) * 1e3), ...
                        'HorizontalAlignment', 'center', 'Clipping', 'off', 'VerticalAlignment', 'middle', ...
                        'FontSize', style.fontSize.tick, 'Color', muted, 'Interpreter', style.interpreter);
                end
                text(axRight, -0.11, -((iTissue - 1) * 4 + 1), tissues{iTissue}, 'Interpreter', style.interpreter, ...
                    'FontSize', style.fontSize.base, 'Color', ink, 'HorizontalAlignment', 'right', ...
                    'VerticalAlignment', 'middle');
            end
            % axes of (d-f): rows CSF, GM, WM with the three subjects each
            style_axes(axRight, style, gridColour);
            set(axRight, 'XLim', [-0.1 0.1], 'YLim', [-10.8 0.8], 'XTick', -0.1:0.05:0.1, ...
                'YTick', -[10 9 8 6 5 4 2 1 0], 'YGrid', 'off');
            % subjects told apart by the symbols (key at the top)
            axRight.YTickLabel       = {};
            axRight.YAxis.TickLength = [0 0];
            axRight.XTickLabel       = arrayfun(@(v) sprintf('$%.2f$', v), -0.1:0.05:0.1, 'UniformOutput', false);
            if i == 1
                text(axRight, 0.113, 0.8, {'SD', '[$10^{-3}$ s$^{-1}$]'}, 'Interpreter', style.interpreter, ...
                    'FontSize', style.fontSize.tick, 'Color', muted, 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom');
                title(axRight, 'tissue medians $-$ mean over protocols', 'Interpreter', style.interpreter, ...
                    'FontSize', style.fontSize.base, 'FontWeight', 'normal', 'Color', ink, ...
                    'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);
            end
            if i == nModels
                xlabel(axRight, '$\Delta R_1$ [s$^{-1}$]', 'Interpreter', style.interpreter, ...
                    'FontSize', style.fontSize.base, 'Color', ink);
            end
            % panel letter above the tissue names, right-aligned with them
            text(axRight, -0.11, 0.8, sprintf('(%s)', 'd' + i - 1), 'Units', 'data', ...
                'Interpreter', style.interpreter, 'FontSize', style.fontSize.title, 'Color', ink, ...
                'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'Clipping', 'off');
        end
        % legend across the top
        overlay = axes(fig, 'Units', 'normalized', 'Position', [0 top 1 1 - top], 'Visible', 'off', ...
            'XLim', [0 1], 'YLim', [0 1]);
        hold(overlay, 'on');
        % protocol keys and the tissue-mean key, packed by the width of their texts and centred over the histograms
        keyLength = 0.025;                                       % length of a key line
        keyGap    = 0.006;                                       % between a key line and its text
        entryGap  = 0.022;                                       % between two entries
        keys      = cell(1, 0);                                  % {line style, colour, label} per entry
        for k = 1:numel(names)
            labelText = er1.fig.protocol_label(names{k});
            lineStyle = '-';
            if isRepeat(k)
                labelText = 'C$_{900}$ (0.9 mm)';
                lineStyle = '--';
            end
            keys{end + 1} = {lineStyle, colour(k), labelText}; %#ok<AGROW>
        end
        keys{end + 1} = {':', [0.35 0.35 0.35], 'tissue mean'};
        % drawn from x = 0, then moved as a group
        keyHandles = gobjects(0);
        xNext      = 0;
        for iKey = 1:numel(keys)
            keyHandles(end + 1) = plot(overlay, xNext + [0 keyLength], [0.55 0.55], keys{iKey}{1}, ...
                'Color', keys{iKey}{2}, 'LineWidth', 1.2); %#ok<AGROW>
            keyHandles(end + 1) = text(overlay, xNext + keyLength + keyGap, 0.55, keys{iKey}{3}, ...
                'Interpreter', style.interpreter, ...
                'FontSize', style.fontSize.base, ...
                'Color', ink, ...
                'VerticalAlignment', 'middle'); %#ok<AGROW>
            xNext = keyHandles(end).Extent(1) + keyHandles(end).Extent(3) + entryGap;
        end
        shift_handles(keyHandles, left + widths(1) / 2 - (xNext - entryGap) / 2);

        % subject key (three symbols and a text) centred over the median column
        subjectHandles = gobjects(0);
        for iSubject = 1:3
            subjectHandles(end + 1) = plot(overlay, 0.003 + (iSubject - 1) * 0.013, 0.55, subjectMarker{iSubject}, ...
                'Color', ink, 'MarkerFaceColor', 'w', 'MarkerSize', 4); %#ok<AGROW>
        end
        subjectHandles(end + 1) = text(overlay, 0.040, 0.55, 'subject 1--3', 'Interpreter', style.interpreter, ...
            'FontSize', style.fontSize.base, 'Color', ink, 'VerticalAlignment', 'middle');
        subjectWidth = subjectHandles(end).Extent(1) + subjectHandles(end).Extent(3);
        shift_handles(subjectHandles, left + widths(1) + gapWidth + widths(2) / 2 - subjectWidth / 2);
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', file));
        close(fig);
        end

        function b1_pulse(config, options)
        %B1_PULSE Figure 3: eta does not depend on B1+ or the pulse amplitude.
        %   fig_curves.b1_pulse(config)
        %   fig_curves.b1_pulse(config, Name, Value)
        %
        %   Draws (a) the best common eta per Sa2RAGE B1+ bin for GM and WM in one panel (same units, one scale; tissues
        %   labelled directly, subjects by symbol) and (b) C900 Normal minus C900 Fast as a rotated dot chart
        %   (difference along x, one row per model and tissue, labels horizontal; as the median panels of Figure 2).
        %
        %   Inputs
        %     config       struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Name'       file name of the figure (default 'eta_fig_b1_pulse')
        %     'Results'    the eta-against-B1+ scan (default 'eta_vs_b1_ses-1.mat')
        %     'Points'     false draws only the smoothed curves (default true)
        %     'Smooth'     per subject a voxel-count-weighted Gaussian mean (etaVsB1.smoothSD; default true)
        %
        %   Outputs (files)
        %     figures/<Name>.{pdf,png}
        %
        %   Reads: results/eta_vs_b1_ses-1.mat (er1.eta_checks.eta_vs_b1), results/eta_numbers.json.
        %
        %   See also er1.eta_checks.eta_vs_b1, er1.util.eta_vs_b1_smooth.

        arguments
            config (1, 1) struct          = er1.config.setup()
            options.Name (1, :) char      = 'eta_fig_b1_pulse'
            options.Results (1, :) char   = 'eta_vs_b1_ses-1.mat'
            options.Points (1, 1) logical = true            % false: only the smoothed curves
            % per subject a voxel-count-weighted Gaussian mean (etaVsB1.smoothSD)
            options.Smooth (1, 1) logical = true
        end
        % settings of the eta-B1+ bins, results of er1.eta_checks.eta_vs_b1 and the tissue medians
        vsB1Parameters = er1.config.analysis(config).etaVsB1;
        shade          = {[0.72 0.72 0.72], [0.45 0.45 0.45], [0.12 0.12 0.12]};   % subjects 1-3 when smoothed
        style          = er1.fig.style();
        commonStyle    = er1.fig.common(style);
        ink            = style.ink;
        vsB1Results    = load(fullfile(config.work, 'results', options.Results));
        numbers        = jsondecode(fileread(fullfile(config.work, 'results', 'eta_numbers.json')));
        % two panels: (a) eta against B1+, (b) C900 Normal - Fast inversion pulse
        heightIn = 2.5;
        fig      = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 style.width.double heightIn * 2.54]);
        axLeft   = axes(fig, 'Units', 'normalized', 'Position', [0.075 0.19 0.40 0.70]);
        hold(axLeft, 'on');
        axRight  = axes(fig, 'Units', 'normalized', 'Position', [0.585 0.19 0.29 0.70]);
        hold(axRight, 'on');

        % (a) eta against B1+, GM and WM in one panel
        tissues      = cellstr(vsB1Results.tissues(:)');                % GM, WM (and CSF when scanned)
        nTissue      = numel(tissues);
        smoothLines  = cell(nTissue, 3);                                % {B1+, eta} of the smoothed curve
        pooled       = cell(1, nTissue);                        % bin eta and voxel counts per tissue, all subjects
        tissueMedian = zeros(1, nTissue);
        textHandle   = gobjects(1, nTissue);                            % tissue labels (grid lines stop before them)
        for i = 1:nTissue
            colour = commonStyle.tissue.(tissues{i});
            for iSubject = 1:3
                % bins with enough voxels (B1+ bin centres, best eta, voxel count); weighted Gaussian mean
                [B1Smooth, etaSmooth, B1Bins, etaBins, binWeight] = er1.util.eta_vs_b1_smooth(vsB1Results, ...
                    iSubject, i, vsB1Parameters);
                pooled{i} = [pooled{i}; etaBins(:) binWeight(:)];
                if isempty(B1Bins)
                    continue
                end
                if options.Smooth                               % points small, one smooth grey line per subject on top
                    if options.Points
                        plot(axLeft, B1Bins, etaBins, commonStyle.subMarker{iSubject}, 'Color', [colour 0.6], ...
                            'MarkerSize', 2.2, 'LineWidth', 0.5);
                    end
                    smoothLines{i, iSubject} = {B1Smooth, etaSmooth};
                else
                    % points joined by a line, no smoothing
                    plot(axLeft, B1Bins, etaBins, '-', 'Color', [colour 0.5], 'LineWidth', 0.7);
                    plot(axLeft, B1Bins, etaBins, commonStyle.subMarker{iSubject}, 'Color', colour, ...
                        'MarkerFaceColor', 'w', 'MarkerSize', 3.2, 'LineWidth', 0.7);
                end
            end
            % tissue median: voxel-weighted median of the bin eta over all subjects; label at the right edge
            pooledSorted     = sortrows(pooled{i}, 1);
            cumulativeWeight = cumsum(pooledSorted(:, 2)) / sum(pooledSorted(:, 2));
            tissueMedian(i)  = pooledSorted(find(cumulativeWeight >= 0.5, 1), 1);
            textHandle(i)    = text(axLeft, 1.245, tissueMedian(i), tissues{i}, 'Color', colour, ...
                'FontSize', style.fontSize.base, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', ...
                'Interpreter', style.interpreter);
        end
        % smoothed lines on top of all points
        for i = 1:nTissue
            for iSubject = 1:3
                if ~isempty(smoothLines{i, iSubject})
                    plot(axLeft, smoothLines{i, iSubject}{1}, smoothLines{i, iSubject}{2}, '-', ...
                        'Color', shade{iSubject}, 'LineWidth', 1.1);
                end
            end
        end
        commonStyle.labels(axLeft, '$B_1^+$ (Sa2RAGE, relative)', 'best common $\eta$', '');
        set(axLeft, 'XLim', [0.7 1.25], 'YLim', [0.76 0.98], 'XTick', 0.7:0.1:1.2, 'YTick', 0.8:0.05:0.95, ...
            'XGrid', 'off');
        axLeft.XTickLabel = compose('$%.1f$', axLeft.XTick);
        axLeft.YTickLabel = compose('$%.2f$', axLeft.YTick);
        if ~options.Points                                  % curves only: one horizontal key at the bottom (lines only)
            % room above the highest smoothed curve
            drawn = smoothLines(~cellfun(@isempty, smoothLines));
            yTop  = max([0.98; cellfun(@(curve) max(curve{2}), drawn) + 0.015]);
            set(axLeft, 'YLim', [0.75 yTop]);
            axKey = axes(fig, 'Units', 'normalized', 'Position', axLeft.Position, 'Visible', 'off', ...
                'XLim', [0 1], 'YLim', [0 1]);
            hold(axKey, 'on');
            xKey = 0.03;
            yKey = 0.07;
            for iSubject = 1:3
                plot(axKey, xKey + [0 0.055], [yKey yKey], '-', 'Color', shade{iSubject}, 'LineWidth', 1.1);
                keyHandle = text(axKey, xKey + 0.07, yKey, sprintf('subject %d', iSubject), ...
                    'FontSize', style.fontSize.base, 'Color', ink, 'VerticalAlignment', 'middle', ...
                    'Interpreter', style.interpreter);
                xKey = keyHandle.Extent(1) + keyHandle.Extent(3) + 0.06;
            end
        end
        % with the points: subject key in the top left
        entry = struct('label', 'subject 1--3', 'lineSpec', '-', 'props', {{'Color', 'none', 'Tag', 'subjects'}});
        if options.Points
            % a key line without colour; the three subject symbols are drawn on it
            axLegend       = er1.fig.manual_legend(axLeft, [0 0.17], 'northwest', entry, ...
                'FontSize', style.fontSize.base);
            subjectHandles = findobj(axLegend, 'Tag', 'subjects');
            xMarks         = linspace(subjectHandles.XData(1), subjectHandles.XData(2), 3);
            for iSubject = 1:3
                keyColour = ink;
                if options.Smooth
                    keyColour = shade{iSubject};
                end
                plot(axLegend, xMarks(iSubject), subjectHandles.YData(1), commonStyle.subMarker{iSubject}, ...
                    'Color', keyColour, 'MarkerFaceColor', 'w', 'MarkerSize', 3.2, 'LineWidth', 0.9);
            end
        end
        axLeft.YTick      = sort(tissueMedian);                          % ticks at the tissue medians
        axLeft.YTickLabel = compose('$%.3f$', axLeft.YTick);
        axLeft.YGrid      = 'off';                                 % horizontal grid lines end before the tissue labels
        for i = 1:nTissue
            guideLine = plot(axLeft, [axLeft.XLim(1), textHandle(i).Extent(1) - 0.012], tissueMedian(i) * [1 1], ...
                '-', 'Color', commonStyle.grid, 'LineWidth', 0.5);
            uistack(guideLine, 'bottom');
        end
        fprintf('fig_b1_pulse: tissue median eta GM %.3f, WM %.3f\n', tissueMedian(1), tissueMedian(2));
        text(axLeft, -0.13, 1.02, '(a)', 'Units', 'normalized', 'FontSize', style.fontSize.title, 'Color', ink, ...
            'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter);

        % (b) C900 Normal - Fast, rotated: one row per model and tissue
        models            = {'M0', 'MB', 'ME'};
        modelLabelHandles = gobjects(1, 3);
        modelLabel        = {'$B^+_{1,\mathrm{nom}}$, $\eta_{96}$', '$B^+_{1,\mathrm{corr}}$, $\eta_{96}$', ...
            '$B^+_{1,\mathrm{corr}}$, $\eta_{R_1}$'};
        tissueOrder = {'CSF', 'GM', 'WM'};
        plot(axRight, [0 0], [-10.8 0.8], '-', 'Color', commonStyle.muted, 'LineWidth', 0.6);
        % per model, tissue and subject: Normal minus Fast median of C900 [10^-3 s^-1]
        for iModel = 1:3
            for iTissue = 1:3
                % row y0: models four rows apart, tissues one row apart
                y0 = -((iModel - 1) * 4 + (iTissue - 1));
                for iSubject = 1:3
                    session1Median   = numbers.medians.(sprintf('sub_%02d', iSubject)).ses1;
                    normalDifference = session1Median.C900Normal.(models{iModel}).(tissueOrder{iTissue}) ...
                        - session1Median.C900.(models{iModel}).(tissueOrder{iTissue});
                    scatter(axRight, normalDifference * 1e3, y0, 14, commonStyle.tissue.(tissueOrder{iTissue}), ...
                        commonStyle.subMarker{iSubject}, 'LineWidth', 0.7);
                end
                text(axRight, -12.4, y0, tissueOrder{iTissue}, 'Color', commonStyle.tissue.(tissueOrder{iTissue}), ...
                    'FontSize', style.fontSize.tick, 'HorizontalAlignment', 'right', ...
                    'VerticalAlignment', 'middle', 'Interpreter', style.interpreter);
            end
            % model label at the right of its three rows
            modelLabelHandles(iModel) = text(axRight, 5.7, -((iModel - 1) * 4 + 1), modelLabel{iModel}, ...
                'Color', ink, 'FontSize', style.fontSize.base, 'HorizontalAlignment', 'left', ...
                'VerticalAlignment', 'middle', 'Interpreter', style.interpreter, 'Clipping', 'off');
        end
        commonStyle.labels(axRight, 'C$_{900}$ Normal $-$ Fast [$10^{-3}$ s$^{-1}$]', '', '');
        set(axRight, 'XLim', [-12 5], 'YLim', [-10.8 0.8], 'XTick', -10:5:5, 'YTick', [], 'YGrid', 'off', ...
            'YColor', 'none');
        axRight.XTickLabel = compose('$%d$', axRight.XTick);
        % grid lines at -10 and -5 only (none at the right edge)
        axRight.XGrid      = 'off';
        for xGuide = [-10 -5]
            guideLine = plot(axRight, [xGuide xGuide], axRight.YLim, '-', 'Color', commonStyle.grid, ...
                'LineWidth', 0.5);
            uistack(guideLine, 'bottom');
        end
        text(axRight, -0.17, 1.02, '(b)', 'Units', 'normalized', 'FontSize', style.fontSize.title, 'Color', ink, ...
            'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter);
        if ~options.Points                                  % subject key of (b)
            % key on the title line
            axOverlay = axes(fig, 'Units', 'normalized', 'Position', axRight.Position, 'Visible', 'off', ...
                'XLim', [0 1], 'YLim', [0 1], 'Clipping', 'off');
            hold(axOverlay, 'on');
            % column key, left-aligned with the model labels
            xKey = (modelLabelHandles(1).Extent(1) - axRight.XLim(1)) / diff(axRight.XLim);
            for iSubject = 1:3
                yKey = 1.08 - (iSubject - 1) * 0.065;
                plot(axOverlay, xKey + 0.012, yKey, commonStyle.subMarker{iSubject}, 'Color', commonStyle.muted, ...
                    'MarkerFaceColor', 'w', 'MarkerSize', 3.5, 'LineWidth', 0.7, 'Clipping', 'off');
                text(axOverlay, xKey + 0.045, yKey, sprintf('subject %d', iSubject), ...
                    'FontSize', style.fontSize.base, 'Color', ink, 'VerticalAlignment', 'middle', ...
                    'Interpreter', style.interpreter, 'Clipping', 'off');
            end
        end
        % panel titles, left-aligned above the axes
        title(axRight, 'inversion-pulse amplitude', 'Interpreter', style.interpreter, ...
            'FontSize', style.fontSize.title, 'FontWeight', 'normal', 'Color', ink, 'HorizontalAlignment', 'left', ...
            'Units', 'normalized', 'Position', [0 1.02 0]);
        title(axLeft, '$\eta$ against $B_1^+$', 'Interpreter', style.interpreter, 'FontSize', style.fontSize.title, ...
            'FontWeight', 'normal', 'Color', ink, 'HorizontalAlignment', 'left', 'Units', 'normalized', ...
            'Position', [0 1.02 0]);
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', options.Name));
        close(fig);
        end

        function sweep(config)
        %SWEEP Figure 4: GM and WM medians and their cross-protocol SD against one constant eta (sub-02).
        %   fig_curves.sweep(config)
        %
        %   Draws (a) GM and (b) WM medians of the five 0.9 mm protocols against the constant eta of the sweep
        %   (er1.eta_checks.eta_sweep; Sa2RAGE B1+) and (c) their cross-protocol SD, with the eta of minimal SD from a
        %   parabola fitted to SD^2 over the grid minimum and two points on each side (drawn instead of the straight
        %   segments there); the x ticks mark these eta (and the ends of the sweep, and 0.96).
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_fig_sweep.{pdf,png}
        %
        %   Reads: results/atr_eta_sweep_ses-1_sub-02.csv.
        %
        %   See also er1.eta_checks.eta_sweep, er1.supporting.d_eta_sensitivity.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        style       = er1.fig.style();
        commonStyle = er1.fig.common(style);
        % GM and WM medians of the five protocols over the eta grid (er1.eta_checks.eta_sweep, sub-02)
        sweepTable = readtable(fullfile(config.work, 'results', 'atr_eta_sweep_ses-1_sub-02.csv'), ...
            'TextType', 'string', 'Delimiter', ',', 'VariableNamingRule', 'preserve');
        names     = {'A900', 'B900', 'C900', 'D900', 'E900'};
        protocols = er1.config.protocols(config, 'Session', 'ses-1');
        fig       = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 style.width.double 2.3 * 2.54]);
        ax        = commonStyle.row_axes(fig, [1 1 1], [0.075 0.99 0.17 0.9], 0.38);
        gmMedians = [];
        wmMedians = [];
        % (a, b) one curve per protocol; gmMedians and wmMedians collect them as columns (eta x protocol)
        for k = 1:numel(names)
            protocolRows = sweepTable(sweepTable.protocol == names{k}, :);
            colour       = er1.fig.hex_to_rgb(protocols(strcmp({protocols.name}, names{k})).colour);
            plot(ax(1), protocolRows.eta, protocolRows.gm_median, '-s', 'MarkerSize', 2.4, 'Color', colour, ...
                'MarkerFaceColor', colour, 'LineWidth', 0.9);
            plot(ax(2), protocolRows.eta, protocolRows.wm_median, '-s', 'MarkerSize', 2.4, 'Color', colour, ...
                'MarkerFaceColor', colour, 'LineWidth', 0.9);
            gmMedians = [gmMedians protocolRows.gm_median]; %#ok<AGROW>
            wmMedians = [wmMedians protocolRows.wm_median]; %#ok<AGROW>
            etaValues = protocolRows.eta;
        end
        % (c) SD over the protocols against eta
        tissues    = {'GM', 'WM'};
        sdTissue   = {std(gmMedians, 0, 2), std(wmMedians, 0, 2)};
        etaMinimum = zeros(1, 2);
        yTop       = 1.05e3 * max(cellfun(@max, sdTissue));
        for iTissue = 1:2
            % parabola fitted to SD^2 at five points: the minimum and two on each side; eta at its vertex
            [~, iMin]           = min(sdTissue{iTissue});
            fitPoints           = max(1, min(numel(etaValues) - 4, iMin - 2)) + (0:4);
            parabola            = polyfit(etaValues(fitPoints), sdTissue{iTissue}(fitPoints) .^ 2, 2);
            etaMinimum(iTissue) = -parabola(2) / (2 * parabola(1));
            % one curve: straight segments between the grid points, the parabola over its five points (least
            % squares, so the joins are nearly but not exactly continuous)
            etaFine  = linspace(etaValues(fitPoints(1)), etaValues(fitPoints(end)), 80);
            etaCurve = [etaValues(1:fitPoints(1) - 1); etaFine(:); etaValues(fitPoints(end) + 1:end)];
            sdCurve  = [sdTissue{iTissue}(1:fitPoints(1) - 1)
                sqrt(max(polyval(parabola, etaFine(:)), 0))
                sdTissue{iTissue}(fitPoints(end) + 1:end)];
            plot(ax(3), etaCurve, sdCurve * 1e3, '-', 'Color', commonStyle.tissue.(tissues{iTissue}), 'LineWidth', 1.0);
            plot(ax(3), etaValues, sdTissue{iTissue} * 1e3, 's', 'MarkerSize', 2.7, ...
                'Color', commonStyle.tissue.(tissues{iTissue}), ...
                'MarkerFaceColor', commonStyle.tissue.(tissues{iTissue}));
        end
        % (a, b) medians against eta, with 0.96 (dashed) and the eta of minimal SD (dotted)
        pad     = @(values) [min(values(:)) max(values(:))] + [-0.05 0.05] * (max(values(:)) - min(values(:)));
        xLimits = pad(etaValues);
        medians = {gmMedians, wmMedians};
        for k = 1:2
            axPanel = ax(k);
            yLimits = pad(medians{k});
            % the same three lines in every panel
            plot(axPanel, [0.96 0.96], yLimits, '--', 'Color', commonStyle.muted, 'LineWidth', 0.6);
            for iTissue = 1:2
                plot(axPanel, etaMinimum(iTissue) * [1 1], yLimits, ':', ...
                    'Color', commonStyle.tissue.(tissues{iTissue}), 'LineWidth', 0.9);
            end
            set(axPanel, 'XLim', xLimits, 'YLim', yLimits);
            % freeze the ticks before labelling them
            yTicks             = axPanel.YTick;
            axPanel.YTick      = yTicks;
            axPanel.YTickLabel = compose('$%.2f$', yTicks);
        end
        for iTissue = 1:2
            plot(ax(3), etaMinimum(iTissue) * [1 1], [0 yTop], ':', ...
                'Color', commonStyle.tissue.(tissues{iTissue}), 'LineWidth', 0.9);
        end
        plot(ax(3), [0.96 0.96], [0 yTop], '--', 'Color', commonStyle.muted, 'LineWidth', 0.6);
        set(ax(3), 'XLim', xLimits);
        % eta ticks at the first grid value, the two minima and 0.96, in every panel
        ticks  = sort([etaValues(1) etaMinimum 0.96]);                         % no tick at 1.00: too close to 0.96
        labels = arrayfun(@(tick) sprintf('$%.3f$', tick), ticks, 'UniformOutput', false);
        labels{ticks == etaValues(1)} = sprintf('$%.2f$', etaValues(1));
        labels{ticks == 0.96}         = '$0.96$';
        for axPanel = ax
            axPanel.XTick      = ticks;
            axPanel.XTickLabel = labels;
        end
        fprintf('fig_sweep: eta of minimal SD GM %.3f, WM %.3f\n', etaMinimum(1), etaMinimum(2));
        commonStyle.labels(ax(1), 'constant $\eta$', '$R_1$ [s$^{-1}$]', 'GM median');
        commonStyle.labels(ax(2), 'constant $\eta$', '$R_1$ [s$^{-1}$]', 'WM median');
        commonStyle.labels(ax(3), 'constant $\eta$', 'SD of medians [$10^{-3}$ s$^{-1}$]', 'cross-protocol SD');
        ylim(ax(3), [0 yTop]);
        % keys: protocols in (a), tissues in (c); panel letters
        colourOf = @(protocolName) er1.fig.hex_to_rgb(protocols(strcmp({protocols.name}, protocolName)).colour);
        entries  = arrayfun(@(k) struct('label', er1.fig.protocol_label(names{k}), 'lineSpec', '-s', ...
            'props', {{'Color', colourOf(names{k}), 'MarkerSize', 2.2, 'LineWidth', 0.9, ...
            'MarkerFaceColor', colourOf(names{k})}}), 1:numel(names));
        er1.fig.manual_legend(ax(1), [0 1], 'northwest', entries);
        entries = arrayfun(@(iTissue) struct('label', tissues{iTissue}, 'lineSpec', '-s', ...
            'props', {{'Color', commonStyle.tissue.(tissues{iTissue}), 'MarkerSize', 2.5, ...
            'MarkerFaceColor', commonStyle.tissue.(tissues{iTissue}), 'LineWidth', 1.0}}), 1:2);
        er1.fig.manual_legend(ax(3), [0.4 1], 'northwest', entries);
        for k = 1:3
            text(ax(k), -0.30, 1.02, sprintf('(%s)', 'a' + k - 1), 'Units', 'normalized', ...
                'FontSize', style.fontSize.title, 'Color', style.ink, 'VerticalAlignment', 'bottom', ...
                'Interpreter', style.interpreter);
        end
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_fig_sweep'));
        close(fig);
        end

        function eta_r1(config)
        %ETA_R1 Figure 5: tissue anchors of the effective inversion efficiency and the linear eta(R1).
        %   fig_curves.eta_r1(config)
        %
        %   Draws the CSF, GM and WM anchors of each subject (eta of minimal cross-protocol SD and the mean R1 there;
        %   bars: range over the leave-one-protocol-out folds; er1.eta_fit.eta_scan), the pooled line and the three
        %   leave-one-subject-out lines, the default eta = 0.96 and b0 = 0.268 s^-1 (R1 of macromolecule-free water,
        %   Callaghan et al.).
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_fig_eta_r1.{pdf,png}
        %
        %   Reads: results/eta_anchors_ses-1.csv, config/literature.json.
        %
        %   See also er1.eta_fit.eta_scan, er1.eta_fit.eta_line.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        style       = er1.fig.style();
        commonStyle = er1.fig.common(style);
        % tissue anchors (er1.eta_fit.eta_scan): fitted eta with its leave-one-protocol-out range, at the tissue R1
        anchorTable = readtable(fullfile(config.work, 'results', 'eta_anchors_ses-1.csv'), 'TextType', 'string');
        subjects    = {'sub-01', 'sub-02', 'sub-03'};
        fig         = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 style.width.onehalf 3.6 * 2.54]);
        axPanel     = axes(fig, 'Units', 'normalized', 'Position', [0.13 0.16 0.85 0.81]);
        hold(axPanel, 'on');
        % leave-one-subject-out lines (dashed), the pooled line and the default 0.96 up to the line
        R1Line = linspace(0, 1.4, 50);
        for iSubject = 1:3
            others       = anchorTable(anchorTable.subject ~= subjects{iSubject}, :);
            lineLeaveOut = polyfit(others.R1, others.eta, 1);
            plot(axPanel, R1Line, polyval(lineLeaveOut, R1Line), '--', 'Color', commonStyle.muted, 'LineWidth', 0.5);
        end
        linePooled = polyfit(anchorTable.R1, anchorTable.eta, 1);
        plot(axPanel, R1Line, polyval(linePooled, R1Line), '-', 'Color', style.ink, 'LineWidth', 0.9);
        % R1 where the pooled line reaches eta = 0.96
        R1At096 = (linePooled(2) - 0.96) / -linePooled(1);
        plot(axPanel, [0 R1At096], [0.96 0.96], ':', 'Color', commonStyle.muted, 'LineWidth', 0.7);
        text(axPanel, 0.015, 0.957, '(default)', 'FontSize', 9, 'Color', commonStyle.muted, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'Interpreter', style.interpreter);
        % anchors: colour tissue, symbol subject
        for k = 1:height(anchorTable)
            iSubject = find(strcmp(subjects, anchorTable.subject(k)));
            colour   = commonStyle.tissue.(char(anchorTable.tissue(k)));
            errorbar(axPanel, anchorTable.R1(k), anchorTable.eta(k), anchorTable.eta(k) - anchorTable.eta_lo(k), ...
                anchorTable.eta_hi(k) - anchorTable.eta(k), commonStyle.subMarker{iSubject}, ...
                'Color', colour, 'MarkerFaceColor', 'w', 'MarkerSize', 4, 'LineWidth', 0.9, 'CapSize', 3);
        end
        % ticks at the values that matter: beta_0, the tissue median R1 of GM and WM (mean over subjects), and eta at
        % R1 = 0 (intercept), the default 0.96 and the line at GM and WM; thin guides from the line to the eta axis
        beta0    = er1.config.literature(config).callaghan2015.beta0;   % R1 of macromolecule-free water
        R1Tissue  = [mean(anchorTable.R1(anchorTable.tissue == "GM")), ...
            mean(anchorTable.R1(anchorTable.tissue == "WM"))];
        etaTissue = polyval(linePooled, R1Tissue);
        % tissue labels above the line and the error bars, centred on the tissue median R1 (mean over subjects);
        % one row per label: {tissue, R1, eta}
        tissueLabels = {
            'CSF', mean(anchorTable.R1(anchorTable.tissue == "CSF")), 1.011
            'GM',  R1Tissue(1),                                        0.906
            'WM',  R1Tissue(2),                                        0.842};
        for k = 1:3
            text(axPanel, tissueLabels{k, 2}, tissueLabels{k, 3}, tissueLabels{k, 1}, ...
                'Color', commonStyle.tissue.(tissueLabels{k, 1}), 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', 'FontSize', 9, 'Interpreter', style.interpreter);
        end
        % dotted guides from the line at GM and WM to the eta axis
        for k = 1:2
            tissueNames = {'GM', 'WM'};
            colour      = commonStyle.tissue.(tissueNames{k});
            plot(axPanel, [0 R1Tissue(k)], etaTissue(k) * [1 1], ':', 'Color', colour, 'LineWidth', 0.8);
        end
        set(axPanel, 'XLim', [0 1.4], 'YLim', [0.625 1.085], 'XTick', [0 beta0 R1Tissue 1.4], ...
            'YTick', sort([etaTissue 0.96]));
        axPanel.XTickLabel = {'$0$', sprintf('$\\beta_0 = %.3f$', beta0), sprintf('$%.2f$', R1Tissue(1)), ...
            sprintf('$%.2f$', R1Tissue(2)), '$1.4$'};
        axPanel.YTickLabel = compose('$%.3f$', axPanel.YTick);
        axPanel.YTickLabel{abs(axPanel.YTick - 0.96) < 1e-9} = '$0.96$';
        commonStyle.labels(axPanel, '$R_1$ [s$^{-1}$] (tissue median at the fitted $\eta$)', ...
            'effective inversion efficiency $\eta$', '');
        set([axPanel, axPanel.XLabel, axPanel.YLabel], 'FontSize', 9);
        set(axPanel, 'XGrid', 'off', 'YGrid', 'off');
        % legend in the upper right, rows left-aligned; the three subject symbols share one handle
        orange        = [0.93 0.49 0.13];
        legendEntries = [ ...
            struct('label', sprintf('pooled: $\\eta(R_1) = %.3f - %.3f\\,\\mathrm{s}\\cdot R_1$', ...
                linePooled(2), -linePooled(1)), 'lineSpec', '-', 'props', {{'Color', style.ink, 'LineWidth', 0.9}}), ...
            struct('label', 'leave-one-subject-out lines', 'lineSpec', '--', ...
                'props', {{'Color', commonStyle.muted, 'LineWidth', 0.5}}), ...
            struct('label', 'subject 1--3', 'lineSpec', '-', 'props', {{'Color', 'none', 'Tag', 'subjects'}}), ...
            struct('label', '$\beta_0$: macromolecule-free water (Callaghan et al.)', 'lineSpec', 'o', ...
                'props', {{'MarkerFaceColor', orange, 'MarkerEdgeColor', orange, 'MarkerSize', 5}})];
        % top of the legend at eta 1.058, in normalised axes units
        y0             = (1.058 - 0.60) / 0.46;
        axLegend       = er1.fig.manual_legend(axPanel, [1, y0], 'northeast', legendEntries, 'FontSize', 9);
        subjectHandles = findobj(axLegend, 'Tag', 'subjects');                    % invisible handle of the subject row
        xMarks         = linspace(subjectHandles.XData(1), subjectHandles.XData(2), 3);
        for iSubject = 1:3
            plot(axLegend, xMarks(iSubject), subjectHandles.YData(1), commonStyle.subMarker{iSubject}, ...
                'Color', style.ink, 'MarkerFaceColor', 'w', 'MarkerSize', 4);
        end
        % margin to the right edge (the PDF text runs wider)
        shift_x(axLegend, -0.03);
        % inset: magnified CSF anchors (subjects 2 and 3 overlap at full scale)
        zoomX = [0.236 0.300];
        zoomY = [0.945 1.006];
        rectangle(axPanel, 'Position', [zoomX(1) zoomY(1) diff(zoomX) diff(zoomY)], ...
            'EdgeColor', commonStyle.tissue.CSF, 'LineWidth', 0.5);
        % inset position given in data units of the main axes, converted to normalised figure units
        insetX     = [0.13 0.93];
        insetY     = [0.665 0.791];
        axPosition = axPanel.Position;
        xLimits    = axPanel.XLim;
        yLimits    = axPanel.YLim;
        position   = [axPosition(1) + axPosition(3) * (insetX(1) - xLimits(1)) / diff(xLimits), ...
            axPosition(2) + axPosition(4) * (insetY(1) - yLimits(1)) / diff(yLimits), ...
            axPosition(3) * diff(insetX) / diff(xLimits), axPosition(4) * diff(insetY) / diff(yLimits)];
        axInset = axes(fig, 'Units', 'normalized', 'Position', position);
        hold(axInset, 'on');
        % inset content: the same lines, beta_0 and the CSF anchors
        xZoom = linspace(zoomX(1), zoomX(2), 20);
        for iSubject = 1:3
            others = anchorTable(anchorTable.subject ~= subjects{iSubject}, :);
            plot(axInset, xZoom, polyval(polyfit(others.R1, others.eta, 1), xZoom), '--', ...
                'Color', commonStyle.muted, 'LineWidth', 0.5);
        end
        plot(axInset, xZoom, polyval(linePooled, xZoom), '-', 'Color', style.ink, 'LineWidth', 0.9);
        plot(axInset, [zoomX(1) R1At096], [0.96 0.96], ':', 'Color', commonStyle.muted, 'LineWidth', 0.7);
        plot(axInset, [beta0 beta0], zoomY, '-.', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6);
        plot(axInset, beta0, 0.96, 'o', 'MarkerFaceColor', [0.93 0.49 0.13], 'MarkerEdgeColor', [0.93 0.49 0.13], ...
            'MarkerSize', 5);
        for k = find(anchorTable.tissue == "CSF")'
            iSubject = find(strcmp(subjects, anchorTable.subject(k)));
            errorbar(axInset, anchorTable.R1(k), anchorTable.eta(k), anchorTable.eta(k) - anchorTable.eta_lo(k), ...
                anchorTable.eta_hi(k) - anchorTable.eta(k), commonStyle.subMarker{iSubject}, ...
                'Color', commonStyle.tissue.CSF, 'MarkerFaceColor', 'w', 'MarkerSize', 5, 'LineWidth', 0.9, ...
                'CapSize', 4);
        end
        set(axInset, 'XLim', zoomX, 'YLim', zoomY, 'XTick', [0.24 0.26 beta0 0.28 0.30], ...
            'YTick', [0.96 0.98 1.00], 'Box', 'on', 'TickDir', 'in', 'XColor', commonStyle.tissue.CSF, ...
            'YColor', commonStyle.tissue.CSF, 'LineWidth', 0.5, 'FontSize', 8, ...
            'TickLabelInterpreter', style.interpreter);
        axInset.XTickLabel = {'$0.24$', '$0.26$', '', '$0.28$', '$0.30$'};
        text(axInset, beta0 + 0.0007, zoomY(2) - 0.003, '$\beta_0$', 'Color', [0.45 0.45 0.45], 'FontSize', 9, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'Interpreter', style.interpreter);
        axInset.YTickLabel = compose('$%.2f$', axInset.YTick);
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_fig_eta_r1'));
        close(fig);
        end

        function leave_one_out(config)
        %LEAVE_ONE_OUT Figure S3: leave-one-protocol-out prediction errors of the three eta models.
        %   fig_curves.leave_one_out(config)
        %
        %   Draws, per tissue (CSF, GM, WM; panels stacked in one column, shared protocol axis), the median of the
        %   left-out protocol minus the mean of the training protocols at the fitted eta, for eta = 0.96, one constant
        %   eta and eta per tissue (er1.eta_checks.leave_one_out), side by side within each protocol. The RMS errors
        %   stand on the title line in the colours of the models.
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_fig_loo.{pdf,png}
        %
        %   Reads: results/eta_loo_ses-1.csv.
        %
        %   See also er1.eta_checks.leave_one_out.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        style       = er1.fig.style();
        commonStyle = er1.fig.common(style);
        fontSize    = style.fontSize.base;
        % leave-one-protocol-out errors (er1.eta_checks.leave_one_out) for three eta models
        errorTable    = readtable(fullfile(config.work, 'results', 'eta_loo_ses-1.csv'), 'TextType', 'string');
        protocolNames = unique(errorTable.left_out);                     % alphabetical: A900-E900
        nProtocols    = numel(protocolNames);
        subjects      = {'sub-01', 'sub-02', 'sub-03'};
        modelLabel    = {'$\eta_{96}$', 'one constant $\eta$ (fitted)', '$\eta_\mathrm{tissue}$ (fitted)'};
        modelColour   = {er1.fig.hex_to_rgb('#b0b0aa'), er1.fig.hex_to_rgb('#e07b39'), style.ink};
        rmsColour     = {commonStyle.muted, modelColour{2}, style.ink};
        tissues       = {'CSF', 'GM', 'WM'};
        heightCm      = 15;
        fig           = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 style.width.single heightCm]);
        % three panels stacked: CSF, GM, WM
        left        = 0.17;
        right       = 0.97;
        bottom      = 0.06;
        top         = 0.88;
        gap         = 0.055;
        panelHeight = (top - bottom - 2 * gap) / 3;
        ax          = gobjects(1, 3);
        for iTissue = 1:3
            axPanel = axes(fig, 'Units', 'normalized', ...
                'Position', [left, top - iTissue * panelHeight - (iTissue - 1) * gap, right - left, panelHeight]);
            hold(axPanel, 'on');
            ax(iTissue) = axPanel;
            plot(axPanel, [-0.6 nProtocols - 0.4], [0 0], '-', 'Color', commonStyle.muted, 'LineWidth', 0.6);
            % per model, left-out protocol and subject: error of the left-out median, models side by side (offset
            % -0.12, 0, +0.12 around the protocol's tick)
            for iModel = 0:2
                for iProtocol = 1:nProtocols
                    for iSubject = 1:3
                        row = errorTable(errorTable.subject == subjects{iSubject} ...
                            & errorTable.left_out == protocolNames(iProtocol) ...
                            & errorTable.tissue == tissues{iTissue} & errorTable.model == iModel, :);
                        scatter(axPanel, iProtocol - 1 + (iModel - 1) * 0.12, row.error * 1e3, 10, ...
                            modelColour{iModel + 1}, commonStyle.subMarker{iSubject}, 'LineWidth', 0.6);
                    end
                end
            end
            % y label on the middle panel only
            yLabel = '';
            if iTissue == 2
                yLabel = 'left-out median $-$ training mean [$10^{-3}$ s$^{-1}$]';
            end
            commonStyle.labels(axPanel, '', yLabel, '');
            set(axPanel, 'XLim', [-0.6 nProtocols - 0.4], 'YLim', [-95 95], 'XTick', 0:nProtocols - 1, ...
                'YTick', -75:25:75, 'XGrid', 'off');
            axPanel.YTickLabel = compose('$%d$', axPanel.YTick);
            axPanel.YTickLabel(mod(axPanel.YTick, 50) ~= 0) = {''};
            if iTissue == 3
                axPanel.XTickLabel           = er1.fig.protocol_label(cellstr(protocolNames));
                axPanel.TickLabelInterpreter = 'latex';
            else
                axPanel.XTickLabel = {};
            end
            text(axPanel, 0, 1.03, sprintf('(%s) %s', 'a' + iTissue - 1, tissues{iTissue}), ...
                'Units', 'normalized', 'FontSize', style.fontSize.title, 'Color', style.ink, ...
                'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter);
            % RMS of each model, right-aligned on the title line, written from the right (model 2 first)
            xText = 1;
            for iModel = 2:-1:0
                modelErrors = errorTable.error(errorTable.tissue == tissues{iTissue} & errorTable.model == iModel);
                textHandle  = text(axPanel, xText, 1.03, sprintf('$%.1f$', sqrt(mean(modelErrors .^ 2)) * 1e3), ...
                    'Units', 'normalized', 'FontSize', fontSize, 'Color', rmsColour{iModel + 1}, ...
                    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter);
                xText = textHandle.Extent(1) - 0.03;
            end
            text(axPanel, xText, 1.03, 'RMS', 'Units', 'normalized', 'FontSize', fontSize, 'Color', style.ink, ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Interpreter', style.interpreter);
        end
        % key at the top, two lines: models (open circles in their colours), then subjects
        % (the third model starts the second line; xKey moves right past each label)
        overlay = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1], 'Visible', 'off', ...
            'XLim', [0 1], 'YLim', [0 1]);
        hold(overlay, 'on');
        yKey = [0.975 0.945];
        xKey = left;
        for k = 1:3
            if k == 3
                xKey = left;
            end
            yRow = yKey(1 + (k == 3));
            plot(overlay, xKey + 0.015, yRow, 'o', 'MarkerEdgeColor', modelColour{k}, 'MarkerFaceColor', 'w', ...
                'MarkerSize', 4, 'LineWidth', 0.8);
            textHandle = text(overlay, xKey + 0.04, yRow, modelLabel{k}, 'FontSize', fontSize, 'Color', style.ink, ...
                'Interpreter', style.interpreter, 'VerticalAlignment', 'middle');
            xKey = textHandle.Extent(1) + textHandle.Extent(3) + 0.06;
        end
        for iSubject = 1:3
            plot(overlay, xKey + (iSubject - 1) * 0.022, yKey(2), commonStyle.subMarker{iSubject}, ...
                'MarkerFaceColor', 'w', 'MarkerEdgeColor', commonStyle.muted, 'MarkerSize', 4);
        end
        text(overlay, xKey + 0.07, yKey(2), 'subject 1--3', 'FontSize', fontSize, 'Color', style.ink, ...
            'Interpreter', style.interpreter, 'VerticalAlignment', 'middle');
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_fig_loo'));
        close(fig);
        end

        function b1_residual(config)
        %B1_RESIDUAL Figure S11: protocol residuals against the local B1+.
        %   fig_curves.b1_residual(config)
        %
        %   Draws, for both sessions (rows) and GM/WM under the models MB and ME (columns), each protocol's median R1
        %   minus the mean over the session's protocols per Sa2RAGE B1+ bin (er1.supporting.b1_bins_residual), for the
        %   three subjects (markers). C900 of the 0.6 mm session dashed grey.
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs (files)
        %     figures/eta_fig_b1_residual.{pdf,png}
        %
        %   Reads: results/eta_b1bins_residual.json.
        %
        %   See also er1.supporting.b1_bins_residual.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        style       = er1.fig.style();
        commonStyle = er1.fig.common(style);
        % residual medians per B1+ bin (er1.supporting.b1_bins_residual); rows: sessions, panels: tissue and model
        residualResults = jsondecode(fileread(fullfile(config.work, 'results', 'eta_b1bins_residual.json')));
        % one row per session: {JSON field, session, label, protocols}
        sessions  = {
            'ses1', 'ses-1', '0.9 mm', {'B900', 'C900', 'A900', 'D900', 'E900'}
            'ses2', 'ses-2', '0.6 mm', {'C600', 'A600', 'B600', 'C900'}};
        % one row per panel: {tissue, model}
        panels    = {'GM', 'MB'; 'WM', 'MB'; 'GM', 'ME'; 'WM', 'ME'};
        modelText = struct('MB', '$B^+_{1,\mathrm{corr}}$, $\eta_{96}$', ...
            'ME', '$B^+_{1,\mathrm{corr}}$, $\eta_{R_1}$');
        subjects  = {'sub_01', 'sub_02', 'sub_03'};
        figWidth  = style.width.double;
        figHeight = 4.0 * 2.54;
        fig       = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 figWidth figHeight]);
        left     = 0.08;
        right    = 0.99;
        bottom   = 0.1;
        top      = 0.88;
        axWidth  = (right - left) / (4 + 3 * 0.08);
        axHeight = (top - bottom) / (2 + 0.3);
        grey     = er1.fig.hex_to_rgb('#444444');
        % one axes per session and panel; one line per subject and protocol (C900 of ses-2 dashed grey)
        for iSession = 1:2
            protocols = er1.config.protocols(config, 'Session', sessions{iSession, 2});
            for k = 1:4
                axPanel = axes(fig, 'Units', 'normalized', 'Position', [left + (k - 1) * 1.08 * axWidth, ...
                    top - iSession * axHeight - (iSession - 1) * 0.3 * axHeight, axWidth, axHeight]);
                % residual against the B1+ bin: one line per subject (marker) and protocol (colour)
                hold(axPanel, 'on');
                panelTissue = panels{k, 1};
                panelModel  = panels{k, 2};
                for iSubject = 1:3
                    residuals = residualResults.residuals.(subjects{iSubject}).(sessions{iSession, 1});
                    for name = sessions{iSession, 4}
                        residual     = residuals.(name{1}).(panelTissue).(panelModel);
                        lineStyle    = '-';
                        markerColour = er1.fig.hex_to_rgb(protocols(strcmp({protocols.name}, name{1})).colour);
                        if iSession == 2 && strcmp(name{1}, 'C900')
                            lineStyle    = '--';
                            markerColour = grey;
                        end
                        plot(axPanel, residual.B1, residual.res * 1e3, lineStyle, ...
                            'Marker', commonStyle.subMarker{iSubject}, 'MarkerSize', 2.2, ...
                            'LineWidth', 0.6, 'Color', markerColour, 'MarkerFaceColor', 'w');
                    end
                end
                plot(axPanel, [0.7 1.2], [0 0], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6);
                set(axPanel, 'XLim', [0.7 1.2], 'YLim', [-90 90], 'XTick', 0.7:0.1:1.2, 'YTick', -75:25:75);
                % x labels on the bottom row, y label on the left column
                xLabel = '';
                if iSession == 2
                    xLabel = '$B_1^+$ (Sa2RAGE)';
                end
                yLabel = '';
                if k == 1
                    yLabel = 'median $-$ protocol mean [$10^{-3}$ s$^{-1}$]';
                end
                commonStyle.labels(axPanel, xLabel, yLabel, ...
                    sprintf('%s, %s, %s', sessions{iSession, 3}, panelTissue, modelText.(panelModel)));
                axPanel.Title.FontSize = style.fontSize.base;
                % no tick labels at the panel edges (they ran into each other)
                axPanel.XTick          = 0.8:0.1:1.1;
                if iSession == 1
                    axPanel.XTickLabel = {};
                else
                    axPanel.XTickLabel = compose('$%.1f$', axPanel.XTick);
                end
                axPanel.YTickLabel = compose('$%d$', axPanel.YTick);
                if k > 1
                    axPanel.YTickLabel = {};
                end
            end
        end
        % legend across the top
        overlay = axes(fig, 'Units', 'normalized', 'Position', [0 0.92 1 0.08], 'Visible', 'off', ...
            'XLim', [0 1], 'YLim', [0 1]);
        hold(overlay, 'on');
        % protocol colours of ses-1 (shared by letter with ses-2)
        protocolsSession1 = er1.config.protocols(config, 'Session', 'ses-1');
        labels            = {'A$_{900}$, A$_{600}$', 'B$_{900}$, B$_{600}$', 'C$_{900}$, C$_{600}$', 'D$_{900}$', ...
            'E$_{900}$', 'C$_{900}$ (0.6 mm session)', 'subject 1--3'};
        names             = {'A900', 'B900', 'C900', 'D900', 'E900'};
        % key entries side by side: a line (protocols, C900 repeat) or the subject symbols, then the label;
        % xKey moves right past each label
        xKey = left;
        for k = 1:numel(labels)
            if k <= 5
                colour = er1.fig.hex_to_rgb(protocolsSession1(strcmp({protocolsSession1.name}, names{k})).colour);
                plot(overlay, xKey + [0 0.02], [0.5 0.5], '-', 'Color', colour, 'LineWidth', 1.2);
                xLabelStart = xKey + 0.026;
            elseif k == 6
                plot(overlay, xKey + [0 0.024], [0.5 0.5], '--', 'Color', grey, 'LineWidth', 1.0);
                xLabelStart = xKey + 0.03;
            else
                for iSubject = 1:3
                    plot(overlay, xKey + 0.004 + (iSubject - 1) * 0.011, 0.5, commonStyle.subMarker{iSubject}, ...
                        'Color', commonStyle.muted, 'MarkerFaceColor', 'w', 'MarkerSize', 3.5);
                end
                xLabelStart = xKey + 0.034;
            end
            labelHandle = text(overlay, xLabelStart, 0.5, labels{k}, 'FontSize', style.fontSize.base, ...
                'Interpreter', style.interpreter, 'VerticalAlignment', 'middle', 'Color', style.ink);
            xKey = labelHandle.Extent(1) + labelHandle.Extent(3) + 0.025;
        end
        er1.fig.save_figure(fig, fullfile(config.work, 'figures', 'eta_fig_b1_residual'));
        close(fig);
        end

    end
end

% --- local functions ---

function key = histogram_key(histograms, subjectField, sessionKey, name, model, nlm)
% Field of eta_hist.mat for this subject, session, protocol and model ('' if absent); the NLM variant if asked for
key = sprintf('%s_%s_%s_%s', subjectField, sessionKey, name, model);
if nlm && isfield(histograms, [key '_NLM'])
    key = [key '_NLM'];
end
if ~isfield(histograms, key)
    key = '';
end
end

function sequence = protocol_sequence(protocol)
% Sequence struct of atr.model from a protocol of config/protocols.json.
sequence = struct('TR', protocol.TR_s, 'TI', protocol.TI_ms / 1e3, 'FA', protocol.FA_deg(:)', ...
    'ES', protocol.ES_ms / 1e3, 'nPart', protocol.nPart);
end

function R1 = apply(lookupTable, atrValue)
% Look-up of atrValue in lookupTable, NaN outside its range.
[R1, outOfRange] = atr.model.apply_atr(atrValue, lookupTable);
R1(outOfRange)  = NaN;
end

function style_axes(ax, style, gridColour)
% Common axes style with grid.
set(ax, 'Box', 'off', 'TickDir', 'out', 'LineWidth', style.axesLineWidth, 'XColor', style.ink, 'YColor', style.ink, ...
    'FontSize', style.fontSize.tick, 'TickLabelInterpreter', style.interpreter, 'XGrid', 'on', 'YGrid', 'on', ...
    'GridColor', gridColour, 'GridAlpha', 1, 'Layer', 'bottom');
end

function shift_x(overlayAxes, shift)
% Shift the lines and texts of legend overlays by shift (normalised units).
for axLegend = overlayAxes
    for lineHandle = findobj(axLegend, 'Type', 'line')'
        lineHandle.XData = lineHandle.XData + shift;
    end
    for textHandle = findobj(axLegend, 'Type', 'text')'
        textHandle.Position(1) = textHandle.Position(1) + shift;
    end
end
end

function shift_handles(handles, shift)
% Shift lines and texts of one legend group by shift (normalised units of their axes).
for handle = handles
    if isa(handle, 'matlab.graphics.primitive.Text')
        handle.Position(1) = handle.Position(1) + shift;
    else
        handle.XData = handle.XData + shift;
    end
end
end
