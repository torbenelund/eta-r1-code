classdef fig
%FIG Figure style and drawing helpers.
%   Static functions, called as <package>.fig.<name>(...); help <package>.fig.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function rgb = batlow()
        %BATLOW The batlow colour map (256 x 3), from the scientific colour maps by Fabio Crameri.
        %   rgb = er1.fig.batlow() returns the 256 colours of batlow, a perceptually uniform colour map that is readable
        %   with colour-vision deficiencies and in grey scale. Values copied from cmcrameri 1.10 (Python).
        %   Licence: MIT. Crameri F. Scientific colour maps. Zenodo 2023, doi:10.5281/zenodo.1243862;
        %   Crameri F, Shephard GE, Heron PJ. The misuse of colour in science communication. Nat Commun 2020;11:5444.

        rgb = [
            0.005193 0.098238 0.349842
            0.009065 0.104487 0.350933
            0.012963 0.110779 0.351992
            0.016530 0.116913 0.353070
            0.019936 0.122985 0.354120
            0.023189 0.129035 0.355182
            0.026291 0.135044 0.356210
            0.029245 0.140964 0.357239
            0.032053 0.146774 0.358239
            0.034853 0.152558 0.359233
            0.037449 0.158313 0.360216
            0.039845 0.163978 0.361187
            0.042104 0.169557 0.362151
            0.044069 0.175053 0.363084
            0.045905 0.180460 0.364007
            0.047665 0.185844 0.364915
            0.049378 0.191076 0.365810
            0.050795 0.196274 0.366684
            0.052164 0.201323 0.367524
            0.053471 0.206357 0.368370
            0.054721 0.211234 0.369184
            0.055928 0.216046 0.369974
            0.057033 0.220754 0.370750
            0.058032 0.225340 0.371509
            0.059164 0.229842 0.372252
            0.060167 0.234299 0.372978
            0.061052 0.238625 0.373691
            0.062060 0.242888 0.374386
            0.063071 0.247085 0.375050
            0.063982 0.251213 0.375709
            0.064936 0.255264 0.376362
            0.065903 0.259257 0.376987
            0.066899 0.263188 0.377594
            0.067921 0.267056 0.378191
            0.069002 0.270922 0.378774
            0.070001 0.274713 0.379342
            0.071115 0.278497 0.379895
            0.072192 0.282249 0.380434
            0.073440 0.285942 0.380957
            0.074595 0.289653 0.381452
            0.075833 0.293321 0.381922
            0.077136 0.296996 0.382376
            0.078517 0.300622 0.382814
            0.079984 0.304252 0.383224
            0.081553 0.307858 0.383598
            0.083082 0.311461 0.383936
            0.084778 0.315043 0.384240
            0.086503 0.318615 0.384506
            0.088353 0.322167 0.384731
            0.090281 0.325685 0.384910
            0.092304 0.329220 0.385040
            0.094462 0.332712 0.385116
            0.096618 0.336161 0.385134
            0.099015 0.339621 0.385090
            0.101481 0.343036 0.384981
            0.104078 0.346410 0.384801
            0.106842 0.349774 0.384548
            0.109695 0.353098 0.384217
            0.112655 0.356391 0.383807
            0.115748 0.359638 0.383310
            0.118992 0.362849 0.382713
            0.122320 0.366030 0.382026
            0.125889 0.369160 0.381259
            0.129519 0.372238 0.380378
            0.133298 0.375282 0.379395
            0.137212 0.378282 0.378315
            0.141260 0.381240 0.377135
            0.145432 0.384130 0.375840
            0.149706 0.386975 0.374449
            0.154073 0.389777 0.372934
            0.158620 0.392531 0.371320
            0.163246 0.395237 0.369609
            0.167952 0.397889 0.367784
            0.172788 0.400496 0.365867
            0.177752 0.403041 0.363833
            0.182732 0.405551 0.361714
            0.187886 0.408003 0.359484
            0.193050 0.410427 0.357177
            0.198310 0.412798 0.354767
            0.203676 0.415116 0.352253
            0.209075 0.417412 0.349677
            0.214555 0.419661 0.347019
            0.220112 0.421864 0.344261
            0.225707 0.424049 0.341459
            0.231362 0.426197 0.338572
            0.237075 0.428325 0.335634
            0.242795 0.430418 0.332635
            0.248617 0.432493 0.329571
            0.254452 0.434529 0.326434
            0.260320 0.436556 0.323285
            0.266241 0.438555 0.320085
            0.272168 0.440541 0.316831
            0.278171 0.442524 0.313552
            0.284175 0.444484 0.310243
            0.290214 0.446420 0.306889
            0.296294 0.448357 0.303509
            0.302379 0.450282 0.300122
            0.308517 0.452205 0.296721
            0.314648 0.454107 0.293279
            0.320834 0.456006 0.289841
            0.327007 0.457900 0.286377
            0.333235 0.459794 0.282937
            0.339469 0.461685 0.279468
            0.345703 0.463563 0.275998
            0.351976 0.465440 0.272492
            0.358277 0.467331 0.269037
            0.364589 0.469213 0.265543
            0.370922 0.471085 0.262064
            0.377291 0.472952 0.258588
            0.383675 0.474842 0.255131
            0.390070 0.476711 0.251665
            0.396505 0.478587 0.248212
            0.402968 0.480466 0.244731
            0.409455 0.482351 0.241314
            0.415967 0.484225 0.237895
            0.422507 0.486113 0.234493
            0.429094 0.488011 0.231096
            0.435714 0.489890 0.227728
            0.442365 0.491795 0.224354
            0.449052 0.493684 0.221074
            0.455774 0.495585 0.217774
            0.462539 0.497497 0.214518
            0.469368 0.499393 0.211318
            0.476221 0.501314 0.208148
            0.483123 0.503216 0.205037
            0.490081 0.505137 0.201976
            0.497089 0.507058 0.198994
            0.504153 0.508984 0.196118
            0.511253 0.510898 0.193296
            0.518425 0.512822 0.190566
            0.525637 0.514746 0.187990
            0.532907 0.516662 0.185497
            0.540225 0.518584 0.183099
            0.547599 0.520486 0.180884
            0.555024 0.522391 0.178854
            0.562506 0.524293 0.176964
            0.570016 0.526186 0.175273
            0.577582 0.528058 0.173775
            0.585199 0.529927 0.172493
            0.592846 0.531777 0.171449
            0.600520 0.533605 0.170648
            0.608240 0.535423 0.170104
            0.615972 0.537231 0.169826
            0.623739 0.539002 0.169814
            0.631513 0.540752 0.170075
            0.639301 0.542484 0.170622
            0.647098 0.544183 0.171465
            0.654889 0.545863 0.172603
            0.662691 0.547503 0.174044
            0.670477 0.549127 0.175747
            0.678244 0.550712 0.177803
            0.685995 0.552274 0.180056
            0.693720 0.553797 0.182610
            0.701421 0.555294 0.185478
            0.709098 0.556772 0.188546
            0.716731 0.558205 0.191851
            0.724322 0.559628 0.195408
            0.731878 0.561011 0.199174
            0.739393 0.562386 0.203179
            0.746850 0.563725 0.207375
            0.754268 0.565033 0.211761
            0.761629 0.566344 0.216322
            0.768942 0.567630 0.221045
            0.776208 0.568899 0.225930
            0.783416 0.570162 0.230962
            0.790568 0.571421 0.236160
            0.797665 0.572682 0.241490
            0.804709 0.573928 0.246955
            0.811692 0.575187 0.252572
            0.818610 0.576462 0.258303
            0.825472 0.577725 0.264197
            0.832272 0.579026 0.270211
            0.838999 0.580339 0.276353
            0.845657 0.581672 0.282631
            0.852247 0.583037 0.289036
            0.858747 0.584440 0.295572
            0.865168 0.585882 0.302255
            0.871505 0.587352 0.309112
            0.877741 0.588873 0.316081
            0.883878 0.590450 0.323195
            0.889900 0.592087 0.330454
            0.895809 0.593765 0.337865
            0.901590 0.595507 0.345429
            0.907242 0.597319 0.353142
            0.912746 0.599191 0.360986
            0.918103 0.601126 0.368999
            0.923300 0.603137 0.377139
            0.928323 0.605212 0.385404
            0.933176 0.607369 0.393817
            0.937850 0.609582 0.402345
            0.942332 0.611867 0.411006
            0.946612 0.614218 0.419767
            0.950697 0.616649 0.428624
            0.954574 0.619137 0.437582
            0.958244 0.621671 0.446604
            0.961696 0.624282 0.455702
            0.964943 0.626934 0.464860
            0.967983 0.629639 0.474057
            0.970804 0.632394 0.483290
            0.973424 0.635183 0.492547
            0.975835 0.638012 0.501826
            0.978052 0.640868 0.511090
            0.980079 0.643752 0.520350
            0.981918 0.646664 0.529602
            0.983574 0.649590 0.538819
            0.985066 0.652522 0.547998
            0.986392 0.655470 0.557142
            0.987567 0.658422 0.566226
            0.988596 0.661378 0.575265
            0.989496 0.664329 0.584246
            0.990268 0.667280 0.593174
            0.990926 0.670230 0.602031
            0.991479 0.673165 0.610835
            0.991935 0.676091 0.619575
            0.992305 0.679007 0.628251
            0.992595 0.681914 0.636869
            0.992813 0.684815 0.645423
            0.992967 0.687705 0.653934
            0.993064 0.690579 0.662398
            0.993111 0.693451 0.670810
            0.993112 0.696314 0.679177
            0.993074 0.699161 0.687519
            0.993002 0.702006 0.695831
            0.992900 0.704852 0.704114
            0.992771 0.707689 0.712380
            0.992619 0.710530 0.720639
            0.992447 0.713366 0.728892
            0.992258 0.716210 0.737146
            0.992054 0.719049 0.745403
            0.991837 0.721893 0.753673
            0.991607 0.724754 0.761959
            0.991367 0.727614 0.770270
            0.991116 0.730489 0.778606
            0.990855 0.733373 0.786976
            0.990586 0.736265 0.795371
            0.990307 0.739184 0.803810
            0.990018 0.742102 0.812285
            0.989720 0.745039 0.820804
            0.989411 0.747997 0.829372
            0.989089 0.750968 0.837979
            0.988754 0.753949 0.846627
            0.988406 0.756949 0.855332
            0.988046 0.759964 0.864078
            0.987672 0.762996 0.872864
            0.987280 0.766047 0.881699
            0.986868 0.769105 0.890573
            0.986435 0.772184 0.899493
            0.985980 0.775272 0.908448
            0.985503 0.778378 0.917444
            0.985002 0.781495 0.926468
            0.984473 0.784624 0.935531
            0.983913 0.787757 0.944626
            0.983322 0.790905 0.953748
            0.982703 0.794068 0.962895
            0.982048 0.797228 0.972070
            0.981354 0.800406 0.981267
            ];
        end

        function axBar = colour_bar(fig, position, colourMap, displayWindow, label, style, options)
        %COLOUR_BAR Horizontal colour bar with the numbers and the quantity on one common baseline below the bar.
        %   axBar = er1.fig.colour_bar(fig, position, colourMap, displayWindow, label, style) draws colourMap over
        %   displayWindow in an axes at position (normalised figure units). Numbers and quantity are text objects with
        %   VerticalAlignment 'baseline' at one height, so a label with sub- or superscripts (B_1^+, R_1 [s^-1]) shares
        %   the baseline of the numbers (built-in tick labels do not). The quantity goes in the widest gap between
        %   numbers, nearest the middle on ties. Font size at least 7 pt.
        %   Default ticks: diff(displayWindow) > 0.1 (R1, B1+): every 0.1, numbers on all but those within 0.08
        %   diff(displayWindow) of the middle; otherwise (SD): every 0.01, numbers every 0.02 and at the ends. Options
        %   Ticks and Labels override them (Labels: cell, '' = tick without number). Baseline options.Drop cm below the
        %   bar (0.40: clear of the ticks drawn on both sides with Box on). Warns if text below the baseline
        %   (subscripts, ~0.12 cm) would leave the figure.

        arguments
            fig
            position (1, 4) double
            colourMap (:, 3) double
            displayWindow (1, 2) double
            label (1, :) char
            style (1, 1) struct
            options.Ticks (1, :) double = []
            options.Labels cell         = {}
            options.Drop (1, 1) double  = 0.40
        end
        fontSize = max(style.fontSize.tick, 7);
        axBar    = axes(fig, 'Units', 'normalized', 'Position', position);
        image(axBar, [displayWindow(1) displayWindow(2)], [0 1], permute(colourMap, [3 1 2]));
        % --- ticks and labels: given, every 0.1 (label near the centre left free for the quantity), or every 0.01
        %     with every second one labelled ---
        if ~isempty(options.Ticks)
            tickValues = options.Ticks;
            labels     = options.Labels;
            if isempty(labels)
                labels = compose('%g', tickValues);
            end
        elseif diff(displayWindow) > 0.1
            tickValues = displayWindow(1):0.1:displayWindow(2) + 1e-9;
            labels     = compose('%g', tickValues);
            % no number near the middle (room for the quantity), except at the ends
            nearMiddle = abs(tickValues - mean(displayWindow)) < 0.08 * diff(displayWindow);
            atEnd      = abs(tickValues - displayWindow(1)) <= 1e-9 | abs(tickValues - displayWindow(2)) <= 1e-9;
            labels(nearMiddle & ~atEnd) = {''};
        else
            tickValues = displayWindow(1):0.01:displayWindow(2) + 1e-9;
            labels     = repmat({''}, size(tickValues));
            % numbers at even hundredths and at both ends
            isLabelled          = mod(round(tickValues / 0.01), 2) == 0;
            isLabelled([1 end]) = true;
            labels(isLabelled)  = compose('%g', tickValues(isLabelled));
        end
        % built-in tick marks only; the numbers are drawn as text below
        set(axBar, 'YTick', [], 'XTick', tickValues, 'XTickLabel', {}, 'TickDir', 'out', 'FontSize', fontSize, ...
            'Box', 'on', 'LineWidth', style.axesLineWidth, 'XLim', displayWindow, ...
            'TickLength', [0.0055 / position(3) 0]);
        % --- common baseline Drop cm below the bar (image(): y axis reversed, so below the bar is > yLimits(2)) ---
        % figure size in cm (units restored afterwards)
        figUnits = get(fig, 'Units');
        set(fig, 'Units', 'centimeters');
        figCm = get(fig, 'Position');
        set(fig, 'Units', figUnits);
        barHeightCm = position(4) * figCm(4);                                   % bar height [cm]
        yLimits     = ylim(axBar);
        yBaseline   = yLimits(2) + options.Drop / barHeightCm * diff(yLimits);
        if position(2) * figCm(4) - options.Drop - 0.12 < 0
            warning('er1:fig:colour_bar', ...
                'colour bar "%s": text below the baseline leaves the figure (raise the bar by %.2f cm)', ...
                label, 0.12 + options.Drop - position(2) * figCm(4));
        end
        for iTick = 1:numel(tickValues)
            if ~isempty(labels{iTick})
                text(axBar, tickValues(iTick), yBaseline, labels{iTick}, 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'baseline', 'Interpreter', style.interpreter, 'FontSize', fontSize);
            end
        end
        % --- the quantity in the widest gap between labels, the one nearest the centre ---
        labelled   = tickValues(~cellfun(@isempty, labels));
        gaps       = diff(labelled);
        midpoints  = (labelled(1:end - 1) + labelled(2:end)) / 2;
        best       = find(gaps > max(gaps) - 1e-9);
        [~, iBest] = min(abs(midpoints(best) - mean(displayWindow)));
        xQuantity  = midpoints(best(iBest));
        text(axBar, xQuantity, yBaseline, label, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline', ...
            'Interpreter', style.interpreter, 'FontSize', fontSize);
        end

        function draw_frame(ax, options)
        %DRAW_FRAME Draw the top and right edges of an axes box without mirrored ticks (as matplotlib's spines).
        %   er1.fig.draw_frame(ax)
        %   er1.fig.draw_frame(ax, Name, Value)
        %
        %   Needs ax.Box = 'off' and fixed XLim and YLim.
        %
        %   Inputs
        %     ax          the axes
        %
        %   Options
        %     'LineWidth'  line width in points (default 0.6)
        %     'Colour'     line colour (default 'k')

        arguments
            ax (1, 1) matlab.graphics.axis.Axes
            options.LineWidth (1, 1) double = 0.6
            options.Colour                  = 'k'
        end
        lineWidth = options.LineWidth;
        colour    = options.Colour;

        xLimits = ax.XLim;
        yLimits = ax.YLim;
        plot(ax, xLimits([1 2 2]), yLimits([2 2 1]), '-', 'Color', colour, 'LineWidth', lineWidth, ...
            'Clipping', 'off', 'HandleVisibility', 'off');
        end

        function rgb = hex_to_rgb(hex)
        %HEX_TO_RGB Convert '#rrggbb' to an RGB triplet in [0, 1].
        %   rgb = er1.fig.hex_to_rgb(hex)
        %
        %   Inputs
        %     hex      colour as '#rrggbb'
        %
        %   Outputs
        %     rgb      1 x 3 RGB in [0, 1]

        arguments
            hex {mustBeTextScalar}
        end
        rgb = double(sscanf(hex(2:end), '%2x', [1 3])) / 255;
        end

        function overlay = manual_legend(ax, anchor, location, entries, options)
        %MANUAL_LEGEND Legend drawn with lines and text on an invisible overlay axes.
        %   overlay = er1.fig.manual_legend(ax, anchor, location, entries) draws a frameless legend over axes ax.
        %   MATLAB allows one legend per axes; this function allows several and places them as matplotlib does.
        %     anchor    [x y] in normalised units of ax (corner of the legend box, including the border padding)
        %     location  'northeast' (anchor is the top right corner) or 'northwest' (top left corner)
        %     entries   struct array with fields
        %                 label     legend text (LaTeX)
        %                 lineSpec  line specification of the handle, e.g. '-' or 'o'
        %                 props     cell array of name-value pairs for plot, e.g. {'Color', c, 'LineWidth', 1.4}
        %   Options (in units of the font size, as matplotlib): FontSize (6.3 pt), HandleLength (1.4), HandleTextPad
        %   (0.8), LabelSpacing (0.25), Pad (0.9 = borderpad + borderaxespad), Interpreter ('latex').

        arguments
            ax (1, 1) matlab.graphics.axis.Axes
            anchor (1, 2) double
            location (1, :) char {mustBeMember(location, {'northeast', 'northwest'})}
            entries struct
            options.FontSize (1, 1) double      = 6.3
            options.HandleLength (1, 1) double  = 1.4
            options.HandleTextPad (1, 1) double = 0.8
            options.LabelSpacing (1, 1) double  = 0.25
            options.Pad (1, 1) double           = 0.9
            options.Interpreter (1, :) char     = 'latex'
            options.TextColour                  = [0.133 0.133 0.133]
        end
        % size of the axes in points, to convert font-size units to normalised units
        units    = ax.Units;
        ax.Units = 'points';
        sizePt   = ax.Position(3:4);
        ax.Units = units;
        % invisible axes on top of ax that holds the legend
        overlay  = axes(ax.Parent, 'Units', ax.Units, 'Position', ax.Position, 'Visible', 'off', 'XLim', [0 1], ...
            'YLim', [0 1], 'HitTest', 'off', 'PickableParts', 'none');
        hold(overlay, 'on');
        % row height and spacing in font-size units, as matplotlib
        fontSize  = options.FontSize;
        xPerPt    = 1 / sizePt(1);
        yPerPt    = 1 / sizePt(2);
        rowHeight = 1.05 * fontSize * yPerPt;
        rowStep   = rowHeight + options.LabelSpacing * fontSize * yPerPt;
        top       = anchor(2) - options.Pad * fontSize * yPerPt;
        yCentre   = top - rowHeight / 2 - (0:numel(entries) - 1) * rowStep;

        % draw the texts first: their width sets the position of a right-anchored legend
        labels = gobjects(1, numel(entries));
        for k = 1:numel(entries)
            labels(k) = text(overlay, 0, yCentre(k), entries(k).label, 'Interpreter', options.Interpreter, ...
                'FontSize', fontSize, 'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left', ...
                'Color', options.TextColour);
        end
        % horizontal layout: handle, padding, text
        handleLength = options.HandleLength * fontSize * xPerPt;
        textPad      = options.HandleTextPad * fontSize * xPerPt;
        if strcmp(location, 'northeast')
            widths = arrayfun(@(handle) handle.Extent(3), labels);
            xText  = anchor(1) - options.Pad * fontSize * xPerPt - max(widths);
        else
            xText = anchor(1) + options.Pad * fontSize * xPerPt + handleLength + textPad;
        end
        xHandle = xText - textPad - [handleLength 0];
        % place each text and draw its handle (line, marker, or line with a marker)
        for k = 1:numel(entries)
            labels(k).Position(1) = xText;
            lineSpec              = entries(k).lineSpec;
            marker                = lineSpec(ismember(lineSpec, 'osdv^'));
            if isempty(marker)
                plot(overlay, xHandle, yCentre(k) * [1 1], lineSpec, entries(k).props{:});
            elseif strcmp(lineSpec, marker)
                plot(overlay, mean(xHandle), yCentre(k), lineSpec, entries(k).props{:});
            else                                            % line with one marker in the middle (as matplotlib)
                plot(overlay, xHandle, yCentre(k) * [1 1], erase(lineSpec, marker), entries(k).props{:}, ...
                    'Marker', 'none');
                plot(overlay, mean(xHandle), yCentre(k), marker, entries(k).props{:});
            end
        end
        end

        function ticks = nice_ticks(high, options)
        %NICE_TICKS Tick values 0:step:high with a 1-2-2.5-5 step and at most maxBins intervals (as MaxNLocator).
        %   ticks = er1.fig.nice_ticks(high)
        %   ticks = er1.fig.nice_ticks(high, 'MaxBins', maxBins)
        %
        %   Inputs
        %     high       upper end of the axis (positive)
        %
        %   Options
        %     'MaxBins'  the largest number of intervals (default 4)
        %
        %   Outputs
        %     ticks      row vector 0:step:high

        arguments
            high (1, 1) double {mustBePositive}
            options.MaxBins (1, 1) double {mustBePositive, mustBeInteger} = 4
        end
        maxBins = options.MaxBins;
        % smallest step of the 1-2-2.5-5 series that covers high in maxBins intervals
        rawStep = high / maxBins;
        decade  = 10 ^ floor(log10(rawStep));
        steps   = [1 2 2.5 5 10] * decade;
        step    = steps(find(steps >= rawStep * (1 - 1e-12), 1));
        ticks   = 0:step:high;
        end

        function labelText = protocol_label(name)
        %PROTOCOL_LABEL LaTeX label of a protocol name with the resolution as subscript, e.g. 'A900' -> 'A$_{900}$'.
        %   labelText = er1.fig.protocol_label(name)
        %
        %   Also handles 'C900Normal' -> 'C$_{900}$ Normal'. For text with Interpreter 'latex'.
        %
        %   Inputs
        %     name        protocol name (char or string), or a cell or string array of names
        %
        %   Outputs
        %     labelText   char, or a cell array of char for several names

        % a list of names: one label each

        arguments
            name {mustBeText}
        end
        if iscell(name) || (isstring(name) && ~isscalar(name))
            labelText = cellfun(@er1.fig.protocol_label, cellstr(name), 'UniformOutput', false);
            return
        end
        name = char(name);
        % letter, resolution and an optional suffix (e.g. 'C600 self5')
        parts    = regexp(name, '^([A-Z])(\d+)(.*)$', 'tokens', 'once');
        if isempty(parts)
            labelText = name;
            return
        end
        labelText = sprintf('%s$_{%s}$', parts{1}, parts{2});
        if ~isempty(parts{3})
            labelText = [labelText ' ' parts{3}];
        end
        end

        function files = save_figure(fig, pathNoExtension, options)
        %SAVE_FIGURE Save a figure as vector PDF and PNG, keeping the figure size (no cropping).
        %   files = er1.fig.save_figure(fig, pathNoExtension)
        %   files = er1.fig.save_figure(..., 'Resolution', dpi)
        %
        %   Inputs
        %     fig               the figure
        %     pathNoExtension   output path without extension; its folder is created if needed
        %
        %   Options
        %     'Resolution'      resolution of the PNG [dpi] (default 300)
        %
        %   Outputs
        %     files             the written files, pathNoExtension.pdf and pathNoExtension.png

        arguments
            fig (1, 1) {mustBeA(fig, 'matlab.ui.Figure')}
            pathNoExtension {mustBeTextScalar}
            options.Resolution (1, 1) double {mustBePositive} = 300
        end
        % create the output folder if needed
        outputFolder = fileparts(pathNoExtension);
        if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
            mkdir(outputFolder);
        end
        files = {[pathNoExtension '.pdf'], [pathNoExtension '.png']};
        exportgraphics(fig, files{1}, 'ContentType', 'vector', 'Padding', 'figure');
        exportgraphics(fig, files{2}, 'Resolution', options.Resolution, 'Padding', 'figure');
        end

        function figureStyle = style()
        %STYLE Shared figure style of both papers (sizes, colours, fonts).
        %   figureStyle = er1.fig.style() returns a struct. All text is typeset by MATLAB's LaTeX interpreter, which
        %   embeds Computer Modern, the design that Latin Modern (the font of the manuscripts) is based on.
        %   Widths follow the MRM style guide (Nov 2022): 8.67 cm single, 13.02 cm 1.5 and 17.56 cm double column.

        % page widths [cm], fonts [pt; nothing below 7 pt at print size] and line width [pt]
        figureStyle.width         = struct('single', 8.67, 'onehalf', 13.02, 'double', 17.56);
        figureStyle.interpreter   = 'latex';
        figureStyle.fontSize      = struct('base', 7, 'title', 7.5, 'tick', 7, 'small', 7);
        figureStyle.axesLineWidth = 0.6;
        % colour of text and lines
        figureStyle.ink           = er1.fig.hex_to_rgb('#222222');
        % tissue ranges (light patches)
        figureStyle.tissue = struct('CSF', er1.fig.hex_to_rgb('#9ecae1'), 'GM', er1.fig.hex_to_rgb('#c9c9c9'), ...
            'WM', er1.fig.hex_to_rgb('#f3dc9a'));
        end

        function commonStyle = common(style)
        %COMMON Colours, markers and small layout helpers shared by the eta paper's figures.
        %   commonStyle = er1.fig.common(style) with style = er1.fig.style() returns
        %     .tissue.CSF/GM/WM   tissue colours
        %     .subMarker          markers of subjects 1-3 (o, s, d)
        %     .muted, .grid       colours
        %     .row_axes(fig, widthRatios, [left right bottom top], wspace)   one row of axes (as matplotlib)
        %     .labels(ax, xLabel, yLabel, titleText)   axis style, labels and a left-aligned panel title
        %
        %   See also er1.fig.style.

        arguments
            style (1, 1) struct
        end
        % tissue colours, subject markers and the helpers below
        hex                   = @er1.fig.hex_to_rgb;
        commonStyle.tissue    = struct('CSF', hex('#2a78d6'), 'GM', hex('#7a7a74'), 'WM', hex('#c2185b'));
        commonStyle.subMarker = {'o', 's', 'd'};
        commonStyle.muted     = hex('#6b6b6b');
        commonStyle.grid      = hex('#e3e3e0');
        commonStyle.ink       = style.ink;
        commonStyle.row_axes  = @row_axes;
        commonStyle.labels    = @(ax, xLabel, yLabel, titleText) labels(ax, xLabel, yLabel, titleText, style, ...
            commonStyle.grid);
        end

    end
end

% --- local functions ---

function ax = row_axes(fig, ratios, extent, wspace)
% One row of axes with widths in the given ratios and a gap of wspace x the mean width (matplotlib's gridspec),
% within extent = [left right bottom top] (normalised figure units).
arguments
    fig (1, 1) {mustBeA(fig, 'matlab.ui.Figure')}
    ratios (1, :) double {mustBePositive}
    extent (1, 4) double
    wspace (1, 1) double {mustBeNonnegative}
end
left   = extent(1);
right  = extent(2);
bottom = extent(3);
top    = extent(4);
% width of one ratio unit, so that the axes and the gaps fill the extent
nAxes  = numel(ratios);
unit   = (right - left) / (sum(ratios) + wspace * mean(ratios) * (nAxes - 1));
gap    = wspace * mean(ratios) * unit;
ax     = gobjects(1, nAxes);
xLeft  = left;
for k = 1:nAxes
    ax(k) = axes(fig, 'Units', 'normalized', 'Position', [xLeft bottom ratios(k) * unit top - bottom]);
    hold(ax(k), 'on');
    xLeft = xLeft + ratios(k) * unit + gap;
end
end

function labels(ax, xLabel, yLabel, titleText, style, gridColour)
% Axis style of the eta figures with grid, labels and a left-aligned title ('' leaves a label out).
set(ax, 'Box', 'off', 'TickDir', 'out', 'LineWidth', style.axesLineWidth, 'XColor', style.ink, 'YColor', style.ink, ...
    'FontSize', style.fontSize.tick, 'TickLabelInterpreter', style.interpreter, 'XGrid', 'on', 'YGrid', 'on', ...
    'GridColor', gridColour, 'GridAlpha', 1, 'Layer', 'bottom');
if ~isempty(xLabel)
    xlabel(ax, xLabel, 'Interpreter', style.interpreter, 'FontSize', style.fontSize.base, 'Color', style.ink);
end
if ~isempty(yLabel)
    ylabel(ax, yLabel, 'Interpreter', style.interpreter, 'FontSize', style.fontSize.base, 'Color', style.ink);
end
if ~isempty(titleText)
    title(ax, titleText, 'Interpreter', style.interpreter, 'FontSize', style.fontSize.title, 'FontWeight', 'normal', ...
        'Color', style.ink, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);
end
end
