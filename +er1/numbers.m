classdef numbers
%NUMBERS The numbers of the eta paper: tissue ranges, eta results, regions, literature values and all keys.
%   er1.numbers.tissue_r1_ranges   R1 ranges of CSF, GM and WM
%   er1.numbers.eta_numbers        eta and R1 numbers of the eta(R1) line and the tissue models
%   er1.numbers.regions_analysis   R1 and eta per atlas region
%   er1.numbers.literature_keys    literature values the text quotes
%   er1.numbers.eta_keys           every result number of the manuscript as a key, and the tables
%   help er1.numbers.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function ranges = tissue_r1_ranges(config)
        %TISSUE_R1_RANGES Typical R1 ranges of CSF, GM and WM in this study (shaded in Figures 2 and 6).
        %   ranges = er1.numbers.tissue_r1_ranges(config)
        %
        %   Pools the ATR R1 (B1+ = 1, eta 0.96) of the six protocols of the ATR paper in all subjects and returns the
        %   percentiles of config/analysis.json (tissueRange) in CSF (c3 > csfStrictThreshold, to limit partial volume),
        %   GM (c1 > tissueThreshold) and WM (c2 > tissueThreshold). Every series has the same weight: it contributes
        %   samplesPerSeries quantiles of its R1 values, so the 0.6 mm series with more voxels do not dominate; the
        %   quantiles make the result deterministic.
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs
        %     ranges    struct of the R1 ranges per tissue [s^-1]
        %     files     results/tissue_r1_ranges.json, tex/keys_tissue_r1_ranges.tex
        %
        %   Reads: derivatives ATR1D and R1seg c1-c3.
        %
        %   See also er1.data.tissue_ranges.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        % settings: percentiles, the series pooled (A-C of both resolutions), tissue thresholds
        parameters = er1.config.analysis(config);
        percent    = parameters.tissueRange.percentiles(:)';
        subjects   = {'sub-01', 'sub-02', 'sub-03'};
        sessions   = {'ses-1', {'A900', 'B900', 'C900'}; 'ses-2', {'A600', 'B600', 'C600'}};
        tissues    = {'GM', 'WM', 'CSF'};
        thresholds = [parameters.tissueThreshold, parameters.tissueThreshold, parameters.csfStrictThreshold];
        values     = {[], [], []};
        % values{iTissue}: the pooled R1 samples of each tissue (GM, WM, CSF) over all series
        for iSession = 1:size(sessions, 1)
            protocols = er1.config.protocols(config, 'Session', sessions{iSession, 1});
            for name = sessions{iSession, 2}
                protocol = protocols(strcmp({protocols.name}, name{1}));
                for subject = subjects
                    % R1 of model M0; an equal number of quantiles per series and tissue, so each series weighs the same
                    R1 = er1.data.read(er1.data.derivative(config, subject{1}, protocol, 'ATR1D'));
                    for iTissue = 1:3
                        tissueProbability = er1.data.read(er1.data.tissue_file(config, subject{1}, protocol, ...
                            iTissue));
                        tissueR1          = R1(tissueProbability > thresholds(iTissue) & R1 > 0);
                        tissueR1          = er1.util.percentile(tissueR1, linspace(0, 100, ...
                            parameters.tissueRange.samplesPerSeries));
                        values{iTissue} = [values{iTissue}; tissueR1(:)];
                    end
                end
            end
        end
        % pooled percentiles and median per tissue
        % ranges.<tissue>: number of series, the configured percentiles (fields p<percent>) and the median
        ranges = struct();
        keys   = cell(0, 2);
        for iTissue = 1:3
            percentileValues = er1.util.percentile(values{iTissue}, percent);
            entry            = struct('nSeries', numel(values{iTissue}) / parameters.tissueRange.samplesPerSeries);
            for k = 1:numel(percent)
                entry.(sprintf('p%g', percent(k))) = percentileValues(k);
            end
            entry.median              = median(double(values{iTissue}));
            ranges.(tissues{iTissue}) = entry;
        end
        % keys: the percentiles used, and the lower and upper as ordinals for the text
        for k = 1:numel(percent)
            keys(end + 1, :) = {sprintf('range/pct%d', k), sprintf('%g', percent(k))}; %#ok<AGROW>
        end
        keys = [keys; {'range/lowerpct', er1.tex.ordinal(parameters.tissueRange.lower); 'range/upperpct', ...
            er1.tex.ordinal(parameters.tissueRange.upper)}];
        writelines(jsonencode(ranges, 'PrettyPrint', true), fullfile(config.work, 'results', 'tissue_r1_ranges.json'));
        er1.tex.write_keys(fullfile(config.work, 'tex', 'keys_tissue_r1_ranges.tex'), keys, 'tissue_r1_ranges');
        end

        function result = eta_numbers(config, options)
        %ETA_NUMBERS Tissue medians, cross-protocol SDs and brain histograms of the four models.
        %   result = er1.numbers.eta_numbers(config)
        %   result = er1.numbers.eta_numbers(config, 'Output', false)
        %
        %   For every subject and protocol of both sessions, the ATR R1 under four models,
        %     M0  B1+ = 1, eta 0.96                   (ATR1D)
        %     MB  Sa2RAGE B1+, eta 0.96               (ATR1DB1c)
        %     MT  Sa2RAGE B1+, one eta per tissue     (ATR1DEta, ses-1 only)
        %     ME  Sa2RAGE B1+, linear eta(R1)         (ATR1DEtaR1; ses-1: line fitted without the subject, ses-2:
        %         pooled)
        %   with the medians in GM (c1 > 0.9), WM (c2 > 0.9) and CSF (c3 > 0.9) of the protocol's own R1 segmentation,
        %   the median B1+ in GM and WM, and the median eta of model ME. Cross-protocol SD and range of the medians per
        %   subject for three sets: the five 0.9 mm protocols of ses-1 (A-E900), the three 0.6 mm protocols of ses-2 and
        %   all four protocols of ses-2 (with C900). Brain histograms (c1 + c2 + c3 > 0.5) of every map, and for the 0.6
        %   mm protocols also of the noise-matched NLM maps (models M0, MB, ME; medians and SDs as <model>_NLM).
        %
        %   Inputs
        %     config      struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Output'    false only returns the struct (default true)
        %
        %   Outputs
        %     result      struct of the medians and SDs
        %     files       results/eta_numbers.json (medians, SDs), results/eta_hist.mat (histograms)
        %
        %   Reads: derivatives ATR1D, ATR1DB1c, ATR1DEta, ATR1DEtaR1 and eta, B1inMP2RAGE, R1seg c1-c3, NLM maps.
        %
        %   See also er1.data.derivative, er1.numbers.eta_keys.

        arguments
            config (1, 1) struct          = er1.config.setup()
            options.Output (1, 1) logical = true
        end
        % --- settings: eta histogram bins, the four models (map desc), the NLM models, the protocol sets of the SD ---
        parameters          = er1.config.analysis(config);
        histogramParameters = parameters.etaHist;
        edges               = histogramParameters.range(1):histogramParameters.binWidth:histogramParameters.range(2);
        subjects            = {'sub-01', 'sub-02', 'sub-03'};
        sessions            = {'ses-1', 'ses-2'};
        models              = struct('name', {'M0', 'MB', 'MT', 'ME'}, 'desc', ...
            {'ATR1D', 'ATR1DB1c', 'ATR1DEta', 'ATR1DEtaR1'});
        nlmModels           = struct('name', {'M0', 'MB', 'ME'}, 'desc', {'ATR1D', 'ATR1DB1c', 'ATR1DEtaR1'});
        tissues             = {'GM', 'WM', 'CSF'};
        % protocol sets of the cross-protocol SD, one per row: name in the results, session, protocols
        sdSets              = {
            'ses1_0p9', 'ses-1', {'A900', 'B900', 'C900', 'D900', 'E900'}
            'ses2_0p6', 'ses-2', {'A600', 'B600', 'C600'}
            'ses2_all', 'ses-2', {'A600', 'B600', 'C600', 'C900'}};

        % tissue medians of every model per subject, session and series, and brain histograms of R1 and eta
        medians = struct();
        hist    = struct();
        for subject = subjects
            subjectField = matlab.lang.makeValidName(subject{1});
            for session = sessions
                for protocol = er1.config.protocols(config, 'Session', session{1})'
                    % series without an R1 segmentation are skipped
                    c1file = er1.data.tissue_file(config, subject{1}, protocol, 1);
                    if ~isfile(c1file)
                        continue
                    end
                    % tissue masks: brain and pure GM, WM and CSF (probability > tissueThreshold)
                    tissueProbability = arrayfun(@(k) er1.data.read(er1.data.tissue_file(config, subject{1}, ...
                        protocol, k)), 1:3, 'UniformOutput', false);
                    tissueSum = tissueProbability{1} + tissueProbability{2} + tissueProbability{3};
                    mask      = struct('brain', tissueSum > parameters.brainThreshold, ...
                        'GM', tissueProbability{1} > parameters.tissueThreshold, ...
                        'WM', tissueProbability{2} > parameters.tissueThreshold, ...
                        'CSF', tissueProbability{3} > parameters.tissueThreshold);
                    entry     = struct();
                    % median Sa2RAGE B1+ in GM and WM
                    b1file = er1.data.derivative(config, subject{1}, protocol, 'B1inMP2RAGE', 'Suffix', 'B1map');
                    if isfile(b1file)
                        B1       = er1.data.read(b1file);
                        entry.B1 = struct('GM', double(median(B1(mask.GM & B1 > 0))), ...
                            'WM', double(median(B1(mask.WM & B1 > 0))));
                    end
                    % histogram name: <subject>_<session>_<protocol>_<model>
                    key = sprintf('%s_%s_%s', subjectField, strrep(session{1}, '-', ''), protocol.name);
                    % medians and brain histogram of each model's R1 map
                    for model = models
                        file = er1.data.derivative(config, subject{1}, protocol, model.desc);
                        if ~isfile(file)
                            continue
                        end
                        R1                          = er1.data.read(file);
                        entry.(model.name)          = tissue_medians(R1, mask, tissues);
                        hist.([key '_' model.name]) = histcounts(R1(mask.brain), edges);
                    end
                    % 0.6 mm series: also the noise-matched NLM versions
                    if strcmp(session{1}, 'ses-2') && contains(protocol.name, '600')
                        for model = nlmModels
                            file = er1.data.derivative(config, subject{1}, protocol, [model.desc 'NLMmatch']);
                            if isfile(file)
                                R1                                 = er1.data.read(file);
                                entry.([model.name '_NLM'])        = tissue_medians(R1, mask, tissues);
                                hist.([key '_' model.name '_NLM']) = histcounts(R1(mask.brain), edges);
                            end
                        end
                    end
                    % medians of the eta map of model ME
                    file = er1.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1', 'Suffix', 'eta');
                    if isfile(file)
                        entry.eta_ME = tissue_medians(er1.data.read(file), mask, tissues);
                    end
                    medians.(subjectField).(strrep(session{1}, '-', '')).(protocol.name) = entry;
                    fprintf('%s %s %s done\n', subject{1}, session{1}, protocol.name);
                end
            end
        end

        % cross-protocol SD and range of the medians per subject, protocol set, model and tissue
        sd = struct();
        for subject = subjects
            subjectField = matlab.lang.makeValidName(subject{1});
            for iSet = 1:size(sdSets, 1)
                % the medians of this subject in the session of the set
                setMedians = medians.(subjectField).(strrep(sdSets{iSet, 2}, '-', ''));
                % the four models and the NLM versions of three of them (fields M0_NLM, MB_NLM, ME_NLM)
                for model = [{models.name}, strcat({nlmModels.name}, '_NLM')]
                    for tissue = tissues
                        % setValues(k): median of protocol k of the set (NaN when the series or model is missing)
                        setValues = nan(1, numel(sdSets{iSet, 3}));
                        for k = 1:numel(setValues)
                            name = sdSets{iSet, 3}{k};
                            if isfield(setMedians, name) && isfield(setMedians.(name), model{1})
                                setValues(k) = setMedians.(name).(model{1}).(tissue{1});
                            end
                        end
                        % only when every protocol of the set has the value
                        if all(isfinite(setValues))
                            sd.(subjectField).(sdSets{iSet, 1}).(model{1}).(tissue{1}) = ...
                                struct('sd', std(setValues), 'range', max(setValues) - min(setValues));
                        end
                    end
                end
            end
        end
        % --- outputs: results/eta_numbers.json and the histograms in eta_hist.mat ---
        result = struct('medians', medians, 'sd', sd);
        if options.Output
            writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', 'eta_numbers.json'));
            save(fullfile(config.work, 'results', 'eta_hist.mat'), '-struct', 'hist');
            save(fullfile(config.work, 'results', 'eta_hist.mat'), 'edges', '-append');
        end
        end

        function rows = regions_analysis(config, options)
        %REGIONS_ANALYSIS Regional effective inversion efficiency on atlas regions (eta(R1) test, iron caveat).
        %   rows = er1.numbers.regions_analysis(config)
        %   rows = er1.numbers.regions_analysis(config, 'Output', false)
        %
        %   Reads, per session and subject, the regional medians of er1.eta_spatial.eta_regions: per series and
        %   Neuromorphometrics region (parenchyma: c3 < 0.1, c1 + c2 > 0.9) the median ATR R1 with Sa2RAGE B1+ for
        %   constant eta 0.70-1.00 ("const"), and the medians of the maps M0 and MB (eta 0.96), ME and of the voxel eta
        %   of ME. For every region measured with at least nMin voxels in all protocols:
        %     eta_reg      eta that minimises the cross-protocol SD of the medians (linear interpolation on a 0.001
        %                  grid; the minimum must lie inside the grid); eta_lo/eta_hi: range where the SD is below the
        %                  minimum + 0.002
        %     R1           mean over protocols of the medians at eta_reg
        %     resid        eta_reg - (a + b R1_ME), with the pooled line of results/eta_line.json and R1_ME the mean ME
        %                  median (independent of the noise in eta_reg)
        %     sd_M0/MB/ME  cross-protocol SD of the medians of the three maps; sd_at096 the SD at eta 0.96
        %   and summarises them per category (line through the region fits, residual per category).
        %
        %   Inputs
        %     config      struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Output'    false only returns the rows (default true)
        %
        %   Outputs
        %     rows        struct array, one element per subject, session and region
        %     files       results/eta_regions_summary.{csv,txt}
        %
        %   Reads: results/eta_regions_<ses>_<sub>.csv, results/eta_line.json, SPM's tpm/labels_Neuromorphometrics.xml.
        %
        %   See also er1.eta_spatial.eta_regions, fig_tissue.regions.

        arguments
            config (1, 1) struct          = er1.config.setup()
            options.Output (1, 1) logical = true
        end
        % --- settings: the pooled eta(R1) line, the eta grid, region names, subjects and sessions ---
        parameters = er1.config.analysis(config).etaRegions;
        pooledLine = jsondecode(fileread(fullfile(config.work, 'results', 'eta_line.json'))).pooled;
        intercept  = pooledLine.intercept;
        slope      = pooledLine.slope;
        etaGrid    = er1.util.grid(parameters.etaGrid);
        names      = label_names(config);                            % containers.Map: label number -> region name
        subjects   = {'sub-01', 'sub-02', 'sub-03'};
        sessions   = {'ses-1', 'ses-2'};
        rows       = struct([]);
        for iSession = 1:numel(sessions)
            for subject = subjects
                % constant-eta scan of every region (er1.eta_spatial.eta_regions): median R1 per protocol and eta
                regionTable   = read_csv(fullfile(config.work, 'results', sprintf('eta_regions_%s_%s.csv', ...
                    sessions{iSession}, subject{1})));
                % rows of the constant-eta scan; every region has one row per protocol and eta of the scan
                isConst       = regionTable.model == "const";
                protocolNames = unique(regionTable.protocol(isConst));
                nMin          = parameters.nMin(iSession);
                labels        = unique(regionTable.label(isConst), 'stable');
                for lab = labels'
                    % regions without a name are skipped
                    if ~isKey(names, lab)
                        continue
                    end
                    rowsLabel  = regionTable(regionTable.label == lab, :);
                    nProtocols = numel(protocolNames);
                    medians    = nan(nProtocols, numel(etaGrid));
                    % per protocol: voxels, B1+, the scan interpolated to the grid, and the medians of models ME, MB, M0
                    % and eta
                    [voxelCounts, B1Median, medianME, medianMB, medianM0, etaME] = deal(nan(1, nProtocols));
                    complete = true;
                    for k = 1:nProtocols
                        constantRow = rowsLabel(rowsLabel.model == "const" & rowsLabel.protocol == protocolNames(k), :);
                        if height(constantRow) < 5
                            complete = false;
                            break
                        end
                        voxelCounts(k) = constantRow.n(1);
                        B1Median(k)    = constantRow.median_B1(1);
                        % median R1 of the scan as a function of eta, interpolated to the fine eta grid (ends clamped)
                        sorted         = sortrows(constantRow, {'eta', 'n', 'median', 'median_B1'});
                        medians(k, :)  = interp1(sorted.eta, sorted.median, min(max(etaGrid, sorted.eta(1)), ...
                            sorted.eta(end)));
                        % medians of the toolbox maps of this protocol (one row each in the CSV)
                        medianME(k)    = first_median(rowsLabel, "ME", protocolNames(k));
                        medianMB(k)    = first_median(rowsLabel, "MB", protocolNames(k));
                        medianM0(k)    = first_median(rowsLabel, "M0", protocolNames(k));
                        etaME(k)       = first_median(rowsLabel, "etaME", protocolNames(k));
                    end
                    % a region needs the whole scan in every protocol and at least nMin voxels
                    if ~complete || min(voxelCounts) < nMin
                        continue
                    end
                    % regional eta: where the cross-protocol SD of the medians is smallest (inside the grid)
                    sd         = std(medians, 0, 1);
                    [sdMin, i] = min(sd);
                    if i == 1 || i == numel(etaGrid)
                        continue
                    end
                    % range of eta within sdMargin of the minimum, and the SD at eta 0.96
                    within       = sd < sdMin + parameters.sdMargin;
                    [~, iEta096] = min(abs(etaGrid - default_eta(config)));
                    name         = names(lab);
                    % one row per session, subject and region; resid = regional eta minus the pooled line at its R1
                    entry = struct('ses', sessions{iSession}, 'sub', subject{1}, 'label', lab, 'name', name, ...
                        'cat', category(name), ...
                        'n', min(voxelCounts), 'b1', mean(B1Median), 'eta_reg', etaGrid(i), ...
                        'eta_lo', min(etaGrid(within)), 'eta_hi', max(etaGrid(within)), ...
                        'R1', mean(medians(:, i)), 'sd_min', sdMin, ...
                        'resid', etaGrid(i) - (intercept + slope * mean(medianME, 'omitnan')), ...
                        'sd_ME', std(medianME, 'omitnan'), 'sd_MB', std(medianMB, 'omitnan'), ...
                        'sd_M0', std(medianM0, 'omitnan'), ...
                        'R1_ME', mean(medianME, 'omitnan'), 'etaME', mean(etaME, 'omitnan'), 'sd_at096', sd(iEta096));
                    rows = [rows entry]; %#ok<AGROW>
                end
            end
        end
        % --- outputs: results/eta_regions_summary.csv and .txt ---
        if options.Output
            writetable(struct2table(rows), fullfile(config.work, 'results', 'eta_regions_summary.csv'));
            writelines(summary_text(rows, intercept, slope), fullfile(config.work, 'results', ...
                'eta_regions_summary.txt'));
        end
        end

        function keys = literature_keys(config)
        %LITERATURE_KEYS The literature values of config/literature.json that the text quotes, as lit/... keys.
        %   keys = er1.numbers.literature_keys(config)
        %
        %   Writes each literature value with the number of decimals the text uses, e.g. \atr{lit/callaghan2015/beta0}
        %   -> 0.268, and the quantities derived from literature values alone:
        %     lit/rioux2016/eta/{min,max,range}  effective inversion efficiency after the short component has decayed,
        %                                        1 + eta = (1 - w)(1 + eta0), for eta0 from the vendor value to 1
        %     lit/sabati2013/ratio/{WM,CSF}      water content relative to GM
        %     lit/pallidumR2star/excess/...      R2* of the pallidum minus cortex (see er1.config.literature)
        %     lit/fastT1/...                     T1 of the fast recovery component at 3 T (Rioux, van Gelderen,
        %                                        Reynolds)
        %     lit/boundRemain/...                remaining bound-pool magnetisation after an adiabatic pulse
        %   Values that are combined with results of this study are derived in er1.numbers.eta_keys.
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs
        %     keys      containers.Map of key -> value text
        %     file      tex/keys_literature.tex
        %
        %   See also er1.config.literature, er1.numbers.eta_keys, er1.tex.collect_keys.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        literature = er1.config.literature(config);
        % K collects {key, value text}; the nested put_ functions below add to it
        K          = cell(0, 2);
            % one key lit/<key> with the value written with the given decimals
            function put_num(key, values, decimals)
                K(end + 1, :) = {['lit/' key], er1.tex.num(values, decimals)};
            end
            function put_pair(key, values, decimals)                   % key/1, key/2 and key/range ("a--b")
                put_num([key '/1'], values(1), decimals);
                put_num([key '/2'], values(2), decimals);
                K(end + 1, :) = {['lit/' key '/range'], [K{end - 1, 2} '--' K{end, 2}]};
            end

        % --- values quoted as they are in the literature ---
        put_num('vendorEta', literature.vendorEta.value, 2);
        put_num('callaghan2015/beta0', literature.callaghan2015.beta0, 3);
        put_pair('pallidumR2star/excess', literature.pallidumR2star.excess, 0);   % derived in er1.config.literature
        vangelderen = literature.vangelderen2016;
        put_num('vangelderen2016/satMP', vangelderen.satMP_pct, 0);
        put_pair('vangelderen2016/minTI', vangelderen.minTI_ms, 0);
        rioux = literature.rioux2016;
        put_num('rioux2016/shortT1', rioux.shortT1_ms, 0);
        put_num('rioux2016/shortWeight', rioux.shortWeight_pct, 0);
        put_num('rioux2016/longT1', rioux.longT1_ms, 0);
        put_num('rioux2016/mp2rageUnder', rioux.mp2rageUnder_ms, 0);
        for tissue = {'WM', 'GM'}
            put_num(['yarnykh/mpf/' tissue{1}], literature.yarnykh.mpf_pct.(tissue{1}), 1);
        end
        sabatiWater = literature.sabati2013.water;
        for tissue = {'WM', 'GM'}
            put_num(['sabati2013/water/' tissue{1}], sabatiWater.(tissue{1}), 2);
        end
        put_num('sabati2013/ratio/WM', sabatiWater.WM / sabatiWater.GM, 2);
        put_num('sabati2013/ratio/CSF', sabatiWater.CSF / sabatiWater.GM, 2);

        % derived: eta of WM once the short component has decayed, for eta0 between the vendor value and 1
        eta0 = [literature.vendorEta.value 1];
        put_pair('eta0', eta0, 2);
        etaShortWeighted = (1 - rioux.shortWeight_pct / 100) * (1 + eta0) - 1;
        put_pair('rioux2016/eta', etaShortWeighted, 2);
        % fast recovery component at 3 T in vivo, and the remaining bound-pool magnetisation after an adiabatic pulse
        reynolds = literature.reynolds2023;
        % Rioux 2016, van Gelderen 2016, Reynolds 2023
        put_pair('fastT1', [rioux.shortT1_ms max(vangelderen.fastT1_ms, reynolds.T1S_ms)], 0);
        % van Gelderen 2016 (1 - S_MP), Rioux 2016 (S_r)
        put_pair('boundRemain', [1 - vangelderen.satMP_pct / 100, rioux.boundRemain(2)], 2);

        % Olsson 2025 (7 T, apparent inversion efficiency mapped with PS-MP4RAGE)
        olsson = literature.olsson2025;
        put_num('olsson2025/HS/a', olsson.HS.a, 3);
        put_num('olsson2025/HS/negb', -olsson.HS.b, 3);
        put_num('olsson2025/TRFOCI/a', olsson.TRFOCI.a, 3);
        put_num('olsson2025/TRFOCI/negb', -olsson.TRFOCI.b, 3);
        put_num('olsson2025/finv/WM', olsson.finv.WM, 2);
        put_num('olsson2025/finv/GM', olsson.finv.GM, 2);
        put_num('olsson2025/field', olsson.field_T, 0);
        put_num('olsson2025/wmBias/fixed', -olsson.wmBias_pct.fixed, 0);
        put_num('olsson2025/wmBias/model', -olsson.wmBias_pct.model, 0);
        put_num('olsson2025/multiprot/spread', ...
            100 * (max(olsson.multiprot_WM_ms) - min(olsson.multiprot_WM_ms)) / min(olsson.multiprot_WM_ms), 1);
        put_num('olsson2025/vendorOver', olsson.vendorOver_pct, 0);
        % Assländer 2025 (MT and the T1 variability in the literature)
        asslander = literature.asslander2025;
        put_pair('asslander2025/wmT1', asslander.wmT1_s, 1);
        % Reynolds 2023 (in vivo WM at 3 T, adiabatic inversion, biexponential fit)
        put_num('reynolds2023/aL', reynolds.aL, 3);
        put_num('reynolds2023/eta', reynolds.aL - 1, 2);
        put_num('reynolds2023/T1L', reynolds.T1L_s, 3);
        put_num('reynolds2023/T1S', reynolds.T1S_ms, 0);
        put_num('reynolds2023/T1sat', reynolds.T1sat_s, 3);
        put_num('reynolds2023/field', reynolds.field_T, 0);

        er1.tex.write_keys(fullfile(config.work, 'tex', 'keys_literature.tex'), K, 'literature_keys');
        keys = K;
        end

        function keys = eta_keys(config)
        %ETA_KEYS Every result number of the manuscript as a key (\atr{eta/...}), and the generated tables.
        %   keys = er1.numbers.eta_keys(config)
        %
        %   Reads the result files of the pipeline and the analyses, derives the numbers that the text, the tables and
        %   the captions quote (ranges over subjects, protocols and tissues, differences, ratios) and writes them as
        %   \atrset lines; it writes no keys the paper does not use. Qualitative statements of the text that rest on
        %   these numbers (an ordering, "in all subjects") are checked; a failed check is listed in the claims file and
        %   printed as a warning, so that the text can be corrected. Ranges: <key>/min, <key>/max and <key>/range
        %   ("a--b", or "a" when both round to the same value).
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs
        %     keys      containers.Map of key -> value text
        %     files     tex/keys_eta.tex; tables/tab_eta_sd.tex, tab_eta_medians_M0.tex, tab_eta_medians_ME.tex,
        %               tab_eta_protocols.tex; results/eta_keys_claims.txt
        %
        %   Reads: results/*.json, *.csv, *.mat and *.txt of the steps; config/analysis.json, config/literature.json.
        %
        %   See also er1.numbers.eta_numbers, er1.tex.collect_keys, er1.tex.write_keys.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        resultsFolder = fullfile(config.work, 'results');
        readJson      = @(fileName) jsondecode(fileread(fullfile(resultsFolder, fileName)));
        % K collects {key, value text} and claims the checked statements; the nested put_ functions add to them
        K             = cell(0, 2);
        claims        = strings(0, 1);
            % one key eta/<key> with its text as given
            function put_key(key, value)
                K(end + 1, :) = {['eta/' key], char(value)};
            end
            % a number with the given decimals
            function put_num(key, value, decimals)
                put_key(key, er1.tex.num(value, decimals));
            end
            % a number with its sign (+ for positive; a value that rounds to zero is written without sign)
            function put_signed(key, value, decimals)
                formatted = er1.tex.num(value, decimals);
                if round(value, decimals) > 0
                    formatted = ['+' formatted];
                elseif round(value, decimals) == 0
                    formatted = er1.tex.num(0, decimals);
                end
                put_key(key, formatted);
            end
            % <key>/min, <key>/max and <key>/range of the finite values (unsigned or signed)
            function put_range(key, values, decimals)
                put_range_with(@put_num, key, values, decimals);
            end
            function put_signed_range(key, values, decimals)
                put_range_with(@put_signed, key, values, decimals);
            end
            function put_range_with(putValue, key, values, decimals)
                % min, max and their range text, the ends written by putValue (put_num or put_signed)
                values = values(isfinite(values));
                putValue([key '/min'], min(values), decimals);
                putValue([key '/max'], max(values), decimals);
                if strcmp(K{end - 1, 2}, K{end, 2})
                    put_key([key '/range'], K{end, 2});
                else
                    put_key([key '/range'], [K{end - 1, 2} '--' K{end, 2}]);
                end
            end
            % a qualitative statement of the text and whether the numbers support it (warning when not)
            function claim(isSupported, text)
                claims(end + 1) = sprintf('%s  %s', string(isSupported), text);
                if ~isSupported
                    warning('er1:claim', 'Claim not supported: %s', text);
                end
            end

        subjects     = {'sub_01', 'sub_02', 'sub_03'};
        protocols900 = {'A900', 'B900', 'C900', 'D900', 'E900'};
        protocols600 = {'C600', 'A600', 'B600'};
        tissues      = {'GM', 'WM', 'CSF'};
        % medians and cross-protocol SDs of er1.numbers.eta_numbers, read by subject, session or set, model and tissue
        numbers      = readJson('eta_numbers.json');
        medians      = @(subject, session, protocolName, model, tissue) ...
            numbers.medians.(subject).(session).(protocolName).(model).(tissue);
        sdOf         = @(subject, set, model, tissue) numbers.sd.(subject).(set).(model).(tissue).sd;

        %% cross-protocol spread and SDs (er1.numbers.eta_numbers)
        % spread (max - min) of the WM medians of model M0 over the five 0.9 mm protocols, per subject
        wmSpread = cellfun(@(subject) spread(cellfun(@(protocolName) ...
            medians(subject, 'ses1', protocolName, 'M0', 'WM'), protocols900)), subjects);
        put_range('span/WM/M0', wmSpread, 3);
        % the order of the protocols (A900 lowest, E900 highest) in every subject
        lowest  = true;
        highest = true;
        for subject = subjects
            wmMedians = cellfun(@(protocolName) medians(subject{1}, 'ses1', protocolName, 'M0', 'WM'), protocols900);
            lowest    = lowest && wmMedians(1) == min(wmMedians);
            highest   = highest && wmMedians(5) == max(wmMedians);
        end
        claim(lowest && highest, 'M0 WM: A900 lowest and E900 highest in all subjects (0.9 mm)');
        % cross-protocol SD of every model, per protocol set and tissue (range over the subjects)
        sets = {'ses1_0p9', {'M0', 'MB', 'MT', 'ME'}; 'ses2_0p6', {'M0', 'MB', 'ME'}};
        for k = 1:size(sets, 1)
            for model = sets{k, 2}
                for tissue = {'GM', 'WM'}
                    subjectSds = cellfun(@(subject) sdOf(subject, sets{k, 1}, model{1}, tissue{1}), subjects);
                    put_range(sprintf('sd/%s/%s/%s', sets{k, 1}, tissue{1}, model{1}), subjectSds, 3);
                end
            end
        end
        % fold reduction of the SD from one model to another, per subject
        fold = @(modelFrom, modelTo, tissue) cellfun(@(subject) ...
            sdOf(subject, 'ses1_0p9', modelFrom, tissue) / sdOf(subject, 'ses1_0p9', modelTo, tissue), subjects);
        put_range('fold/MB_ME/WM', fold('MB', 'ME', 'WM'), 1);   % one decimal, as Table S1
        put_range('fold/M0_ME/WM', fold('M0', 'ME', 'WM'), 0);

        %% Table 1 (SDs) and Table S2 (medians)
        % Table 1: one row per model; per column (set and tissue) the SD of the three subjects, "s1/s2/s3" in 1e-3 s^-1
        rows   = {};
        labels = {                                              % model, its label (notation macros of the eta paper)
            'M0', '\model{\Bnom}{\etaN{96}}'
            'MB', '\model{\Bcorr}{\etaN{96}}'
            'MT', '\model{\Bcorr}{\etaT}'
            'ME', '\model{\Bcorr}{\etaR}'};
        for k = 1:4
            model = labels{k, 1};
            cells = {};
            for setT = {'ses1_0p9', 'GM'; 'ses1_0p9', 'WM'; 'ses2_0p6', 'GM'; 'ses2_0p6', 'WM'}'
                % '---' where the model does not exist in the set (MT in ses-2)
                if isfield(numbers.sd.sub_01.(setT{1}), model)
                    subjectSds     = arrayfun(@(i) er1.tex.num(1000 * sdOf(subjects{i}, setT{1}, model, setT{2}), ...
                        1), 1:3, 'UniformOutput', false);
                    cells{end + 1} = strjoin(subjectSds, '/'); %#ok<AGROW>
                else
                    cells{end + 1} = '---'; %#ok<AGROW>
                end
            end
            rows{end + 1} = strjoin([labels(k, 2), cells], ' & '); %#ok<AGROW>
        end
        er1.tex.write_table(fullfile(config.work, 'tables', 'tab_eta_sd.tex'), rows, 'eta_keys');
        % Tables S1 and S2: the rows in order; columns: session (or 'sd' for an SD row, '' for a rule), protocol (or
        % protocol set), row label; each row gets the GM and WM medians (or SDs) of the three subjects
        order = {
            'ses1', 'A900',       '\prot{A}{900}'
            'ses1', 'B900',       '\prot{B}{900}'
            'ses1', 'C900',       '\prot{C}{900}'
            'ses1', 'D900',       '\prot{D}{900}'
            'ses1', 'E900',       '\prot{E}{900}'
            'sd',   'ses1_0p9',   'SD (\prot{A}{900}--\prot{E}{900})'
            '',     '',           ''
            'ses2', 'A600',       '\prot{A}{600}'
            'ses2', 'B600',       '\prot{B}{600}'
            'ses2', 'C600',       '\prot{C}{600}'
            'sd',   'ses2_0p6',   'SD (\prot{A}{600}--\prot{C}{600})'
            '',     '',           ''
            'ses1', 'C900',       '\prot{C}{900}, \SI{0.9}{\milli\metre} session'
            'ses1', 'C900Normal', '\prot{C}{900} Normal, \SI{0.9}{\milli\metre} session'
            'ses2', 'C900',       '\prot{C}{900}, \SI{0.6}{\milli\metre} session'};
        for model = {'M0', 'ME'}                             % one table per model: Tables S1 (M0) and S2 (ME)
            rows = {};
            for k = 1:size(order, 1)
                switch order{k, 1}
                    case ''
                        rows{end + 1} = '\midrule'; %#ok<AGROW>
                        continue
                    case 'sd'
                        % SD row in italics: GM and WM SD of each subject
                        sdCells = cellfun(@(subject) {
                            sprintf('\\textit{%.3f}', sdOf(subject, order{k, 2}, model{1}, 'GM')), ...
                            sprintf('\\textit{%.3f}', sdOf(subject, order{k, 2}, model{1}, 'WM'))}, ...
                            subjects, 'UniformOutput', false);
                        rows{end + 1} = ['\addlinespace[2pt] \textit{' order{k, 3} '}']; %#ok<AGROW>
                        rows{end} = strjoin([rows(end), [sdCells{:}]], ' & ');
                        continue
                end
                % median row: GM and WM median of each subject
                medianCells = cellfun(@(subject) ...
                    {sprintf('%.3f', medians(subject, order{k, 1}, order{k, 2}, model{1}, 'GM')), ...
                    sprintf('%.3f', medians(subject, order{k, 1}, order{k, 2}, model{1}, 'WM'))}, ...
                    subjects, 'UniformOutput', false);
                rows{end + 1} = strjoin([order(k, 3), [medianCells{:}]], ' & '); %#ok<AGROW>
            end
            er1.tex.write_table(fullfile(config.work, 'tables', sprintf('tab_eta_medians_%s.tex', model{1})), rows, ...
                'eta_keys');
        end

        %% tissue eta (anchors of er1.eta_fit.eta_scan) and the eta(R1) line (er1.eta_fit.eta_line)
        % tissue eta of every subject: range, mean and each subject's value
        anchors = readtable(fullfile(resultsFolder, 'eta_anchors_ses-1.csv'), 'TextType', 'string');
        for tissue = tissues
            tissueEtas = anchors.eta(anchors.tissue == tissue{1});
            put_range(sprintf('tissue/%s', tissue{1}), tissueEtas, 2);
            put_num(sprintf('tissue/%s/mean', tissue{1}), mean(tissueEtas), 2);
            for i = 1:3
                put_num(sprintf('tissue/%s/s%d', tissue{1}, i), tissueEtas(i), 3);
            end
        end
        % the pooled line eta = a + b R1 (written with -b), its RMS residual, and the change of a and b when one subject
        % is left out
        lineFit = jsondecode(fileread(fullfile(config.work, 'results', 'eta_line.json')));
        put_num('line/a', lineFit.pooled.intercept, 3);
        put_num('line/negb', -lineFit.pooled.slope, 3);
        put_num('line/rms', lineFit.pooled.rms, 3);
        residual    = anchors.eta - (lineFit.pooled.intercept + lineFit.pooled.slope * anchors.R1);
        [~, iWorst] = max(abs(residual));
        claim(anchors.tissue(iWorst) == "CSF", 'largest anchor residual: a CSF anchor');
        put_num('line/loso/da', ...
            max(cellfun(@(subject) abs(lineFit.leaveOut.(subject).intercept - lineFit.pooled.intercept), subjects)), 3);
        put_num('line/loso/db', max(cellfun(@(subject) abs(lineFit.leaveOut.(subject).slope - lineFit.pooled.slope), ...
            subjects)), 3);
        % slope of the eta(R1) segments between the tissue anchors: CSF-GM and GM-WM, per subject
        segmentationCsfGm = zeros(1, 3);
        segmentationGmWm  = segmentationCsfGm;
        for i = 1:3
            subjectAnchors       = anchors(anchors.subject == compose("sub-%02d", i), :);
            etaValue             = @(tissue) subjectAnchors.eta(subjectAnchors.tissue == tissue);
            R1Value              = @(tissue) subjectAnchors.R1(subjectAnchors.tissue == tissue);
            segmentationCsfGm(i) = (etaValue("GM") - etaValue("CSF")) / (R1Value("GM") - R1Value("CSF"));
            segmentationGmWm(i)  = (etaValue("WM") - etaValue("GM")) / (R1Value("WM") - R1Value("GM"));
        end
        claim(all(segmentationCsfGm < segmentationGmWm), ...
            sprintf('CSF-GM segment steeper than GM-WM in every subject (mean %.3f vs %.3f)', ...
            mean(segmentationCsfGm), mean(segmentationGmWm)));
        literature = er1.config.literature(config);                    % config/literature.json
        % R1 of macromolecule-free water (Callaghan et al. 2015)
        beta0      = literature.callaghan2015.beta0;
        put_num('line/atb0', lineFit.pooled.intercept + lineFit.pooled.slope * beta0, 3);

        %% eta per B1+ bin (er1.eta_checks.eta_vs_b1) and the pulse amplitude
        vsB1           = load(fullfile(resultsFolder, 'eta_vs_b1_ses-1.mat'));
        vsB1Parameters = er1.config.analysis(config).etaVsB1;
        B1Used         = [];
        for iTissue = 1:numel(vsB1.tissues)                      % GM, WM (and CSF); b1span from GM and WM only
            etaValue = [];
            B1Values = [];
            % as Figure 3a: range of the smoothed curves over the bins used
            for iSubject = 1:3
                [~, etaSmooth, B1Bins] = er1.util.eta_vs_b1_smooth(vsB1, iSubject, iTissue, vsB1Parameters);
                etaValue               = [etaValue, etaSmooth(isfinite(etaSmooth))]; %#ok<AGROW>
                B1Values               = [B1Values, B1Bins]; %#ok<AGROW>
            end
            put_range(sprintf('vsb1/%s/eta', vsB1.tissues{iTissue}), etaValue, 3);
            put_range(sprintf('vsb1/%s/b1', vsB1.tissues{iTissue}), B1Values, 2);
            if ismember(vsB1.tissues{iTissue}, {'GM', 'WM'})
                B1Used = [B1Used, B1Values]; %#ok<AGROW>
            end
        end
        put_num('vsb1/b1span', 100 * (max(B1Used) - min(B1Used)), 0);
        % inversion pulse: R1 with the Normal pulse minus R1 with the default pulse (C900), all models and tissues
        differences = [];
        for subject = subjects
            for model = {'M0', 'MB', 'ME'}
                for tissue = {'GM', 'WM'}
                    differences(end + 1) = medians(subject{1}, 'ses1', 'C900Normal', model{1}, tissue{1}) ...
                        - medians(subject{1}, 'ses1', 'C900', model{1}, tissue{1}); %#ok<AGROW>
                end
            end
        end
        put_signed_range('pulse/diff', differences, 3);

        %% constant-eta sweep (er1.eta_checks.eta_sweep, subject 2) and sensitivities
        % subject 2: cross-protocol SD of the GM and WM medians at every constant eta of the sweep
        sweep        = readtable(fullfile(resultsFolder, 'atr_eta_sweep_ses-1_sub-02.csv'), 'TextType', 'string', ...
            'VariableNamingRule', 'preserve');
        etas         = unique(sweep.eta)';
        sdGm         = arrayfun(@(etaValue) std(sweep.gm_median(abs(sweep.eta - etaValue) < 1e-9)), etas);
        sdWm         = arrayfun(@(etaValue) std(sweep.wm_median(abs(sweep.eta - etaValue) < 1e-9)), etas);
        [minGm, iGm] = min(sdGm);
        [minWm, iWm] = min(sdWm);
        % minimum of a parabola fitted to SD^2 over the grid minimum and two points on each side, as drawn in Figure 4
        % (fig_curves.sweep): subject 2, and the range over the three subjects
        [etaFitGm, sdFitGm] = parabola_min(etas, sdGm);
        [etaFitWm, sdFitWm] = parabola_min(etas, sdWm);
        put_num('sweep/GM/etafit', etaFitGm, 3);
        put_num('sweep/GM/sdfit', sdFitGm, 3);
        put_num('sweep/WM/etafit', etaFitWm, 3);
        put_num('sweep/WM/sdfit', sdFitWm, 3);
        % the same parabola minimum for every subject (columns GM, WM)
        fitAll = zeros(3, 2);
        for iSubject = 1:3
            sweepSubject = readtable(fullfile(resultsFolder, sprintf('atr_eta_sweep_ses-1_sub-%02d.csv', iSubject)), ...
                'TextType', 'string', 'VariableNamingRule', 'preserve');
            etasSubject         = unique(sweepSubject.eta)';
            fitAll(iSubject, 1) = parabola_min(etasSubject, ...
                arrayfun(@(etaValue) std(sweepSubject.gm_median(abs(sweepSubject.eta - etaValue) < 1e-9)), ...
                etasSubject));
            fitAll(iSubject, 2) = parabola_min(etasSubject, ...
                arrayfun(@(etaValue) std(sweepSubject.wm_median(abs(sweepSubject.eta - etaValue) < 1e-9)), ...
                etasSubject));
        end
        put_range('sweep/all/GM/etafit', fitAll(:, 1), 2);
        put_range('sweep/all/WM/etafit', fitAll(:, 2), 2);
        % eta where the GM and WM SD curves of subject 2 cross, between their minima, and the SD there relative to the
        % minima
        etaFine      = linspace(etas(1), etas(end), 1601);
        sdDifference = interp1(etas, sdGm - sdWm, etaFine);
        % the crossing between the two minima
        sdDifference(etaFine < min(etas(iGm), etas(iWm)) | etaFine > max(etas(iGm), etas(iWm))) = Inf;
        [~, iCross] = min(abs(sdDifference));
        sdCross     = interp1(etas, sdGm, etaFine(iCross));
        put_num('sweep/cross/eta', etaFine(iCross), 2);
        put_num('sweep/cross/sd', sdCross, 3);
        put_range('sweep/cross/fold', [sdCross / minGm, sdCross / minWm], 1);
        % dR1/deta in WM: ratio of the largest to the smallest over the 0.9 mm protocols
        sensitivity      = readJson('eta_sensitivity.json');
        sensitivityWm900 = cellfun(@(protocolName) sensitivity.ses1.(protocolName).WM, protocols900);
        put_num('deta/ratio/WM', max(sensitivityWm900) / min(sensitivityWm900), 1);
        claim(sensitivityWm900(1) == min(sensitivityWm900) && sensitivityWm900(5) == max(sensitivityWm900), ...
            'dR1/deta in WM: A900 lowest, E900 highest');

        %% voxel-wise eta map (er1.eta_spatial.eta_map, figS5, eta_csf_fraction)
        % GM eta at the lateral surface against the interior, in voxels with little CSF
        csfFraction   = readJson('eta_csf_fraction_ses-1.json');
        lateralExcess = cellfun(@(subject) csfFraction.(subject).GM.lateral.csf_lt2.median ...
            - csfFraction.(subject).GM.interior.csf_lt2.median, subjects);
        claim(all(lateralExcess > 0), 'GM eta higher at the lateral surface than in the interior (CSF < 2 %)');
        % median eta of the map in GM and WM, read from the summary text (one number per subject)
        mapSummary = fileread(fullfile(resultsFolder, 'eta_map_ses-1.txt'));
        for tissue = {'GM', 'WM'}
            tokens        = regexp(mapSummary, [tissue{1} ' ([0-9.]+) \['], 'tokens');
            tissueMedians = cellfun(@(match) str2double(match{1}), tokens);
            put_range(sprintf('map/median/%s', tissue{1}), tissueMedians, 3);
        end

        %% leave one protocol out (er1.eta_checks.leave_one_out) and between subjects (er1.eta_fit.eta_scan)
        % RMS error of the predicted R1 when one protocol is left out, per tissue and model (0, 1, 2 as in the CSV)
        leaveOneOut = readtable(fullfile(resultsFolder, 'eta_loo_ses-1.csv'), 'TextType', 'string');
        for tissue = tissues
            for model = 0:2
                etaValue = leaveOneOut.error(leaveOneOut.tissue == tissue{1} & leaveOneOut.model == model);
                put_num(sprintf('loo/rms/%s/m%d', tissue{1}, model), sqrt(mean(etaValue .^ 2)), 3);
            end
        end
        % errors of one left-out protocol, tissue and model
        selected = @(protocolName, tissue, model) leaveOneOut.error(leaveOneOut.left_out == protocolName ...
            & leaveOneOut.tissue == tissue & leaveOneOut.model == model);
        put_range('loo/E900/WM/m2abs', abs(selected("E900", "WM", 2)), 3);
        put_num('loo/E900/WM/m0abs', abs(mean(selected("E900", "WM", 0))), 2);
        leaveOneOutCsf = leaveOneOut(leaveOneOut.tissue == "CSF" & leaveOneOut.model == 2, :);
        [~, iWorst]    = max(abs(leaveOneOutCsf.error));
        claim(leaveOneOutCsf.subject(iWorst) == "sub-01" && leaveOneOutCsf.left_out(iWorst) == "E900", ...
            'largest CSF error with tissue eta: subject 1, E900');
        put_num('loo/s1/E900/CSF/eta', ...
            leaveOneOut.eta(leaveOneOut.subject == "sub-01" & leaveOneOut.left_out == "E900" ...
            & leaveOneOut.tissue == "CSF" & leaveOneOut.model == 2), 2);
        % between subjects: increase of the GM/WM SD when the eta of the other subjects is used instead of the own
        summaryText = fileread(fullfile(resultsFolder, 'eta_anchors_ses-1.txt'));
        tokens      = regexp(summaryText, '(GM|WM) own ([0-9.]+) others ([0-9.]+)', 'tokens');
        sdPairs     = cellfun(@(match) str2double(match(2:3)), tokens, 'UniformOutput', false);
        sdPairs     = vertcat(sdPairs{:});
        put_num('loso/GMWM/increase/max', max(sdPairs(:, 2) - sdPairs(:, 1)), 4);

        %% 0.6 mm session (er1.numbers.eta_numbers)
        % model ME in ses-2: C600 against A600 in WM, C900 against the mean of A600 and C600, and the offset of B600
        medianME     = @(subject, protocolName, tissue) medians(subject, 'ses2', protocolName, 'ME', tissue);
        differenceCA = cellfun(@(subject) abs(medianME(subject, 'C600', 'WM') - medianME(subject, 'A600', 'WM')), ...
            subjects);
        put_num('ses2/CA/WM/max', max(differenceCA), 3);
        % difference of a protocol from the mean of C600 and A600, in one subject and tissue
        fromCA         = @(subject, protocolName, tissue) medianME(subject, protocolName, tissue) ...
            - mean([medianME(subject, 'C600', tissue), medianME(subject, 'A600', tissue)]);
        differenceC900 = cellfun(@(subject) ...
            max(abs([fromCA(subject, 'C900', 'GM'), fromCA(subject, 'C900', 'WM')])), subjects);
        put_num('ses2/C900vsCA/max', max(differenceC900), 3);
        % offsetB600{iSubject} = [GM WM]
        offsetB600     = cellfun(@(subject) [fromCA(subject, 'B600', 'GM'), fromCA(subject, 'B600', 'WM')], ...
            subjects, 'UniformOutput', false);
        put_range('ses2/B600offset', [offsetB600{:}], 3);
        % B600 against the mean of A600 and C600 with B1+ = 1 and eta(R1) (model M0E, no_b1_test): isolates the B1+
        % correction
        noB1      = readJson('no_b1_test.json');
        medianM0E = @(subject, protocolName, tissue) noB1.(subject).ses2.(protocolName).median.M0E.(tissue);
        offsetM0E = cellfun(@(subject) max(abs(arrayfun(@(tissue) medianM0E(subject, 'B600', tissue{1}) ...
            - mean([medianM0E(subject, 'A600', tissue{1}), medianM0E(subject, 'C600', tissue{1})]), ...
            {'GM', 'WM'}))), subjects);
        put_num('ses2/B600offset/M0E/max', max(offsetM0E), 3);
        % B1+ error of the Sa2RAGE level that the B600 offset implies: offset / -(s_B600 - mean(s_A600, s_C600)), with
        % s = dR1/dln(B1+) at each subject's GM and WM median (er1.b1_source.b1_source_numbers, sensTissue); a map too
        % low by e shifts R1 by -s e
        if isfile(fullfile(resultsFolder, 'b1source_600.json'))
            b1Source600 = readJson('b1source_600.json');
            B1Error     = [];
            for i = 1:3
                tissuePair = {'GM', 'WM'};
                for k = 1:2
                    entry                 = b1Source600.sensTissue.(subjects{i}).(tissuePair{k});
                    sensitivityDifference = -(entry.B600 - mean([entry.A600, entry.C600]));
                    B1Error(end + 1)      = 100 * offsetB600{i}(k) / sensitivityDifference; %#ok<AGROW>
                end
            end
            put_range('ses2/B600offset/b1err', B1Error, 0);
        end

        %% Sa2RAGE repeat (sa2rage_pair)
        % how much lower the repeated Sa2RAGE B1+ is [%], per subject
        sa2ragePair = readJson('sa2rage_pair_ses-2.json');
        put_range('sa2rage/lower', cellfun(@(subject) 100 * (1 - sa2ragePair.(subject).coregistered.ratio), ...
            subjects), 1);

        %% atlas regions (er1.eta_spatial.eta_regions, er1.numbers.regions_analysis)
        regions = readtable(fullfile(resultsFolder, 'eta_regions_summary.csv'), 'TextType', 'string');
        nuclei  = ["thalamus", "caudate", "putamen", "pallidum"];
        for entry = {'ses-1', 'ses1'; 'ses-2', 'ses2'}'
            sessionRows = regions(regions.ses == entry{1}, :);
            prefix      = ['regions/' entry{2}];
            put_num([prefix '/n'], height(sessionRows), 0);
            % line eta_reg = a + b R1 through the regions (as er1.numbers.regions_analysis); polyfit gives [b a]
            fit              = sessionRows(~ismember(sessionRows.cat, ["tissue", "other"]), :);
            lineCoefficients = polyfit(fit.R1_ME, fit.eta_reg, 1);
            put_num([prefix '/a'], lineCoefficients(2), 3);
            put_num([prefix '/negb'], -lineCoefficients(1), 3);
            correlation = corrcoef(fit.R1_ME, fit.eta_reg);
            put_signed([prefix '/r'], correlation(1, 2), 2);
            % the same line without the basal ganglia and ventral DC (iron-rich regions)
            noBackground  = fit(~ismember(fit.cat, ["pallidum", "putamen", "ventral DC", "caudate"]), :);
            pNoBackground = polyfit(noBackground.R1_ME, noBackground.eta_reg, 1);
            put_num([prefix '/noBG/a'], pNoBackground(2), 3);
            put_num([prefix '/noBG/negb'], -pNoBackground(1), 3);
            regLine.(entry{2}) = pNoBackground;
            % median of one column over the regions of a category
            categoryMedian     = @(match, column) median(sessionRows.(column)(sessionRows.cat == match));
            put_range([prefix '/nuclei/resid'], arrayfun(@(match) categoryMedian(match, 'resid'), nuclei), 3);
            put_num([prefix '/nuclei/resid/approx'], median(arrayfun(@(match) categoryMedian(match, 'resid'), ...
                nuclei)), 2);
            for match = ["pallidum", "thalamus", "ventral DC"]
                put_signed(sprintf('%s/%s/resid', prefix, strrep(match, ' ', '')), categoryMedian(match, 'resid'), 3);
            end
            if strcmp(entry{1}, 'ses-1')
                % R1 at the regional eta relative to R1 of model ME in the nuclei [%]
                isCategory = @(match) sessionRows.cat == match;
                relativeR1 = @(match) (sessionRows.R1(isCategory(match)) - sessionRows.R1_ME(isCategory(match))) ...
                    ./ sessionRows.R1_ME(isCategory(match));
                put_range([prefix '/nuclei/dR1pct'], 100 * arrayfun(@(match) median(relativeR1(match)), nuclei), 0);
                cerebellar = ["cerebellar cortex", "cerebellar WM", "brainstem"];
                put_range([prefix '/cerebellum/sdmin'], arrayfun(@(match) categoryMedian(match, 'sd_min'), ...
                    cerebellar), 3);
                R1Middle = median(noBackground.R1_ME);
            end
        end
        put_signed('regions/ses2/offset', polyval(regLine.ses2, R1Middle) - polyval(regLine.ses1, R1Middle), 3);

        %% proton density (er1.pd_analyses.pd_models)
        for entry = {'ses-1', 'ses1'; 'ses-2', 'ses2'}'
            pdData = readJson(sprintf('pd_models_%s.json', entry{1}));
            names  = protocols900;
            if strcmp(entry{1}, 'ses-2')
                names = {'A600', 'B600', 'C600'};
            end
            % per model and tissue (WM = PD index 2, CSF = 3; relative to GM): SD over the protocols, leave-one-out
            % error and the range of the ratios
            for model = {'M0', 'MB', 'ME'}
                pdOf = @(subject, n, tissue) pdData.([subject '_' n]).(model{1}).PD(tissue);
                for tissue = {'WM', 2; 'CSF', 3}'
                    meanSd = mean(cellfun(@(subject) std(cellfun(@(n) pdOf(subject, n, tissue{2}), names), 1), ...
                        subjects));
                    put_num(sprintf('pd/%s/%s/%s/sd', entry{2}, model{1}, tissue{1}), meanSd, 3);
                    % leave-one-out: the mean of the other protocols predicts the left-out one
                    errors = [];
                    for subject = subjects
                        for k = 1:numel(names)
                            others = names(setdiff(1:numel(names), k));
                            errors(end + 1) = abs(mean(cellfun(@(n) pdOf(subject{1}, n, tissue{2}), others)) / ...
                                pdOf(subject{1}, names{k}, tissue{2}) - 1); %#ok<AGROW>
                        end
                    end
                    put_num(sprintf('pd/%s/%s/%s/loo', entry{2}, model{1}, tissue{1}), 100 * median(errors), 1);
                    ratios = cellfun(@(subject) cellfun(@(n) pdOf(subject, n, tissue{2}), names), subjects, ...
                        'UniformOutput', false);
                    put_range(sprintf('pd/%s/%s/%s/ratio', entry{2}, model{1}, tissue{1}), [ratios{:}], 2);
                end
            end
            if strcmp(entry{1}, 'ses-1')
                % model M0: is E900 (the 5th protocol) the one with the highest CSF PD in every subject?
                csfPd       = @(subject) cellfun(@(n) pdData.([subject '_' n]).M0.PD(3), names);
                e900Highest = all(cellfun(@(subject) find(csfPd(subject) == max(csfPd(subject))) == 5, subjects));
                claim(e900Highest, 'M0: E900 gives the highest CSF/GM PD in all subjects');
            end
        end

        %% MTV (er1.pd_analyses.pd_mtv_regions)
        % number of regions and the correlations of R1 and of MTV with the reference, read from the summary text
        mtSummary = fileread(fullfile(resultsFolder, 'pd_mtv_regions_s10.txt'));
        put_num('mtv/n', str2double(regexp(mtSummary, '(\d+) regions', 'tokens', 'once')), 0);
        tokens = regexp(mtSummary, 'R1: r = (-?[0-9.]+), RMS resid ([0-9.]+)', 'tokens', 'once');
        put_signed('mtv/R1/r', str2double(tokens{1}), 2);
        tokens = regexp(mtSummary, 'MTV: r = (-?[0-9.]+), RMS resid ([0-9.]+)', 'tokens', 'once');
        put_signed('mtv/MTV/r', str2double(tokens{1}), 2);

        %% noise (nlm_0p9_test at 0.9 mm)
        % noise reduction of NLM at 0.9 mm, and the rise of the WM median of ME that NLM causes per protocol
        nlmTest = readJson('nlm_0p9_test.json');
        put_range('noise/A900', cellfun(@(subject) nlmTest.(subject).A900.fdRatio, subjects), 1);
        rise         = [];
        riseProtocol = strings(0);
        for subject = subjects
            for protocolName = {'A900', 'B900', 'C900', 'E900'}
                rise(end + 1) = nlmTest.(subject{1}).(protocolName{1}).ME.WM(2) ...
                    - nlmTest.(subject{1}).(protocolName{1}).ME.WM(1); %#ok<AGROW>
                riseProtocol(end + 1) = protocolName{1}; %#ok<AGROW>
            end
        end
        put_num('nlm09/rise/max', max(rise), 3);
        claim(riseProtocol(rise == min(rise)) == "E900" && riseProtocol(rise == max(rise)) == "A900", ...
            'NLM 0.9 mm: smallest rise E900, largest A900');

        %% Discussion: bias of eta = 0.96, bound-pool fraction, iron
        % bias of the constant eta 0.96: R1 of model MB minus R1 of model ME, every subject, protocol and tissue
        bias        = struct('WM', [], 'GM', [], 'CSF', []);
        biasPercent = bias;
        for subject = subjects
            for entry = {'ses1', protocols900; 'ses2', protocols600}'
                for protocolName = entry{2}
                    for tissue = tissues
                        medianMB                         = medians(subject{1}, entry{1}, protocolName{1}, 'MB', ...
                            tissue{1});
                        medianModelME                    = medians(subject{1}, entry{1}, protocolName{1}, 'ME', ...
                            tissue{1});
                        bias.(tissue{1})(end + 1)        = medianMB - medianModelME;
                        biasPercent.(tissue{1})(end + 1) = 100 * (medianMB - medianModelME) / medianModelME;
                    end
                end
            end
        end
        put_range('bias/WM', bias.WM, 2);
        put_range('bias/WM/pct', biasPercent.WM, 0);
        put_range('bias/GM', bias.GM, 2);
        put_range('bias/GM/pct', biasPercent.GM, 0);
        put_num('bias/CSF/pctmax', max(abs(biasPercent.CSF)), 0);
        % eta of free water: the mean CSF anchor
        eta0 = mean(anchors.eta(anchors.tissue == "CSF"));
        put_num('pool/eta0', eta0, 2);
        % bound-pool saturation s from f (eta0 + s) = eta0 - eta, with the macromolecular proton fraction f from qMT at
        % 3 T (Yarnykh 2012, 2016); computed from the unrounded anchors, s is sensitive to eta0 - eta
        % (ds = d(eta0 - eta) / f)
        mpfFraction = structfun(@(v) v / 100, literature.yarnykh.mpf_pct, 'UniformOutput', false);
        dEta        = struct();
        for tissue = {'WM', 'GM'}
            dEta.(tissue{1}) = eta0 - mean(anchors.eta(anchors.tissue == tissue{1}));
            put_num(sprintf('pool/deta/%s', tissue{1}), dEta.(tissue{1}), 3);
            satMT = dEta.(tissue{1}) / mpfFraction.(tissue{1}) - eta0;
            put_num(sprintf('pool/sMT/%s', tissue{1}), satMT, 1);
            claim(satMT > 0 && satMT < 1, sprintf('bound-pool saturation s in %s between 0 and 1', tissue{1}));
        end
        put_num('pool/deta/ratio', dEta.WM / dEta.GM, 1);
        put_num('pool/mpf/ratio', mpfFraction.WM / mpfFraction.GM, 1);
        % weight of the short recovery component in GM implied by its tissue eta: 1 + eta = (1 - w)(1 + eta0), eta0 from
        % the vendor value to 1 (as for the WM value of Rioux et al., lit/rioux2016/eta)
        vendorEta = [literature.vendorEta.value 1];
        put_range('pool/wShort/GM', 100 * (1 - (1 + mean(anchors.eta(anchors.tissue == "GM"))) ./ (1 + vendorEta)), 0);
        % iron: eta change of the pallidum expected from its R2* excess, via R1 = ... + beta2 R2* and the eta(R1) slope
        % R1 per unit R2* [s^-1 / s^-1] (Callaghan et al. 2015)
        beta2   = literature.callaghan2015.beta2;
        % R2* of the pallidum minus cortex [s^-1] (Barbosa 2015, Weiskopf 2013)
        dR2Star = literature.pallidumR2star.excess;
        put_range('iron/deta', -lineFit.pooled.slope * beta2 * dR2Star, 3);

        %% slab profile (er1.eta_spatial.slab_profile)
        % best flip-angle scale k per bin: near the slab edges (|u| > 50 mm) and in the centre (|u| < 10 mm) with the
        % slab-selective excitation (ses-0), all bins with the non-selective one (ses-1); only bins whose k is inside
        % the k grid and within 57 mm of the centre
        edge   = [];
        centre = [];
        flat   = [];
        for subject = {'sub-01', 'sub-02', 'sub-03'}
            for session = {'ses-0', 'ses-1'}
                slab        = readJson(sprintf('eta_slab_profile_%s_%s.json', session{1}, subject{1}));
                uMm         = 0.5 * (slab.uedges(1:end - 1) + slab.uedges(2:end)) * slab.slabThickness_mm;
                k           = slab.kbest(:)';
                isSupported = isfinite(k) & k > min(slab.K) + 1e-6 & k < max(slab.K) - 1e-6 & abs(uMm(:)') <= 57;
                if strcmp(session{1}, 'ses-0')
                    edge   = [edge, k(isSupported & abs(uMm(:)') > 50)]; %#ok<AGROW>
                    centre = [centre, k(isSupported & abs(uMm(:)') < 10)]; %#ok<AGROW>
                else
                    flat = [flat, k(isSupported)]; %#ok<AGROW>
                end
            end
        end
        put_range('slab/edge', edge, 2);
        put_range('slab/edgeloss', 100 * (1 - edge), 0);
        put_range('slab/centre', centre, 2);
        put_range('slab/nonsel', flat, 2);

        %% protocol table (BIDS sidecars of subject 1; identical in all subjects except the reference voltage)
        % One row per series: the MP2RAGE protocols of both sessions, the two repeats of C900, and the Sa2RAGE B1+ map.
        % sidecar of a file of subject 1, and the sidecar of inversion k (1 or 2) of an MP2RAGE series
        sidecarOf      = @(session, datatype, name) jsondecode(fileread(fullfile(config.data, 'sub-01', session, ...
            datatype, name)));
        mp2rageSidecar = @(session, acquisition, k) sidecarOf(session, 'anat', ...
            sprintf('sub-01_%s_acq-%s_inv-%d_MP2RAGE.json', session, acquisition, k));
        % the rows: session, acquisition ('' = the Sa2RAGE), row label
        series = {
            'ses-1', 'A900',       '\prot{A}{900}'
            'ses-1', 'B900',       '\prot{B}{900}'
            'ses-1', 'C900',       '\prot{C}{900}'
            'ses-1', 'D900',       '\prot{D}{900}'
            'ses-1', 'E900',       '\prot{E}{900}'
            'ses-1', 'C900Normal', '\prot{C}{900} Normal$^a$'
            'ses-2', 'C900',       '\prot{C}{900} repeat$^b$'
            'ses-2', 'A600',       '\prot{A}{600}'
            'ses-2', 'B600',       '\prot{B}{600}'
            'ses-2', 'C600',       '\prot{C}{600}'
            'ses-1', '',           'Sa2RAGE$^c$'};
        rows = {};
        for i = 1:size(series, 1)
            % sidecars of the first and second image; the sum of squared flip angles and the sweep SDs (only MP2RAGE)
            if isempty(series{i, 2})
                sidecar1       = sidecarOf('ses-1', 'fmap', 'sub-01_ses-1_flip-1_inv-1_TB1SRGE.json');
                sidecar2       = sidecarOf('ses-1', 'fmap', 'sub-01_ses-1_flip-2_inv-2_TB1SRGE.json');
                flipSumSquared = '---';
                sweepSd        = '---';
            else
                sidecar1       = mp2rageSidecar(series{i, 1}, series{i, 2}, 1);
                sidecar2       = mp2rageSidecar(series{i, 1}, series{i, 2}, 2);
                flipSumSquared = sprintf('%g', sidecar1.FlipAngle^2 + sidecar2.FlipAngle^2);
                session        = strrep(series{i, 1}, '-', '');
                source         = sensitivity;
                % repeat series: separate sweep (er1.eta_checks.eta_sweep Repeats)
                if any(i == [6 7])
                    source = sensitivity.repeats;
                end
                % dR1/deta of GM and WM ('---' when the series has no sweep)
                if isfield(source, session) && isfield(source.(session), series{i, 2})
                    seriesSensitivity = source.(session).(series{i, 2});
                    sweepSd           = sprintf('%s/%s', er1.tex.num(seriesSensitivity.GM, 3), ...
                        er1.tex.num(seriesSensitivity.WM, 3));
                else
                    sweepSd = '---';
                end
            end
            % columns: label, voxel size [mm], TR, TI1/TI2 [ms], FA1/FA2 [deg], FA1^2 + FA2^2, shots, TE/echo spacing
            % [ms], bandwidth [Hz/pixel], scan time [min:s], dR1/deta
            voxel         = mean(sidecar1.FieldOfView_mm(:)' ./ sidecar1.AcquisitionMatrix(:)');
            rows{end + 1} = strjoin({series{i, 3}, sprintf('%.1f', voxel), ...
                sprintf('%g', sidecar1.RepetitionTimePreparation), ...
                sprintf('%g/%g', 1000 * sidecar1.InversionTime, 1000 * sidecar2.InversionTime), ...
                sprintf('%g/%g', sidecar1.FlipAngle, sidecar2.FlipAngle), ...
                flipSumSquared, sprintf('%d', sidecar1.NumberShots), ...
                sprintf('%.2f/%.2f', 1000 * sidecar1.RepetitionTimeExcitation, 1000 * sidecar1.EchoTime), ...
                sprintf('%.0f', 1 / (2 * sidecar1.AcquisitionMatrix(1) * sidecar1.DwellTime)), ...
                sprintf('%d:%02d', floor(sidecar1.TotalScanTime / 60), mod(sidecar1.TotalScanTime, 60)), ...
                sweepSd}, ' & '); %#ok<AGROW>
            % rules after the 0.9 mm session and after the 0.6 mm session
            if any(i == [7 10])
                rows{end + 1} = '\midrule'; %#ok<AGROW>
            end
        end
        er1.tex.write_table(fullfile(config.work, 'tables', 'tab_eta_protocols.tex'), rows, 'eta_keys');
        % acquisition keys of the Methods (matrix, field of view, acceleration)
        sidecar900     = mp2rageSidecar('ses-1', 'C900', 1);
        sidecar600     = mp2rageSidecar('ses-2', 'C600', 1);
        sidecarSa2rage = sidecarOf('ses-1', 'fmap', 'sub-01_ses-1_flip-1_inv-1_TB1SRGE.json');
        put_key('acq/matrix/900', sprintf('%d \\times %d \\times %d', sidecar900.AcquisitionMatrix));
        put_key('acq/matrix/600', sprintf('%d \\times %d \\times %d', sidecar600.AcquisitionMatrix));
        put_key('acq/matrix/sa2rage', sprintf('%d \\times %d \\times %d', sidecarSa2rage.AcquisitionMatrix));
        put_key('acq/fov/900', sprintf('%g \\times %.1f \\times %.1f', sidecar900.FieldOfView_mm));
        put_key('acq/fov/600', sprintf('%g \\times %.1f \\times %.1f', sidecar600.FieldOfView_mm));
        put_key('acq/grappa', sprintf('%d', sidecar900.ParallelReductionFactorInPlane));
        put_key('acq/pf', sprintf('%d/8', round(8 * sidecar900.PartialFourier)));
        % Theory: where in k-space the fast (MT) recovery ends, worst case over the eta protocols.
        % TI is to the k-space centre; linear partition order with partial Fourier, so the centre is excitation
        % NumberShots - nPartitions/2 (ses-1 C900/E900: centre partition 48 of 144, echo spacing 7.255 ms). The fast
        % recovery is over (apparent T1 within 5 %) at the upper minimum TI of van Gelderen et al. 2016.
        tFast         = 1e-3 * max(literature.vangelderen2016.minTI_ms);
        protocolNames = {
            'ses-1', 'A900'
            'ses-1', 'B900'
            'ses-1', 'C900'
            'ses-1', 'D900'
            'ses-1', 'E900'
            'ses-2', 'A600'
            'ses-2', 'B600'
            'ses-2', 'C600'};
        % the protocol with the fewest excitations between the end of the fast recovery and the k-space centre
        nLate     = inf;
        kFraction = inf;
        for i = 1:size(protocolNames, 1)
            sidecar1    = mp2rageSidecar(protocolNames{i, 1}, protocolNames{i, 2}, 1);
            nPartitions = sidecar1.AcquisitionMatrix(3);
            % check of the assumption above: the centre is excitation NumberShots - nPartitions/2
            assert(sidecar1.NumberShots - nPartitions / 2 ...
                == round(nPartitions * (sidecar1.PartialFourier - 0.5)), 'centre excitation');
            % excitations between end of fast recovery and centre
            nExcitations = (sidecar1.InversionTime - tFast) / sidecar1.RepetitionTimeExcitation;
            if nExcitations < nLate
                nLate     = nExcitations;
                kFraction = nExcitations / (nPartitions / 2);
                tiShort   = sidecar1.InversionTime;
            end
        end
        put_num('kspace/TI1', 1000 * tiShort, 0);
        put_key('kspace/nexcLate', sprintf('%d', floor(nLate)));               % conservative: at least this many
        put_key('kspace/kfrac', sprintf('%d', floor(100 * kFraction)));            % partitions beyond this % of k_max
        put_num('acq/channels', sidecar900.ReceiveCoilChannels, 0);
        put_num('acq/fatnav', sidecar900.Reconstruction.FatNavResolution_mm, 0);

        %% where the 0.6 mm protocols still disagree; MP2RAGE-derived B1+ (er1.b1_source.b1_source_numbers,
        %% fig_maps.b1_source_maps)
        if isfile(fullfile(resultsFolder, 'b1source_600.json'))
            % subjectValues(getter): getter applied to each subject's entry (sa2 = Sa2RAGE B1+, mp2 = MP2RAGE B1+)
            b1SourceSummary = readJson('b1source_600.json');
            subjectValues   = @(getter) cellfun(@(subject) getter(b1SourceSummary.(subject)), subjects);
            % keys: top-SD voxel share and B600 - A600 offset (BA) with each B1+ map, SDs in the top voxels, their B1+,
            % and the B1+ sensitivity of each 0.6 mm protocol
            put_num('b1src/top', b1SourceSummary.topPct, 0);
            put_range('b1src/shareB/sa2', 100 * subjectValues(@(entry) entry.sa2.share(2)), 0);
            put_range('b1src/BA/sa2', subjectValues(@(entry) entry.sa2.BA), 3);
            put_range('b1src/BA/mp2', subjectValues(@(entry) entry.mp2.BA), 3);
            put_range('b1src/sdTop/sa2', subjectValues(@(entry) entry.sa2.sdTop), 3);
            put_range('b1src/sdTop/mp2', subjectValues(@(entry) entry.mp2.sdTop), 3);
            put_num('b1src/sdAll/sub03/sa2', b1SourceSummary.sub_03.sa2.sdAll, 4);
            put_num('b1src/sdAll/sub03/mp2', b1SourceSummary.sub_03.mp2.sdAll, 4);
            put_range('b1src/b1Top', subjectValues(@(entry) entry.b1Top), 2);
            put_range('b1src/b1All', subjectValues(@(entry) entry.b1All), 2);
            put_signed('b1src/sens/A600', b1SourceSummary.sens.A600, 2);
            put_signed('b1src/sens/B600', b1SourceSummary.sens.B600, 2);
            put_signed('b1src/sens/C600', b1SourceSummary.sens.C600, 2);
            % claims the text makes about these numbers
            claim(all(subjectValues(@(entry) entry.sa2.share(2)) ...
                > subjectValues(@(entry) max(entry.sa2.share([1 3])))), ...
                ['b1src: B600 carries the largest share of the variance in the top-SD voxels, all subjects ' ...
                '(Sa2RAGE B1+)']);
            claim(all(subjectValues(@(entry) entry.mp2.BA) < subjectValues(@(entry) entry.sa2.BA)) ...
                && all(subjectValues(@(entry) entry.mp2.BA) > 0), ...
                'b1src: B600 - A600 smaller with MP2RAGE B1+, all subjects');
            claim(all(subjectValues(@(entry) entry.sa2.CA) < 0) && all(subjectValues(@(entry) entry.mp2.CA) < 0), ...
                'b1src: C600 below A600 with either map, all subjects');
            claim(sign(b1SourceSummary.sens.C600) == sign(b1SourceSummary.sens.B600) ...
                && abs(b1SourceSummary.sens.C600) < abs(b1SourceSummary.sens.B600) / 3, ...
                'b1src: C600 B1+ sensitivity has the sign of B600 and is much smaller');
            % local B1+ dips (drops > dipPct % within dipRadius): fraction of top-SD and other voxels that have one
            put_num('b1src/dip/radius', b1SourceSummary.dipRadius, 0);
            put_num('b1src/dip/pct', b1SourceSummary.dipPct, 0);
            for dipMap = {'sa2s6', 'mp2'}
                put_range(['b1src/dip/' dipMap{1} '/fracTop'], ...
                    100 * subjectValues(@(entry) entry.dip.(dipMap{1}).fracTop), 0);
                put_range(['b1src/dip/' dipMap{1} '/fracRest'], ...
                    100 * subjectValues(@(entry) entry.dip.(dipMap{1}).fracRest), 0);
            end
            % how much more often the top-SD voxels have a dip than the rest
            excessSa2rage = subjectValues(@(entry) entry.dip.sa2s6.fracTop / entry.dip.sa2s6.fracRest);
            excessMp2rage = subjectValues(@(entry) entry.dip.mp2.fracTop / entry.dip.mp2.fracRest);
            claim(all(excessSa2rage > 2), ...
                ['b1src: smoothed Sa2RAGE drops > DipPct within DipRadius at least twice as frequent ', ...
                 'in top-SD voxels, all subjects']);
            claim(all(excessSa2rage > excessMp2rage), ...
                'b1src: that excess is larger for Sa2RAGE (smoothed) than for the MP2RAGE-derived map, all subjects');
            sdChange = subjectValues(@(entry) entry.mp2.sdAll - entry.sa2.sdAll);
            claim(isequal(sdChange > 0, [false false true]), 'b1src: median SD rose with MP2RAGE B1+ in sub-03 only');
        end

        %% WM spread of the five 0.9 mm protocols, full model, in % of the mean (max - min; compared with Olsson et al.)
        wmMediansME = @(subject) cellfun(@(protocolName) medians(subject, 'ses1', protocolName, 'ME', 'WM'), ...
            protocols900);
        wmSpread    = cellfun(@(subject) 100 * range(wmMediansME(subject)) / mean(wmMediansME(subject)), subjects);
        put_range('wmspread/900', wmSpread, 1);

        %% cortex: change of the median cortical R1 by the B1+ correction with eta(R1) (ME - M0E), all subjects
        %% (fig_maps.cortex)
        % cortexMedians{iSubject}.<model>.<protocol>: median cortical R1 (fig_maps.cortex)
        cortexMedians = cell(1, 3);
        for i = 1:3
            cortexJson       = jsondecode(fileread(fullfile(resultsFolder, ...
                sprintf('cortex_%s.json', strrep(subjects{i}, '_', '-')))));
            cortexMedians{i} = cortexJson.median;
        end
        % dB1(protocol): |ME - M0E| per subject, the change by the B1+ correction
        dB1 = @(protocolName) cellfun(@(match) abs(match.ME.(protocolName) - match.M0E.(protocolName)), cortexMedians);
        put_num('cortex/dB1/robust/max', max([dB1('A900') dB1('B900') dB1('C900') dB1('C600')]), 3);
        put_range('cortex/dB1/DE900', [dB1('D900') dB1('E900')], 3);
        put_range('cortex/dB1/A600', dB1('A600'), 3);
        put_range('cortex/dB1/B600', dB1('B600'), 3);
        claim(max([dB1('A900') dB1('B900') dB1('C900') dB1('C600')]) < ...
            min([dB1('D900') dB1('E900') dB1('A600') dB1('B600')]), ...
            'cortex: B1+ correction changes A900, B900, C900, C600 less than D900, E900, A600, B600, all subjects');

        %% cortex and volume: median vertex-/voxel-wise SD over the protocols per model, all subjects (fig_maps.cortex,
        %% fig_maps.volume)
        cortexSd = @(model) cellfun(@(match) match.(model).SDall, cortexMedians);
        put_range('cortex/sd/M0', cortexSd('M0'), 3);
        put_range('cortex/sd/MB', cortexSd('MB'), 3);
        put_range('cortex/sd/MBcM0E', [cortexSd('MBc') cortexSd('M0E')], 3);
        put_range('cortex/sd/ME', cortexSd('ME'), 3);
        volumeSd = cell(1, 3);
        for i = 1:3
            volumeJson  = jsondecode(fileread(fullfile(resultsFolder, ...
                sprintf('volume900_%s.json', strrep(subjects{i}, '_', '-')))));
            volumeSd{i} = volumeJson.medianSD;
        end
        put_range('volume/sd/M0', cellfun(@(v) v.M0, volumeSd), 3);
        put_range('volume/sd/ME', cellfun(@(v) v.ME, volumeSd), 3);

        %% WM T1 of the full model, 0.9 mm protocols, all subjects (ms, rounded to 10 ms)
        T1Wm = 1000 ./ cell2mat(cellfun(wmMediansME, subjects, 'UniformOutput', false));
        put_num('wmT1/ME/min', round(min(T1Wm), -1), 0);
        put_num('wmT1/ME/max', round(max(T1Wm), -1), 0);

        %% CAT12 cortical thickness: |mean thickness at eta 0.80 - at 0.96| of C900, per subject
        %% (er1.cortex_maps.eta_thickness)
        thickness  = jsondecode(fileread(fullfile(resultsFolder, 'eta_thickness.json')));
        dThickness = zeros(1, 3);
        for i = 1:3
            % one row per CAT12 run: eta of the run and the mean thickness; jsondecode gives a struct array or a cell
            rows = thickness.(subjects{i});
            if ~iscell(rows)
                rows = num2cell(rows);
            end
            etaValue = NaN(1, numel(rows));
            thick    = NaN(1, numel(rows));
            for j = 1:numel(rows)
                if ~isempty(rows{j}.eta)  % the eta(R1) run has eta = null
                    etaValue(j) = rows{j}.eta;
                end
                thick(j) = rows{j}.thicknessMean;
            end
            dThickness(i) = abs(thick(abs(etaValue - 0.80) < 1e-6) - thick(abs(etaValue - 0.96) < 1e-6));
        end
        put_range('thickness/d096_080', dThickness, 3);

        %% Sa2RAGE look-up with T1 = 1 s: largest relative B1+ error in CSF (T1 4.3 s) over B1+ 0.7-1.3
        put_num('sa2rage/t1bias/CSF/max', sa2rage_t1_bias(config, 4.3), 1);

        %% write
        er1.tex.write_keys(fullfile(config.work, 'tex', 'keys_eta.tex'), K, 'eta_keys');
        writelines(claims, fullfile(resultsFolder, 'eta_keys_claims.txt'));
        fprintf('eta_keys: %d keys, %d claims (%d not supported)\n', size(K, 1), numel(claims), ...
            sum(startsWith(claims, "false")));
        keys = K;
        end

    end
end

% =====================================================================================================================

function output = tissue_medians(imageData, mask, tissues)
% Median of an image in each tissue mask.
output = struct();
for tissue = tissues
    output.(tissue{1}) = double(median(imageData(mask.(tissue{1}))));
end
end

function eta = default_eta(config)
% The constant eta of the analysis (0.96).
eta = er1.config.analysis(config).eta;
end

function csvTable = read_csv(file)
% Region table with text columns as strings.
csvTable          = readtable(file, 'TextType', 'string', 'Delimiter', ',');
csvTable.model    = string(csvTable.model);
csvTable.protocol = string(csvTable.protocol);
end

function medianValue = first_median(medianTable, model, protocolName)
% First median of a model and protocol, NaN if there is none.
iRow = find(medianTable.model == model & medianTable.protocol == protocolName, 1);
if isempty(iRow)
    medianValue = NaN;
else
    medianValue = medianTable.median(iRow);
end
end

function names = label_names(config)
% Neuromorphometrics label names from SPM, plus the two whole-tissue pseudo-labels of er1.eta_spatial.eta_regions.
% containers.Map: label index -> name
xml    = fileread(fullfile(config.spm, 'tpm', 'labels_Neuromorphometrics.xml'));
tokens = regexp(xml, '<index>(\d+)</index>\s*<name>([^<]*)</name>', 'tokens');
names  = containers.Map('KeyType', 'double', 'ValueType', 'char');
for k = 1:numel(tokens)
    names(str2double(tokens{k}{1})) = strtrim(tokens{k}{2});
end
names(1001) = 'GM (all)';
names(1002) = 'WM (all)';
end

function categoryName = category(name)
% Category of a region (the groups of the text) from its Neuromorphometrics name.
lowerName = lower(name);
% name fragment -> category, tested in this order (deep GM nuclei and WM); then cerebellum, brainstem, other,
% other deep GM, the pseudo-labels; else cerebral cortex
rules     = {'pallidum', 'pallidum'; 'putamen', 'putamen'; 'caudate', 'caudate'; 'thalamus', 'thalamus'; ...
    'ventral dc', 'ventral DC'; 'cerebral white matter', 'cerebral WM'; 'cerebellum white', 'cerebellar WM'};
for k = 1:size(rules, 1)
    if contains(lowerName, rules{k, 1})
        categoryName = rules{k, 2};
        return
    end
end
if contains(lowerName, 'cerebellum exterior') || contains(lowerName, 'vermal')
    categoryName = 'cerebellar cortex';
elseif contains(lowerName, 'brain stem')
    categoryName = 'brainstem';
elseif any(cellfun(@(k) contains(lowerName, k), {'ventricle', 'vent', 'csf', 'vessel', 'chiasm'}))
    categoryName = 'other';
elseif any(cellfun(@(k) contains(lowerName, k), {'hippocampus', 'amygdala', 'accumbens', 'basal forebrain'}))
    categoryName = 'other deep GM';
elseif any(strcmp(lowerName, {'gm (all)', 'wm (all)'}))
    categoryName = 'tissue';
else
    categoryName = 'cerebral cortex';
end
end

function output = summary_text(rows, intercept, slope)
% Text summary per session: lines through the regions, medians per category and the deep GM regions.
output = strings(0, 1);
cats   = {'tissue', 'cerebral cortex', 'cerebral WM', 'cerebellar cortex', 'cerebellar WM', 'thalamus', 'caudate', ...
    'putamen', 'pallidum', 'ventral DC', 'brainstem', 'other deep GM'};
for session = {'ses-1', 'ses-2'}
    sessionRows = rows(strcmp({rows.ses}, session{1}));
    if isempty(sessionRows)
        continue
    end
    output(end + 1) = sprintf('%s: %d region fits (%d subjects)', session{1}, numel(sessionRows), ...
        numel(unique({sessionRows.sub}))); %#ok<AGROW>
    % line through the regions (without the pseudo-labels and 'other'), and without the iron-rich regions
    fit = sessionRows(~ismember({sessionRows.cat}, {'tissue', 'other'}));
    if numel(fit) > 3
        lineCoefficients = polyfit([fit.R1_ME], [fit.eta_reg], 1);
        correlation      = corrcoef([fit.R1_ME], [fit.eta_reg]);
        output(end + 1) = sprintf(['  line through all region fits (excl. tissue/other): ' ...
            'eta = %.3f %+.3f R1, r = %.2f, RMS resid to pooled line %.4f'], lineCoefficients(2), ...
            lineCoefficients(1), correlation(1, 2), ...
            sqrt(mean([fit.resid] .^ 2))); %#ok<AGROW>
        nonFe       = fit(~ismember({fit.cat}, {'pallidum', 'putamen', 'ventral DC', 'caudate'}));
        lineNonIron = polyfit([nonFe.R1_ME], [nonFe.eta_reg], 1);
        output(end + 1) = sprintf('  line excluding basal ganglia/ventral DC: eta = %.3f %+.3f R1', lineNonIron(2), ...
            lineNonIron(1)); %#ok<AGROW>
    end
    for categoryName = cats
        categoryRows = sessionRows(strcmp({sessionRows.cat}, categoryName{1}));
        if isempty(categoryRows)
            continue
        end
        % medians over the regions of the category (SDs in 1e-3 s^-1)
        output(end + 1) = sprintf(['  %-18s n=%3d  R1 %.3f  eta_reg %.3f  resid median %+.4f [%+.3f %+.3f]  ' ...
            'SD_M0 %5.1f  SD_MB %5.1f  SD_ME %5.1f  SDmin %5.1f  B1 %.2f  etaME %.3f'], ...
            categoryName{1}, numel(categoryRows), median([categoryRows.R1_ME]), median([categoryRows.eta_reg]), ...
            median([categoryRows.resid]), min([categoryRows.resid]), max([categoryRows.resid]), ...
            median([categoryRows.sd_M0]) * 1e3, median([categoryRows.sd_MB]) * 1e3, ...
            median([categoryRows.sd_ME]) * 1e3, median([categoryRows.sd_min]) * 1e3, ...
            median([categoryRows.b1]), median([categoryRows.etaME])); %#ok<AGROW>
    end
    % one line per region of the deep GM and the tissue pseudo-labels
    for row = sessionRows
        if ismember(row.cat, {'pallidum', 'putamen', 'tissue', 'ventral DC', 'caudate', 'thalamus'})
            output(end + 1) = sprintf(['    %s %-28s R1 %.3f eta_reg %.3f [%.3f %.3f] R1_ME %.3f line %.3f ' ...
                'resid %+.3f SD_ME %.1f SDmin %.1f'], row.sub, row.name, row.R1, row.eta_reg, row.eta_lo, ...
                row.eta_hi, row.R1_ME, intercept + slope * row.R1_ME, row.resid, row.sd_ME * 1e3, ...
                row.sd_min * 1e3); %#ok<AGROW>
        end
    end
end
end

function spreadValue = spread(values)
% Largest minus smallest value.
spreadValue = max(values) - min(values);
end

function [etaMinimum, sdMin] = parabola_min(etaValues, sd)
% eta of minimal SD from a parabola fitted to SD^2 over the grid minimum and two points on each side (as in
% fig_curves.sweep), and the SD there.
etaValues  = etaValues(:);
sd         = sd(:);
[~, iMin]  = min(sd);
j          = max(1, min(numel(etaValues) - 4, iMin - 2)) + (0:4);
parabola   = polyfit(etaValues(j), sd(j) .^ 2, 2);
etaMinimum = -parabola(2) / (2 * parabola(1));
sdMin      = sqrt(max(polyval(parabola, etaMinimum), 0));
end

function biasPercent = sa2rage_t1_bias(config, T1)
% Largest relative error [%] of the Sa2RAGE B1+ map for tissue of the given T1 when the look-up assumes T1 = 1 s,
% for true B1+ 0.7-1.3 (both sessions have the same Sa2RAGE protocol; session 1 is used).
protocol  = er1.config.sa2rage_protocol('ses-1');
[~, side] = er1.data.recon_files(config, 'sub-01', protocol);
sequence  = er1.model.sequence(side);
B1Grid    = (0.3:0.001:1.8)';
    function curveData = curve(T1Value)
        % Sa2RAGE: saturation instead of inversion, so eta = -Mz after the saturation pulse
        S         = atr.model.signal(sequence, ones(size(B1Grid)) / T1Value, 'B1', B1Grid, ...
            'Eta', -er1.model.sa2rage_saturation_mz(B1Grid));
        curveData = atr.model.contrasts(S(:, 1), S(:, 2));
    end
% B1+ that the look-up (T1 = 1 s, B1+ 0.6-1.4) assigns to the ATR of tissue with the given T1 at each true B1+
atrAtT1            = curve(1);
inWindow           = B1Grid > 0.6 & B1Grid < 1.4;
[atrSorted, order] = sort(atrAtT1(inWindow));
B1Window           = B1Grid(inWindow);
B1True             = (0.7:0.01:1.3)';
B1Mapped           = interp1(atrSorted, B1Window(order), interp1(B1Grid, curve(T1), B1True));
biasPercent        = max(abs(100 * (B1Mapped ./ B1True - 1)));
end
