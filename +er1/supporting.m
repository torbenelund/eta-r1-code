classdef supporting
%SUPPORTING The smaller analyses of the eta paper behind single statements of the text and the SI.
%   er1.supporting.run_all            all of them in turn
%   er1.supporting.d_eta_sensitivity  dR1/deta per protocol (Table 1, Figure 4)
%   er1.supporting.b1_bins_residual   residuals per B1+ bin (Figure S11)
%   er1.supporting.sa2rage_pair       Sa2RAGE repeat in the 0.6 mm session
%   er1.supporting.nlm_0p9_test       noise and noise-matched filtering at 0.9 mm
%   er1.supporting.readout_mt_test    readout MT against the local B1+ (Discussion)
%   er1.supporting.eta_csf_fraction   voxel-wise eta against the CSF fraction (Figure S2)
%   er1.supporting.no_b1_test         B600 offset without B1+ correction
%   help er1.supporting.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function run_all(config)
        %RUN_ALL All supporting analyses in turn, with their run times.
        %   er1.supporting.run_all(config)
        %
        %   Each analysis writes its results/<name>.json (and .txt), which er1.numbers.eta_keys and the figures read.
        %
        %   Inputs
        %     config   struct of paths (default: er1.config.setup())
        %
        %   See also er1.numbers.eta_keys.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        names = {'d_eta_sensitivity', 'b1_bins_residual', 'sa2rage_pair', 'nlm_0p9_test', 'readout_mt_test', ...
            'eta_csf_fraction', 'no_b1_test'};
        for iAnalysis = 1:numel(names)
            started = tic;
            feval(['er1.supporting.' names{iAnalysis}], config);
            fprintf('  %-18s %6.1f min\n', names{iAnalysis}, toc(started) / 60);
        end
        end

        function result = d_eta_sensitivity(config, options)
        %D_ETA_SENSITIVITY Sensitivity of the tissue R1 to the inversion efficiency, dR1/deta (Table 1).
        %   result = er1.supporting.d_eta_sensitivity(config)
        %   result = er1.supporting.d_eta_sensitivity(config, Name, Value)
        %
        %   Reads the constant-eta sweep of one subject (er1.eta_checks.eta_sweep: GM and WM medians of the ATR R1 with
        %   Sa2RAGE B1+ for each eta, per protocol) and returns per protocol the slope of a straight-line fit of the
        %   median against eta over the whole sweep, for GM and WM, and the ratio of the largest to the smallest GM
        %   slope of the 0.9 mm session. The repeat series (C900Normal, the ses-2 C900) are fitted alike into
        %   result.repeats.<ses>.
        %
        %   Inputs
        %     config      struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subject'   the subject of the sweep (default 'sub-02')
        %     'Output'    false writes no file (default true)
        %
        %   Outputs
        %     result      struct of the slopes per protocol and tissue
        %     file        results/eta_sensitivity.json
        %
        %   Reads: results/atr_eta_sweep_<ses>_<sub>[_repeats].csv.
        %
        %   See also er1.eta_checks.eta_sweep.

        arguments
            config (1, 1) struct          = er1.config.setup()
            options.Subject (1, :) char   = 'sub-02'
            options.Output (1, 1) logical = true
        end
        result = struct('subject', options.Subject);
        % slopes dR1/deta of the GM and WM medians per protocol (er1.eta_checks.eta_sweep, one subject)
        for session = {'ses-1', 'ses-2'}
            sweep       = readtable(er1.data.result_file(config, sprintf('atr_eta_sweep_%s_%s.csv', session{1}, ...
                options.Subject)), 'TextType', 'string', 'Delimiter', ',', 'VariableNamingRule', 'preserve');
            sweep       = sweep(:, {'protocol', 'eta', 'gm_median', 'wm_median'});
            protocols   = er1.config.protocols(config, 'Session', session{1});
            sensitivity = struct();
            for protocol = protocols'
                rows = sweep(sweep.protocol == string(protocol.name), :);
                if isempty(rows)
                    continue
                end
                % straight line median = slope * eta + intercept; polyfit returns [slope intercept]
                lineGm = polyfit(rows.eta, rows.gm_median, 1);
                lineWm = polyfit(rows.eta, rows.wm_median, 1);
                sensitivity.(protocol.name) = struct('GM', lineGm(1), 'WM', lineWm(1), ...
                    'eta', [min(rows.eta) max(rows.eta)]);
            end
            result.(strrep(session{1}, '-', '')) = sensitivity;
        end
        % the same for the repeat series, when swept
        for session = {'ses-1', 'ses-2'}
            fileName = fullfile(config.work, 'results', sprintf('atr_eta_sweep_%s_%s_repeats.csv', session{1}, ...
                options.Subject));
            if ~isfile(fileName)
                continue
            end
            sweep = readtable(fileName, 'TextType', 'string', 'Delimiter', ',', 'VariableNamingRule', 'preserve');
            for name = unique(sweep.protocol)'
                rows         = sweep(sweep.protocol == name, :);
                lineGmRepeat = polyfit(rows.eta, rows.gm_median, 1);
                lineWmRepeat = polyfit(rows.eta, rows.wm_median, 1);
                result.repeats.(strrep(session{1}, '-', '')).(char(name)) = struct('GM', lineGmRepeat(1), ...
                    'WM', lineWmRepeat(1), 'eta', [min(rows.eta) max(rows.eta)]);
            end
        end
        % largest over smallest GM slope of the 0.9 mm protocols
        sensitivityGm       = structfun(@(entry) entry.GM, result.ses1);
        result.ratioGM_ses1 = max(sensitivityGm) / min(sensitivityGm);
        if options.Output
            writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', ...
                'eta_sensitivity.json'));
        end
        end

        function result = b1_bins_residual(config, options)
        %B1_BINS_RESIDUAL Protocol residuals as a function of the local B1+ (Figure S11).
        %   result = er1.supporting.b1_bins_residual(config)
        %   result = er1.supporting.b1_bins_residual(config, 'Output', false)
        %
        %   Bins, per series (native grid, own R1 segmentation), the GM (c1 > 0.9) and WM (c2 > 0.9) voxels by the
        %   Sa2RAGE B1+ resampled to that series (bins 0.70:0.05:1.20) and computes the median R1 of models M0, MB and
        %   ME per bin (bins with at least nMin voxels). The residual of a protocol in a bin is its median minus the
        %   mean of the session's protocols in that bin (only bins valid in every protocol): flat in B1+ means a
        %   constant offset, a slope a flip-angle error.
        %
        %   Inputs
        %     config      struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Output'    false writes no file (default true)
        %
        %   Outputs
        %     result      struct of medians, voxel counts and residuals
        %     file        results/eta_b1bins_residual.json
        %
        %   Reads: derivatives ATR1D, ATR1DB1c, ATR1DEtaR1, B1inMP2RAGE, R1seg c1, c2.
        %
        %   See also fig_curves.b1_residual.

        arguments
            config (1, 1) struct          = er1.config.setup()
            options.Output (1, 1) logical = true
        end
        % B1+ bins (etaB1Bins), series per session (reference first) and models
        parameters    = er1.config.analysis(config);
        binParameters = parameters.etaB1Bins;
        edges         = er1.util.grid([binParameters.range(1), binParameters.width, binParameters.range(2)]);
        centres       = 0.5 * (edges(1:end - 1) + edges(2:end));
        nBins         = numel(centres);
        subjects      = {'sub-01', 'sub-02', 'sub-03'};
        % session and its series (the reference series first)
        sessions      = {
            'ses-1', {'B900', 'C900', 'A900', 'D900', 'E900'}
            'ses-2', {'C600', 'A600', 'B600', 'C900'}};
        models        = struct('name', {'M0', 'MB', 'ME'}, 'desc', {'ATR1D', 'ATR1DB1c', 'ATR1DEtaR1'});
        tissues       = {'GM', 'WM'};
        % medians.<subject>.<session>.<protocol>.<tissue>: voxel counts n and the median of each model per bin
        medians       = struct();
        % medians of R1 per B1+ bin, tissue and model in each series (own segmentation, bins with >= nMin voxels)
        for subject = subjects
            subjectField = matlab.lang.makeValidName(subject{1});
            for iSession = 1:size(sessions, 1)
                protocols = er1.config.protocols(config, 'Session', sessions{iSession, 1});
                for name = sessions{iSession, 2}
                    protocol      = protocols(strcmp({protocols.name}, name{1}));
                    gmProbability = er1.data.read(er1.data.tissue_file(config, subject{1}, protocol, 1));
                    wmProbability = er1.data.read(er1.data.tissue_file(config, subject{1}, protocol, 2));
                    B1            = er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                        'B1inMP2RAGE', 'Suffix', 'B1map'));
                    maps          = struct();
                    for model = models
                        maps.(model.name) = er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                            model.desc));
                    end
                    mask = {gmProbability > parameters.tissueThreshold, wmProbability > parameters.tissueThreshold};
                    for iTissue = 1:2
                        % bin index as numpy.digitize (in double): edges(k) <= B1 < edges(k + 1)
                        binOf  = sum(double(B1(mask{iTissue})) >= edges, 2);
                        counts = accumarray(binOf(binOf >= 1 & binOf <= nBins), 1, [nBins 1])';
                        entry  = struct('n', counts);
                        for model = models
                            modelValues = maps.(model.name)(mask{iTissue});
                            binMedians  = nan(1, nBins);
                            for k = find(counts >= binParameters.nMin)
                                binMedians(k) = double(median(modelValues(binOf == k)));
                            end
                            entry.(model.name) = binMedians;
                        end
                        sessionField = strrep(sessions{iSession, 1}, '-', '');
                        medians.(subjectField).(sessionField).(name{1}).(tissues{iTissue}) = entry;
                    end
                    fprintf('%s %s %s done\n', subject{1}, sessions{iSession, 1}, name{1});
                end
            end
        end
        % residual: median minus the mean over the series of the session, per bin with all series present
        residuals = struct();
        for subject = subjects
            subjectField = matlab.lang.makeValidName(subject{1});
            for iSession = 1:size(sessions, 1)
                sessionMedians = medians.(subjectField).(strrep(sessions{iSession, 1}, '-', ''));
                for tissue = tissues
                    for model = {models.name}
                        % binMedians(protocol, bin); only bins with a median in every protocol are kept
                        medianOf     = @(protocolName) sessionMedians.(protocolName).(tissue{1}).(model{1});
                        binMedians   = cell2mat(cellfun(medianOf, sessions{iSession, 2}', 'UniformOutput', false));
                        valid        = all(isfinite(binMedians), 1);
                        binResiduals = binMedians - mean(binMedians, 1, 'omitnan');
                        sessionField = strrep(sessions{iSession, 1}, '-', '');
                        for k = 1:numel(sessions{iSession, 2})
                            protocolName = sessions{iSession, 2}{k};
                            residuals.(subjectField).(sessionField).(protocolName).(tissue{1}).(model{1}) = ...
                                struct('B1', centres(valid), 'res', binResiduals(k, valid));
                        end
                    end
                end
            end
        end
        result = struct('edges', edges, 'medians', medians, 'residuals', residuals);
        if options.Output
            writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', ...
                'eta_b1bins_residual.json'));
        end
        end

        function result = sa2rage_pair(config, options)
        %SA2RAGE_PAIR Repeatability of the Sa2RAGE B1+ map within a session (two Sa2RAGE acquisitions).
        %   result = er1.supporting.sa2rage_pair(config)
        %   result = er1.supporting.sa2rage_pair(config, Name, Value)
        %
        %   Compares, for every subject with two Sa2RAGE maps in a session, the main map (acquired with the MP2RAGE
        %   protocols) with the earlier one (acq-pre, about 75 min before; made by er1.inputs.series_extras). The main
        %   |INV2| is rigidly coregistered to the earlier |INV2| (SPM, normalised mutual information, as the toolbox)
        %   and the main B1+ and head mask are sampled on the earlier grid. In the joint head mask with B1+ > 0.3 in
        %   both maps: median B1+ of each, the median and IQR of the voxel ratio main/earlier, the voxel correlation and
        %   the robust SD of the difference; the same without coregistration (voxel-wise on the common grid) for
        %   comparison.
        %
        %   Inputs
        %     config      struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Session'   the session (default 'ses-2')
        %     'Output'    false writes no files (default true)
        %
        %   Outputs
        %     result      struct per subject: coregistered and voxel-wise comparison
        %     files       results/sa2rage_pair_<ses>.{json,txt}
        %
        %   Reads: derivatives of both Sa2RAGE series (desc-UNI B1map, desc-head mask, desc-mag inv2).
        %
        %   See also er1.inputs.series_extras.

        arguments
            config (1, 1) struct          = er1.config.setup()
            options.Session (1, :) char   = 'ses-2'
            options.Output (1, 1) logical = true
        end
        addpath(config.spm);
        % the main and the earlier Sa2RAGE of the session; registration settings of the B1+ correction
        parameters  = er1.config.analysis(config).b1Correction;
        minB1       = 0.3;
        subjects    = {'sub-01', 'sub-02', 'sub-03'};
        main        = er1.config.sa2rage_protocol(options.Session);
        pre         = er1.config.sa2rage_protocol(options.Session, 'Earlier', true);
        file        = @(subject, protocol, desc, suffix) er1.data.derivative(config, subject, protocol, desc, ...
            'Suffix', suffix);
        result      = struct();
        summaryText = strings(0, 1);
        for subject = subjects
            if ~isfile(file(subject{1}, pre, 'UNI', 'B1map'))
                continue
            end
            % earlier map as the target: rigid registration of the main |INV2| to it (NMI), trilinear sampling
            preVolume  = spm_vol(file(subject{1}, pre, 'mag', 'inv2'));
            mainVolume = spm_vol(file(subject{1}, main, 'mag', 'inv2'));
            B1Pre      = spm_read_vols(spm_vol(file(subject{1}, pre, 'UNI', 'B1map')));
            headPre    = spm_read_vols(spm_vol(file(subject{1}, pre, 'head', 'mask'))) > 0.5;
            x          = spm_coreg(preVolume, mainVolume, struct('cost_fun', 'nmi', 'sep', parameters.coregSep, ...
                'tol', parameters.coregTol));
            % voxel of the earlier map -> world -> main world (rigid transform x) -> voxel of the main map
            toMain      = mainVolume.mat \ spm_matrix(x(:)') * preVolume.mat;
            [i, j, k]   = ndgrid(1:preVolume.dim(1), 1:preVolume.dim(2), 1:preVolume.dim(3));
            coordinates = toMain * [i(:) j(:) k(:) ones(numel(i), 1)]';
            clear i j k
            % trilinear sample of an image of the main series at every voxel of the earlier grid
            sample         = @(fileName) reshape(spm_sample_vol(spm_vol(fileName), ...
                coordinates(1, :), coordinates(2, :), coordinates(3, :), 1), preVolume.dim);
            B1Main         = sample(file(subject{1}, main, 'UNI', 'B1map'));
            headMain       = sample(file(subject{1}, main, 'head', 'mask')) > parameters.validThreshold;
            coregistration = compare(B1Pre, B1Main, headPre & headMain, minB1);
            coregistration.translation_mm = x(1:3);
            coregistration.rotation_deg   = x(4:6) * 180 / pi;
            % the same without registration: voxel by voxel in the common grid
            headRaw = spm_read_vols(spm_vol(file(subject{1}, main, 'head', 'mask'))) > 0.5;
            raw     = compare(B1Pre, spm_read_vols(spm_vol(file(subject{1}, main, 'UNI', 'B1map'))), ...
                headPre & headRaw, minB1);
            key          = matlab.lang.makeValidName(subject{1});
            result.(key) = struct('coregistered', coregistration, 'voxelwise', raw);
            summaryText(end + 1) = sprintf(['%s %s: main/earlier median %.4f, IQR [%.4f %.4f], corr %.4f, ' ...
                'robust SD of the difference %.4f; median B1+ earlier %.4f, main %.4f ' ...
                '(coregistration: %.2f %.2f %.2f mm, ' ...
                '%.2f %.2f %.2f deg; without: ratio %.4f)'], subject{1}, options.Session, ...
                coregistration.ratio, coregistration.ratioIQR, coregistration.corr, coregistration.robustSD, ...
                coregistration.medianPre, coregistration.medianMain, ...
                coregistration.translation_mm, coregistration.rotation_deg, raw.ratio); %#ok<AGROW>
            fprintf('%s\n', summaryText(end));
        end
        if options.Output
            writelines(jsonencode(result, 'PrettyPrint', true), ...
                fullfile(config.work, 'results', sprintf('sa2rage_pair_%s.json', options.Session)));
            writelines(summaryText, fullfile(config.work, 'results', sprintf('sa2rage_pair_%s.txt', options.Session)));
        end
        end

        function result = nlm_0p9_test(config, options)
        %NLM_0P9_TEST Noise of the 0.9 mm protocols and the effect of noise-matched NLM on the medians.
        %   result = er1.supporting.nlm_0p9_test(config)
        %   result = er1.supporting.nlm_0p9_test(config, Name, Value)
        %
        %   Measures, per subject, the WM noise of every 0.9 mm protocol of ses-1 on the uncorrected ATR map (B1+ = 1,
        %   eta 0.96): the robust SD in the WM core (c2 > coreThreshold) and the first-difference noise. The four
        %   noisier protocols are then filtered with the noise-matched NLM of the ATR paper (atr.nlm.denoise with the
        %   head mask and its noise map scaled by kappa) to the WM-core SD of the target protocol: kappa is interpolated
        %   in a kappa scan of the uncorrected map and applied to the maps of models M0, MB and ME. Reported per model:
        %   the WM (c2 > 0.9) and GM medians and the WM-core SD before and after, and the cross-protocol SD of the WM
        %   and GM medians before and after. For the Discussion and the Figure 1 caption.
        %
        %   Inputs
        %     config      struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Target'    the protocol whose noise the others are matched to (default 'D900')
        %     'Kappas'    the kappa scan (default 0:0.1:1.6)
        %     'Output'    false writes no files (default true)
        %
        %   Outputs
        %     result      struct per subject, protocol and model
        %     files       results/nlm_0p9_test.{json,txt}
        %
        %   Reads: derivatives ATR1D, ATR1DB1c, ATR1DEtaR1, head mask, R1seg c1-c3.
        %
        %   See also atr.nlm.denoise, atr.nlm.first_difference_noise.

        arguments
            config (1, 1) struct          = er1.config.setup()
            options.Target (1, :) char    = 'D900'
            options.Kappas (1, :) double  = 0:0.1:1.6
            options.Output (1, 1) logical = true
        end
        % NLM settings; target series and the five 0.9 mm protocols
        parameters  = er1.config.analysis(config);
        nlm         = parameters.nlm;
        subjects    = {'sub-01', 'sub-02', 'sub-03'};
        names       = {'A900', 'B900', 'C900', 'D900', 'E900'};
        models      = struct('name', {'M0', 'MB', 'ME'}, 'desc', {'ATR1D', 'ATR1DB1c', 'ATR1DEtaR1'});
        protocols   = er1.config.protocols(config, 'Session', 'ses-1');
        result      = struct('target', options.Target, 'kappas', options.Kappas);
        summaryText = strings(0, 1);
        for subject = subjects
            subjectField            = matlab.lang.makeValidName(subject{1});
            % noise of the target in the WM core (uncorrected map M0): robust SD and first-difference estimate
            protocolTarget          = protocols(strcmp({protocols.name}, options.Target));
            [R1Target, ~, wmTarget] = load_series(config, subject{1}, protocolTarget, models(1));
            sdTarget                = atr.nlm.robust_sd(double(R1Target(wmTarget > nlm.coreThreshold)));
            fdTarget                = atr.nlm.first_difference_noise(double(R1Target), wmTarget > nlm.coreThreshold);
            summaryText(end + 1) = sprintf('%s target %s: WM-core SD %.4f, first-difference noise %.4f', subject{1}, ...
                options.Target, sdTarget, fdTarget); %#ok<AGROW>
            % per protocol: the filter strength kappa that brings its WM-core SD to the target's
            for name = names
                protocol = protocols(strcmp({protocols.name}, name{1}));
                % first-difference noise of this protocol relative to the target
                [R1, gmProbability, wmProbability, head] = load_series(config, subject{1}, protocol, models(1));
                entry         = struct('fdWM', atr.nlm.first_difference_noise(double(R1), ...
                    wmProbability > nlm.coreThreshold));
                entry.fdRatio = entry.fdWM / fdTarget;
                if strcmp(name{1}, options.Target)
                    kappa = 0;
                else
                    % WM-core SD after filtering with each kappa of the scan, then the kappa that gives the target SD
                    % (linear interpolation; the largest kappa when the target is not reached)
                    sdScan = zeros(size(options.Kappas));
                    for k = 1:numel(options.Kappas)
                        R1Filtered = filter_series(R1, gmProbability, wmProbability, options.Kappas(k), head, nlm);
                        sdScan(k)  = atr.nlm.robust_sd(double(R1Filtered(wmProbability > nlm.coreThreshold)));
                    end
                    [sdUnique, iFirst] = unique(sdScan);
                    kappa              = interp1(sdUnique, options.Kappas(iFirst), sdTarget, 'linear', NaN);
                    if isnan(kappa)
                        kappa = options.Kappas(end);
                    end
                    entry.sdScan = sdScan;
                end
                entry.kappa = kappa;
                % medians and WM-core SD of every model before and after filtering with this kappa
                for model = models
                    R1Model    = single(er1.data.read(er1.data.derivative(config, subject{1}, protocol, model.desc)));
                    R1Filtered = filter_series(R1Model, gmProbability, wmProbability, kappa, head, nlm);
                    isWM       = wmProbability > parameters.tissueThreshold;
                    isGM       = gmProbability > parameters.tissueThreshold;
                    % [before after] for each quantity
                    entry.(model.name) = struct( ...
                        'WM', [median(R1Model(isWM)) median(R1Filtered(isWM))], ...
                        'GM', [median(R1Model(isGM)) median(R1Filtered(isGM))], ...
                        'sdWMcore', [atr.nlm.robust_sd(double(R1Model(wmProbability > nlm.coreThreshold))), ...
                        atr.nlm.robust_sd(double(R1Filtered(wmProbability > nlm.coreThreshold)))]);
                    summaryText(end + 1) = sprintf(['%s %s %s: kappa %.3f, WM median %.4f -> %.4f, ' ...
                        'GM median %.4f -> %.4f, WM-core SD %.4f -> %.4f'], subject{1}, name{1}, model.name, kappa, ...
                        entry.(model.name).WM, entry.(model.name).GM, entry.(model.name).sdWMcore); %#ok<AGROW>
                end
                result.(subjectField).(name{1}) = entry;
                fprintf('%s\n', summaryText(end));
            end
            % cross-protocol SD of the medians, before and after filtering
            for model = {models.name}
                for tissue = {'WM', 'GM'}
                    % protocolValues(protocol, [before after])
                    protocolValues = cell2mat(cellfun(@(n) result.(subjectField).(n).(model{1}).(tissue{1}), names', ...
                        'UniformOutput', false));
                    result.(subjectField).crossSD.(model{1}).(tissue{1}) = std(protocolValues, 0, 1);
                    summaryText(end + 1) = sprintf('%s cross-protocol SD %s %s: %.4f -> %.4f', subject{1}, model{1}, ...
                        tissue{1}, std(protocolValues, 0, 1)); %#ok<AGROW>
                end
            end
            ratios               = cellfun(@(n) sprintf('%s %.2f', n, result.(subjectField).(n).fdRatio), names, ...
                'UniformOutput', false);
            summaryText(end + 1) = sprintf('%s first-difference WM noise relative to %s: %s', subject{1}, ...
                options.Target, strjoin(ratios, ', ')); %#ok<AGROW>
        end
        result.text = summaryText;
        if options.Output
            writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', 'nlm_0p9_test.json'));
            writelines(summaryText, fullfile(config.work, 'results', 'nlm_0p9_test.txt'));
        end
        end

        function result = readout_mt_test(config, options)
        %READOUT_MT_TEST Readout MT test via the local B1+ (Discussion).
        %   result = er1.supporting.readout_mt_test(config)
        %   result = er1.supporting.readout_mt_test(config, Name, Value)
        %
        %   Tests whether the R1 difference between protocols of high and low readout RF energy grows with B1+. The
        %   inversion efficiency is flat in B1+, whereas magnetisation transfer from the readout pulses scales with RF_p
        %   B1+^2 (RF_p = FA1^2 + FA2^2, the same pulse in all protocols), so readout MT predicts that the slope of
        %   Delta_p against B1+^2 is proportional to RF_p - mean(RF). For every subject and tissue (GM c1 > 0.9, WM
        %   c2 > 0.9) of the five 0.9 mm protocols of ses-1: median R1 per B1+ bin (0.74:0.04:1.22, each series in its
        %   own grid; bins with at least nMin voxels in every protocol), Delta_p = median - mean over protocols, the
        %   slope of Delta_p against B1+^2 per protocol, and the correlation and regression of these slopes on RF_p -
        %   mean(RF).
        %
        %   Inputs
        %     config      struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Model'     'MT' (default: Sa2RAGE B1+, one eta per tissue) or 'ME'
        %     'Output'    false writes no files (default true)
        %
        %   Outputs
        %     result      struct of the slopes, correlations and regressions
        %     files       results/readout_mt_test.{json,txt}
        %
        %   Reads: derivatives ATR1DEta (or the map of 'Model'), B1inMP2RAGE, R1seg c1, c2; config/protocols.json.
        %
        %   See also er1.supporting.b1_bins_residual.

        arguments
            config (1, 1) struct                                               = er1.config.setup()
            options.Model (1, :) char {mustBeMember(options.Model, {'MT', 'ME'})} = 'MT'
            options.Output (1, 1) logical                                      = true
        end
        % B1+ bins of the test (readoutMT) and the R1 map of the model tested
        parameters        = er1.config.analysis(config);
        readoutParameters = parameters.readoutMT;
        edges             = er1.util.grid([readoutParameters.range(1), readoutParameters.width, ...
            readoutParameters.range(2)]);
        centres           = 0.5 * (edges(1:end - 1) + edges(2:end));
        switch options.Model
            case 'MT'
                desc = 'ATR1DEta';
            case 'ME'
                desc = 'ATR1DEtaR1';
        end
        subjects  = {'sub-01', 'sub-02', 'sub-03'};
        names     = {'B900', 'C900', 'A900', 'D900', 'E900'};
        protocols = er1.config.protocols(config, 'Session', 'ses-1');
        % readout RF power of each protocol: sum of the squared flip angles, centred
        rfPower = zeros(1, numel(names));
        for k = 1:numel(names)
            rfPower(k) = sum(protocols(strcmp({protocols.name}, names{k})).FA_deg .^ 2);
        end
        rfPowerCentred = rfPower - mean(rfPower);
        result         = struct('model', options.Model, 'protocols', {names}, 'RF', rfPower, 'B1centres', centres);
        summaryText    = [sprintf("Readout-MT test (model %s): slope of Delta_p (R1 minus protocol mean, " + ...
            "per B1+ bin) vs B1+^2 [s^-1]", options.Model); ...
            sprintf("protocols %s, RF = FA1^2+FA2^2 = %s", strjoin(names, ' '), mat2str(rfPower)); ""];
        tissues = {'GM', 'WM'};
        for subject = subjects
            % medians(tissue, protocol, bin): median R1 per tissue and B1+ bin of each protocol
            medians = nan(2, numel(names), numel(centres));
            for k = 1:numel(names)
                protocol = protocols(strcmp({protocols.name}, names{k}));
                R1       = er1.data.read(er1.data.derivative(config, subject{1}, protocol, desc));
                B1       = double(er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                    'B1inMP2RAGE', 'Suffix', 'B1map')));
                for iTissue = 1:2
                    tissueMask = er1.data.read(er1.data.tissue_file(config, subject{1}, protocol, ...
                        iTissue)) > parameters.tissueThreshold;
                    for iBin = 1:numel(centres)
                        inBin = tissueMask & B1 >= edges(iBin) & B1 < edges(iBin + 1);
                        if nnz(inBin) >= readoutParameters.nMin
                            medians(iTissue, k, iBin) = median(R1(inBin));
                        end
                    end
                end
            end
            % per tissue: deviation from the protocol mean against B1+^2; its slope against the RF power
            for iTissue = 1:2
                % tissueMedians(protocol, bin); bins with a median in every protocol
                tissueMedians    = squeeze(medians(iTissue, :, :));
                isComplete       = all(isfinite(tissueMedians), 1);
                deviation        = tissueMedians(:, isComplete) - mean(tissueMedians(:, isComplete), 1);
                % slope of each protocol's deviation against B1+^2 (first polyfit coefficient)
                B1Squared        = centres(isComplete) .^ 2;
                slope            = arrayfun(@(k) polyfit(B1Squared, deviation(k, :), 1) * [1; 0], 1:numel(names));
                % readout MT predicts slopes proportional to the centred RF power
                lineCoefficients = polyfit(rfPowerCentred, slope, 1);
                correlation      = corrcoef(rfPowerCentred, slope);
                result.(matlab.lang.makeValidName(subject{1})).(tissues{iTissue}) = struct( ...
                    'B1', centres(isComplete), 'delta', deviation, 'slope', slope, 'corr', correlation(1, 2), ...
                    'slopePer80RF', lineCoefficients(1) * 80);
                slopes               = strjoin(arrayfun(@(k) sprintf('%s %+.4f', names{k}, slope(k)), ...
                    1:numel(names), 'UniformOutput', false), ' ');
                summaryText(end + 1) = sprintf(['%s %s: B1+ bins %.2f-%.2f | slopes %s | corr(slope, RF) %+.2f; ' ...
                    'slope per 80 RF units %+.4f'], subject{1}, tissues{iTissue}, ...
                    min(centres(isComplete)), max(centres(isComplete)), slopes, ...
                    correlation(1, 2), lineCoefficients(1) * 80); %#ok<AGROW>
            end
        end
        result.text = summaryText;
        fprintf('%s\n', summaryText);
        if options.Output
            writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', ...
                'readout_mt_test.json'));
            writelines(summaryText, fullfile(config.work, 'results', 'readout_mt_test.txt'));
        end
        end

        function result = eta_csf_fraction(config)
        %ETA_CSF_FRACTION Raw voxel-wise eta against the local CSF fraction and the position in the brain.
        %   result = er1.supporting.eta_csf_fraction(config)
        %
        %   Bins the raw voxel-wise eta of er1.eta_spatial.eta_map (ses-1, five 0.9 mm protocols, grid and R1
        %   segmentation of the reference series C900) in GM (c1 > 0.9) and WM (c2 > 0.9) by the local CSF fraction
        %   (mean c3 in a 5 x 5 x 5-voxel box, 4.5 mm: < 2 %, 2-10 %, 10-25 %, > 25 %) and by the position in the
        %   brain's bounding box (x left-right = slab axis, y anterior-posterior): interior |x| < 0.5 & |y| < 0.6,
        %   lateral edge |x| > 0.7 & |y| < 0.6, A-P edge |y| > 0.7 & |x| < 0.5. Median per cell with at least 200
        %   voxels. Partial volume predicts an eta that rises with the CSF fraction alike at both edges.
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs
        %     result    struct per subject, tissue, region and CSF bin
        %     files     results/eta_csf_fraction_ses-1.{json,txt}
        %
        %   Reads: derivatives desc-etamapRaw (er1.eta_spatial.eta_map), R1seg c1-c3 of C900.
        %
        %   See also er1.eta_spatial.eta_map, fig_maps.eta_map.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        subjects  = {'sub-01', 'sub-02', 'sub-03'};
        protocols = er1.config.protocols(config, 'Session', 'ses-1');
        protocol  = protocols(strcmp({protocols.name}, 'C900'));
        % bins of local CSF fraction and three regions of the axial plane
        binEdges    = [0 0.02 0.1 0.25 1.01];
        binNames    = {'lt2', '2to10', '10to25', 'gt25'};
        regionNames = {'interior', 'lateral', 'AP'};
        summaryText = "Raw voxel-wise eta (ses-1, A900-E900, grid of C900): median [n] by local CSF fraction " + ...
            "(4.5 mm box) and region";
        result = struct();
        for subject = subjects
            % raw voxel-wise eta (er1.eta_spatial.eta_map) and the tissue maps of C900
            eta = double(er1.data.read(er1.data.output_file(config, subject{1}, protocol, 'etamapRaw', ...
                'Suffix', 'etamap')));
            tissueProbability = arrayfun(@(k) double(er1.data.read(er1.data.tissue_file(config, subject{1}, ...
                protocol, k))), 1:3, 'UniformOutput', false);
            % local CSF fraction: mean of c3 in a 5-voxel (4.5 mm) box
            csfLocal = convn(tissueProbability{3}, ones(5, 5, 5) / 125, 'same');
            brain    = (tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) > 0.5;
            % regions from the brain extent: interior, lateral and anterior/posterior; X and Y run from -1 to 1 over
            % the extent of the brain along the first (left-right) and second (anterior-posterior) axis
            xRange       = find(any(any(brain, 3), 2));
            yRange       = find(any(any(brain, 3), 1));
            X            = ((1:size(eta, 1))' - (xRange(1) + xRange(end)) / 2) / ((xRange(end) - xRange(1)) / 2);
            Y            = ((1:size(eta, 2)) - (yRange(1) + yRange(end)) / 2) / ((yRange(end) - yRange(1)) / 2);
            X            = repmat(X, 1, size(eta, 2), size(eta, 3));
            Y            = repmat(Y, size(eta, 1), 1, size(eta, 3));
            region       = {abs(X) < 0.5 & abs(Y) < 0.6, abs(X) > 0.7 & abs(Y) < 0.6, abs(Y) > 0.7 & abs(X) < 0.5};
            subjectField = matlab.lang.makeValidName(subject{1});
            summaryText(end + 1) = string(subject{1}); %#ok<AGROW>
            % median eta per tissue, region and CSF bin (at least 200 voxels)
            for tissue = {'GM', 1; 'WM', 2}'
                tissueMask = tissueProbability{tissue{2}} > 0.9 & eta > 0;
                summaryText(end + 1) = sprintf('  %s: %s', tissue{1}, strjoin(binNames, ' | ')); %#ok<AGROW>
                for iRegion = 1:3
                    row = strings(1, 4);
                    for k = 1:4
                        inBin     = tissueMask & region{iRegion} & csfLocal >= binEdges(k) ...
                            & csfLocal < binEdges(k + 1);
                        nVoxels   = nnz(inBin);
                        medianEta = NaN;
                        if nVoxels >= 200
                            medianEta = median(eta(inBin));
                        end
                        binField = ['csf_' binNames{k}];
                        result.(subjectField).(tissue{1}).(regionNames{iRegion}).(binField) = ...
                            struct('median', medianEta, 'n', nVoxels);
                        row(k) = sprintf('%.3f [%6d]', medianEta, nVoxels);
                    end
                    summaryText(end + 1) = sprintf('    %-9s %s', regionNames{iRegion}, ...
                        strjoin(row, ' | ')); %#ok<AGROW>
                end
            end
        end
        writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', ...
            'eta_csf_fraction_ses-1.json'));
        writelines(summaryText, fullfile(config.work, 'results', 'eta_csf_fraction_ses-1.txt'));
        fprintf('%s\n', summaryText);
        end

        function result = no_b1_test(config)
        %NO_B1_TEST Can eta(R1) be applied without a B1+ map (model M0E: B1+ = 1, linear eta(R1))?
        %   result = er1.supporting.no_b1_test(config)
        %
        %   Compares, for every subject and protocol of both sessions, the ATR R1 of four models: M0 (B1+ = 1, eta
        %   0.96), MB (B1+, eta 0.96), ME (B1+, eta(R1)) and M0E (B1+ = 1, eta(R1); desc-ATR1DEtaR1noB1 of the toolbox).
        %   Per series: GM (c1 > 0.9) and WM (c2 > 0.9) medians and the cross-protocol SD of each session (0.9 mm:
        %   A-E900; 0.6 mm: A-C600). Per series and Sa2RAGE B1+ bin (0.70-1.20, width 0.05, at least 2000 voxels): the
        %   median of M0E - ME (the error left by ignoring B1+ after the eta correction) and of M0 - MB (the same
        %   without it), in GM and WM. The spread of M0E - ME over the bins is the spatial error of a B1+-free eta(R1)
        %   correction.
        %
        %   Inputs
        %     config    struct of paths (default: er1.config.setup())
        %
        %   Outputs
        %     result    struct of medians, SDs and binned differences
        %     files     results/no_b1_test.{json,txt}
        %
        %   Reads: derivatives ATR1D, ATR1DB1c, ATR1DEtaR1, ATR1DEtaR1noB1, B1inMP2RAGE, R1seg c1, c2.
        %
        %   See also er1.numbers.eta_numbers.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        subjects    = {'sub-01', 'sub-02', 'sub-03'};
        sessions    = {'ses1', {'A900', 'B900', 'C900', 'D900', 'E900'}; 'ses2', {'A600', 'B600', 'C600'}};
        % B1+ bins and the minimum voxel count per bin
        edges       = 0.70:0.05:1.20;
        nMin        = 2000;
        read        = @(fileName) double(er1.data.read(fileName));
        result      = struct('edges', edges);
        summaryText = "B1+-free eta(R1) (M0E) against B1+-corrected eta(R1) (ME); medians [s^-1]";
        for subject = subjects
            subjectField = matlab.lang.makeValidName(subject{1});
            for iSession = 1:2
                for name = sessions{iSession, 2}
                    protocol = er1.config.protocol(config, sprintf('ses-%d/%s', iSession, name{1}));
                    % the four models, B1+ and tissue maps of the series
                    R1Maps = struct('M0', read(er1.data.derivative(config, subject{1}, protocol, 'ATR1D')), ...
                        'MB', read(er1.data.derivative(config, subject{1}, protocol, 'ATR1DB1c')), ...
                        'ME', read(er1.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1')), ...
                        'M0E', read(er1.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1noB1')));
                    B1                = read(er1.data.derivative(config, subject{1}, protocol, 'B1inMP2RAGE', ...
                        'Suffix', 'B1map'));
                    tissueProbability = arrayfun(@(n) read(er1.data.tissue_file(config, subject{1}, protocol, n)), ...
                        1:2, 'UniformOutput', false);
                    entry             = struct();
                    % tissue medians and the per-bin medians of M0E - ME and M0 - MB
                    for tissue = {'GM', 1; 'WM', 2}'
                        tissueMask = tissueProbability{tissue{2}} > 0.9 & B1 > 0;
                        for model = fieldnames(R1Maps)'
                            entry.median.(model{1}).(tissue{1}) = median(R1Maps.(model{1})(tissueMask));
                        end
                        [differenceM0E, differenceM0, centre] = deal([]);
                        for k = 1:numel(edges) - 1
                            binMask = tissueMask & B1 >= edges(k) & B1 < edges(k + 1);
                            if nnz(binMask) >= nMin
                                differenceM0E(end + 1) = median(R1Maps.M0E(binMask) - R1Maps.ME(binMask)); %#ok<AGROW>
                                differenceM0(end + 1)  = median(R1Maps.M0(binMask) - R1Maps.MB(binMask)); %#ok<AGROW>
                                centre(end + 1)        = (edges(k) + edges(k + 1)) / 2; %#ok<AGROW>
                            end
                        end
                        entry.bins.(tissue{1}) = struct('B1', centre, 'M0E_ME', differenceM0E, 'M0_MB', differenceM0);
                    end
                    result.(subjectField).(sessions{iSession, 1}).(name{1}) = entry;
                    span                 = @(values) [min(values) max(values)];
                    summaryText(end + 1) = sprintf(['%s %s | GM M0E-ME %+.3f, WM %+.3f | over B1+ bins %.2f-%.2f: ' ...
                        'M0E-ME GM %+.3f..%+.3f WM %+.3f..%+.3f; M0-MB WM %+.3f..%+.3f'], subject{1}, name{1}, ...
                        entry.median.M0E.GM - entry.median.ME.GM, entry.median.M0E.WM - entry.median.ME.WM, ...
                        span(entry.bins.WM.B1), span(entry.bins.GM.M0E_ME), span(entry.bins.WM.M0E_ME), ...
                        span(entry.bins.WM.M0_MB)); %#ok<AGROW>
                end
            end
        end
        summaryText(end + 1) = "Cross-protocol SD of the medians [s^-1], subjects 1/2/3 " + ...
            "(0.9 mm: A-E900; 0.6 mm: A-C600)";
        % cross-protocol SD of the tissue medians per session, tissue and model
        for iSession = 1:2
            for tissue = {'GM', 'WM'}
                summaryLine = string(sprintf('%s %s:', sessions{iSession, 1}, tissue{1}));
                for model = {'M0', 'MB', 'ME', 'M0E'}
                    % median of this model and tissue in one subject and series; SD over the series per subject
                    medians    = @(subject, n) result.(matlab.lang.makeValidName(subject)).(sessions{iSession, 1}) ...
                        .(n).median.(model{1}).(tissue{1});
                    subjectSds = cellfun(@(subject) std(cellfun(@(n) medians(subject, n), sessions{iSession, 2})), ...
                        subjects);
                    result.sd.(sessions{iSession, 1}).(tissue{1}).(model{1}) = subjectSds;
                    summaryLine = summaryLine + sprintf('  %s %s', model{1}, ...
                        strjoin(compose('%.3f', subjectSds), '/'));
                end
                summaryText(end + 1) = summaryLine; %#ok<AGROW>
            end
        end
        writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', 'no_b1_test.json'));
        writelines(summaryText, fullfile(config.work, 'results', 'no_b1_test.txt'));
        fprintf('%s\n', summaryText);
        end

    end
end

% =====================================================================================================================

function result = compare(pre, main, mask, minB1)
% Agreement of two B1+ maps in the mask: ratio, its IQR, correlation and robust SD of the difference (both maps above
% minB1).
bothValid   = mask & pre > minB1 & main > minB1;
B1Pre       = pre(bothValid);
B1Main      = main(bothValid);
ratio       = B1Main ./ B1Pre;
difference  = B1Main - B1Pre;
correlation = corrcoef(B1Pre, B1Main);
% robust SD: 1.4826 x the median absolute deviation (the SD for normally distributed values)
result      = struct('n', nnz(bothValid), 'medianPre', median(B1Pre), 'medianMain', median(B1Main), ...
    'ratio', median(ratio), 'ratioIQR', er1.util.percentile(ratio, [25 75]), 'corr', correlation(1, 2), ...
    'robustSD', 1.4826 * median(abs(difference - median(difference))));
end

function [R1, gmProb, wmProb, head] = load_series(config, subject, protocol, model)
% R1 map, GM and WM probabilities and head mask of a series.
R1     = single(er1.data.read(er1.data.derivative(config, subject, protocol, model.desc)));
gmProb = er1.data.read(er1.data.tissue_file(config, subject, protocol, 1));
wmProb = er1.data.read(er1.data.tissue_file(config, subject, protocol, 2));
head   = er1.data.read_mask(er1.data.derivative(config, subject, protocol, 'head', 'Suffix', 'mask'));
end

function R1Filtered = filter_series(R1, gmProbability, wmProbability, kappa, head, nlm)
% The NLM of the toolbox with the noise map of this series scaled by kappa; voxels outside the head keep their value.
R1Filtered = atr.nlm.denoise(R1, gmProbability, wmProbability, 'Kappa', kappa, 'Head', head, 'H', nlm.h, ...
    'SearchRadius', nlm.searchRadius, 'CoreThreshold', nlm.coreThreshold);
end
