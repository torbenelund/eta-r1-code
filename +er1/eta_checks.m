classdef eta_checks
%ETA_CHECKS Eta paper, pipeline: tissue R1 against a constant eta, best eta against B1+, leave-one-protocol-out.
%   Static methods, one per step, called as er1.eta_checks.<name>(config, ...); help er1.eta_checks.<name> gives the
%   details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function eta_sweep(config, options)
        %ETA_SWEEP Tissue R1 with the Sa2RAGE B1+ and one constant eta, for a list of eta (Figure 4).
        %   er1.eta_checks.eta_sweep(config)
        %   er1.eta_checks.eta_sweep(config, Name, Value)
        %
        %   For one subject and every protocol of the session, the ATR R1 in the brain (c1 + c2 + c3 > 0.5) with the B1+
        %   of the toolbox (B1+ <= 0 set to 1; linear in B1+ between look-up tables) and each constant eta of
        %   config/analysis.json (etaSweep, 0.80:0.02:0.96); stores the GM (c1 > 0.9) and WM (c2 > 0.9) medians. No maps
        %   are written. Figure 4 and er1.supporting.d_eta_sensitivity read the result.
        %
        %   Inputs
        %     config       struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Session'    'ses-1' (default) or 'ses-2'
        %     'Subject'    the subject ('' (default) = sub-02, the subject of Figure 4)
        %     'Repeats'    true sweeps the repeat series of etaSweep.repeats (C900Normal in ses-1, the C900 repeat in
        %                  ses-2) instead, into a separate file, so that the protocol comparison is unchanged (default
        %                  false)
        %
        %   Outputs (files)
        %     results/atr_eta_sweep_<ses>_<sub>[_repeats].csv   protocol, eta, gm_median, wm_median
        %
        %   Reads: the complex images and sidecars; derivatives B1inMP2RAGE, R1seg c1-c3.
        %
        %   See also er1.supporting.d_eta_sensitivity, er1.model.lookup_table_bank, er1.model.lookup_b1.

        arguments
            config (1, 1) struct                                                         = er1.config.setup()
            options.Session (1, :) char {mustBeMember(options.Session, {'ses-1', 'ses-2'})} = 'ses-1'
            options.Subject (1, :) char    = ''
            options.Repeats (1, 1) logical = false
        end
        % settings: subject, eta list, look-up grids and the protocols (or their repeats)
        parameters      = er1.config.analysis(config);
        sweepParameters = parameters.etaSweep;
        if isempty(options.Subject)
            options.Subject = sweepParameters.subject;
        end
        etas   = er1.util.grid(sweepParameters.etaGrid);
        B1Grid = er1.util.grid(sweepParameters.B1Grid);
        R1Grid = (sweepParameters.R1Range(1):sweepParameters.R1Step:sweepParameters.R1Range(2))';
        suffix = '';
        list   = sweepParameters.protocols;
        if options.Repeats
            suffix = '_repeats';
            list   = sweepParameters.repeats;
        end
        names     = list.(strrep(options.Session, '-', '_'));
        names     = cellstr(names(:)');
        protocols = er1.config.protocols(config, 'Session', options.Session);
        file      = fullfile(config.work, 'results', sprintf('atr_eta_sweep_%s_%s%s.csv', options.Session, ...
            options.Subject, suffix));
        csvLines = "protocol,eta,gm_median,wm_median";
        for name = names
            % complex ATR of this protocol
            protocol      = protocols(strcmp({protocols.name}, name{1}));
            [recon, side] = er1.data.recon_files(config, options.Subject, protocol);
            [I1, I2]      = er1.data.read_complex(recon);
            [~, ~, ATR]   = atr.model.contrasts(I1, I2);
            clear I1 I2
            % brain, GM and WM voxels; Sa2RAGE B1+ (1 where not valid)
            % (index lists the brain voxels; gmMask, wmMask and B1Voxels are over index)
            tissueProbability = arrayfun(@(n) er1.data.read(er1.data.tissue_file(config, options.Subject, ...
                protocol, n)), 1:3, 'UniformOutput', false);
            index             = find((tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) ...
                > parameters.brainThreshold);
            gmMask            = tissueProbability{1}(index) > parameters.tissueThreshold;
            wmMask            = tissueProbability{2}(index) > parameters.tissueThreshold;
            B1                = double(er1.data.read(er1.data.derivative(config, options.Subject, protocol, ...
                'B1inMP2RAGE', 'Suffix', 'B1map')));
            B1Voxels          = B1(index);
            B1Voxels(B1Voxels <= 0) = 1;
            % GM and WM medians of R1 for every eta of the list, one CSV line per eta
            bank = er1.model.lookup_table_bank(side, struct('B1', B1Grid, 'eta', etas, 'R1', R1Grid));
            for iEta = 1:numel(etas)
                R1  = er1.model.lookup_b1(ATR(index), B1Voxels, bank(:, iEta), B1Grid);
                row = sprintf('%s,%.3f,%.5f,%.5f', protocol.name, etas(iEta), median(R1(gmMask)), median(R1(wmMask)));
                csvLines(end + 1) = row; %#ok<AGROW>
            end
            fprintf('%s %s %s done\n', options.Subject, options.Session, name{1});
        end
        writelines(csvLines, file);
        end

        function scan = eta_vs_b1(config, options)
        %ETA_VS_B1 Does the effective inversion efficiency depend on the local B1+ (Figure 3)?
        %   scan = er1.eta_checks.eta_vs_b1(config)
        %   scan = er1.eta_checks.eta_vs_b1(config, Name, Value)
        %
        %   Bins the GM (c1 > 0.9), WM (c2 > 0.9) and CSF (c3 > 0.9) voxels of every 0.9 mm series by their Sa2RAGE B1+
        %   (bins of config/analysis.json, etaVsB1), samples up to nSample voxels per tissue and bin, and computes in
        %   each bin the R1 medians of the five protocols with the B1+-corrected ATR look-up for every eta of the grid
        %   (bins with at least nMin voxels). The eta that minimises the cross-protocol SD is the bin's effective eta.
        %   An adiabatic inversion gives an eta that is flat in B1+; a drop at low B1+ would mean an adiabatic
        %   threshold.
        %
        %   Inputs
        %     config       struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Session'    the session (default 'ses-1')
        %     'Subjects'   subjects (default all three)
        %
        %   Outputs
        %     scan         struct: bin edges and centres, voxel counts, the best eta and the SD there per subject,
        %                  tissue and bin
        %     files        results/eta_vs_b1_<ses>.{mat,txt}
        %
        %   Reads: the complex images and sidecars; derivatives B1inMP2RAGE, R1seg c1-c3.
        %
        %   See also er1.util.eta_vs_b1_smooth, er1.model.lookup_table_bank, er1.model.lookup_b1.

        arguments
            config (1, 1) struct        = er1.config.setup()
            options.Session (1, :) char = 'ses-1'
            options.Subjects cell       = {'sub-01', 'sub-02', 'sub-03'}
        end
        % settings: eta grid, B1+ bins, look-up grids and protocols (the scan of er1.eta_fit.eta_scan at k = 1, finer)
        parameters     = er1.config.analysis(config);
        vsB1Parameters = parameters.etaVsB1;
        etas           = er1.util.grid(vsB1Parameters.etaGrid);
        B1Grid         = er1.util.grid(vsB1Parameters.B1Grid);
        edges          = er1.util.grid(vsB1Parameters.binEdges);
        R1Grid         = (vsB1Parameters.R1Range(1):vsB1Parameters.R1Step:vsB1Parameters.R1Range(2))';
        names          = vsB1Parameters.protocols(:)';
        protocols      = er1.config.protocols(config, 'Session', options.Session);
        tissues        = cellstr(vsB1Parameters.tissues(:)');                % c1, c2, c3 in this order (GM, WM, CSF)
        nBin           = numel(edges) - 1;
        % fixed random sample of voxels per tissue and B1+ bin (reproducible)
        rng('default');                                 % SPM may have switched to the legacy generator
        rng(vsB1Parameters.seed);
        % medians(subject, protocol, tissue, bin, eta): median R1 of the sample; counts: voxels in the bin
        medians = nan(numel(options.Subjects), numel(names), numel(tissues), nBin, numel(etas));
        counts  = zeros(numel(options.Subjects), numel(names), numel(tissues), nBin);
        for iSubject = 1:numel(options.Subjects)
            subject = options.Subjects{iSubject};
            for iProtocol = 1:numel(names)
                % complex ATR, Sa2RAGE B1+ and tissue masks of this protocol
                protocol      = protocols(strcmp({protocols.name}, names{iProtocol}));
                [recon, side] = er1.data.recon_files(config, subject, protocol);
                [I1, I2]      = er1.data.read_complex(recon);
                [~, ~, ATR]   = atr.model.contrasts(I1, I2);
                clear I1 I2
                B1       = double(er1.data.read(er1.data.derivative(config, subject, protocol, ...
                    'B1inMP2RAGE', 'Suffix', 'B1map')));
                % tissue name -> SPM class number (c1 GM, c2 WM, c3 CSF), and its mask
                classOf  = struct('GM', 1, 'WM', 2, 'CSF', 3);
                isTissue = @(tissueName) er1.data.read(er1.data.tissue_file(config, subject, protocol, ...
                    classOf.(tissueName))) > parameters.tissueThreshold;
                masks    = cellfun(isTissue, tissues, 'UniformOutput', false);
                % sample of each tissue in each B1+ bin, and the number of voxels there
                index = cell(numel(tissues), nBin);
                for iTissue = 1:numel(tissues)
                    for iBin = 1:nBin
                        binVoxels = find(masks{iTissue} & B1 >= edges(iBin) & B1 < edges(iBin + 1));
                        counts(iSubject, iProtocol, iTissue, iBin) = numel(binVoxels);
                        nKeep                                      = min(vsB1Parameters.nSample, numel(binVoxels));
                        index{iTissue, iBin}                       = binVoxels(randperm(numel(binVoxels), nKeep));
                    end
                end
                % median R1 of every sample for every eta (bins with fewer than nMin voxels stay NaN); all samples
                % are looked up at once and split again in the same order (offset counts through them)
                sample = vertcat(index{:});                      % tissue fastest, then bin
                bank   = er1.model.lookup_table_bank(side, struct('B1', B1Grid, 'eta', etas, 'R1', R1Grid));
                for iEta = 1:numel(etas)
                    R1Sample = er1.model.lookup_b1(ATR(sample), B1(sample), bank(:, iEta), B1Grid);
                    offset   = 0;
                    for iBin = 1:nBin
                        for iTissue = 1:numel(tissues)
                            nSample = numel(index{iTissue, iBin});
                            if nSample >= vsB1Parameters.nMin
                                medians(iSubject, iProtocol, iTissue, iBin, iEta) = ...
                                    median(R1Sample(offset + (1:nSample)));
                            end
                            offset = offset + nSample;
                        end
                    end
                end
                fprintf('%s %s %s done\n', subject, options.Session, names{iProtocol});
            end
        end
        % per subject, tissue and bin: the eta of minimal cross-protocol SD (SD over dimension 2, the protocols)
        centres       = 0.5 * (edges(1:end - 1) + edges(2:end));
        [best, sdMin] = deal(nan(numel(options.Subjects), numel(tissues), nBin));
        for iSubject = 1:numel(options.Subjects)
            for iTissue = 1:numel(tissues)
                for iBin = 1:nBin
                    sd = squeeze(std(medians(iSubject, :, iTissue, iBin, :), 0, 2));
                    if all(isfinite(sd))
                        [sdMin(iSubject, iTissue, iBin), i] = min(sd);
                        best(iSubject, iTissue, iBin)       = etas(i);
                    end
                end
            end
        end
        % save the scan and a text table
        scan = struct('med', medians, 'cnt', counts, 'etas', etas, 'edges', edges, 'centres', centres, 'best', best, ...
            'sdMin', sdMin, 'subjects', {options.Subjects}, 'protocols', {names}, 'tissues', {tissues});
        save(fullfile(config.work, 'results', sprintf('eta_vs_b1_%s.mat', options.Session)), '-struct', 'scan');
        summaryLines = sprintf( ...
            "Best common eta per B1+ bin (cross-protocol SD of medians minimised; B1+-corrected ATR look-up); " + ...
            "%s, protocols %s", options.Session, strjoin(names, ' '));
        summaryLines(end + 1) = string(sprintf('%10s', 'B1 bin')) + sprintf('%7.2f', centres);
        for iSubject = 1:numel(options.Subjects)
            for iTissue = 1:numel(tissues)
                rowHead = @(what) string(sprintf('%6s %-3s %s', options.Subjects{iSubject}, tissues{iTissue}, what));
                % smallest protocol, x1000
                nK1000      = round(squeeze(min(counts(iSubject, :, iTissue, :), [], 2)) / 1000);
                summaryLines(end + 1) = rowHead('eta') ...
                    + sprintf('%7.3f', squeeze(best(iSubject, iTissue, :))); %#ok<AGROW>
                summaryLines(end + 1) = rowHead(' SD') ...
                    + sprintf('%7.3f', squeeze(sdMin(iSubject, iTissue, :))); %#ok<AGROW>
                summaryLines(end + 1) = rowHead('  n') ...
                    + sprintf('%7d', nK1000) + "  (x1000, smallest protocol)"; %#ok<AGROW>
            end
        end
        writelines(summaryLines, fullfile(config.work, 'results', sprintf('eta_vs_b1_%s.txt', options.Session)));
        fprintf('%s\n', summaryLines);
        end

        function leave_one_out(config, options)
        %LEAVE_ONE_OUT Leave-one-protocol-out cross-validation of the eta models (Figure S3).
        %   er1.eta_checks.leave_one_out(config)
        %   er1.eta_checks.leave_one_out(config, Name, Value)
        %
        %   Uses the (k, eta) scan of er1.eta_fit.eta_scan (k = 1, medians interpolated on a 0.001 eta grid). For each
        %   subject and left-out protocol p, with the other protocols as training set:
        %     model 0  eta = eta0 everywhere (no fit; eta0 = the eta of config/analysis.json, 0.96)
        %     model 1  one constant eta, fitted on the training protocols (summed cross-protocol variance of GM and WM)
        %     model 2  eta per tissue (eta(R1) piecewise linear through the CSF, GM and WM anchors), each fitted on the
        %              training protocols; anchor R1 = mean training median at that eta
        %   The prediction error is the median of p at the fitted eta minus the mean of the training protocols at the
        %   same eta, per tissue.
        %
        %   Inputs
        %     config      struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Session'   the session (default 'ses-1')
        %
        %   Outputs (files)
        %     results/eta_loo_ses-1.{csv,txt}
        %
        %   Reads: results/eta_kscan_ses-1.mat (er1.eta_fit.eta_scan).
        %
        %   See also er1.eta_fit.eta_scan, fig_curves.leave_one_out.

        arguments
            config (1, 1) struct        = er1.config.setup()
            options.Session (1, :) char = 'ses-1'
        end
        % the k-eta scan at k = 1, interpolated on a fine eta grid below; eta0 is the default eta (model 0)
        parameters = er1.config.analysis(config);
        eta0       = parameters.eta;
        scan       = load_scan(config, options.Session);
        iK         = find(abs(scan.K - 1) < 1e-9);
        etaFine    = (min(scan.E):0.001:max(scan.E))';
        nProtocols = numel(scan.protocols);
        tissues    = scan.tissues;
        iGm        = find(strcmp(tissues, 'GM'));
        iWm        = find(strcmp(tissues, 'WM'));
        % one CSV row per subject, left-out protocol, tissue and model; text summary alongside
        rows        = strings(0, 1);
        summaryText = sprintf( ...
            "Leave-one-protocol-out, %s, k = 1; error = left-out median - mean of training protocols [s^-1]", ...
            options.Session);
        for iSubject = 1:numel(scan.subjects)
            % tissue medians of every protocol against eta
            medianFine = zeros(nProtocols, numel(tissues), numel(etaFine));
            for iProtocol = 1:nProtocols
                for iTissue = 1:numel(tissues)
                    medianFine(iProtocol, iTissue, :) = interp1(scan.E(:), ...
                        squeeze(scan.med(iSubject, iProtocol, iTissue, iK, :)), etaFine, 'linear');
                end
            end
            for leftOut = 1:nProtocols
                % the eta (index j on etaFine) of each model, chosen on the training protocols (all but leftOut):
                % model 0 eta0 (jDefault), model 1 the eta of minimal summed GM + WM variance (jJoint)
                train         = setdiff(1:nProtocols, leftOut);
                varianceOf    = @(iTissue) squeeze(var(medianFine(train, iTissue, :), 0, 1));
                [~, jJoint]   = min(varianceOf(iGm) + varianceOf(iWm));
                [~, jDefault] = min(abs(etaFine - eta0));
                % model 2: the eta of minimal variance of this tissue (jTissue); error of each model: median of the
                % left-out protocol minus the mean of the training protocols, at the model's eta
                for iTissue = 1:numel(tissues)
                    [~, jTissue] = min(varianceOf(iTissue));
                    errors       = @(j) medianFine(leftOut, iTissue, j) - mean(medianFine(train, iTissue, j));
                    % one row per model 0, 1, 2: [eta error]
                    modelResults = [
                        eta0             errors(jDefault)
                        etaFine(jJoint)  errors(jJoint)
                        etaFine(jTissue) errors(jTissue)];
                    for iModel = 1:3
                        rows(end + 1, 1) = sprintf('%s,%s,%s,%d,%.3f,%.5f', scan.subjects{iSubject}, ...
                            scan.protocols{leftOut}, tissues{iTissue}, iModel - 1, ...
                            modelResults(iModel, 1), modelResults(iModel, 2)); %#ok<AGROW>
                    end
                    summaryText(end + 1) = sprintf(['%s %-6s %-3s | eta0 %+.4f | const eta %.3f %+.4f | ' ...
                        'tissue eta %.3f %+.4f'], scan.subjects{iSubject}, scan.protocols{leftOut}, ...
                        tissues{iTissue}, ...
                        modelResults(1, 2), modelResults(2, 1), modelResults(2, 2), ...
                        modelResults(3, 1), modelResults(3, 2)); %#ok<AGROW>
                end
            end
        end
        % write the table, then the RMS error per tissue and model over subjects and left-out protocols
        csvFile = fullfile(config.work, 'results', sprintf('eta_loo_%s.csv', options.Session));
        writelines(["subject,left_out,tissue,model,eta,error"; rows], csvFile);
        errorTable = readtable(csvFile, 'TextType', 'string');
        summaryText(end + 1) = "";
        summaryText(end + 1) = "RMS prediction error over subjects and left-out protocols [s^-1]";
        for iTissue = 1:numel(tissues)
            tissueLabel = string(sprintf('%-3s', tissues{iTissue}));
            for iModel = 0:2
                modelErrors = errorTable.error(errorTable.tissue == tissues{iTissue} & errorTable.model == iModel);
                tissueLabel = tissueLabel + sprintf(' | model %d %.4f', iModel, sqrt(mean(modelErrors .^ 2)));
            end
            summaryText(end + 1) = tissueLabel; %#ok<AGROW>
        end
        writelines(summaryText, fullfile(config.work, 'results', sprintf('eta_loo_%s.txt', options.Session)));
        fprintf('%s\n', summaryText(end - 3:end));
        end

    end
end

% --- local functions ---

function scan = load_scan(config, session)
% The k-eta scan of er1.eta_fit.eta_scan.
scan = load(er1.data.result_file(config, sprintf('eta_kscan_%s.mat', session)));
end
