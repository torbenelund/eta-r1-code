classdef pd_analyses
%PD_ANALYSES Eta paper, analysis: proton density from the MP2RAGE signal (models, regions, MTV).
%   Static methods, one per step, called as er1.pd_analyses.<name>(config, ...); help er1.pd_analyses.<name> gives the
%   details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function result = pd_models(config, options)
        %PD_MODELS Tissue PD from the radius of the signal pair, per protocol and signal model (Figure S12).
        %   result = er1.pd_analyses.pd_models(config)
        %   result = er1.pd_analyses.pd_models(config, 'Session', session)
        %
        %   Fits, for every subject and protocol of the session, the tissue PD of GM, WM and CSF (GM = 1) for three
        %   models: M0 (B1+ = 1, eta 0.96), MB (Sa2RAGE B1+, eta 0.96) and ME (B1+ and linear eta(R1)), as the ATR paper
        %   does for ME (er1.util.fit_receive; mask: brain, valid B1+ > minB1, R1 > minR1 in all three maps). A correct
        %   model gives the same PD in every protocol of a session. Summary: SD across protocols per subject and its
        %   mean, and the leave-one-protocol-out prediction error (PD from the other protocols against the held-out
        %   one).
        %
        %   Inputs
        %     config     struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Session'  'ses-1' (default: the 0.9 mm protocols) or 'ses-2' (the 0.6 mm protocols)
        %
        %   Outputs
        %     result     struct of the tissue PD per subject, protocol and model, and the summary
        %     files      results/pd_models_<ses>.{json,txt}
        %
        %   Reads: the complex images; derivatives ATR1D, ATR1DB1c, ATR1DEtaR1 and eta, B1inMP2RAGE, B1valid, R1seg
        %   c1-c3.
        %
        %   See also er1.util.fit_receive, fig_tissue.pd_models.

        arguments
            config (1, 1) struct        = er1.config.setup()
            options.Session (1, :) char = 'ses-1'
        end
        session = options.Session;
        % --- settings: PD fit, subjects and the protocols of the session; the three models ---
        parameters    = er1.config.analysis(config);
        fitParameters = parameters.pdFit;
        subjects      = {'sub-01', 'sub-02', 'sub-03'};
        if strcmp(session, 'ses-1')
            names = {'A900', 'B900', 'C900', 'D900', 'E900'};
        else
            names = {'A600', 'B600', 'C600'};
        end
        models    = {'M0', 'MB', 'ME'};
        protocols = er1.config.protocols(config, 'Session', session);
        read      = @(file) double(er1.data.read(file));
        result    = struct();
        % per subject and protocol: fit tissue PD with the R1 (and B1+, eta) of each model
        for subject = subjects
            for name = names
                protocol      = protocols(strcmp({protocols.name}, name{1}));
                % sequence parameters and the magnitude of the INV1/INV2 pair after removing their common phase
                [recon, side] = er1.data.recon_files(config, subject{1}, protocol);
                sequence      = er1.model.sequence(side);
                % (the largest singular value of the real 2 x 2 matrix [Re I1 Im I1; Re I2 Im I2]: the length of the
                % pair (I1, I2) rotated by the common phase that makes it as real as possible)
                I1                = complex(read(recon.inv1Real), read(recon.inv1Imag));
                I2                = complex(read(recon.inv2Real), read(recon.inv2Imag));
                magnitude1Squared = abs(I1) .^ 2;
                magnitude2Squared = abs(I2) .^ 2;
                magnitude         = sqrt(0.5 * (magnitude1Squared + magnitude2Squared) + ...
                    0.5 * sqrt((magnitude2Squared - magnitude1Squared) .^ 2 + 4 * real(conj(I1) .* I2) .^ 2));
                clear I1 I2 magnitude1Squared magnitude2Squared
                % tissue probabilities, the R1 maps of the three models, eta(R1), B1+ and where it is valid
                tissueProbability = arrayfun(@(n) read(er1.data.tissue_file(config, subject{1}, protocol, n)), 1:3, ...
                    'UniformOutput', false);
                % R1.<model>: M0 = desc ATR1D, MB = ATR1DB1c, ME = ATR1DEtaR1 (whose eta map is read below)
                R1 = struct( ...
                    'M0', read(er1.data.derivative(config, subject{1}, protocol, 'ATR1D')), ...
                    'MB', read(er1.data.derivative(config, subject{1}, protocol, 'ATR1DB1c')), ...
                    'ME', read(er1.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1')));
                eta     = read(er1.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1', 'Suffix', 'eta'));
                B1      = read(er1.data.derivative(config, subject{1}, protocol, 'B1inMP2RAGE', 'Suffix', 'B1map'));
                B1Valid = read(er1.data.derivative(config, subject{1}, protocol, 'B1valid', 'Suffix', 'mask')) > 0.5;
                % voxels used: brain, valid B1+ above minB1, a signal, and R1 above minR1 in all three models
                mask    = (tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) ...
                    > parameters.brainThreshold & B1Valid & B1 > fitParameters.minB1 & magnitude > 0 & ...
                    R1.M0 > fitParameters.minR1 & R1.MB > fitParameters.minR1 & R1.ME > fitParameters.minR1;
                index = find(mask);
                info  = niftiinfo(recon.inv1Real);
                % receive-field smoothness in voxels, tissue fractions (rows sum to 1) and pure-tissue voxels;
                % weights and pure have one row per voxel of index, columns GM, WM, CSF
                sigmaVoxels = fitParameters.sigmaMm ./ info.PixelDimensions(1:3);
                weights     = [tissueProbability{1}(index), tissueProbability{2}(index), tissueProbability{3}(index)];
                weights     = weights ./ max(sum(weights, 2), 1e-6);
                pure        = [tissueProbability{1}(index), tissueProbability{2}(index), ...
                    tissueProbability{3}(index)] > parameters.tissueThreshold;
                % result field of this subject and protocol, e.g. sub_01_A900
                key = matlab.lang.makeValidName(sprintf('%s_%s', subject{1}, name{1}));
                for model = models
                    % B1+ and eta of the model: M0 B1+ = 1 and eta 0.96, MB the Sa2RAGE B1+ and eta 0.96, ME the
                    % Sa2RAGE B1+ and the voxel eta(R1)
                    switch model{1}
                        case 'M0'
                            B1Model  = ones(numel(index), 1);
                            etaModel = parameters.eta;
                        case 'MB'
                            B1Model  = B1(index);
                            etaModel = parameters.eta;
                        case 'ME'
                            B1Model  = B1(index);
                            etaModel = eta(index);
                    end
                    % model signal pair S (one row per voxel) at the model's R1, B1+ and eta; q = measured / model
                    % = PD x receive field, which fit_receive separates into tissue PD (GM = 1) and a smooth field
                    S           = atr.model.signal(sequence, R1.(model{1})(index), 'B1', B1Model, 'Eta', etaModel);
                    signalRatio = magnitude(index) ./ vecnorm(S, 2, 2);
                    pdTissue    = er1.util.fit_receive(signalRatio, mask, weights, pure, ...
                        'SigmaVoxels', sigmaVoxels, ...
                        'Iterations', fitParameters.iterations);
                    result.(key).(model{1}) = struct('PD', pdTissue, 'n', sum(pure, 1));
                end
                fprintf('%s %s: WM/GM %s, CSF/GM %s (M0 MB ME)\n', subject{1}, name{1}, ...
                    mat2str(cellfun(@(model) result.(key).(model).PD(2), models), 3), ...
                    mat2str(cellfun(@(model) result.(key).(model).PD(3), models), 3));
            end
        end
        % summary per model: SD of the PD ratios across protocols and the leave-one-protocol-out error
        summaryText = sprintf( ...
            "Fitted tissue PD (GM = 1) per protocol, %s; models M0 (B1+ = 1, eta 0.96), MB (B1+, eta 0.96), " + ...
            "ME (B1+, eta(R1))", session);
        for model = models
            % pdOf(subject, protocol, tissue): fitted PD of this model (tissue 2 = WM/GM, 3 = CSF/GM)
            pdOf  = @(subjectName, protocolName, iTissue) ...
                result.(matlab.lang.makeValidName([subjectName '_' protocolName])).(model{1}).PD(iTissue);
            % SD over the protocols per subject, then the mean over subjects
            sdWm  = mean(cellfun(@(subjectName) std(cellfun(@(n) pdOf(subjectName, n, 2), names), 1), subjects));
            sdCsf = mean(cellfun(@(subjectName) std(cellfun(@(n) pdOf(subjectName, n, 3), names), 1), subjects));
            [leaveOneOutWm, leaveOneOutCsf] = deal([]);
            for subjectName = subjects
                for k = 1:numel(names)
                    % error of predicting a protocol's PD ratio by the mean of the others
                    others        = names(setdiff(1:numel(names), k));
                    relativeError = @(iTissue) abs(mean(cellfun(@(n) pdOf(subjectName{1}, n, iTissue), others)) ...
                        / pdOf(subjectName{1}, names{k}, iTissue) - 1);
                    leaveOneOutWm(end + 1)  = relativeError(2);                         %#ok<AGROW> WM/GM
                    leaveOneOutCsf(end + 1) = relativeError(3);                         %#ok<AGROW> CSF/GM
                end
            end
            summaryText(end + 1) = sprintf(['  %s: SD across protocols (mean of subjects) WM/GM %.3f, CSF/GM %.3f; ' ...
                'leave-one-out error median WM %.1f %%, CSF %.1f %% (max %.1f %%, %.1f %%)'], ...
                model{1}, sdWm, sdCsf, 100 * median(leaveOneOutWm), 100 * median(leaveOneOutCsf), ...
                100 * max(leaveOneOutWm), 100 * max(leaveOneOutCsf)); %#ok<AGROW>
        end
        % range of the PD ratios over the protocols, per subject and model
        for subjectName = subjects
            for model = models
                pdRatios = cellfun(@(n) ...
                    result.(matlab.lang.makeValidName([subjectName{1} '_' n])).(model{1}).PD(2:3), names, ...
                    'UniformOutput', false);
                pdRatios = cell2mat(pdRatios');
                summaryText(end + 1) = sprintf('  %s %s: WM/GM %.3f-%.3f, CSF/GM %.3f-%.3f', subjectName{1}, ...
                    model{1}, min(pdRatios(:, 1)), max(pdRatios(:, 1)), ...
                    min(pdRatios(:, 2)), max(pdRatios(:, 2))); %#ok<AGROW>
            end
        end
        % --- outputs: results/pd_models_<session>.json and .txt ---
        fprintf('%s\n', summaryText);
        writelines(jsonencode(result, 'PrettyPrint', true), ...
            fullfile(config.work, 'results', sprintf('pd_models_%s.json', session)));
        writelines(summaryText, fullfile(config.work, 'results', sprintf('pd_models_%s.txt', session)));
        end

        function result = pd_mtv_regions(config, options)
        %PD_MTV_REGIONS Is the regional eta better predicted by MTV = 1 - PD than by R1 (Discussion)?
        %   result = er1.pd_analyses.pd_mtv_regions(config)
        %   result = er1.pd_analyses.pd_mtv_regions(config, Name, Value)
        %
        %   Fits, for every series of the 0.9 mm session, the voxel PD with model ME (Sa2RAGE B1+, linear eta(R1)):
        %   q = |S| / |S(R1; eta, B1+)| = A_rx PD, with the smooth receive field A_rx and tissue PD of
        %   er1.util.fit_receive; voxel PD = q / A_rx, scaled so that the CSF median is 1, and MTV = 1 - PD (Mezer et
        %   al. 2013). The regional median PD per series in the Neuromorphometrics regions (parenchyma: c3 < 0.1,
        %   c1 + c2 > 0.9; plus all GM and all WM), averaged over the protocols, is merged with the regional eta fits of
        %   er1.numbers.regions_analysis, and the regional eta is regressed on R1, on MTV and on both (regions without
        %   the categories tissue and other). Unlike the receive-field fit of the ATR paper, this mask does not require
        %   R1 > 0.02 in the maps M0 and MB.
        %
        %   Inputs
        %     config         struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'SigmaMm'      Gaussian sigma of the receive field [mm] (default NaN: the value of config/analysis.json,
        %                    10 mm); 20 tests the scale of the receive field
        %     'WriteMaps'    true also writes the voxel PD as derivatives (desc PDs<sigma>, suffix PDmap; default false)
        %     'Output'       false writes no results files (default true)
        %
        %   Outputs
        %     result         struct of the regional table and the regressions
        %     files          results/pd_mtv_regions_s<sigma>.{csv,txt}
        %
        %   Reads: the complex images; derivatives ATR1DEtaR1 and eta, B1inMP2RAGE, B1valid, R1seg c1-c3,
        %   Neuromorphometrics labels; results/eta_regions_summary.csv.
        %
        %   See also er1.numbers.regions_analysis, er1.util.fit_receive.

        arguments
            config (1, 1) struct             = er1.config.setup()
            options.SigmaMm (1, 1) double    = NaN
            options.WriteMaps (1, 1) logical = false
            options.Output (1, 1) logical    = true
        end
        % --- settings: PD fit (receive-field width SigmaMm), subjects and the five 0.9 mm protocols ---
        parameters    = er1.config.analysis(config);
        fitParameters = parameters.pdFit;
        if isnan(options.SigmaMm)
            options.SigmaMm = fitParameters.sigmaMm;
        end
        subjects  = {'sub-01', 'sub-02', 'sub-03'};
        names     = {'A900', 'B900', 'C900', 'D900', 'E900'};
        protocols = er1.config.protocols(config, 'Session', 'ses-1');
        read      = @(file) double(er1.data.read(file));
        % regional PD per 'subject|label', one value per protocol
        pdRegion = containers.Map('KeyType', 'char', 'ValueType', 'any');
        for subject = subjects
            for name = names
                protocol      = protocols(strcmp({protocols.name}, name{1}));
                % sequence parameters and the magnitude of the INV1/INV2 pair after removing their common phase
                [recon, side] = er1.data.recon_files(config, subject{1}, protocol);
                sequence      = er1.model.sequence(side);
                % (the largest singular value of the real 2 x 2 matrix [Re I1 Im I1; Re I2 Im I2]: the length of the
                % pair (I1, I2) rotated by the common phase that makes it as real as possible)
                I1                = complex(read(recon.inv1Real), read(recon.inv1Imag));
                I2                = complex(read(recon.inv2Real), read(recon.inv2Imag));
                magnitude1Squared = abs(I1) .^ 2;
                magnitude2Squared = abs(I2) .^ 2;
                magnitude         = sqrt(0.5 * (magnitude1Squared + magnitude2Squared) + ...
                    0.5 * sqrt((magnitude2Squared - magnitude1Squared) .^ 2 + 4 * real(conj(I1) .* I2) .^ 2));
                clear I1 I2 magnitude1Squared magnitude2Squared
                % tissue probabilities, R1 and eta of model ME, B1+ and where it is valid
                tissueProbability = arrayfun(@(n) read(er1.data.tissue_file(config, subject{1}, protocol, n)), ...
                    1:3, 'UniformOutput', false);
                R1      = read(er1.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1'));
                eta     = read(er1.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1', 'Suffix', 'eta'));
                B1      = read(er1.data.derivative(config, subject{1}, protocol, 'B1inMP2RAGE', 'Suffix', 'B1map'));
                B1Valid = read(er1.data.derivative(config, subject{1}, protocol, 'B1valid', 'Suffix', 'mask')) > 0.5;
                % voxels used: brain, valid B1+ above minB1, a signal and R1 above minR1
                mask    = (tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) ...
                    > parameters.brainThreshold & B1Valid & B1 > fitParameters.minB1 & magnitude > 0 & ...
                    R1 > fitParameters.minR1;
                index = find(mask);
                info  = niftiinfo(recon.inv1Real);
                % receive-field smoothness in voxels, tissue fractions (rows sum to 1) and pure-tissue voxels
                sigmaVoxels = options.SigmaMm ./ info.PixelDimensions(1:3);
                weights     = [tissueProbability{1}(index), tissueProbability{2}(index), tissueProbability{3}(index)];
                weights     = weights ./ max(sum(weights, 2), 1e-6);
                pure        = [tissueProbability{1}(index), tissueProbability{2}(index), ...
                    tissueProbability{3}(index)] > parameters.tissueThreshold;
                % q = measured / model signal = PD x receive field; voxel PD = q / A, scaled so that CSF = 1
                S                 = atr.model.signal(sequence, R1(index), 'B1', B1(index), 'Eta', eta(index));
                signalRatio       = magnitude(index) ./ vecnorm(S, 2, 2);
                [~, receiveField] = er1.util.fit_receive(signalRatio, mask, weights, pure, ...
                    'SigmaVoxels', sigmaVoxels, 'Iterations', fitParameters.iterations);
                pdVoxel   = signalRatio ./ receiveField;
                pdVoxel   = pdVoxel / median(pdVoxel(pure(:, 3)));          % CSF = 1
                PD        = zeros(size(mask));
                PD(index) = pdVoxel;
                % optional derivative desc-PDs<sigma>_PDmap (single)
                if options.WriteMaps
                    output              = info;
                    output.Datatype     = 'single';
                    output.BitsPerPixel = 32;
                    file                = er1.data.output_file(config, subject{1}, protocol, ...
                        sprintf('PDs%g', options.SigmaMm), 'Suffix', 'PDmap');
                    niftiwrite(single(PD), file, output);
                end
                % median PD per Neuromorphometrics region in the parenchyma (no CSF), plus all GM (1001) and WM (1002)
                % (add appends to the list of the region key 'subject|label', one value per protocol)
                labels      = read(er1.data.derivative(config, subject{1}, protocol, 'neuromorphometrics', ...
                    'Suffix', 'dseg'));
                parenchyma  = tissueProbability{3} < 0.1 ...
                    & (tissueProbability{1} + tissueProbability{2}) > parameters.tissueThreshold & mask;
                labelValues = round(labels(parenchyma));
                pdValues    = PD(parenchyma);
                for labelValue = unique(labelValues(labelValues > 0))'
                    add(sprintf('%s|%d', subject{1}, labelValue), median(pdValues(labelValues == labelValue)));
                end
                add(sprintf('%s|1001', subject{1}), ...
                    median(PD(tissueProbability{1} > parameters.tissueThreshold & mask)));
                add(sprintf('%s|1002', subject{1}), ...
                    median(PD(tissueProbability{2} > parameters.tissueThreshold & mask)));
                fprintf('%s %s: tissue PD (CSF = 1) GM %.3f WM %.3f\n', subject{1}, name{1}, ...
                    median(pdVoxel(pure(:, 1))), median(pdVoxel(pure(:, 2))));
            end
        end

        % join with the regional eta of er1.eta_spatial.eta_regions (session 1): mean PD over the protocols,
        % MTV = 1 - PD; regions not measured in all five protocols are left out
        regions = readtable(er1.data.result_file(config, 'eta_regions_summary.csv'), ...
            'TextType', 'string', 'Delimiter', ',');
        regions = regions(regions.ses == "ses-1", :);
        rows    = struct([]);
        for k = 1:height(regions)
            key = sprintf('%s|%d', regions.sub(k), regions.label(k));
            if isKey(pdRegion, key) && numel(pdRegion(key)) == numel(names)
                pdValues = pdRegion(key);
                rows     = [rows struct('sub', char(regions.sub(k)), 'label', regions.label(k), ...
                    'name', char(regions.name(k)), 'cat', char(regions.cat(k)), 'eta', regions.eta_reg(k), ...
                    'R1', regions.R1_ME(k), 'PD', mean(pdValues), 'MTV', 1 - mean(pdValues), ...
                    'pd_sd', std(pdValues))]; %#ok<AGROW>
            end
        end
        % --- outputs: results/pd_mtv_regions_s<sigma>.csv and .txt ---
        result = struct('sigmaMm', options.SigmaMm, 'rows', rows, 'text', summary(rows, options.SigmaMm));
        if options.Output
            writetable(struct2table(rows), fullfile(config.work, 'results', sprintf('pd_mtv_regions_s%g.csv', ...
                options.SigmaMm)));
            writelines(result.text, fullfile(config.work, 'results', sprintf('pd_mtv_regions_s%g.txt', ...
                options.SigmaMm)));
        end
        fprintf('%s\n', result.text);

            function add(key, value)
                % Append a value to the list of a region.
                if isKey(pdRegion, key)
                    pdRegion(key) = [pdRegion(key) value];
                else
                    pdRegion(key) = value;
                end
            end
        end

    end
end

% --- local functions ---

function summaryText = summary(rows, sigma)
% Regional eta against R1, MTV and both (regions of brain tissue only), and residuals per category.
fit         = rows(~ismember({rows.cat}, {'tissue', 'other'}));
etaRegions  = [fit.eta]';
regressors  = struct('R1', [fit.R1]', 'MTV', [fit.MTV]');
summaryText = sprintf("Regional eta vs R1 and MTV, ses-1, %d regions, receive-field sigma %g mm", numel(fit), sigma);
% residualsOf.<regressor>: residual eta of each region after the fit on that regressor (R1, MTV, both)
residualsOf = struct();
% one regressor at a time: straight line, correlation and RMS residual
for regressorName = {'R1', 'MTV'}
    regressor                      = regressors.(regressorName{1});
    lineCoefficients               = polyfit(regressor, etaRegions, 1);
    residuals                      = etaRegions - polyval(lineCoefficients, regressor);
    residualsOf.(regressorName{1}) = residuals;
    correlation                    = corrcoef(regressor, etaRegions);
    summaryText(end + 1) = sprintf("  eta = %.3f %+.3f %s: r = %.2f, RMS resid %.4f", ...
        lineCoefficients(2), lineCoefficients(1), regressorName{1}, correlation(1, 2), ...
        sqrt(mean(residuals .^ 2))); %#ok<AGROW>
end
% both regressors together: eta = c1 + c2 R1 + c3 MTV
designMatrix       = [ones(numel(etaRegions), 1), regressors.R1, regressors.MTV];
coefficients       = designMatrix \ etaRegions;
residuals          = etaRegions - designMatrix * coefficients;
residualsOf.R1_MTV = residuals;
summaryText(end + 1) = sprintf("  eta = %.3f %+.3f R1 %+.3f MTV: RMS resid %.4f", coefficients(1), coefficients(2), ...
    coefficients(3), sqrt(mean(residuals .^ 2)));
correlation = corrcoef(regressors.R1, regressors.MTV);
summaryText(end + 1) = sprintf("  R1 vs MTV: r = %.2f", correlation(1, 2));
summaryText(end + 1) = "  median residual per category (R1 / MTV / R1+MTV), median MTV, median R1:";
% median residuals per category
for category = {'cerebral cortex', 'cerebral WM', 'cerebellar cortex', 'cerebellar WM', 'thalamus', 'caudate', ...
        'putamen', 'pallidum', 'ventral DC', 'brainstem', 'other deep GM'}
    inCategory = strcmp({fit.cat}, category{1})';
    if any(inCategory)
        summaryText(end + 1) = sprintf("    %-18s n=%3d  %+.4f  %+.4f  %+.4f   MTV %.3f  R1 %.3f", category{1}, ...
            sum(inCategory), median(residualsOf.R1(inCategory)), median(residualsOf.MTV(inCategory)), ...
            median(residualsOf.R1_MTV(inCategory)), median(regressors.MTV(inCategory)), ...
            median(regressors.R1(inCategory))); %#ok<AGROW>
    end
end
% the whole-tissue rows (all GM, all WM) per subject
for row = rows(strcmp({rows.cat}, 'tissue'))
    summaryText(end + 1) = sprintf("    tissue %s %s: eta %.3f R1 %.3f MTV %.3f (SD over protocols %.3f)", row.sub, ...
        row.name, row.eta, row.R1, row.MTV, row.pd_sd); %#ok<AGROW>
end
end
