function result = eta_numbers(config, options)
%ETA_NUMBERS Eta paper: tissue medians, cross-protocol SDs and brain histograms of the four models.
%   result = eta_numbers(config) computes, for every subject and every protocol of both sessions, the ATR 1D-LUT R1
%   under four models,
%     M0  B1+ = 1, eta 0.96                     (ATR1D)
%     MB  Sa2RAGE B1+, eta 0.96                 (ATR1DB1c)
%     MT  Sa2RAGE B1+, one eta per tissue       (ATR1DEta, ses-1 only)
%     ME  Sa2RAGE B1+, linear eta(R1)           (ATR1DEtaR1; ses-1: line fitted without the subject, ses-2: pooled)
%   with the medians in GM (c1 > 0.9), WM (c2 > 0.9) and CSF (c3 > 0.9) of the protocol's own R1 segmentation, the
%   median B1+ in GM and WM, and the median eta of model ME. Cross-protocol SD and range of the medians per subject
%   for three sets: the five 0.9 mm protocols of ses-1 (A-E900), the three 0.6 mm protocols of ses-2 and all four
%   protocols of ses-2 (with C900). Brain histograms (c1 + c2 + c3 > 0.5) of every map, and for the 0.6 mm protocols
%   also of the noise-matched NLM maps (models M0, MB, ME; medians and SDs as <model>_NLM).
%   result = eta_numbers(config, 'Output', false) only returns the struct.
%
%   Reads:  derivatives ATR1D, ATR1DB1c, ATR1DEta, ATR1DEtaR1 + eta, B1inMP2RAGE, R1seg c1-c3, NLM maps
%   Writes: results/eta_numbers.json (medians, SDs); results/eta_hist.mat (histograms)
%
%   See also er1.io.find_derivative.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct          = er1_setup()
    options.Output (1, 1) logical = true
end
% --- settings: eta histogram bins, the four models (map desc), the NLM models and the protocol sets of the SD ---
parameters          = er1.io.analysis_config(config);
histogramParameters = parameters.etaHist;
edges               = histogramParameters.range(1):histogramParameters.binWidth:histogramParameters.range(2);
subjects            = {'sub-01', 'sub-02', 'sub-03'};
sessions            = {'ses-1', 'ses-2'};
models              = struct('name', {'M0', 'MB', 'MT', 'ME'}, 'desc', {'ATR1D', 'ATR1DB1c', 'ATR1DEta', 'ATR1DEtaR1'});
nlmModels           = struct('name', {'M0', 'MB', 'ME'}, 'desc', {'ATR1D', 'ATR1DB1c', 'ATR1DEtaR1'});
tissues             = {'GM', 'WM', 'CSF'};
sdSets              = {'ses1_0p9', 'ses-1', {'A900', 'B900', 'C900', 'D900', 'E900'}; ...  % name, session, protocols
             'ses2_0p6', 'ses-2', {'A600', 'B600', 'C600'}; ...
             'ses2_all', 'ses-2', {'A600', 'B600', 'C600', 'C900'}};

% tissue medians of every model per subject, session and series, and brain histograms of R1 and eta
medians = struct();
hist    = struct();
for subject = subjects
    subjectField = matlab.lang.makeValidName(subject{1});
    for session = sessions
        for protocol = er1.io.protocols(config, session{1})'
            % series without an R1 segmentation are skipped
            c1file = er1.io.tissue_file(config, subject{1}, protocol, 1);
            if ~isfile(c1file)
                continue
            end
            % tissue masks: brain and pure GM, WM and CSF (probability > tissueThreshold)
            tissueProbability    = arrayfun(@(k) er1.io.read_nifti(er1.io.tissue_file(config, subject{1}, protocol, ...
                k)), 1:3, 'UniformOutput', false);
            mask = struct('brain', ...
                (tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) > parameters.brainThreshold, ...
                'GM', tissueProbability{1} > parameters.tissueThreshold, ...
                'WM', tissueProbability{2} > parameters.tissueThreshold, 'CSF', tissueProbability{3} ...
                > parameters.tissueThreshold);
            entry    = struct();
            % median Sa2RAGE B1+ in GM and WM
            b1file = er1.io.find_derivative(config, subject{1}, protocol, 'B1inMP2RAGE', 'B1map');
            if isfile(b1file)
                B1       = er1.io.read_nifti(b1file);
                entry.B1 = struct('GM', double(median(B1(mask.GM & B1 > 0))), 'WM', ...
                    double(median(B1(mask.WM & B1 > 0))));
            end
            key = sprintf('%s_%s_%s', subjectField, strrep(session{1}, '-', ''), protocol.name);
            % medians and brain histogram of each model's R1 map
            for model = models
                file = er1.io.find_derivative(config, subject{1}, protocol, model.desc);
                if ~isfile(file)
                    continue
                end
                R1             = er1.io.read_nifti(file);
                entry.(model.name) = tissue_medians(R1, mask, tissues);
                hist.([key '_' model.name]) = histcounts(R1(mask.brain), edges);
            end
            % 0.6 mm series: also the noise-matched NLM versions
            if strcmp(session{1}, 'ses-2') && contains(protocol.name, '600')
                for model = nlmModels
                    file = er1.io.find_derivative(config, subject{1}, protocol, [model.desc 'NLMmatch']);
                    if isfile(file)
                        R1 = er1.io.read_nifti(file);
                        entry.([model.name '_NLM']) = tissue_medians(R1, mask, tissues);
                        hist.([key '_' model.name '_NLM']) = histcounts(R1(mask.brain), edges);
                    end
                end
            end
            % medians of the eta map of model ME
            file = er1.io.find_derivative(config, subject{1}, protocol, 'ATR1DEtaR1', 'eta');
            if isfile(file)
                entry.eta_ME = tissue_medians(er1.io.read_nifti(file), mask, tissues);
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
        setMedians = medians.(subjectField).(strrep(sdSets{iSet, 2}, '-', ''));
        for model = [{models.name}, strcat({nlmModels.name}, '_NLM')]
            for tissue = tissues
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

function output = tissue_medians(imageData, mask, tissues)
% Median of an image in each tissue mask.
output = struct();
for tissue = tissues
    output.(tissue{1}) = double(median(imageData(mask.(tissue{1}))));
end
end
