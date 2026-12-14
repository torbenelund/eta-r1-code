function ranges = tissue_r1_ranges(config)
%TISSUE_R1_RANGES Typical R1 ranges of CSF, GM and WM in this study (shaded in Figures 2 and 6, used to place folds).
%   ranges = tissue_r1_ranges(config) pools the ATR 1D-LUT R1 (B1+ = 1, eta 0.96) of the six protocols of the ATR paper
%   in all subjects and returns the percentiles of config/analysis.json (tissueRange) in CSF
%   (c3 > csfStrictThreshold, to limit partial volume), GM (c1 > tissueThreshold) and WM (c2 > tissueThreshold).
%   Every series (protocol and subject) has the same weight: it contributes samplesPerSeries quantiles of its R1
%   values, so the 0.6 mm series with more voxels do not dominate; the quantiles make the result deterministic.
%
%   Reads:  config/protocols.json; config/analysis.json; derivatives/r1 (ATR R1 maps); derivatives/segR1
%   Writes: results/tissue_r1_ranges.json; tex/keys_tissue_r1_ranges.tex
%
%   See also er1.io.tissue_ranges.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = er1_setup()
end
% settings: percentiles, the series pooled (A-C of both resolutions), tissue thresholds
parameters = er1.io.analysis_config(config);
percent    = parameters.tissueRange.percentiles(:)';
subjects   = {'sub-01', 'sub-02', 'sub-03'};
sessions   = {'ses-1', {'A900', 'B900', 'C900'}; 'ses-2', {'A600', 'B600', 'C600'}};
tissues    = {'GM', 'WM', 'CSF'};
thresholds = [parameters.tissueThreshold, parameters.tissueThreshold, parameters.csfStrictThreshold];
values     = {[], [], []};
for iSession = 1:size(sessions, 1)
    protocols = er1.io.protocols(config, sessions{iSession, 1});
    for name = sessions{iSession, 2}
        protocol = protocols(strcmp({protocols.name}, name{1}));
        for subject = subjects
            % R1 of model M0; an equal number of quantiles per series and tissue, so each series weighs the same
            R1 = er1.io.read_nifti(er1.io.find_derivative(config, subject{1}, protocol, 'ATR1D'));
            for iTissue = 1:3
                tissueProbability         = er1.io.read_nifti(er1.io.tissue_file(config, subject{1}, protocol, ...
                    iTissue));
                tissueR1 = R1(tissueProbability > thresholds(iTissue) & R1 > 0);
                tissueR1 = er1.util.percentile(tissueR1, linspace(0, 100, parameters.tissueRange.samplesPerSeries));
                values{iTissue} = [values{iTissue}; tissueR1(:)];
            end
        end
    end
end
% pooled percentiles and median per tissue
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
keys = [keys; {'range/lowerpct', ordinal(parameters.tissueRange.lower); 'range/upperpct', ...
    ordinal(parameters.tissueRange.upper)}];
writelines(jsonencode(ranges, 'PrettyPrint', true), fullfile(config.work, 'results', 'tissue_r1_ranges.json'));
er1.tex.write_keys(fullfile(config.work, 'tex', 'keys_tissue_r1_ranges.tex'), keys, 'tissue_r1_ranges');
end

function ordinalText = ordinal(n)
% 10 -> '10th', 1 -> '1st', 2 -> '2nd', 3 -> '3rd'
% English ordinal of n: 1st, 2nd, 3rd, 4th, 11th, ...
suffix = 'th';
if mod(n, 100) < 11 || mod(n, 100) > 13
    switch mod(n, 10)
        case 1
            suffix = 'st';
        case 2
            suffix = 'nd';
        case 3
            suffix = 'rd';
    end
end
ordinalText = sprintf('%g%s', n, suffix);
end
