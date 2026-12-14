function rows = regions_analysis(config, options)
%REGIONS_ANALYSIS Eta paper: regional effective inversion efficiency on atlas regions (eta(R1) test, iron caveat).
%   rows = regions_analysis(config) reads, per session and subject, the regional medians of eta_spatial.eta_regions
%   (eta_spatial.eta_regions): per series and Neuromorphometrics region (parenchyma: c3 < 0.1, c1 + c2 > 0.9) the median
%   ATR R1 with Sa2RAGE B1+ for constant eta 0.70-1.00 ("const"), and the medians of the maps M0 and MB (fixed eta 0.96,
%   separate file), ME and of the voxel eta of ME. For every region measured with at least nMin voxels in all protocols:
%     eta_reg  eta that minimises the cross-protocol SD of the medians (linear interpolation on a 0.001 grid; the
%              minimum must lie inside the grid); eta_lo/eta_hi: range where the SD is below the minimum + 0.002
%     R1       mean over protocols of the medians at eta_reg
%     resid    eta_reg - (a + b R1_ME), with the pooled line of results/eta_line.json and R1_ME the mean ME median
%              (independent of the noise in eta_reg)
%     sd_M0/MB/ME  cross-protocol SD of the medians of the three maps; sd_at096 the SD at eta 0.96
%   and summarises them per category (line through the region fits, residual per category).
%   The figure is figures/eta/fig_regions.m.
%
%   Reads:  results/eta_regions_<ses>_<sub>.csv of eta_spatial.eta_regions;
%           results/eta_line.json; SPM's tpm/labels_Neuromorphometrics.xml
%   Writes: results/eta_regions_summary.csv, results/eta_regions_summary.txt
%
%   See also eta_numbers, er1.io.find_result.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct          = er1_setup()
    options.Output (1, 1) logical = true
end
% --- settings: the pooled eta(R1) line, the eta grid, region names, subjects and sessions ---
parameters = er1.io.analysis_config(config).etaRegions;
pooledLine = jsondecode(fileread(fullfile(config.work, 'results', 'eta_line.json'))).pooled;
intercept  = pooledLine.intercept;
slope      = pooledLine.slope;
etaGrid    = parameters.etaGrid(1) ...
    + (0:round((parameters.etaGrid(3) - parameters.etaGrid(1)) / parameters.etaGrid(2))) * parameters.etaGrid(2);
names    = label_names(config);
subjects = {'sub-01', 'sub-02', 'sub-03'};
sessions = {'ses-1', 'ses-2'};
rows     = struct([]);
for iSession = 1:numel(sessions)
    for subject = subjects
        % constant-eta scan of every region (eta_spatial.eta_regions): median R1 per protocol and eta
        regionTable       = read_csv(fullfile(config.work, 'results', sprintf('eta_regions_%s_%s.csv', ...
            sessions{iSession}, subject{1})));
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
            % per protocol: voxels, B1+, the scan interpolated to the grid, and the medians of models ME, MB, M0 and eta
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
                sorted         = sortrows(constantRow, {'eta', 'n', 'median', 'median_B1'});
                medians(k, :)  = interp1(sorted.eta, sorted.median, min(max(etaGrid, sorted.eta(1)), sorted.eta(end)));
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
            [~, iEta096] = min(abs(etaGrid - cfg_eta(config)));
            name         = names(lab);
            % one row per session, subject and region; resid = regional eta minus the pooled line at its R1
            entry = struct('ses', sessions{iSession}, 'sub', subject{1}, 'label', lab, 'name', name, 'cat', ...
                category(name), ...
                'n', min(voxelCounts), 'b1', mean(B1Median), 'eta_reg', etaGrid(i), ...
                'eta_lo', min(etaGrid(within)), 'eta_hi', max(etaGrid(within)), ...
                'R1', mean(medians(:, i)), 'sd_min', sdMin, 'resid', etaGrid(i) ...
                - (intercept + slope * mean(medianME, 'omitnan')), ...
                'sd_ME', std(medianME, 'omitnan'), 'sd_MB', std(medianMB, 'omitnan'), 'sd_M0', std(medianM0, ...
                'omitnan'), ...
                'R1_ME', mean(medianME, 'omitnan'), 'etaME', mean(etaME, 'omitnan'), 'sd_at096', sd(iEta096));
            rows = [rows entry]; %#ok<AGROW>
        end
    end
end
% --- outputs: results/eta_regions_summary.csv and .txt ---
if options.Output
    writetable(struct2table(rows), fullfile(config.work, 'results', 'eta_regions_summary.csv'));
    writelines(summary_text(rows, intercept, slope), fullfile(config.work, 'results', 'eta_regions_summary.txt'));
end
end

function etaLine = cfg_eta(config)
% The constant eta of the analysis (0.96).
% the default eta (0.96)
etaLine = er1.io.analysis_config(config).eta;
end

function csvTable = read_csv(file)
% Region table with text columns as strings.
% region scan CSV with the text columns as strings
csvTable          = readtable(file, 'TextType', 'string', 'Delimiter', ',');
csvTable.model    = string(csvTable.model);
csvTable.protocol = string(csvTable.protocol);
end

function medianValue = first_median(medianTable, model, protocolName)
% First median of a model and protocol, NaN if there is none.
% median of a model row of one protocol (NaN when absent)
iRow = find(medianTable.model == model & medianTable.protocol == protocolName, 1);
if isempty(iRow)
    medianValue = NaN;
else
    medianValue = medianTable.median(iRow);
end
end

function names = label_names(config)
% Neuromorphometrics label names from SPM, plus the two whole-tissue pseudo-labels of eta_spatial.eta_regions.
% label index -> name label index -> name of the Neuromorphometrics atlas, plus the two whole-tissue labels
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
% region category by name: deep GM nuclei, WM, cerebellum, brainstem, other; else cerebral cortex
lowerName = lower(name);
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
output  = strings(0, 1);
% per session: lines through the region fits, a row per category, and the deep GM regions
cats = {'tissue', 'cerebral cortex', 'cerebral WM', 'cerebellar cortex', 'cerebellar WM', 'thalamus', 'caudate', ...
    'putamen', 'pallidum', 'ventral DC', 'brainstem', 'other deep GM'};
for session = {'ses-1', 'ses-2'}
    sessionRows = rows(strcmp({rows.ses}, session{1}));
    if isempty(sessionRows)
        continue
    end
    %#ok<AGROW>
    output(end + 1) = sprintf('%s: %d region fits (%d subjects)', session{1}, numel(sessionRows), ...
        numel(unique({sessionRows.sub})));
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
        output(end + 1) = sprintf(['  %-18s n=%3d  R1 %.3f  eta_reg %.3f  resid median %+.4f [%+.3f %+.3f]  ' ...
            'SD_M0 %5.1f  SD_MB %5.1f  SD_ME %5.1f  SDmin %5.1f  B1 %.2f  etaME %.3f'], ...
            categoryName{1}, numel(categoryRows), median([categoryRows.R1_ME]), median([categoryRows.eta_reg]), ...
            median([categoryRows.resid]), min([categoryRows.resid]), ...
            max([categoryRows.resid]), median([categoryRows.sd_M0]) * 1e3, median([categoryRows.sd_MB]) ...
            * 1e3, median([categoryRows.sd_ME]) * 1e3, ...
            median([categoryRows.sd_min]) * 1e3, median([categoryRows.b1]), median([categoryRows.etaME])); %#ok<AGROW>
    end
    for row = sessionRows
        if ismember(row.cat, {'pallidum', 'putamen', 'tissue', 'ventral DC', 'caudate', 'thalamus'})
            output(end + 1) = sprintf(['    %s %-28s R1 %.3f eta_reg %.3f [%.3f %.3f] R1_ME %.3f line %.3f ' ...
                'resid %+.3f SD_ME %.1f SDmin %.1f'], row.sub, row.name, row.R1, row.eta_reg, row.eta_lo, ...
                row.eta_hi, ...
                row.R1_ME, intercept + slope * row.R1_ME, row.resid, row.sd_ME * 1e3, row.sd_min * 1e3); %#ok<AGROW>
        end
    end
end
end
