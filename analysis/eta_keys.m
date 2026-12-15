function keys = eta_keys(config)
%ETA_KEYS Eta paper: every result number of the manuscript as a key (\atr{eta/...}), and the generated tables.
%   keys = eta_keys(config) reads the result files of the pipeline and the analyses and results/eta_line.json,
%   derives the numbers that the text, the tables and the captions quote (ranges over subjects, protocols and
%   tissues, differences, ratios) and writes them as \atrset lines; it writes no keys the paper does not use.
%   Qualitative statements of the text that rest on these numbers (an ordering, "in all subjects") are checked; a
%   failed check is listed in the claims file and printed as a warning, so the text can be corrected.
%   Ranges: <key>/min, <key>/max and <key>/range ("a--b", or "a" when both round to the same value).
%
%   Reads:  results/*.json, *.csv, *.mat, *.txt of the eta pipeline; results/eta_line.json, config/analysis.json,
%   config/literature.json
%   Writes: tex/keys_eta.tex; tables/tab_eta_sd.tex, tab_eta_medians_M0.tex, tab_eta_medians_ME.tex,
%           tab_eta_protocols.tex; results/eta_keys_claims.txt
%
%   See also eta_numbers, collect_keys, er1.tex.write_keys.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = er1_setup()
end
resultsFolder = fullfile(config.work, 'results');
readJson      = @(fileName) jsondecode(fileread(fullfile(resultsFolder, fileName)));
K             = cell(0, 2);
claims        = strings(0, 1);
    function put_key(key, value)
        K(end + 1, :) = {['eta/' key], char(value)};
    end
    function put_num(key, value, decimals)
        put_key(key, er1.tex.num(value, decimals));
    end
    function put_signed(key, value, decimals)
        formatted = er1.tex.num(value, decimals);
        if round(value, decimals) > 0
            formatted = ['+' formatted];
        elseif round(value, decimals) == 0
            formatted = er1.tex.num(0, decimals);
        end
        put_key(key, formatted);
    end
    function put_range(key, values, decimals, signed)
        if nargin < 4
            signed = false;
        end
        values = values(isfinite(values));
        if signed
            put_signed([key '/min'], min(values), decimals);
            put_signed([key '/max'], max(values), decimals);
        else
            put_num([key '/min'], min(values), decimals);
            put_num([key '/max'], max(values), decimals);
        end
        if strcmp(K{end - 1, 2}, K{end, 2})
            put_key([key '/range'], K{end, 2});
        else
            put_key([key '/range'], [K{end - 1, 2} '--' K{end, 2}]);
        end
    end
    function claim(isSupported, text)
        claims(end + 1) = sprintf('%s  %s', string(isSupported), text);
        if ~isSupported
            warning('eta:claim', 'Claim not supported: %s', text);
        end
    end

subjects     = {'sub_01', 'sub_02', 'sub_03'};
protocols900 = {'A900', 'B900', 'C900', 'D900', 'E900'};
protocols600 = {'C600', 'A600', 'B600'};
tissues      = {'GM', 'WM', 'CSF'};
numbers      = readJson('eta_numbers.json');
medians      = @(subject, session, protocolName, model, ...
    tissue) numbers.medians.(subject).(session).(protocolName).(model).(tissue);
sdOf     = @(subject, set, model, tissue) numbers.sd.(subject).(set).(model).(tissue).sd;

%% cross-protocol spread and SDs (eta_numbers)
put_range('span/WM/M0', cellfun(@(subject) spread(cellfun(@(protocolName) medians(subject, 'ses1', protocolName, ...
    'M0', 'WM'), protocols900)), subjects), 3);
lowest  = true;
highest = true;
for subject = subjects
    wmMedians = cellfun(@(protocolName) medians(subject{1}, 'ses1', protocolName, 'M0', 'WM'), protocols900);
    lowest    = lowest && wmMedians(1) == min(wmMedians);
    highest   = highest && wmMedians(5) == max(wmMedians);
end
claim(lowest && highest, 'M0 WM: A900 lowest and E900 highest in all subjects (0.9 mm)');
sets = {'ses1_0p9', {'M0', 'MB', 'MT', 'ME'}; 'ses2_0p6', {'M0', 'MB', 'ME'}};
for k = 1:size(sets, 1)
    for model = sets{k, 2}
        for tissue = {'GM', 'WM'}
            subjectSds = cellfun(@(subject) sdOf(subject, sets{k, 1}, model{1}, tissue{1}), subjects);
            put_range(sprintf('sd/%s/%s/%s', sets{k, 1}, tissue{1}, model{1}), subjectSds, 3);
        end
    end
end
fold = @(subjectAnchors, B1Values, tissue) cellfun(@(subject) sdOf(subject, 'ses1_0p9', subjectAnchors, ...
    tissue) / sdOf(subject, 'ses1_0p9', B1Values, tissue), subjects);
put_range('fold/MB_ME/WM', fold('MB', 'ME', 'WM'), 1);   % one decimal, as Table S1
put_range('fold/M0_ME/WM', fold('M0', 'ME', 'WM'), 0);

%% Table 1 (SDs) and Table S2 (medians)
rows   = {};
labels = {'M0', '\model{\Bnom}{\etaN{96}}'; 'MB', '\model{\Bcorr}{\etaN{96}}'; ...
    'MT', '\model{\Bcorr}{\etaT}'; 'ME', '\model{\Bcorr}{\etaR}'};   % notation macros of the eta paper
for k = 1:4
    model = labels{k, 1};
    cells = {};
    for setT = {'ses1_0p9', 'GM'; 'ses1_0p9', 'WM'; 'ses2_0p6', 'GM'; 'ses2_0p6', 'WM'}'
        if isfield(numbers.sd.sub_01.(setT{1}), model)
            cells{end + 1} = strjoin(arrayfun(@(i) er1.tex.num(1000 * sdOf(subjects{i}, setT{1}, model, setT{2}), ...
                1), ...
                1:3, 'UniformOutput', false), '/'); %#ok<AGROW>
        else
            cells{end + 1} = '---'; %#ok<AGROW>
        end
    end
    rows{end + 1} = strjoin([labels(k, 2), cells], ' & '); %#ok<AGROW>
end
er1.tex.write_table(fullfile(config.work, 'tables', 'tab_eta_sd.tex'), rows, 'eta_keys');
order = {'ses1', 'A900', '\prot{A}{900}'; 'ses1', 'B900', '\prot{B}{900}'; 'ses1', 'C900', '\prot{C}{900}'; ...
    'ses1', 'D900', '\prot{D}{900}'; 'ses1', 'E900', '\prot{E}{900}'; ...
    'sd', 'ses1_0p9', 'SD (\prot{A}{900}--\prot{E}{900})'; ...
    '', '', ''; 'ses2', 'A600', '\prot{A}{600}'; 'ses2', 'B600', '\prot{B}{600}'; 'ses2', 'C600', '\prot{C}{600}'; ...
    'sd', 'ses2_0p6', 'SD (\prot{A}{600}--\prot{C}{600})'; ...
    '', '', ''; 'ses1', 'C900', '\prot{C}{900}, \SI{0.9}{\milli\metre} session'; ...
    'ses1', 'C900Normal', '\prot{C}{900} Normal, \SI{0.9}{\milli\metre} session'; ...
    'ses2', 'C900', '\prot{C}{900}, \SI{0.6}{\milli\metre} session'};
for model = {'M0', 'ME'}                             % one table per model: Tables S1 (M0) and S2 (ME)
    rows = {};
    for k = 1:size(order, 1)
        switch order{k, 1}
            case ''
                rows{end + 1} = '\midrule'; %#ok<AGROW>
                continue
            case 'sd'
                sdCells = cellfun(@(subject) {sprintf('\\textit{%.3f}', sdOf(subject, order{k, 2}, model{1}, 'GM')), ...
                    sprintf('\\textit{%.3f}', sdOf(subject, order{k, 2}, model{1}, ...
                    'WM'))}, subjects, 'UniformOutput', false);
                rows{end + 1} = ['\addlinespace[2pt] \textit{' order{k, 3} '}']; %#ok<AGROW>
                rows{end} = strjoin([rows(end), [sdCells{:}]], ' & ');
                continue
        end
        medianCells = cellfun(@(subject) ...
            {sprintf('%.3f', medians(subject, order{k, 1}, order{k, 2}, model{1}, 'GM')), ...
            sprintf('%.3f', medians(subject, order{k, 1}, order{k, 2}, model{1}, 'WM'))}, ...
            subjects, 'UniformOutput', false);
        rows{end + 1} = strjoin([order(k, 3), [medianCells{:}]], ' & '); %#ok<AGROW>
    end
    er1.tex.write_table(fullfile(config.work, 'tables', sprintf('tab_eta_medians_%s.tex', model{1})), rows, 'eta_keys');
end

%% tissue eta (anchors of eta_fit.eta_scan) and the eta(R1) line (eta_fit.eta_line)
anchors = readtable(fullfile(resultsFolder, 'eta_anchors_ses-1.csv'), 'TextType', 'string');
for tissue = tissues
    tissueEtas = anchors.eta(anchors.tissue == tissue{1});
    put_range(sprintf('tissue/%s', tissue{1}), tissueEtas, 2);
    put_num(sprintf('tissue/%s/mean', tissue{1}), mean(tissueEtas), 2);
    for i = 1:3
        put_num(sprintf('tissue/%s/s%d', tissue{1}, i), tissueEtas(i), 3);
    end
end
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
literature = er1.io.literature(config);                    % config/literature.json
beta0      = literature.callaghan2015.beta0;                    % R1 of macromolecule-free water (Callaghan et al. 2015)
put_num('line/atb0', lineFit.pooled.intercept + lineFit.pooled.slope * beta0, 3);

%% eta per B1+ bin (eta_checks.eta_vs_b1) and the pulse amplitude
vsB1           = load(fullfile(resultsFolder, 'eta_vs_b1_ses-1.mat'));
vsB1Parameters = er1.io.analysis_config(config).etaVsB1;
B1Used         = [];
for iTissue = 1:numel(vsB1.tissues)                      % GM, WM (and CSF); b1span from GM and WM only
    etaValue = [];
    B1Values = [];
    for iSubject = 1:3                                 % as Figure 3a: range of the smoothed curves over the bins used
        [~, etaSmooth, x] = er1.util.eta_vs_b1_smooth(vsB1, iSubject, iTissue, vsB1Parameters);
        etaValue          = [etaValue, etaSmooth(isfinite(etaSmooth))]; %#ok<AGROW>
        B1Values          = [B1Values, x]; %#ok<AGROW>
    end
    put_range(sprintf('vsb1/%s/eta', vsB1.tissues{iTissue}), etaValue, 3);
    put_range(sprintf('vsb1/%s/b1', vsB1.tissues{iTissue}), B1Values, 2);
    if ismember(vsB1.tissues{iTissue}, {'GM', 'WM'})
        B1Used = [B1Used, B1Values]; %#ok<AGROW>
    end
end
put_num('vsb1/b1span', 100 * (max(B1Used) - min(B1Used)), 0);
differences = [];
for subject = subjects
    for model = {'M0', 'MB', 'ME'}
        for tissue = {'GM', 'WM'}
            differences(end + 1) = medians(subject{1}, 'ses1', 'C900Normal', model{1}, tissue{1}) ...
                - medians(subject{1}, 'ses1', 'C900', model{1}, ...
                tissue{1}); %#ok<AGROW>
        end
    end
end
put_range('pulse/diff', differences, 3, true);

%% constant-eta sweep (eta_checks.eta_sweep, subject 2) and sensitivities
sweep   = readtable(fullfile(resultsFolder, 'atr_eta_sweep_ses-1_sub-02.csv'), 'TextType', 'string', ...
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
fitAll = zeros(3, 2);
for iSubject = 1:3
    sweepSubject = readtable(fullfile(resultsFolder, sprintf('atr_eta_sweep_ses-1_sub-%02d.csv', iSubject)), ...
        'TextType', ...
        'string', ...
        'VariableNamingRule', 'preserve');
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
etaFine      = linspace(etas(1), etas(end), 1601);
sdDifference = interp1(etas, sdGm - sdWm, etaFine);
% the crossing between the two minima
sdDifference(etaFine < min(etas(iGm), etas(iWm)) | etaFine > max(etas(iGm), etas(iWm))) = Inf;
[~, iCross] = min(abs(sdDifference));
sdCross     = interp1(etas, sdGm, etaFine(iCross));
put_num('sweep/cross/eta', etaFine(iCross), 2);
put_num('sweep/cross/sd', sdCross, 3);
put_range('sweep/cross/fold', [sdCross / minGm, sdCross / minWm], 1);
sensitivity      = readJson('eta_sensitivity.json');
sensitivityWm900 = cellfun(@(protocolName) sensitivity.ses1.(protocolName).WM, protocols900);
put_num('deta/ratio/WM', max(sensitivityWm900) / min(sensitivityWm900), 1);
claim(sensitivityWm900(1) == min(sensitivityWm900) && sensitivityWm900(5) == max(sensitivityWm900), ...
    'dR1/deta in WM: A900 lowest, E900 highest');

%% voxel-wise eta map (eta_spatial.eta_map, figS5, eta_csf_fraction)
csfFraction   = readJson('eta_csf_fraction_ses-1.json');
lateralExcess = cellfun(@(subject) csfFraction.(subject).GM.lateral.csf_lt2.median ...
    - csfFraction.(subject).GM.interior.csf_lt2.median, subjects);
claim(all(lateralExcess > 0), 'GM eta higher at the lateral surface than in the interior (CSF < 2 %)');
mapSummary = fileread(fullfile(resultsFolder, 'eta_map_ses-1.txt'));
for tissue = {'GM', 'WM'}
    tokens        = regexp(mapSummary, [tissue{1} ' ([0-9.]+) \['], 'tokens');
    tissueMedians = cellfun(@(match) str2double(match{1}), tokens);
    put_range(sprintf('map/median/%s', tissue{1}), tissueMedians, 3);
end

%% leave one protocol out (eta_checks.leave_one_out) and between subjects (eta_fit.eta_scan)
leaveOneOut = readtable(fullfile(resultsFolder, 'eta_loo_ses-1.csv'), 'TextType', 'string');
for tissue = tissues
    for model = 0:2
        etaValue = leaveOneOut.error(leaveOneOut.tissue == tissue{1} & leaveOneOut.model == model);
        put_num(sprintf('loo/rms/%s/m%d', tissue{1}, model), sqrt(mean(etaValue .^ 2)), 3);
    end
end
selected = @(protocolName, tissue, ...
    model) leaveOneOut.error(leaveOneOut.left_out == protocolName & leaveOneOut.tissue == tissue ...
    & leaveOneOut.model == model);
put_range('loo/E900/WM/m2abs', abs(selected("E900", "WM", 2)), 3);
put_num('loo/E900/WM/m0abs', abs(mean(selected("E900", "WM", 0))), 2);
leaveOneOutCsf = leaveOneOut(leaveOneOut.tissue == "CSF" & leaveOneOut.model == 2, :);
[~, iWorst]    = max(abs(leaveOneOutCsf.error));
claim(leaveOneOutCsf.subject(iWorst) == "sub-01" && leaveOneOutCsf.left_out(iWorst) == "E900", ...
    'largest CSF error with tissue eta: subject 1, E900');
put_num('loo/s1/E900/CSF/eta', ...
    leaveOneOut.eta(leaveOneOut.subject == "sub-01" & leaveOneOut.left_out == "E900" & leaveOneOut.tissue == "CSF" ...
    & leaveOneOut.model == 2), 2);
summaryText = fileread(fullfile(resultsFolder, 'eta_anchors_ses-1.txt'));
tokens      = regexp(summaryText, '(GM|WM) own ([0-9.]+) others ([0-9.]+)', 'tokens');
sdPairs     = cellfun(@(match) str2double(match(2:3)), tokens, 'UniformOutput', false);
sdPairs     = vertcat(sdPairs{:});
put_num('loso/GMWM/increase/max', max(sdPairs(:, 2) - sdPairs(:, 1)), 4);

%% 0.6 mm session (eta_numbers)
medianME     = @(subject, protocolName, tissue) medians(subject, 'ses2', protocolName, 'ME', tissue);
differenceCA = cellfun(@(subject) abs(medianME(subject, 'C600', 'WM') - medianME(subject, 'A600', 'WM')), subjects);
put_num('ses2/CA/WM/max', max(differenceCA), 3);
differenceC900 = cellfun(@(subject) max(abs([medianME(subject, 'C900', 'GM') - mean([medianME(subject, 'C600', ...
    'GM'), medianME(subject, 'A600', 'GM')]), ...
    medianME(subject, 'C900', 'WM') - mean([medianME(subject, 'C600', 'WM'), medianME(subject, 'A600', ...
    'WM')])])), subjects);
put_num('ses2/C900vsCA/max', max(differenceC900), 3);
offsetB600 = cellfun(@(subject) [medianME(subject, 'B600', 'GM') - mean([medianME(subject, 'C600', 'GM'), ...
    medianME(subject, 'A600', 'GM')]), ...
    medianME(subject, 'B600', 'WM') - mean([medianME(subject, 'C600', 'WM'), medianME(subject, 'A600', ...
    'WM')])], subjects, 'UniformOutput', false);
put_range('ses2/B600offset', [offsetB600{:}], 3);
% B600 against the mean of A600 and C600 with B1+ = 1 and eta(R1) (model M0E, no_b1_test): isolates the B1+ correction
noB1      = readJson('no_b1_test.json');
offsetM0E = cellfun(@(subject) max(abs(arrayfun(@(tissue) noB1.(subject).ses2.B600.median.M0E.(tissue{1}) - ...
    mean([noB1.(subject).ses2.A600.median.M0E.(tissue{1}), ...
    noB1.(subject).ses2.C600.median.M0E.(tissue{1})]), {'GM', 'WM'}))), subjects);
put_num('ses2/B600offset/M0E/max', max(offsetM0E), 3);
% B1+ error of the Sa2RAGE level that the B600 offset implies: offset / -(s_B600 - mean(s_A600, s_C600)), with
% s = dR1/dln(B1+) at each subject's GM and WM median (b1_source.b1_source_numbers, sensTissue); a map too low by e
% shifts R1 by -s e
if isfile(fullfile(resultsFolder, 'b1source_600.json'))
    b1Source600 = readJson('b1source_600.json');
    B1Error     = [];
    for i = 1:3
        tissuePair = {'GM', 'WM'};
        for k = 1:2
            entry        = b1Source600.sensTissue.(subjects{i}).(tissuePair{k});
            sensitivityDifference = -(entry.B600 - mean([entry.A600, entry.C600]));
            B1Error(end + 1) = 100 * offsetB600{i}(k) / sensitivityDifference; %#ok<AGROW>
        end
    end
    put_range('ses2/B600offset/b1err', B1Error, 0);
end

%% Sa2RAGE repeat (sa2rage_pair)
sa2ragePair = readJson('sa2rage_pair_ses-2.json');
put_range('sa2rage/lower', cellfun(@(subject) 100 * (1 - sa2ragePair.(subject).coregistered.ratio), subjects), 1);

%% atlas regions (eta_spatial.eta_regions, regions_analysis)
regions = readtable(fullfile(resultsFolder, 'eta_regions_summary.csv'), 'TextType', 'string');
nuclei  = ["thalamus", "caudate", "putamen", "pallidum"];
for entry = {'ses-1', 'ses1'; 'ses-2', 'ses2'}'
    sessionRows = regions(regions.ses == entry{1}, :);
    prefix      = ['regions/' entry{2}];
    put_num([prefix '/n'], height(sessionRows), 0);
    fit          = sessionRows(~ismember(sessionRows.cat, ["tissue", "other"]), :);       % as regions_analysis
    protocolName = polyfit(fit.R1_ME, fit.eta_reg, 1);
    put_num([prefix '/a'], protocolName(2), 3);
    put_num([prefix '/negb'], -protocolName(1), 3);
    correlation = corrcoef(fit.R1_ME, fit.eta_reg);
    put_signed([prefix '/r'], correlation(1, 2), 2);
    noBackground  = fit(~ismember(fit.cat, ["pallidum", "putamen", "ventral DC", "caudate"]), :);
    pNoBackground = polyfit(noBackground.R1_ME, noBackground.eta_reg, 1);
    put_num([prefix '/noBG/a'], pNoBackground(2), 3);
    put_num([prefix '/noBG/negb'], -pNoBackground(1), 3);
    regLine.(entry{2}) = pNoBackground;
    categoryMedian     = @(match, colour) median(sessionRows.(colour)(sessionRows.cat == match));
    put_range([prefix '/nuclei/resid'], arrayfun(@(match) categoryMedian(match, 'resid'), nuclei), 3);
    put_num([prefix '/nuclei/resid/approx'], median(arrayfun(@(match) categoryMedian(match, 'resid'), nuclei)), 2);
    for match = ["pallidum", "thalamus", "ventral DC"]
        put_signed(sprintf('%s/%s/resid', prefix, strrep(match, ' ', '')), categoryMedian(match, 'resid'), 3);
    end
    if strcmp(entry{1}, 'ses-1')
        put_range([prefix '/nuclei/dR1pct'], 100 * arrayfun(@(match) median((sessionRows.R1(sessionRows.cat ...
            == match) - sessionRows.R1_ME(sessionRows.cat == match)) ./ ...
            sessionRows.R1_ME(sessionRows.cat == match)), nuclei), 0);
        cerebellar = ["cerebellar cortex", "cerebellar WM", "brainstem"];
        put_range([prefix '/cerebellum/sdmin'], arrayfun(@(match) categoryMedian(match, 'sd_min'), cerebellar), 3);
        R1Middle = median(noBackground.R1_ME);
    end
end
put_signed('regions/ses2/offset', polyval(regLine.ses2, R1Middle) - polyval(regLine.ses1, R1Middle), 3);

%% proton density (pd_analyses.pd_models)
for entry = {'ses-1', 'ses1'; 'ses-2', 'ses2'}'
    pdData = readJson(sprintf('pd_models_%s.json', entry{1}));
    names  = protocols900;
    if strcmp(entry{1}, 'ses-2')
        names = {'A600', 'B600', 'C600'};
    end
    for model = {'M0', 'MB', 'ME'}
        pdOf = @(subject, n, tissue) pdData.([subject '_' n]).(model{1}).PD(tissue);
        for tissue = {'WM', 2; 'CSF', 3}'
            meanSd = mean(cellfun(@(subject) std(cellfun(@(n) pdOf(subject, n, tissue{2}), names), 1), subjects));
            put_num(sprintf('pd/%s/%s/%s/sd', entry{2}, model{1}, tissue{1}), meanSd, 3);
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
        e900Highest = all(cellfun(@(subject) find(cellfun(@(n) pdData.([subject '_' n]).M0.PD(3), names) == ...
            max(cellfun(@(n) pdData.([subject '_' n]).M0.PD(3), names))) == 5, subjects));
        claim(e900Highest, 'M0: E900 gives the highest CSF/GM PD in all subjects');
    end
end

%% MTV (pd_analyses.pd_mtv_regions)
mtSummary = fileread(fullfile(resultsFolder, 'pd_mtv_regions_s10.txt'));
put_num('mtv/n', str2double(regexp(mtSummary, '(\d+) regions', 'tokens', 'once')), 0);
tokens = regexp(mtSummary, 'R1: r = (-?[0-9.]+), RMS resid ([0-9.]+)', 'tokens', 'once');
put_signed('mtv/R1/r', str2double(tokens{1}), 2);
tokens = regexp(mtSummary, 'MTV: r = (-?[0-9.]+), RMS resid ([0-9.]+)', 'tokens', 'once');
put_signed('mtv/MTV/r', str2double(tokens{1}), 2);

%% noise (nlm_0p9_test at 0.9 mm)
nlmTest = readJson('nlm_0p9_test.json');
put_range('noise/A900', cellfun(@(subject) nlmTest.(subject).A900.fdRatio, subjects), 1);
rise         = [];
riseProtocol = strings(0);
for subject = subjects
    for protocolName = {'A900', 'B900', 'C900', 'E900'}
        %#ok<AGROW>
        rise(end + 1) = nlmTest.(subject{1}).(protocolName{1}).ME.WM(2) ...
            - nlmTest.(subject{1}).(protocolName{1}).ME.WM(1);
        riseProtocol(end + 1) = protocolName{1}; %#ok<AGROW>
    end
end
put_num('nlm09/rise/max', max(rise), 3);
claim(riseProtocol(rise == min(rise)) == "E900" && riseProtocol(rise == max(rise)) == "A900", ...
    'NLM 0.9 mm: smallest rise E900, largest A900');

%% Discussion: bias of eta = 0.96, bound-pool fraction, iron
bias        = struct('WM', [], 'GM', [], 'CSF', []);
biasPercent = bias;
for subject = subjects
    for entry = {'ses1', protocols900; 'ses2', protocols600}'
        for protocolName = entry{2}
            for tissue = tissues
                subjectAnchors = medians(subject{1}, entry{1}, protocolName{1}, 'MB', tissue{1});
                B1Values       = medians(subject{1}, entry{1}, protocolName{1}, 'ME', tissue{1});
                bias.(tissue{1})(end + 1) = subjectAnchors - B1Values;
                biasPercent.(tissue{1})(end + 1) = 100 * (subjectAnchors - B1Values) / B1Values;
            end
        end
    end
end
put_range('bias/WM', bias.WM, 2);
put_range('bias/WM/pct', biasPercent.WM, 0);
put_range('bias/GM', bias.GM, 2);
put_range('bias/GM/pct', biasPercent.GM, 0);
put_num('bias/CSF/pctmax', max(abs(biasPercent.CSF)), 0);
eta0 = mean(anchors.eta(anchors.tissue == "CSF"));
put_num('pool/eta0', eta0, 2);
% bound-pool saturation s from f (eta0 + s) = eta0 - eta, with the macromolecular proton fraction f from qMT at 3 T
% (Yarnykh 2012, 2016); computed from the unrounded anchors, s is sensitive to eta0 - eta (ds = d(eta0 - eta) / f)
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
beta2  = literature.callaghan2015.beta2;                    % R1 per unit R2* [s^-1 / s^-1] (Callaghan et al. 2015)
% R2* of the pallidum minus cortex [s^-1] (Barbosa 2015, Weiskopf 2013)
dR2Star = literature.pallidumR2star.excess;
put_range('iron/deta', -lineFit.pooled.slope * beta2 * dR2Star, 3);

%% slab profile (eta_spatial.slab_profile)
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
sidecarOf      = @(session, datatype, name) jsondecode(fileread(fullfile(config.data, 'sub-01', session, datatype, ...
    name)));
mp2rageSidecar = @(session, acquisition, k) sidecarOf(session, 'anat', ...
    sprintf('sub-01_%s_acq-%s_inv-%d_MP2RAGE.json', session, acquisition, k));
series = {'ses-1', 'A900', '\prot{A}{900}'; 'ses-1', 'B900', '\prot{B}{900}'; 'ses-1', 'C900', '\prot{C}{900}'; ...
    'ses-1', 'D900', '\prot{D}{900}'; 'ses-1', 'E900', '\prot{E}{900}'; ...
    'ses-1', 'C900Normal', '\prot{C}{900} Normal$^a$'; 'ses-2', 'C900', '\prot{C}{900} repeat$^b$'; ...
    'ses-2', 'A600', '\prot{A}{600}'; 'ses-2', 'B600', '\prot{B}{600}'; 'ses-2', 'C600', '\prot{C}{600}'; ...
    'ses-1', '', 'Sa2RAGE$^c$'};
rows = {};
for i = 1:size(series, 1)
    if isempty(series{i, 2})
        subjectAnchors = sidecarOf('ses-1', 'fmap', 'sub-01_ses-1_flip-1_inv-1_TB1SRGE.json');
        B1Values       = sidecarOf('ses-1', 'fmap', 'sub-01_ses-1_flip-2_inv-2_TB1SRGE.json');
        flipSumSquared = '---';
        sweepSd        = '---';
    else
        subjectAnchors = mp2rageSidecar(series{i, 1}, series{i, 2}, 1);
        B1Values       = mp2rageSidecar(series{i, 1}, series{i, 2}, 2);
        flipSumSquared = sprintf('%g', subjectAnchors.FlipAngle^2 + B1Values.FlipAngle^2);
        session        = strrep(series{i, 1}, '-', '');
        source         = sensitivity;
        if any(i == [6 7])                       % repeat series: separate sweep (eta_checks.eta_sweep Repeats)
            source = sensitivity.repeats;
        end
        if isfield(source, session) && isfield(source.(session), series{i, 2})
            differences = source.(session).(series{i, 2});
            sweepSd     = sprintf('%s/%s', er1.tex.num(differences.GM, 3), er1.tex.num(differences.WM, 3));
        else
            sweepSd = '---';
        end
    end
    voxel = mean(subjectAnchors.FieldOfView_mm(:)' ./ subjectAnchors.AcquisitionMatrix(:)');
    rows{end + 1} = strjoin({series{i, 3}, sprintf('%.1f', voxel), ...
        sprintf('%g', subjectAnchors.RepetitionTimePreparation), ...
        sprintf('%g/%g', 1000 * subjectAnchors.InversionTime, 1000 * B1Values.InversionTime), ...
        sprintf('%g/%g', subjectAnchors.FlipAngle, B1Values.FlipAngle), ...
        flipSumSquared, sprintf('%d', subjectAnchors.NumberShots), ...
        sprintf('%.2f/%.2f', 1000 * subjectAnchors.RepetitionTimeExcitation, 1000 * subjectAnchors.EchoTime), ...
        sprintf('%.0f', 1 / (2 * subjectAnchors.AcquisitionMatrix(1) * subjectAnchors.DwellTime)), ...
        sprintf('%d:%02d', floor(subjectAnchors.TotalScanTime / 60), mod(subjectAnchors.TotalScanTime, 60)), ...
        sweepSd}, ' & '); %#ok<AGROW>
    if any(i == [7 10])
        rows{end + 1} = '\midrule'; %#ok<AGROW>
    end
end
er1.tex.write_table(fullfile(config.work, 'tables', 'tab_eta_protocols.tex'), rows, 'eta_keys');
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
% Theory: where in k-space the fast (MT) recovery ends, worst case over the eta protocols
% TI is to the k-space centre; linear partition order with partial
% Fourier, so the centre is excitation NumberShots - nPartitions/2 (ses-1 C900/E900:
% centre partition 48 of 144, echo spacing 7.255 ms). The fast recovery
% is over (apparent T1 within 5 %) at the upper minimum TI of van Gelderen et al. 2016.
tFast         = 1e-3 * max(literature.vangelderen2016.minTI_ms);
protocolNames = {'ses-1', 'A900'; 'ses-1', 'B900'; 'ses-1', 'C900'; 'ses-1', 'D900'; 'ses-1', 'E900'; ...
    'ses-2', 'A600'; 'ses-2', 'B600'; 'ses-2', 'C600'};
nLate     = inf;
kFraction = inf;
for i = 1:size(protocolNames, 1)
    subjectAnchors = mp2rageSidecar(protocolNames{i, 1}, protocolNames{i, 2}, 1);
    nPartitions    = subjectAnchors.AcquisitionMatrix(3);
    assert(subjectAnchors.NumberShots - nPartitions / 2 == round(nPartitions * (subjectAnchors.PartialFourier ...
        - 0.5)), 'centre excitation');
    % excitations between end of fast recovery and centre
    nExcitations = (subjectAnchors.InversionTime - tFast) / subjectAnchors.RepetitionTimeExcitation;
    if nExcitations < nLate
        nLate     = nExcitations;
        kFraction = nExcitations / (nPartitions / 2);
        tiShort   = subjectAnchors.InversionTime;
    end
end
put_num('kspace/TI1', 1000 * tiShort, 0);
put_key('kspace/nexcLate', sprintf('%d', floor(nLate)));               % conservative: at least this many
put_key('kspace/kfrac', sprintf('%d', floor(100 * kFraction)));            % partitions beyond this % of k_max
put_num('acq/channels', sidecar900.ReceiveCoilChannels, 0);
put_num('acq/fatnav', sidecar900.Reconstruction.FatNavResolution_mm, 0);

%% where the 0.6 mm protocols still disagree; MP2RAGE-derived B1+ (b1_source.b1_source_numbers, fig_maps.b1_source_maps)
if isfile(fullfile(resultsFolder, 'b1source_600.json'))
    b1SourceSummary = readJson('b1source_600.json');
    sessionRows     = @(getter) cellfun(@(subject) getter(b1SourceSummary.(subject)), subjects);
    put_num('b1src/top', b1SourceSummary.topPct, 0);
    put_range('b1src/shareB/sa2', 100 * sessionRows(@(entry) entry.sa2.share(2)), 0);
    put_range('b1src/BA/sa2', sessionRows(@(entry) entry.sa2.BA), 3);
    put_range('b1src/BA/mp2', sessionRows(@(entry) entry.mp2.BA), 3);
    put_range('b1src/sdTop/sa2', sessionRows(@(entry) entry.sa2.sdTop), 3);
    put_range('b1src/sdTop/mp2', sessionRows(@(entry) entry.mp2.sdTop), 3);
    put_num('b1src/sdAll/sub03/sa2', b1SourceSummary.sub_03.sa2.sdAll, 4);
    put_num('b1src/sdAll/sub03/mp2', b1SourceSummary.sub_03.mp2.sdAll, 4);
    put_range('b1src/b1Top', sessionRows(@(entry) entry.b1Top), 2);
    put_range('b1src/b1All', sessionRows(@(entry) entry.b1All), 2);
    put_signed('b1src/sens/A600', b1SourceSummary.sens.A600, 2);
    put_signed('b1src/sens/B600', b1SourceSummary.sens.B600, 2);
    put_signed('b1src/sens/C600', b1SourceSummary.sens.C600, 2);
    claim(all(sessionRows(@(entry) entry.sa2.share(2)) > sessionRows(@(entry) max(entry.sa2.share([1 3])))), ...
        'b1src: B600 carries the largest share of the variance in the top-SD voxels, all subjects (Sa2RAGE B1+)');
    claim(all(sessionRows(@(entry) entry.mp2.BA) < sessionRows(@(entry) entry.sa2.BA)) ...
        && all(sessionRows(@(entry) entry.mp2.BA) > 0), ...
        'b1src: B600 - A600 smaller with MP2RAGE B1+, all subjects');
    claim(all(sessionRows(@(entry) entry.sa2.CA) < 0) && all(sessionRows(@(entry) entry.mp2.CA) < 0), ...
        'b1src: C600 below A600 with either map, all subjects');
    claim(sign(b1SourceSummary.sens.C600) == sign(b1SourceSummary.sens.B600) && abs(b1SourceSummary.sens.C600) ...
        < abs(b1SourceSummary.sens.B600) / 3, ...
        'b1src: C600 B1+ sensitivity has the sign of B600 and is much smaller');
    put_num('b1src/dip/radius', b1SourceSummary.dipRadius, 0);
    put_num('b1src/dip/pct', b1SourceSummary.dipPct, 0);
    for dipMap = {'sa2s6', 'mp2'}
        put_range(['b1src/dip/' dipMap{1} '/fracTop'], 100 * sessionRows(@(entry) entry.dip.(dipMap{1}).fracTop), 0);
        put_range(['b1src/dip/' dipMap{1} '/fracRest'], 100 * sessionRows(@(entry) entry.dip.(dipMap{1}).fracRest), 0);
    end
    excessSa2rage = sessionRows(@(entry) entry.dip.sa2s6.fracTop / entry.dip.sa2s6.fracRest);
    excessMp2rage = sessionRows(@(entry) entry.dip.mp2.fracTop / entry.dip.mp2.fracRest);
    claim(all(excessSa2rage > 2), ...
        ['b1src: smoothed Sa2RAGE drops > DipPct within DipRadius at least twice as frequent ', ...
         'in top-SD voxels, all subjects']);
    claim(all(excessSa2rage > excessMp2rage), ...
        'b1src: that excess is larger for Sa2RAGE (smoothed) than for the MP2RAGE-derived map, all subjects');
    dAll = sessionRows(@(entry) entry.mp2.sdAll - entry.sa2.sdAll);
    claim(isequal(dAll > 0, [false false true]), 'b1src: median SD rose with MP2RAGE B1+ in sub-03 only');
end

%% WM spread of the five 0.9 mm protocols, full model, in % of the mean (max - min; compared with Olsson et al.)
wmSpread = cellfun(@(subject) 100 * range(cellfun(@(protocolName) medians(subject, 'ses1', protocolName, 'ME', ...
    'WM'), protocols900)) / ...
    mean(cellfun(@(protocolName) medians(subject, 'ses1', protocolName, 'ME', 'WM'), protocols900)), subjects);
put_range('wmspread/900', wmSpread, 1);

%% cortex: change of the median cortical R1 by the B1+ correction with eta(R1) (ME - M0E), all subjects
%% (fig_maps.cortex)
cortexMedians = cell(1, 3);
for i = 1:3
    cortexJson       = jsondecode(fileread(fullfile(resultsFolder, sprintf('cortex_%s.json', strrep(subjects{i}, ...
        '_', '-')))));
    cortexMedians{i} = cortexJson.median;
end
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
    volumeJson  = jsondecode(fileread(fullfile(resultsFolder, sprintf('volume900_%s.json', strrep(subjects{i}, '_', ...
        '-')))));
    volumeSd{i} = volumeJson.medianSD;
end
put_range('volume/sd/M0', cellfun(@(v) v.M0, volumeSd), 3);
put_range('volume/sd/ME', cellfun(@(v) v.ME, volumeSd), 3);

%% WM T1 of the full model, 0.9 mm protocols, all subjects (ms, rounded to 10 ms)
T1Wm = 1000 ./ cell2mat(cellfun(@(subject) cellfun(@(protocolName) medians(subject, 'ses1', protocolName, 'ME', ...
    'WM'), protocols900), subjects, 'UniformOutput', ...
    false));
put_num('wmT1/ME/min', round(min(T1Wm), -1), 0);
put_num('wmT1/ME/max', round(max(T1Wm), -1), 0);

%% CAT12 cortical thickness: |mean thickness at eta 0.80 - at 0.96| of C900, per subject (cortex_maps.eta_thickness)
thickness  = jsondecode(fileread(fullfile(resultsFolder, 'eta_thickness.json')));
dThickness = zeros(1, 3);
for i = 1:3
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

function spreadValue = spread(values)
spreadValue = max(values) - min(values);
end

function [eMin, sdMin] = parabola_min(etaValues, sd)
% eta of minimal SD from a parabola fitted to SD^2 over the grid minimum and two points on each side (as in
% fig_curves.sweep), and the SD there.
etaValues = etaValues(:);
sd        = sd(:);
[~, iMin] = min(sd);
j         = max(1, min(numel(etaValues) - 4, iMin - 2)) + (0:4);
parabola  = polyfit(etaValues(j), sd(j) .^ 2, 2);
eMin      = -parabola(2) / (2 * parabola(1));
sdMin     = sqrt(max(polyval(parabola, eMin), 0));
end

function biasPercent = sa2rage_t1_bias(config, T1)
% Largest relative error [%] of the Sa2RAGE B1+ map for tissue of the given T1 when the look-up assumes T1 = 1 s,
% for true B1+ 0.7-1.3 (both sessions have the same Sa2RAGE protocol; session 1 is used).
protocol    = er1.io.sa2rage_protocol(config, 'ses-1');
[~, side]   = er1.io.recon_files(config, 'sub-01', protocol);
nPartitions = side.Matrix(3) * [side.PartialFourier.slice - 0.5, 0.5];
B1Grid      = (0.3:0.001:1.8)';
    function curveData = curve(T1Value)
        S = er1.model.mp2rage_signal(side.RepetitionTimePreparation_s, side.InversionTime_ms(:)' / 1e3, nPartitions, ...
            side.EchoSpacing_ms / 1e3, B1Grid * side.FlipAngle_deg(:)', ones(size(B1Grid)) / T1Value, ...
            -er1.model.sa2rage_saturation_mz(B1Grid, 0, 2e-3, 125));
        curveData = er1.model.contrasts(S(:, 1), S(:, 2));
    end
atrAtT1            = curve(1);
inWindow           = B1Grid > 0.6 & B1Grid < 1.4;
[atrSorted, order] = sort(atrAtT1(inWindow));
B1Window           = B1Grid(inWindow);
B1True             = (0.7:0.01:1.3)';
B1Mapped           = interp1(atrSorted, B1Window(order), interp1(B1Grid, curve(T1), B1True));
biasPercent        = max(abs(100 * (B1Mapped ./ B1True - 1)));
end

