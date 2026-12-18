function report = reproduce(options)
%REPRODUCE All numbers and figures of the eta paper from the data set, compared with the published values.
%   report = reproduce()
%   report = reproduce(Name, Value)
%
%   Runs the analysis of the paper in the order of its dependencies (the list of steps below): the eta scans and the
%   eta(R1) line, the cortical and volume maps, the analyses behind the numbers, the figures (main and supporting
%   information) and the keys (every number of the paper as \atrset{key}{value}). Then it compares every key with
%   the published value in tests/reference_keys.tex. The paths are set once with er1.config.setup, or given here.
%
%   Options
%     'Figures'          false skips the figures (default true)
%     'From'             name of the step to start from (earlier steps already done), e.g. 'cortical_surfaces'
%     'KeepTmp'          true keeps <Out>/tmp (unpacked copies of the derivatives, about 21 GB) after the run, which
%                        saves unpacking them again when a later run resumes with 'From' (default false: removed)
%     'RunCAT12'         true runs CAT12 on the reference R1 maps (segmentation, surfaces, cortical sampling) instead
%                        of importing the shared CAT12 results of the data set; about 3.5 h in all. Use a new 'Out'.
%     'RunCAT12EtaScan'  with RunCAT12, true also reruns the 54 CAT12 runs of the thickness check (R1 with a constant
%                        eta, 3 subjects x 18 eta; about 10 h more); false (default) imports their shared results
%     'Data', 'Toolbox', 'SPM', 'Derivatives', 'CAT12', 'Out'   paths, see er1.config.setup
%
%   Outputs
%     report   table of the keys with their reproduced and published values and whether they are the same; the
%              numeric difference matters with RunCAT12, since a new CAT12 run (another version, platform or MATLAB
%              release) does not reproduce the shared results bit for bit. Also written to <Out>/reproduce_report.csv.
%
%   Example
%     reproduce('Data', '~/data/ds009211', 'Toolbox', '~/code/atr-toolbox', 'SPM', '~/spm25');
%
%   See also er1.config.setup, er1.tex.collect_keys.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    options.Figures (1, 1) logical         = true
    options.RunCAT12 (1, 1) logical        = false
    options.RunCAT12EtaScan (1, 1) logical = false
    options.From (1, :) char               = ''
    options.KeepTmp (1, 1) logical         = false
    options.Data (1, :) char               = ''
    options.Toolbox (1, :) char            = ''
    options.SPM (1, :) char                = ''
    options.Derivatives (1, :) char        = ''
    options.CAT12 (1, :) char              = ''
    options.Out (1, :) char                = ''
end
% --- paths: this repository's folder first, so that the package +er1 is found ---
addpath(fileparts(mfilename('fullpath')));
config   = er1.config.setup('Data', options.Data, 'Toolbox', options.Toolbox, 'SPM', options.SPM, ...
    'Derivatives', options.Derivatives, 'CAT12', options.CAT12, 'Out', options.Out);
sessions = {'ses-1', 'ses-2'};

% --- 1. inputs: maps besides the toolbox derivatives; the shared CAT12 results (unless CAT12 is run) ---
steps = {
    'series_extras',    @() er1.inputs.series_extras(config)
    'tissue_r1_ranges', @() er1.numbers.tissue_r1_ranges(config)};
if ~options.RunCAT12
    steps(end + 1, :) = {'cat12_import', @() er1.inputs.cat12_import(config)};
elseif ~options.RunCAT12EtaScan
    % only the thickness check is imported
    steps(end + 1, :) = {'cat12_import', @() er1.inputs.cat12_import(config, 'Only', 'etascan')};
end

% --- 2. eta scans, the eta(R1) line and the analyses of the eta pipeline ---
sweeps = {{'ses-1', false, ''}, {'ses-2', false, ''}, {'ses-1', true, ''}, {'ses-2', true, ''}, ...
    {'ses-1', false, 'sub-01'}, {'ses-1', false, 'sub-03'}};                % '' = sub-02 (Figure 4)
steps  = [steps; {
    'eta_scan',      @() each(@(session) er1.eta_fit.eta_scan(config, 'Session', session), sessions)
    'eta_line',      @() er1.eta_fit.eta_line(config)
    'eta_tissue',    @() er1.eta_fit.eta_tissue(config)
    'eta_sweep',     @() each(@(sweep) er1.eta_checks.eta_sweep(config, 'Session', sweep{1}, ...
        'Repeats', sweep{2}, 'Subject', sweep{3}), sweeps)
    'eta_vs_b1',     @() er1.eta_checks.eta_vs_b1(config)
    'leave_one_out', @() er1.eta_checks.leave_one_out(config)
    'eta_regions',   @() er1.eta_spatial.eta_regions(config)
    'eta_map',       @() er1.eta_spatial.eta_map(config)
    'slab_profile',  @() er1.eta_spatial.slab_profile(config)}];

% --- 3. cortex and volume maps (CAT12 steps skipped when the shared results are in place); MP2RAGE-derived B1+ ---
steps = [steps; {
    'cortical_surfaces', @() cortex_sets(config)
    'sd_volumes',        @() sd_sets(config)
    'eta_thickness',     @() thickness(config, 'RunCAT', options.RunCAT12 && options.RunCAT12EtaScan)
    'self_b1_fit',       @() er1.b1_source.self_b1_fit(config)
    'self_b1_600_maps',  @() er1.b1_source.self_b1_600_maps(config)}];

% --- 4. the numbers (eta_keys last: it reads all results) ---
steps = [steps; {
    'pd_models',           @() each(@(session) er1.pd_analyses.pd_models(config, 'Session', session), sessions)
    'eta_numbers',         @() er1.numbers.eta_numbers(config)
    'regions_analysis',    @() er1.numbers.regions_analysis(config)
    'pd_mtv_regions',      @() er1.pd_analyses.pd_mtv_regions(config)
    'supporting_analyses', @() er1.supporting.run_all(config)
    'literature_keys',     @() er1.numbers.literature_keys(config)}];

% --- 5. figures (they also write the cortex and volume medians that eta_keys reads) ---
if options.Figures
    steps = [steps; figure_steps(config)];
else
    steps = [steps; {'cortex and volume medians', @() each(@(drawFigure) drawFigure(), figure_list(config, ...
        'MediansOnly', true))}];
end
steps = [steps; {
    'b1_source_numbers', @() er1.b1_source.b1_source_numbers(config)
    'eta_keys',          @() er1.numbers.eta_keys(config)}];

% --- run (from options.From, if given) ---
first = 1;
if ~isempty(options.From)
    first = find(strcmp(steps(:, 1), options.From), 1);
    if isempty(first)
        error('er1:reproduce', 'Unknown step %s.', options.From);
    end
end
for iStep = first:size(steps, 1)
    started = tic;
    steps{iStep, 2}();
    fprintf('%-24s %7.1f min\n', steps{iStep, 1}, toc(started) / 60);
    close all
end

% --- every key into one file, compared with the published values ---
keyFile = er1.tex.collect_keys(config);
report  = compare_keys(keyFile, fullfile(config.repoRoot, 'tests', 'reference_keys.tex'));
writetable(report, fullfile(config.work, 'reproduce_report.csv'));

% --- the unpacked derivatives are only a cache: remove them unless asked to keep them ---
if ~options.KeepTmp && exist(fullfile(config.work, 'tmp'), 'dir')
    rmdir(fullfile(config.work, 'tmp'), 's');
    fprintf('Removed %s (KeepTmp keeps it)\n', fullfile(config.work, 'tmp'));
end
end

% =====================================================================================================================

function cortex_sets(config)
% The two sets of the paper: 0.9 mm (C900 surface, ses-1) and 0.6 mm (C600 surface, ses-2).
er1.cortex_maps.cortical_surfaces(config);
er1.cortex_maps.cortical_surfaces(config, 'Session', 'ses-2', ...
    'Reference', 'C600', 'Protocols', {'A600', 'B600', 'C600'}, 'Tag', 'ses-2_C600');
end

function sd_sets(config)
% Voxel-wise SD over the protocols (6 mm, brain with CSF) for both sets.
for protocolSet = {'900', '600'}
    er1.cortex_maps.sd_volumes(config, 'Set', protocolSet{1});
end
end

function thickness(config, options)
% Cortical thickness against eta: CAT12 runs (only with 'RunCAT', true), then the collected measures.
arguments
    config (1, 1) struct
    options.RunCAT (1, 1) logical = false
end
if options.RunCAT
    er1.cortex_maps.eta_thickness(config);
end
er1.cortex_maps.eta_thickness(config, 'Collect', true);
end

function steps = figure_steps(config)
% One step per figure of the paper (main and supporting information).
list  = figure_list(config);
steps = [cellfun(@func2str, list, 'UniformOutput', false), list];
end

function each(action, items)
% The action applied to every item (functions without outputs).
for iItem = 1:numel(items)
    action(items{iItem});
end
end

function list = figure_list(config, options)
% Figure calls; 'MediansOnly', true keeps the ones whose JSON results feed the keys.
arguments
    config (1, 1) struct
    options.MediansOnly (1, 1) logical = false
end
% cortex: Figure 7 (sub-02) and S4 (sub-01, sub-03); volume: Figure 8 (0.9 mm, sub-02) and S5-S9
cortex = {@() fig_maps.cortex(config, 'Subject', 'sub-01')
    @() fig_maps.cortex(config)
    @() fig_maps.cortex(config, 'Subject', 'sub-03')}';
volume = {@() fig_maps.volume(config, 'Set', '900', 'MidlineDist', -9)
    @() fig_maps.volume(config, 'Set', '900', 'Subject', 'sub-01', 'MidlineDist', -9)
    @() fig_maps.volume(config, 'Set', '900', 'Subject', 'sub-03', 'MidlineDist', -9)
    @() fig_maps.volume(config, 'Set', '600')
    @() fig_maps.volume(config, 'Set', '600', 'Subject', 'sub-01', 'MidlineDist', -9)
    @() fig_maps.volume(config, 'Set', '600', 'Subject', 'sub-03', 'MidlineDist', -9)}';
if options.MediansOnly
    list = [cortex, volume];
    return
end
% main figures 1-6 and 9, then the supporting figures S1-S3, S11 and S12; cortex, volume and S10 last
list = [{@() fig_curves.protocols(config)
    @() fig_curves.cross_protocol(config, 'Session', 'ses-1')
    @() fig_curves.b1_pulse(config)
    @() fig_curves.sweep(config)
    @() fig_curves.eta_r1(config)
    @() fig_curves.leave_one_out(config)
    @() fig_curves.cross_protocol(config, 'Session', 'ses-2')
    @() fig_tissue.regions(config)
    @() fig_tissue.pd_models(config)
    @() fig_maps.slab_profile(config)
    @() fig_maps.eta_map(config)
    @() fig_curves.b1_residual(config)}', cortex, volume, {@() fig_maps.b1_source_maps(config)}];
list = list(:);
end

function report = compare_keys(newFile, referenceFile)
% Every reproduced key against the published value; numeric difference where both are numbers.
reproduced = er1.tex.read_keys(newFile);
reference  = er1.tex.read_keys(referenceFile);
keys       = reproduced.keys(isKey(reference.map, reproduced.keys));
value      = cellfun(@(key) reproduced.map(key), keys, 'UniformOutput', false);
published  = cellfun(@(key) reference.map(key), keys, 'UniformOutput', false);
difference = str2double(value) - str2double(published);
report     = table(keys, value, published, strcmp(value, published), difference, ...
    'VariableNames', {'key', 'reproduced', 'published', 'same', 'difference'});

% --- summary, and the keys that differ ---
fprintf('\n%d keys reproduced: %d identical, %d different; %d published keys not reproduced.\n', ...
    height(report), nnz(report.same), nnz(~report.same), numel(setdiff(reference.keys, reproduced.keys)));
if any(~report.same)
    disp(report(~report.same, :));
end
end
