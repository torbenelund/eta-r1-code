function config = er1_setup(options)
%ER1_SETUP Paths of the reproduction: the data set, its derivatives, the toolbox, SPM/CAT12 and the output folder.
%   config = er1_setup('Data', bidsRoot, 'Toolbox', toolboxFolder) sets the paths once and stores them in
%   config/paths.json; later calls without arguments (as every analysis and figure function makes) read them.
%   Options
%     'Data'         root of the BIDS data set (OpenNeuro), with the complex MP2RAGE images and their sidecars
%     'Derivatives'  the atr-toolbox derivatives (default <Data>/derivatives/atr-toolbox)
%     'CAT12'        the shared CAT12 results (default <Data>/derivatives/cat12)
%     'SPM'          folder of SPM (25 or later), with CAT12 installed in toolbox/CAT
%     'Toolbox'      folder of atr-toolbox (the version in requirements.json)
%     'Out'          output folder for keys, tables, figures and intermediate results (default <repo>/output)
%   config has the fields data, derivatives, cat12, toolbox, spm, work (= Out) and repoRoot.
%
%   Example
%     config = er1_setup('Data', '~/data/ds-atr-mp2rage', 'Toolbox', '~/code/atr-toolbox', 'SPM', '~/spm25');
%
%   See also reproduce.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    options.Data (1, :) char        = ''
    options.Derivatives (1, :) char = ''
    options.CAT12 (1, :) char       = ''
    options.SPM (1, :) char         = ''
    options.Toolbox (1, :) char     = ''
    options.Out (1, :) char         = ''
end
repositoryRoot = fileparts(mfilename('fullpath'));
pathFile       = fullfile(repositoryRoot, 'config', 'paths.json');

% --- stored paths, overridden by the options given ---
config = struct('data', '', 'derivatives', '', 'cat12', '', 'toolbox', '', 'spm', '', ...
    'work', fullfile(repositoryRoot, 'output'));
if isfile(pathFile)
    config = jsondecode(fileread(pathFile));
end
given = {'Data', 'data'; 'Derivatives', 'derivatives'; 'CAT12', 'cat12'; 'Toolbox', 'toolbox'; 'SPM', 'spm'; ...
    'Out', 'work'};
% options given replace the stored paths (made absolute)
for k = 1:size(given, 1)
    if ~isempty(options.(given{k, 1}))
        config.(given{k, 2}) = char(java.io.File(options.(given{k, 1})).getCanonicalPath());
    end
end
% derivatives and CAT12 results default to the data set; data, toolbox and SPM are needed
if isempty(config.derivatives) && ~isempty(config.data)
    config.derivatives = fullfile(config.data, 'derivatives', 'atr-toolbox');
end
if isempty(config.cat12) && ~isempty(config.data)
    config.cat12 = fullfile(config.data, 'derivatives', 'cat12');
end
if isempty(config.data) || isempty(config.toolbox) || isempty(config.spm)
    error('er1:setup', ['Give the data set, the toolbox and SPM once: ' ...
        'er1_setup(''Data'', folder, ''Toolbox'', folder, ''SPM'', folder).']);
end
% remember the paths for the next call
writelines(jsonencode(config, 'PrettyPrint', true), pathFile);

% --- paths: this repository and the toolbox (whose atr_setup checks MATLAB and its toolboxes) ---
addpath(repositoryRoot, fullfile(repositoryRoot, 'pipeline'), fullfile(repositoryRoot, 'analysis'), ...
    fullfile(repositoryRoot, 'figures'));
if ~exist('atr_setup', 'file')
    addpath(config.toolbox);
    atr_setup('SPM', config.spm);
end
if ~exist(fullfile(config.spm, 'toolbox', 'CAT'), 'dir')
    error('er1:setup', 'CAT12 not found in %s (it reads the CAT12 reports and template surfaces).', ...
        fullfile(config.spm, 'toolbox', 'CAT'));
end
addpath(fullfile(config.spm, 'toolbox', 'CAT'));
config.repoRoot = repositoryRoot;

% --- output folders ---
for folder = {'results', 'tex', 'tables', 'figures', 'derivatives', 'cat12', 'tmp'}
    if ~exist(fullfile(config.work, folder{1}), 'dir')
        mkdir(fullfile(config.work, folder{1}));
    end
end
end
