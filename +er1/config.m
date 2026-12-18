classdef config
%CONFIG Paths, method constants, literature values and protocols of the eta paper.
%   er1.config.setup             paths of the data set, its derivatives, the toolbox, SPM/CAT12 and the output folder
%   er1.config.analysis          method constants of config/analysis.json
%   er1.config.literature        literature values of config/literature.json
%   er1.config.protocols         MP2RAGE protocols of config/protocols.json, all or one session
%   er1.config.protocol          one MP2RAGE protocol, by name
%   er1.config.sa2rage_protocol  the protocol struct of the Sa2RAGE B1+ acquisition of a session
%   help er1.config.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function config = setup(options)
        %SETUP Paths of the reproduction, stored in config/paths.json for later calls.
        %   config = er1.config.setup('Data', bidsRoot, 'Toolbox', toolboxFolder, 'SPM', spmFolder)
        %   config = er1.config.setup(..., Name, Value)
        %   config = er1.config.setup()
        %
        %   The paths given are stored in config/paths.json (not part of the repository); a call without options, as
        %   every step of reproduce makes, reads them. A new 'Data' resets the derivatives, the CAT12 results and the
        %   output folder to their defaults, unless they are given too. Puts the toolbox, SPM and CAT12 on the path.
        %
        %   Options
        %     'Data'         folder of the BIDS data set (OpenNeuro ds009211), with the complex MP2RAGE images
        %     'Derivatives'  folder of the atr-toolbox derivatives (default <Data>/derivatives/atr-toolbox)
        %     'CAT12'        folder of the shared CAT12 results (default <Data>/derivatives/cat12)
        %     'SPM'          folder of SPM (25 or later), with CAT12 installed in toolbox/CAT
        %     'Toolbox'      folder of atr-toolbox (the version in requirements.json)
        %     'Out'          output folder for keys, tables, figures and results (default <repository>/output)
        %
        %   Outputs
        %     config         struct of folder names: .data, .derivatives, .cat12, .toolbox, .spm, .work (the output
        %                    folder) and .repoRoot (this repository)
        %
        %   Example
        %     config = er1.config.setup('Data', '~/data/ds009211', 'Toolbox', '~/code/atr-toolbox', 'SPM', '~/spm25');
        %
        %   See also reproduce.

        arguments
            options.Data (1, :) char        = ''
            options.Derivatives (1, :) char = ''
            options.CAT12 (1, :) char       = ''
            options.SPM (1, :) char         = ''
            options.Toolbox (1, :) char     = ''
            options.Out (1, :) char         = ''
        end
        repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
        pathFile       = fullfile(repositoryRoot, 'config', 'paths.json');

        % --- stored paths of an earlier call ---
        config = struct('data', '', 'derivatives', '', 'cat12', '', 'toolbox', '', 'spm', '', ...
            'work', fullfile(repositoryRoot, 'output'));
        if isfile(pathFile)
            config = jsondecode(fileread(pathFile));
        end

        % --- a new data set brings its own derivatives, CAT12 results and the default output folder ---
        if ~isempty(options.Data)
            if isempty(options.Derivatives)
                config.derivatives = '';
            end
            if isempty(options.CAT12)
                config.cat12 = '';
            end
            if isempty(options.Out)
                config.work = fullfile(repositoryRoot, 'output');
            end
        end

        % --- the options given replace the stored paths, as absolute paths ---
        given = {'Data', 'data'; 'Derivatives', 'derivatives'; 'CAT12', 'cat12'; 'Toolbox', 'toolbox'; ...
            'SPM', 'spm'; 'Out', 'work'};
        for iOption = 1:size(given, 1)
            if ~isempty(options.(given{iOption, 1}))
                config.(given{iOption, 2}) = absolute_path(options.(given{iOption, 1}));
            end
        end

        % --- derivatives and CAT12 results are part of the data set by default ---
        if isempty(config.derivatives) && ~isempty(config.data)
            config.derivatives = fullfile(config.data, 'derivatives', 'atr-toolbox');
        end
        if isempty(config.cat12) && ~isempty(config.data)
            config.cat12 = fullfile(config.data, 'derivatives', 'cat12');
        end
        if isempty(config.data) || isempty(config.toolbox) || isempty(config.spm)
            error('er1:setup', ['Give the data set, the toolbox and SPM once: ' ...
                'er1.config.setup(''Data'', folder, ''Toolbox'', folder, ''SPM'', folder).']);
        end
        writelines(jsonencode(config, 'PrettyPrint', true), pathFile);

        % --- this repository, the toolbox and SPM on the path (atr_setup checks MATLAB and its toolboxes) ---
        addpath(repositoryRoot, fullfile(repositoryRoot, 'figures'));
        isToolboxNew = ~exist('atr_setup', 'file');
        if isToolboxNew
            addpath(config.toolbox);
        end
        if isToolboxNew || ~exist('spm', 'file')
            atr_setup('SPM', config.spm);
        end

        % --- CAT12 (its reports and template surfaces are read) ---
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

        function parameters = analysis(config)
        %ANALYSIS Method constants of the paper from config/analysis.json.
        %   parameters = er1.config.analysis(config)
        %
        %   Inputs
        %     config       struct of paths (er1.config.setup)
        %
        %   Outputs
        %     parameters   struct of config/analysis.json: eta grids, thresholds, ranges, the NLM and segmentation
        %                  settings and more (er1.numbers.eta_keys writes the quoted ones as const/... keys)

        arguments
            config (1, 1) struct
        end
        parameters = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'analysis.json')));
        end

        function literatureValues = literature(config)
        %LITERATURE Values from the literature (config/literature.json).
        %   literatureValues = er1.config.literature(config)
        %
        %   The literature values that the manuscripts quote or the analysis uses, in the units of the text, each with
        %   its reference (field x_cite for value x). One value is derived here, so that every user gets the same:
        %   pallidumR2star.excess, the R2* of the globus pallidus minus that of cortex [s^-1], [low high]: low via the
        %   caudate (GP - CN within Barbosa 2015, plus CN - GM within Weiskopf 2013), high directly (Barbosa GP -
        %   Weiskopf GM); the two studies differ in age and method.
        %
        %   Inputs
        %     config             struct of paths (er1.config.setup)
        %
        %   Outputs
        %     literatureValues   struct of config/literature.json, plus pallidumR2star.excess
        %
        %   See also er1.numbers.literature_keys.

        arguments
            config (1, 1) struct
        end
        literatureValues = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'literature.json')));

        % --- excess R2* of the pallidum over cortex, [via the caudate, direct] ---
        barbosa  = literatureValues.barbosa2015.R2star;
        weiskopf = literatureValues.weiskopf2013.R2star;
        literatureValues.pallidumR2star.excess = [(barbosa.GP - barbosa.CN) + (weiskopf.CN - weiskopf.GM), ...
            barbosa.GP - weiskopf.GM];
        end

        function protocols = protocols(config, options)
        %PROTOCOLS MP2RAGE protocols of config/protocols.json, all or those of one session.
        %   protocols = er1.config.protocols(config)
        %   protocols = er1.config.protocols(config, 'Session', session)
        %
        %   Inputs
        %     config      struct of paths (er1.config.setup)
        %
        %   Options
        %     'Session'   'ses-1' or 'ses-2' (default: all sessions)
        %
        %   Outputs
        %     protocols   struct array in file order, with the fields of config/protocols.json (name, ses, TR_s,
        %                 ES_ms, TI_ms, FA_deg, matrix, pf_slice, colour) and nPart, the readout pulses [before after]
        %                 the k-space centre
        %
        %   See also er1.config.protocol.

        arguments
            config (1, 1) struct
            options.Session (1, :) char = ''
        end
        session = options.Session;

        protocolFile = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'protocols.json')));
        protocols    = protocolFile.protocols;
        if iscell(protocols)
            protocols = [protocols{:}];
        end

        % --- partitions before and after the k-space centre (partial Fourier) ---
        for iProtocol = 1:numel(protocols)
            nPartitions               = protocols(iProtocol).matrix(3);
            protocols(iProtocol).nPart = nPartitions * [protocols(iProtocol).pf_slice - 0.5, 0.5];
        end

        % --- keep the protocols of one session ---
        if ~isempty(session)
            protocols = protocols(strcmp({protocols.ses}, session));
        end
        end

        function protocol = protocol(config, name)
        %PROTOCOL One MP2RAGE protocol of config/protocols.json by its name.
        %   protocol = er1.config.protocol(config, name)
        %
        %   Names ending in 600 belong to ses-2, all others to ses-1. A session prefix selects a protocol that exists in
        %   both sessions, e.g. 'ses-2/C900' (the C900 repeat of the 0.6 mm session).
        %
        %   Inputs
        %     config     struct of paths (er1.config.setup)
        %     name       protocol name, e.g. 'B900', or 'ses-2/C900'
        %
        %   Outputs
        %     protocol   the protocol struct (see er1.config.protocols)
        %
        %   See also er1.config.protocols.

        arguments
            config (1, 1) struct
            name (1, :) char
        end
        % --- 'ses-2/C900' names the session; otherwise 0.6 mm protocols are in session 2 ---
        parts = split(name, '/');
        if numel(parts) == 2
            session = parts{1};
            name    = parts{2};
        elseif endsWith(name, '600')
            session = 'ses-2';
        else
            session = 'ses-1';
        end

        % --- the protocol of that session ---
        protocols = er1.config.protocols(config, 'Session', session);
        protocol  = protocols(strcmp({protocols.name}, name));
        if isempty(protocol)
            error('er1:protocol', 'No protocol %s in %s.', name, session);
        end
        end

        function protocol = sa2rage_protocol(session, options)
        %SA2RAGE_PROTOCOL The protocol struct of the Sa2RAGE B1+ acquisition of a session.
        %   protocol = er1.config.sa2rage_protocol(session)
        %   protocol = er1.config.sa2rage_protocol(session, 'Earlier', true)
        %
        %   Inputs
        %     session     'ses-1' or 'ses-2'
        %
        %   Options
        %     'Earlier'   true for the earlier Sa2RAGE of the session (only ses-2; default false)
        %
        %   Outputs
        %     protocol    struct('name', 'Sa2RAGE' or 'Sa2RAGEpre', 'ses', session), accepted wherever a protocol
        %                 struct is (er1.data.derivative, er1.data.recon_files)
        %
        %   See also er1.inputs.series_extras.

        arguments
            session (1, :) char
            options.Earlier (1, 1) logical = false
        end
        isEarlier = options.Earlier;

        protocol = struct('name', 'Sa2RAGE', 'ses', session);
        if isEarlier
            protocol.name = 'Sa2RAGEpre';
        end
        end

    end
end

% --- local functions of setup ---

function folder = absolute_path(folder)
% Absolute, canonical path; a leading ~ is the home folder.
if startsWith(folder, '~')
    folder = [getenv('HOME') folder(2:end)];
end
folder = char(java.io.File(folder).getCanonicalPath());
end
