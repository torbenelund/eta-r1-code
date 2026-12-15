classdef io
%IO File access: data set, derivatives, results and configuration of the eta paper.
%   Static functions, called as <package>.io.<name>(...); help <package>.io.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function parameters = analysis_config(config)
        %ANALYSIS_CONFIG Method constants from config/analysis.json.
        %   parameters = er1.io.analysis_config(config) returns the struct of config/analysis.json (eta, thresholds,
        %   ranges, the nulling windows, ...). These values are also written as const/... keys for the manuscripts.
        %
        %   Reads:  config/analysis.json

        arguments
            config (1, 1) struct
        end
        parameters = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'analysis.json')));
        end

        function file = derivative_file(config, subject, protocol, desc, suffix)
        %DERIVATIVE_FILE Path of a derivative written by this repository (BIDS-like names).
        %   file = er1.io.derivative_file(config, subject, protocol, desc, suffix) returns
        %   <config.work>/derivatives/<subject>/<ses>/anat/<subject>_<ses>_acq-<name>_desc-<desc>_<suffix>.nii,
        %   e.g. .../sub-02/ses-2/anat/sub-02_ses-2_acq-A600_desc-ATR1DNLMmatch_R1map.nii. The folder is created if
        %   needed.
        %
        %   See also er1.io.find_derivative.

        arguments
            config (1, 1) struct
            subject (1, :) char
            protocol (1, 1) struct
            desc (1, :) char
            suffix (1, :) char = 'R1map'
        end
        % <out>/derivatives/<sub>/<ses>/anat, created if needed
        folder = fullfile(config.work, 'derivatives', subject, protocol.ses, 'anat');
        if ~exist(folder, 'dir')
            mkdir(folder);
        end
        file = fullfile(folder, sprintf('%s_%s_acq-%s_desc-%s_%s.nii', subject, protocol.ses, protocol.name, desc, ...
            suffix));
        end

        function file = find_derivative(config, subject, protocol, desc, suffix)
        %FIND_DERIVATIVE File of a derivative map of a series: made by this repository, else by atr-toolbox.
        %   file = er1.io.find_derivative(config, subject, protocol, desc, suffix) looks first in <out>/derivatives
        %   (maps this repository makes, er1.io.derivative_file) and then in the atr-toolbox derivatives of the data set
        %   (BIDS names, .nii.gz, unpacked to <out>/tmp/derivatives so SPM can read them); suffix defaults to R1map.
        %   Names used in this repository are translated to the toolbox's: B1map -> TB1map, <map>NLMmatch -> <map>NLM,
        %   R1seg c1/c2/c3 -> label-GM/WM/CSF_probseg, and the Sa2RAGE maps UNI B1map, head mask and mag inv2 ->
        %   desc-Sa2RAGE_TB1map, desc-Sa2RAGEhead_mask, desc-Sa2RAGEinv2_mag. A map found nowhere gives the toolbox
        %   path, which does not exist (test with isfile).

        if nargin < 5 || isempty(suffix)
            suffix = 'R1map';
        end
        % --- 1. made by this repository ---
        file = fullfile(config.work, 'derivatives', subject, protocol.ses, 'anat', ...
            sprintf('%s_%s_acq-%s_desc-%s_%s.nii', subject, protocol.ses, protocol.name, desc, suffix));
        if isfile(file)
            return
        end

        % --- 2. atr-toolbox derivatives, with the toolbox's names ---
        stem = sprintf('%s_%s_acq-%s', subject, protocol.ses, protocol.name);
        if startsWith(protocol.name, 'Sa2RAGE')
            stem   = sprintf('%s_%s', subject, protocol.ses);              % one Sa2RAGE per session, no acq entity
            desc   = ['Sa2RAGE' strrep(strrep(desc, 'UNI', ''), 'mag', 'inv2')];
            suffix = strrep(strrep(suffix, 'inv2', 'mag'), 'B1map', 'TB1map');
        end
        % tissue maps: label-<tissue>_probseg; other maps: desc-<desc>_<suffix>
        if strcmp(desc, 'R1seg')
            labels = struct('c1', 'GM', 'c2', 'WM', 'c3', 'CSF');
            name   = sprintf('%s_label-%s_probseg.nii.gz', stem, labels.(suffix));
        else
            desc   = regexprep(desc, 'NLMmatch$', 'NLM');
            suffix = regexprep(suffix, '^B1map$', 'TB1map');
            name   = sprintf('%s_desc-%s_%s.nii.gz', stem, desc, suffix);
        end
        file = fullfile(config.derivatives, subject, protocol.ses, 'anat', name);
        if ~isfile(file)
            return                                                   % missing: callers test isfile; readers fail on it
        end

        % --- 3. SPM cannot read .nii.gz: unpack once to <out>/tmp/derivatives ---
        cache = fullfile(config.work, 'tmp', 'derivatives', subject, protocol.ses, 'anat');
        plain = fullfile(cache, erase(name, '.gz'));
        if ~isfile(plain)
            gunzip(file, cache);
        end
        file = plain;
        end

        function file = find_result(config, name)
        %FIND_RESULT File of an intermediate result: <out>/results/<name>.

        file = fullfile(config.work, 'results', name);
        end

        function lit = literature(config)
        %LITERATURE Values from the literature (config/literature.json).
        %   lit = er1.io.literature(config) returns the struct of config/literature.json: the literature values that the
        %   manuscripts quote or the analysis uses, in the units of the text, each with its reference (_cite, read as
        %   x_cite). The quoted values are written as lit/... keys by literature_keys.
        %   Derived here, so that every user gets the same value:
        %     lit.pallidumR2star.excess  R2* of the globus pallidus minus that of cortex [s^-1], [low high]: low via the
        %                                caudate (GP - CN within Barbosa 2015, plus CN - GM within Weiskopf 2013), high
        %                                directly (Barbosa GP - Weiskopf GM); the two studies differ in age and method.
        %
        %   Reads:  config/literature.json
        %
        %   See also er1.io.analysis_config.

        arguments
            config (1, 1) struct
        end
        lit = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'literature.json')));
        % excess R2* of the pallidum over cortex, [via the caudate, direct]
        barbosa  = lit.barbosa2015.R2star;
        weiskopf = lit.weiskopf2013.R2star;
        lit.pallidumR2star.excess = [(barbosa.GP - barbosa.CN) + (weiskopf.CN - weiskopf.GM), barbosa.GP - weiskopf.GM];
        end

        function sequenceParameters = mp2rage_parameters(config, subject, protocol)
        %MP2RAGE_PARAMS Sequence parameters of a series as the model uses them: TR, TRFLASH, TIs, NZslices, FlipDegrees.

        [~, side] = er1.io.recon_files(config, subject, protocol);
        % --- partitions before and after the k-space centre: partial Fourier in the partition direction ---
        sequenceParameters = struct('B0', 3, 'TR', side.RepetitionTimePreparation_s, 'TRFLASH', ...
            side.EchoSpacing_ms / 1e3, ...
            'TIs', side.InversionTime_ms(:)' / 1e3, ...
            'NZslices', side.Matrix(3) * [side.PartialFourier.slice - 0.5, 0.5], ...
            'FlipDegrees', side.FlipAngle_deg(:)');
        end

        function protocolEntry = protocol(config, name)
        %PROTOCOL One protocol of config/protocols.json by its public name.
        %   protocolEntry = er1.io.protocol(config, name) returns the protocol struct (see er1.io.protocols). name is a
        %   public protocol name; names ending in 600 belong to ses-2, all others to ses-1. A session prefix selects a
        %   protocol that exists in both sessions, e.g. 'ses-2/C900' (the C900 repeat of the 0.6 mm session).
        %
        %   See also er1.io.protocols.

        arguments
            config (1, 1) struct
            name (1, :) char
        end
        % 'ses-2/C600' names the session; otherwise 0.6 mm protocols are in session 2
        parts = split(name, '/');
        if numel(parts) == 2
            session = parts{1};
            name    = parts{2};
        elseif endsWith(name, '600')
            session = 'ses-2';
        else
            session = 'ses-1';
        end
        protocols     = er1.io.protocols(config, session);
        protocolEntry = protocols(strcmp({protocols.name}, name));
        if isempty(protocolEntry)
            error('atr:protocol', 'No protocol %s in %s.', name, session);
        end
        end

        function prot = protocols(config, session)
        %PROTOCOLS Protocol table from config/protocols.json.
        %   protocols = er1.io.protocols(config) returns a struct array with the fields of config/protocols.json
        %   (name, ses, TR_s, ES_ms, TI_ms, FA_deg, matrix, pf_slice, colour), plus
        %   nPart = [before after] readout pulses around the k-space centre.
        %   protocols = er1.io.protocols(config, 'ses-1') returns only the protocols of that session, in file order.

        data = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'protocols.json')));
        prot = data.protocols;
        if iscell(prot)
            prot = [prot{:}];
        end
        for k = 1:numel(prot)
            % partitions before and after the k-space centre (partial Fourier)
            nPartitions   = prot(k).matrix(3);
            prot(k).nPart = nPartitions * [prot(k).pf_slice - 0.5, 0.5];
        end
        % keep the protocols of one session
        if nargin > 1
            prot = prot(strcmp({prot.ses}, session));
        end
        end

        function [imageData, info] = read_nifti(file)
        %READ_NIFTI Read a NIfTI image as single, with the header scaling applied.
        %   [imageData, info] = er1.io.read_nifti(file) returns scl_slope * data + scl_inter. SPM's tissue maps c1-c3
        %   are uint8 with slope 1/255, so they must be read with this function (niftiread alone returns 0-255).

        arguments
            file (1, :) char
        end
        info      = niftiinfo(file);
        imageData = single(niftiread(info));
        % apply the scaling only when the header sets one (slope 0 means none)
        slope = info.MultiplicativeScaling;
        if slope ~= 0 && isfinite(slope) && (slope ~= 1 || info.AdditiveOffset ~= 0)
            imageData = imageData * single(slope) + single(info.AdditiveOffset);
        end
        end

        function [files, side] = recon_files(config, subject, protocol)
        %RECON_FILES Complex reconstruction of a series (INV1/INV2, real/imaginary) and its sequence parameters.
        %   [files, side] = er1.io.recon_files(config, subject, protocol) returns files.inv1Real, inv1Imag, inv2Real,
        %   inv2Imag and the sequence parameters side (fields as the internal sidecar: RepetitionTimePreparation_s,
        %   EchoSpacing_ms, InversionTime_ms, FlipAngle_deg, EchoTime_ms, Matrix, PartialFourier.slice, ...) from the
        %   BIDS data set (config.data). protocol is a protocol struct of er1.io.protocols, or a Sa2RAGE struct (name
        %   'Sa2RAGE' or 'Sa2RAGEpre', ses). A series that does not exist gives file names that do not exist and an
        %   empty side.

        arguments
            config (1, 1) struct
            subject (1, :) char
            protocol (1, 1) struct
        end
        % --- complex images and sidecars of the data set (MP2RAGE in anat, Sa2RAGE in fmap) ---
        if startsWith(protocol.name, 'Sa2RAGE')
            % the main Sa2RAGE has no acq label, except in ses-2 (acq-post, after the MP2RAGE protocols);
            % the earlier one of ses-2 is acq-pre; BIDS names with flip-1_inv-1 and flip-2_inv-2
            folder      = fullfile(config.data, subject, protocol.ses, 'fmap');
            acquisition = '';
            if endsWith(protocol.name, 'pre')
                acquisition = '_acq-pre';
            elseif isfile(fullfile(folder, sprintf('%s_%s_acq-post_flip-1_inv-1_TB1SRGE.json', subject, protocol.ses)))
                acquisition = '_acq-post';
            end
            stem   = @(inversion) sprintf('%s_%s%s_flip-%d_inv-%d', subject, protocol.ses, acquisition, inversion, ...
                inversion);
            suffix = 'TB1SRGE';
        else
            folder = fullfile(config.data, subject, protocol.ses, 'anat');
            stem   = @(inversion) sprintf('%s_%s_acq-%s_inv-%d', subject, protocol.ses, protocol.name, inversion);
            suffix = 'MP2RAGE';
        end
        % the four images: INV1/INV2, real/imaginary parts
        imageFile = @(inversion, part) fullfile(folder, sprintf('%s_part-%s_%s.nii.gz', stem(inversion), part, suffix));
        files     = struct('inv1Real', imageFile(1, 'real'), 'inv1Imag', imageFile(1, 'imag'), ...
            'inv2Real', imageFile(2, 'real'), 'inv2Imag', imageFile(2, 'imag'));
        side  = struct();                               % no such series (e.g. no earlier Sa2RAGE): no files
        if isfile(files.inv1Real)
            side = from_bids(fullfile(folder, sprintf('%s_%s.json', stem(1), suffix)), ...
                fullfile(folder, sprintf('%s_%s.json', stem(2), suffix)));
        end
        end

        function protocolEntry = sa2rage_protocol(config, session, pre)
        %SA2RAGE_PROTOCOL The protocol struct of the Sa2RAGE B1+ acquisition of a session.
        %   protocolEntry = er1.io.sa2rage_protocol(config, session) returns struct('name', 'Sa2RAGE', 'ses', session).
        %   With pre true, the earlier Sa2RAGE of the session (name 'Sa2RAGEpre'; only ses-2).
        %
        %   See also inputs.series_extras.

        arguments
            config (1, 1) struct
            session (1, :) char
            pre (1, 1) logical = false
        end
        protocolEntry = struct('name', 'Sa2RAGE', 'ses', session);
        if pre
            protocolEntry.name = 'Sa2RAGEpre';
        end
        end

        function file = series_file(config, subject, session, acquisition, descriptionSuffix)
        %SERIES_FILE Derivative of a series given by its acquisition name and '<desc>_<suffix>'.
        %   file = er1.io.series_file(config, 'sub-01', 'ses-1', 'C900', 'B1inMP2RAGE_B1map') is a short form of
        %   er1.io.find_derivative for code that names series by acq (A900 ... Sa2RAGE, Sa2RAGEpre) rather than by
        %   protocol struct. The text after the last underscore is the suffix.
        %
        %   See also er1.io.find_derivative.

        cut       = find(descriptionSuffix == '_', 1, 'last');                     % desc may itself contain underscores
        protocols = struct('ses', session, 'name', acquisition);
        file      = er1.io.find_derivative(config, subject, protocols, descriptionSuffix(1:cut - 1), ...
            descriptionSuffix(cut + 1:end));
        end

        function file = tissue_file(config, subject, protocol, class)
        %TISSUE_FILE SPM tissue map of the R1 map of a series: class 1 GM, 2 WM, 3 CSF.

        file = er1.io.find_derivative(config, subject, protocol, 'R1seg', sprintf('c%d', class));
        end

        function ranges = tissue_ranges(config)
        %TISSUE_RANGES R1 ranges [lower upper] of CSF, GM and WM (results/tissue_r1_ranges.json, tissue_r1_ranges).

        data       = jsondecode(fileread(fullfile(config.work, 'results', 'tissue_r1_ranges.json')));
        parameters = er1.io.analysis_config(config);
        lower      = sprintf('p%g', parameters.tissueRange.lower);
        upper      = sprintf('p%g', parameters.tissueRange.upper);
        for name = {'CSF', 'GM', 'WM'}
            ranges.(name{1}) = [data.(name{1}).(lower), data.(name{1}).(upper)];
        end
        end

    end
end

% --- local functions ---

function side = from_bids(sidecar1, sidecar2)
% Acquisition facts of the two sidecars, in the units of the analysis.
s1   = jsondecode(fileread(sidecar1));
s2   = jsondecode(fileread(sidecar2));
side = struct('RepetitionTimePreparation_s', s1.RepetitionTimePreparation, ...
    'EchoSpacing_ms', 1e3 * s1.RepetitionTimeExcitation, ...
    'InversionTime_ms', 1e3 * [s1.InversionTime; s2.InversionTime], ...
    'FlipAngle_deg', [s1.FlipAngle; s2.FlipAngle], 'EchoTime_ms', 1e3 * s1.EchoTime, ...
    'Matrix', s1.AcquisitionMatrix(:), 'FOV_mm', s1.FieldOfView_mm(:), ...
    'PartialFourier', struct('phase', 1, 'slice', s1.PartialFourier), ...
    'GRAPPA', [s1.ParallelReductionFactorInPlane; 1], ...
    'FatNavRes_mm', s1.Reconstruction.FatNavResolution_mm);
% optional fields
if isfield(s1, 'ReceiveCoilChannels')
    side.ReceiveCoilChannels = s1.ReceiveCoilChannels;
end
if isfield(s1, 'TotalScanTime')
    side.TotalScanTime_s = s1.TotalScanTime;
end
end
