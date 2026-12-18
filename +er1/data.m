classdef data
%DATA Reading the data set, the toolbox derivatives and the maps and results of this repository.
%   er1.data.read                 an image as single, with the header scaling applied
%   er1.data.read_complex         the complex INV1 and INV2 images of a series
%   er1.data.read_mask            a mask as logical
%   er1.data.derivative           file of a derivative of a series: made by this repository, else by atr-toolbox
%   er1.data.output_file          path of a derivative this repository writes
%   er1.data.series_file          er1.data.derivative for a series given by its acquisition name
%   er1.data.tissue_file          SPM tissue map (GM, WM, CSF) of the R1 map of a series
%   er1.data.result_file          path of an intermediate result in <out>/results
%   er1.data.recon_files          complex images of a series and its sequence parameters
%   er1.data.tissue_ranges        R1 ranges of CSF, GM and WM
%   help er1.data.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function [imageData, info] = read(file)
        %READ Read a NIfTI image as single, with the header scaling applied.
        %   [imageData, info] = er1.data.read(file)
        %
        %   SPM's tissue maps c1-c3 are uint8 with slope 1/255, so they must be read with the scaling (niftiread
        %   alone returns 0-255).
        %
        %   Inputs
        %     file        NIfTI file (.nii or .nii.gz)
        %
        %   Outputs
        %     imageData   single array, scl_slope * data + scl_inter
        %     info        the header (niftiinfo)
        %
        %   See also atr.io.read_image.

        arguments
            file (1, :) char
        end
        [imageData, info] = atr.io.read_image(file, 'Class', 'single');
        end

        function [I1, I2, info] = read_complex(recon)
        %READ_COMPLEX The complex INV1 and INV2 images of a series, in double precision.
        %   [I1, I2, info] = er1.data.read_complex(recon)
        %
        %   Inputs
        %     recon    struct of file names from er1.data.recon_files (.inv1Real, .inv1Imag, .inv2Real, .inv2Imag)
        %
        %   Outputs
        %     I1, I2   complex double arrays of INV1 and INV2, with the header scaling applied
        %     info     the header of the INV1 real part (niftiinfo)
        %
        %   See also er1.data.recon_files, atr.model.contrasts.

        arguments
            recon (1, 1) struct
        end
        [I1, info] = atr.io.read_image({recon.inv1Real, recon.inv1Imag});
        I2         = atr.io.read_image({recon.inv2Real, recon.inv2Imag});
        end

        function mask = read_mask(file)
        %READ_MASK Read a mask as logical: voxels above 0.5 (NaN is outside).
        %   mask = er1.data.read_mask(file)
        %
        %   Inputs
        %     file    NIfTI file of the mask, e.g. from er1.data.derivative(..., 'head', 'mask')
        %
        %   Outputs
        %     mask    logical array

        arguments
            file (1, :) char
        end
        mask = er1.data.read(file) > 0.5;
        end

        function file = derivative(config, subject, protocol, desc, options)
        %DERIVATIVE File of a derivative map of a series: made by this repository, else by atr-toolbox.
        %   file = er1.data.derivative(config, subject, protocol, desc)
        %   file = er1.data.derivative(config, subject, protocol, desc, 'Suffix', suffix)
        %
        %   Looks first in <out>/derivatives (maps this repository makes, er1.data.output_file) and then in the
        %   atr-toolbox derivatives of the data set (BIDS names, .nii.gz, unpacked once to <out>/tmp/derivatives so SPM
        %   can read them). Names used in this repository are translated to the toolbox's: B1map -> TB1map,
        %   <map>NLMmatch -> <map>NLM, R1seg c1/c2/c3 -> label-GM/WM/CSF_probseg, and the Sa2RAGE maps UNI B1map, head
        %   mask and mag inv2 -> desc-Sa2RAGE_TB1map, desc-Sa2RAGEhead_mask, desc-Sa2RAGEinv2_mag.
        %
        %   Inputs
        %     config     struct of paths (er1.config.setup)
        %     subject    e.g. 'sub-02'
        %     protocol   protocol struct (er1.config.protocols, er1.config.sa2rage_protocol); fields name and ses
        %     desc       the desc entity, e.g. 'ATR1DB1c'
        %
        %   Options
        %     'Suffix'   the suffix (default 'R1map')
        %
        %   Outputs
        %     file       the file; a map found nowhere gives the toolbox path, which does not exist (test with isfile)
        %
        %   See also er1.data.output_file, er1.data.series_file.

        arguments
            config (1, 1) struct
            subject (1, :) char
            protocol (1, 1) struct
            desc (1, :) char
            options.Suffix (1, :) char = 'R1map'
        end
        suffix = options.Suffix;

        if isempty(suffix)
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

        % --- 3. SPM cannot read .nii.gz: unpack once to <out>/tmp/derivatives (again if the source is newer) ---
        cache = fullfile(config.work, 'tmp', 'derivatives', subject, protocol.ses, 'anat');
        plain = fullfile(cache, erase(name, '.gz'));
        if ~isfile(plain) || dir(file).datenum > dir(plain).datenum
            gunzip(file, cache);
        end
        file = plain;
        end

        function file = output_file(config, subject, protocol, desc, options)
        %OUTPUT_FILE Path of a derivative this repository writes (BIDS-like names); the folder is created.
        %   file = er1.data.output_file(config, subject, protocol, desc)
        %   file = er1.data.output_file(config, subject, protocol, desc, 'Suffix', suffix)
        %
        %   Inputs
        %     config     struct of paths (er1.config.setup)
        %     subject    e.g. 'sub-02'
        %     protocol   protocol struct (fields name and ses)
        %     desc       the desc entity, e.g. 'ATR1DEta'
        %
        %   Options
        %     'Suffix'   the suffix (default 'R1map')
        %
        %   Outputs
        %     file       <out>/derivatives/<subject>/<ses>/anat/<subject>_<ses>_acq-<name>_desc-<desc>_<suffix>.nii
        %
        %   See also er1.data.derivative.

        arguments
            config (1, 1) struct
            subject (1, :) char
            protocol (1, 1) struct
            desc (1, :) char
            options.Suffix (1, :) char = 'R1map'
        end
        suffix = options.Suffix;

        folder = fullfile(config.work, 'derivatives', subject, protocol.ses, 'anat');
        if ~exist(folder, 'dir')
            mkdir(folder);
        end
        file = fullfile(folder, sprintf('%s_%s_acq-%s_desc-%s_%s.nii', subject, protocol.ses, protocol.name, desc, ...
            suffix));
        end

        function file = series_file(config, subject, series, descriptionSuffix)
        %SERIES_FILE Derivative of a series given as '<session>/<acquisition>' and '<desc>_<suffix>'.
        %   file = er1.data.series_file(config, subject, series, descriptionSuffix)
        %
        %   A short form of er1.data.derivative for code that names series by acquisition (A900 ... Sa2RAGE,
        %   Sa2RAGEpre) rather than by protocol struct.
        %
        %   Inputs
        %     config              struct of paths (er1.config.setup)
        %     subject             e.g. 'sub-01'
        %     series              session and acquisition, e.g. 'ses-1/C900' or 'ses-2/Sa2RAGE'
        %     descriptionSuffix   e.g. 'B1inMP2RAGE_B1map'; the text after the last underscore is the suffix
        %
        %   Outputs
        %     file                as er1.data.derivative
        %
        %   Example
        %     file = er1.data.series_file(config, 'sub-01', 'ses-1/C900', 'B1inMP2RAGE_B1map');

        arguments
            config (1, 1) struct
            subject (1, :) char
            series (1, :) char {mustContainText(series, '/')}
            descriptionSuffix (1, :) char
        end
        % session and acquisition of the series; desc and suffix split at the last underscore
        parts          = split(series, '/');
        cut            = find(descriptionSuffix == '_', 1, 'last');          % desc may itself contain underscores
        seriesProtocol = struct('ses', parts{1}, 'name', parts{2});
        file           = er1.data.derivative(config, subject, seriesProtocol, descriptionSuffix(1:cut - 1), ...
            'Suffix', descriptionSuffix(cut + 1:end));
        end

        function file = tissue_file(config, subject, protocol, iTissue)
        %TISSUE_FILE SPM tissue map of the R1 map of a series.
        %   file = er1.data.tissue_file(config, subject, protocol, iTissue)
        %
        %   Inputs
        %     config     struct of paths (er1.config.setup)
        %     subject    e.g. 'sub-02'
        %     protocol   protocol struct
        %     iTissue    1 GM, 2 WM, 3 CSF
        %
        %   Outputs
        %     file       the probability map (read it with er1.data.read: uint8 with slope 1/255)

        arguments
            config (1, 1) struct
            subject {mustBeTextScalar}
            protocol (1, 1) struct
            iTissue (1, 1) double {mustBeMember(iTissue, 1:3)}
        end
        file = er1.data.derivative(config, subject, protocol, 'R1seg', 'Suffix', sprintf('c%d', iTissue));
        end

        function file = result_file(config, name)
        %RESULT_FILE Path of an intermediate result.
        %   file = er1.data.result_file(config, name)
        %
        %   Inputs
        %     config   struct of paths (er1.config.setup)
        %     name     file name, e.g. 'eta_anchors_ses-1.csv'
        %
        %   Outputs
        %     file     <out>/results/<name>

        arguments
            config (1, 1) struct
            name {mustBeTextScalar}
        end
        file = fullfile(config.work, 'results', name);
        end

        function [files, side] = recon_files(config, subject, protocol)
        %RECON_FILES Complex reconstruction of a series (INV1/INV2, real/imaginary) and its sequence parameters.
        %   [files, side] = er1.data.recon_files(config, subject, protocol)
        %
        %   Inputs
        %     config     struct of paths (er1.config.setup)
        %     subject    e.g. 'sub-02'
        %     protocol   protocol struct of er1.config.protocols, or of er1.config.sa2rage_protocol
        %
        %   Outputs
        %     files      struct of file names: .inv1Real, .inv1Imag, .inv2Real, .inv2Imag (they do not exist for a
        %                series that does not exist)
        %     side       sequence parameters from the sidecars: .RepetitionTimePreparation_s, .EchoSpacing_ms,
        %                .InversionTime_ms, .FlipAngle_deg, .EchoTime_ms, .Matrix, .FOV_mm, .PartialFourier.slice,
        %                .GRAPPA, .FatNavRes_mm and, when given, .ReceiveCoilChannels and .TotalScanTime_s; empty for a
        %                series that does not exist
        %
        %   See also er1.data.read_complex, er1.model.sequence.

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

        % --- the four images: INV1/INV2, real/imaginary parts ---
        imageFile = @(inversion, part) fullfile(folder, sprintf('%s_part-%s_%s.nii.gz', stem(inversion), part, suffix));
        files     = struct('inv1Real', imageFile(1, 'real'), 'inv1Imag', imageFile(1, 'imag'), ...
            'inv2Real', imageFile(2, 'real'), 'inv2Imag', imageFile(2, 'imag'));

        % --- sequence parameters of the two sidecars (none for a series that does not exist) ---
        side = struct();
        if isfile(files.inv1Real)
            side = from_bids(fullfile(folder, sprintf('%s_%s.json', stem(1), suffix)), ...
                fullfile(folder, sprintf('%s_%s.json', stem(2), suffix)));
        end
        end

        function ranges = tissue_ranges(config)
        %TISSUE_RANGES R1 ranges [lower upper] of CSF, GM and WM.
        %   ranges = er1.data.tissue_ranges(config)
        %
        %   Inputs
        %     config   struct of paths (er1.config.setup)
        %
        %   Outputs
        %     ranges   struct with fields CSF, GM and WM, each [lower upper] percentile of the ATR R1 [1/s]
        %              (results/tissue_r1_ranges.json of er1.numbers.tissue_r1_ranges; percentiles of
        %              config/analysis.json)

        arguments
            config (1, 1) struct
        end
        rangeFile       = jsondecode(fileread(fullfile(config.work, 'results', 'tissue_r1_ranges.json')));
        parameters      = er1.config.analysis(config);
        lowerPercentile = sprintf('p%g', parameters.tissueRange.lower);
        upperPercentile = sprintf('p%g', parameters.tissueRange.upper);
        for name = {'CSF', 'GM', 'WM'}
            ranges.(name{1}) = [rangeFile.(name{1}).(lowerPercentile), rangeFile.(name{1}).(upperPercentile)];
        end
        end

    end
end

% --- local functions of recon_files ---

function side = from_bids(sidecarFile1, sidecarFile2)
% Acquisition facts of the two sidecars, in the units of the analysis.
sidecar1 = jsondecode(fileread(sidecarFile1));
sidecar2 = jsondecode(fileread(sidecarFile2));
side     = struct('RepetitionTimePreparation_s', sidecar1.RepetitionTimePreparation, ...
    'EchoSpacing_ms', 1e3 * sidecar1.RepetitionTimeExcitation, ...
    'InversionTime_ms', 1e3 * [sidecar1.InversionTime; sidecar2.InversionTime], ...
    'FlipAngle_deg', [sidecar1.FlipAngle; sidecar2.FlipAngle], ...
    'EchoTime_ms', 1e3 * sidecar1.EchoTime, ...
    'Matrix', sidecar1.AcquisitionMatrix(:), ...
    'FOV_mm', sidecar1.FieldOfView_mm(:), ...
    'PartialFourier', struct('phase', 1, 'slice', sidecar1.PartialFourier), ...
    'GRAPPA', [sidecar1.ParallelReductionFactorInPlane; 1], ...
    'FatNavRes_mm', sidecar1.Reconstruction.FatNavResolution_mm);

% --- optional fields ---
if isfield(sidecar1, 'ReceiveCoilChannels')
    side.ReceiveCoilChannels = sidecar1.ReceiveCoilChannels;
end
if isfield(sidecar1, 'TotalScanTime')
    side.TotalScanTime_s = sidecar1.TotalScanTime;
end
end

function mustContainText(value, pattern)
% Validator: value contains pattern (series_file needs '<session>/<acquisition>').
if ~contains(value, pattern)
    error('er1:data', 'Expected text containing ''%s'', e.g. ''ses-1/C900''; got ''%s''.', pattern, value);
end
end
