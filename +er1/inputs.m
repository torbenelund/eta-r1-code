classdef inputs
%INPUTS Eta paper, pipeline: maps besides the toolbox derivatives and the shared CAT12 results.
%   Static methods, one per step, called as er1.inputs.<name>(config, ...); help er1.inputs.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function series_extras(config, options)
        %SERIES_EXTRAS Maps the analysis reads besides the atr-toolbox derivatives.
        %   er1.inputs.series_extras(config)
        %   er1.inputs.series_extras(config, Name, Value)
        %
        %   Writes the |INV2| of every MP2RAGE series, and the B1+ map (atr.b1.sa2rage), head mask and |INV2| of the
        %   earlier Sa2RAGE of session 2. The main Sa2RAGE maps come from the toolbox derivatives.
        %
        %   Inputs
        %     config         struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'     subjects (default all three)
        %     'Overwrite'    true remakes maps that exist (default false)
        %
        %   Outputs (files in <out>/derivatives)
        %     desc-mag_inv2 of every series; desc-UNI_B1map, desc-head_mask and desc-mag_inv2 of the earlier Sa2RAGE
        %
        %   See also er1.config.sa2rage_protocol, atr.b1.sa2rage.

        arguments
            config (1, 1) struct             = er1.config.setup()
            options.Subjects cell            = {'sub-01', 'sub-02', 'sub-03'}
            options.Overwrite (1, 1) logical = false
        end
        for subject = options.Subjects
            % --- |INV2| of every MP2RAGE series (the coregistration target of the B1+ maps and atlases) ---
            allProtocols = er1.config.protocols(config);
            for protocol = allProtocols(:)'
                output = er1.data.output_file(config, subject{1}, protocol, 'mag', 'Suffix', 'inv2');
                recon  = er1.data.recon_files(config, subject{1}, protocol);
                if (isfile(output) && ~options.Overwrite) || ~isfile(recon.inv1Real)
                    continue
                end
                write_like(recon.inv2Real, abs(atr.io.read_image({recon.inv2Real, recon.inv2Imag})), output);
            end

            % --- the earlier Sa2RAGE of session 2: B1+ (atr.b1.sa2rage), head mask and |INV2| ---
            pre           = er1.config.sa2rage_protocol('ses-2', 'Earlier', true);
            [recon, side] = er1.data.recon_files(config, subject{1}, pre);
            output        = er1.data.output_file(config, subject{1}, pre, 'UNI', 'Suffix', 'B1map');
            if ~isfile(recon.inv1Real) || (isfile(output) && ~options.Overwrite)
                continue
            end
            [I1, I2]   = er1.data.read_complex(recon);
            [B1, head] = atr.b1.sa2rage(I1, I2, er1.model.sequence(side));
            write_like(recon.inv1Real, B1, output);
            write_like(recon.inv1Real, single(head), er1.data.output_file(config, subject{1}, pre, 'head', ...
                'Suffix', 'mask'));
            write_like(recon.inv1Real, abs(I2), er1.data.output_file(config, subject{1}, pre, 'mag', 'Suffix', 'inv2'));
            fprintf('%s %s: Sa2RAGE (earlier) B1+ median %.3f in the head\n', subject{1}, pre.ses, median(B1(head)));
        end
        end

        function cat12_import(config, options)
        %CAT12_IMPORT Copies the shared CAT12 results of the data set into <out>/cat12, where the analysis reads them.
        %   er1.inputs.cat12_import(config)
        %   er1.inputs.cat12_import(config, Name, Value)
        %
        %   Copies every file of config.cat12 (derivatives/cat12 of the data set: CAT12 segmentations p1-p3 and central
        %   surfaces of the reference R1 maps, the R1 maps sampled on the cortex, the thickness of the eta scan and the
        %   CAT12 reports) to the same relative path under <out>/cat12, decompressing .gz. With these in place,
        %   er1.cortex_maps.cortical_surfaces and er1.cortex_maps.eta_thickness skip their CAT12 steps.
        %   reproduce('RunCAT12', true) imports only the results of the eta scan ('Only', 'etascan'), unless
        %   RunCAT12EtaScan is true as well.
        %
        %   Inputs
        %     config         struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Overwrite'    true copies files that exist (default false)
        %     'Only'         '' (default) all files, 'etascan' only those of the eta scan
        %
        %   Outputs (files)
        %     <out>/cat12/...   the shared CAT12 results
        %
        %   See also er1.cortex_maps.cortical_surfaces, er1.cortex_maps.eta_thickness.

        arguments
            config (1, 1) struct             = er1.config.setup()
            options.Overwrite (1, 1) logical = false
            options.Only (1, :) char {mustBeMember(options.Only, {'', 'etascan'})} = ''
        end
        % every file of the shared CAT12 results (optionally only the eta-scan runs)
        files = dir(fullfile(config.cat12, '**', '*'));
        files = files(~[files.isdir]);
        if ~isempty(options.Only)
            files = files(contains({files.folder}, [filesep options.Only]));     % <sub>/etascan and CAT*/<sub>/etascan
        end
        nImported = 0;
        for file = files'
            % --- target: same relative path under <out>/cat12, without .gz ---
            relative = erase(fullfile(file.folder, file.name), [config.cat12 filesep]);
            output   = fullfile(config.work, 'cat12', regexprep(relative, '\.gz$', ''));
            if (isfile(output) && ~options.Overwrite) || any(strcmp(file.name, {'README.md', ...
                'dataset_description.json'}))
                continue
            end
            if ~exist(fileparts(output), 'dir')
                mkdir(fileparts(output));
            end
            if endsWith(file.name, '.gz')
                gunzip(fullfile(file.folder, file.name), fileparts(output));
            else
                copyfile(fullfile(file.folder, file.name), output);
            end
            nImported = nImported + 1;
        end
        fprintf('cat12_import: %d files from %s\n', nImported, config.cat12);
        end

    end
end

% --- local functions ---

function write_like(template, v, output)
% Single-precision NIfTI with the geometry of template.
% write v as single with the header of template (no scaling)
info              = niftiinfo(template);
info.Datatype     = 'single';
info.BitsPerPixel = 32;
info.MultiplicativeScaling = 1;
info.AdditiveOffset        = 0;
info.Filename              = '';
info.Compressed            = false;
niftiwrite(single(v), output, info);
end
