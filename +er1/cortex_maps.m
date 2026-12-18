classdef cortex_maps
%CORTEX_MAPS Eta paper, pipeline: R1 at mid-cortex and in the volume, its cross-protocol SD, thickness against eta.
%   Static methods, one per step, called as er1.cortex_maps.<name>(config, ...); help er1.cortex_maps.<name> gives the
%   details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function cortical_surfaces(config, options)
        %CORTICAL_SURFACES R1 of every protocol and model on one mid-GM surface (Figures 7, S4).
        %   er1.cortex_maps.cortical_surfaces(config)
        %   er1.cortex_maps.cortical_surfaces(config, Name, Value)
        %
        %   Builds, per subject, the cortical surface of the reference series (model ME: Sa2RAGE B1+ and eta(R1)) with
        %   CAT12 and samples on it the R1 of the protocols for five models: M0 (B1+ = 1, eta 0.96), MB (Sa2RAGE B1+,
        %   eta 0.96), MBc (Sa2RAGE B1+, the constant eta 'EtaConst' at which the GM and WM cross-protocol SDs of the
        %   constant-eta sweep cross; computed here with the look-ups of er1.eta_checks.eta_sweep), M0E (B1+ = 1,
        %   eta(R1)) and ME (Sa2RAGE B1+, eta(R1)). As in the 2D-LUT paper (Ruijters et al. 2025;
        %   github.com/torbenelund/2D-lookup-tools-for-MP2RAGE):
        %     1. CAT12 segmentation and surfaces of the reference ME R1 map (CAT input: the R1 map).
        %     2. Each protocol rigidly registered to the reference (|INV2|, NMI, as er1.eta_spatial.eta_map) and its R1
        %        maps resliced into the reference grid (trilinear).
        %     3. Mean curvature of the equi-volume mid-GM layer surface (CAT_Central2Pial -equivolume, CAT_DumpCurv) on
        %        the subject's mesh.
        %     4. Sampling at the equi-volume mid-GM depth (vol2surf, relative equi-volume mapping, GM, start = end = 0,
        %        trilinear; all maps in one batch). The curvature trend (polynomial of order 'CurvOrder': C and C^2) is
        %        regressed out of each unsmoothed sample on the subject's mesh (both hemispheres; mean kept), which is
        %        then resampled to the 164k FreeSurfer average mesh (both hemispheres merged) with FWHM 'FWHM' on the
        %        surface. The 2D-LUT paper (order 1) fits the smoothed average-mesh maps instead, which leaves a
        %        non-linear residual against the local curvature.
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'    subjects (default all three)
        %     'FWHM'        smoothing on the surface [mm] (default 6)
        %     'Overwrite'   true reruns CAT12 (default false: the CAT12 run is reused when its surfaces exist)
        %     'Resample'    true redoes steps 3-4 only (default false)
        %     'EtaConst'    the constant eta of model MBc (default 0.84, key eta/sweep/cross/eta)
        %     'CurvOrder'   order of the curvature regression (default 2)
        %     'Session'     session (default 'ses-1')
        %     'Reference'   series whose ME map gives the surface (default 'C900')
        %     'Protocols'   series sampled on it (default A-E900)
        %     'Tag'         subfolder of <out>/cat12/<sub>/ and suffix of the CAT12 name ('' (default) for the 0.9 mm
        %                   set; the 0.6 mm set: 'Session' 'ses-2', 'Reference' 'C600', 'Protocols' {A600 B600 C600},
        %                   'Tag' 'ses-2_C600')
        %
        %   Outputs (files in <out>/cat12)
        %     <sub>/[<Tag>/]: CAT12 input, resliced volumes vol/, surface data surf/ (s<FWHM>.mesh.curvcor.R1EqVol050_
        %     <protocol>_<model>.gii); CAT12 output, layer surfaces and native-mesh samples in derivatives/CAT*/<sub>/
        %
        %   Reads: derivatives ATR1D, ATR1DB1c, ATR1DEtaR1, ATR1DEtaR1noB1, mag inv2, head mask, B1inMP2RAGE, B1valid;
        %   the complex images and sidecars for MBc.
        %
        %   See also er1.cortex_maps.sd_volumes, fig_maps.cortex.

        arguments
            config (1, 1) struct             = er1.config.setup()
            options.Subjects cell            = {'sub-01', 'sub-02', 'sub-03'}
            options.FWHM (1, 1) double       = 6
            options.Overwrite (1, 1) logical = false
            options.Resample (1, 1) logical  = false
            options.EtaConst (1, 1) double   = 0.84
            options.Session (1, :) char      = 'ses-1'
            options.Reference (1, :) char    = 'C900'
            options.Protocols cell           = {'A900', 'B900', 'C900', 'D900', 'E900'}
            options.Tag (1, :) char          = ''
            options.CurvOrder (1, 1) double {mustBeInteger, mustBePositive} = 2
        end
        addpath(config.spm);
        spm('defaults', 'fmri');
        spm_jobman('initcfg');
        cat_get_defaults('extopts.expertgui', 2);
        % settings: protocols, reference series, models and file names
        parameters    = er1.config.analysis(config);
        protocols     = er1.config.protocols(config, 'Session', options.Session);
        names         = options.Protocols;
        reference     = protocols(strcmp({protocols.name}, options.Reference));
        % the five models: M0, MB, MBc (Sa2RAGE B1+, constant eta EtaConst), M0E (B1+ = 1, eta(R1)), ME
        models        = {'M0', 'MB', 'MBc', 'M0E', 'ME'};
        magnitudeFile = @(subject, protocol) er1.data.derivative(config, subject, protocol, 'mag', 'Suffix', 'inv2');
        r1file        = @(subject, protocol, model) model_file(config, subject, protocol, model);
        for subject = options.Subjects
            % output folders vol/ (resliced R1) and surf/ (surface samples) of this subject and set
            root = fullfile(config.work, 'cat12', subject{1}, options.Tag);
            base = sprintf('R1_%s', subject{1});                 % CAT12 subject name of the surfaces
            if ~isempty(options.Tag)
                base = sprintf('R1_%s_%s', subject{1}, strrep(options.Tag, '-', ''));
            end
            volumeFolder  = fullfile(root, 'vol');
            surfaceFolder = fullfile(root, 'surf');
            if ~exist(volumeFolder, 'dir')
                mkdir(volumeFolder);
            end
            started = tic;
            %% 1. CAT12 on the reference ME R1 map
            cat12Input = fullfile(root, [base '.nii']);
            if ~exist(surfaceFolder, 'dir')
                mkdir(surfaceFolder);
            end
            % CAT12 writes BIDS-style: <work>/cat12/derivatives/CAT*/<sub>/
            cat12Folder = cat12_folder(config, base);
            if isempty(cat12Folder) || options.Overwrite
                % CAT12 input: the reference ME map, negative and non-finite values set to 0
                R1Volume = spm_vol(r1file(subject{1}, reference, 'ME'));
                R1Map    = spm_read_vols(R1Volume);
                R1Map(~isfinite(R1Map) | R1Map < 0) = 0;
                R1Volume.fname = cat12Input;
                R1Volume.dt    = [spm_type('float32') 0];
                R1Volume.pinfo = [1; 0; 0];
                spm_write_vol(R1Volume, R1Map);
                % CAT12 segmentation with surfaces; native tissue maps, no warps
                catJob                      = struct();
                catJob.data                 = {[cat12Input ',1']};
                catJob.nproc                = 0;                                    % no parallel CAT12 processes
                catJob.opts.tpm             = {fullfile(spm('dir'), 'tpm', 'TPM.nii')};
                catJob.opts.affreg          = 'mni';
                catJob.output.surface       = 1;
                catJob.output.ROImenu.noROI = struct([]);
                catJob.output.GM.native     = 1;
                catJob.output.WM.native     = 1;
                catJob.output.CSF.native    = 1;
                catJob.output.warps         = [0 0];
                matlabbatch                 = {};
                matlabbatch{1}.spm.tools.cat.estwrite = catJob;
                spm_jobman('run', matlabbatch);
                fprintf('%s: CAT12 done (%.0f min)\n', subject{1}, toc(started) / 60);
                cat12Folder = cat12_folder(config, base);
            end
            %% 2. reslice the R1 maps into the reference grid (only the missing ones)
            referenceVolume = spm_vol(magnitudeFile(subject{1}, reference));
            for protocolName = names
                protocol = protocols(strcmp({protocols.name}, protocolName{1}));
                % the models whose resliced map is missing (all with Overwrite)
                output   = @(model) fullfile(volumeFolder, sprintf('R1_%s_%s.nii', protocolName{1}, model));
                need     = models(~cellfun(@(model) isfile(output(model)), models) | options.Overwrite);
                if isempty(need)
                    continue
                end
                % rigid registration of this protocol to the reference (|INV2|, NMI)
                if strcmp(protocolName{1}, reference.name)
                    transform = eye(4);
                else
                    protocolVolume = spm_vol(magnitudeFile(subject{1}, protocol));
                    x              = spm_coreg(referenceVolume, protocolVolume, struct('cost_fun', 'nmi', ...
                        'sep', parameters.etaMap.coregSep, 'tol', parameters.b1Correction.coregTol));
                    transform      = spm_matrix(x(:)');
                    fprintf('%s %s -> %s: translation %s mm\n', subject{1}, protocolName{1}, reference.name, ...
                        mat2str(x(1:3), 3));
                end
                % each missing model map: MBc is recomputed with the constant eta, the others are read
                for model = need
                    if strcmp(model{1}, 'MBc')
                        protocolVolume = spm_vol(r1file(subject{1}, protocol, 'MB'));     % same grid
                        R1Map          = er1.model.constant_eta_r1(config, subject{1}, protocol, options.EtaConst);
                    else
                        protocolVolume = spm_vol(r1file(subject{1}, protocol, model{1}));
                        R1Map          = spm_read_vols(protocolVolume);
                    end
                    % trilinear sampling in the reference grid:
                    % reference voxel -> world -> protocol world (rigid transform) -> protocol voxel
                    [iVoxel, jVoxel, kVoxel] = ndgrid(1:referenceVolume.dim(1), 1:referenceVolume.dim(2), ...
                        1:referenceVolume.dim(3));
                    coordinates             = (protocolVolume.mat \ transform * referenceVolume.mat) ...
                        * [iVoxel(:)'; jVoxel(:)'; kVoxel(:)'; ones(1, numel(iVoxel))];
                    clear iVoxel jVoxel kVoxel
                    R1Map(~isfinite(R1Map)) = 0;
                    R1Resampled             = reshape(spm_sample_vol(R1Map, coordinates(1, :), coordinates(2, :), ...
                        coordinates(3, :), 1), referenceVolume.dim);
                    % float32, unscaled
                    outputVolume         = referenceVolume;
                    outputVolume.fname   = output(model{1});
                    outputVolume.dt      = [spm_type('float32') 0];
                    outputVolume.pinfo   = [1; 0; 0];
                    outputVolume.descrip = sprintf('R1 %s %s in the %s grid', protocolName{1}, model{1}, ...
                        reference.name);
                    spm_write_vol(outputVolume, R1Resampled);
                end
            end
            % surface sample names of every protocol and model; those not yet made are to do (with the shared CAT12
            % derivatives they all exist and steps 3-4 are skipped)
            tags = {};
            for protocolName = names
                for model = models
                    tags{end + 1} = sprintf('R1EqVol050_%s_%s', protocolName{1}, model{1}); %#ok<AGROW>
                end
            end
            % final files: smoothed (s<FWHM>), on the average mesh, curvature-corrected (curvcor)
            finals = cellfun(@(tag) fullfile(surfaceFolder, sprintf('s%g.mesh.curvcor.%s.gii', options.FWHM, tag)), ...
                tags, 'UniformOutput', false);
            todo   = find(~cellfun(@isfile, finals) | options.Overwrite | options.Resample);
            %% 3. curvature of the equi-volume mid-GM layer (only when samples are to be made)
            if ~isempty(todo)
                % mean curvature of the equi-volume mid-GM layer per hemisphere, on the subject's mesh
                % (CAT_Central2Pial makes the layer, CAT_DumpCurv its mean curvature); cnat: native-mesh curvature
                cnat = cellfun(@(hemisphere) fullfile(cat12Folder, sprintf('%s.curvaturelayerEqVol050.%s', ...
                    hemisphere, base)), {'lh', 'rh'}, 'UniformOutput', false);
                if ~all(cellfun(@isfile, cnat)) || options.Overwrite
                    for hemisphere = {'lh', 'rh'}
                        centralFile   = fullfile(cat12Folder, sprintf('%s.central.%s.gii', hemisphere{1}, base));
                        pbtFile       = fullfile(cat12Folder, sprintf('%s.pbt.%s', hemisphere{1}, base));
                        layer         = fullfile(cat12Folder, sprintf('%s.layerEqVol050.%s.gii', hemisphere{1}, base));
                        curvatureFile = fullfile(cat12Folder, sprintf('%s.curvaturelayerEqVol050.%s', ...
                            hemisphere{1}, base));
                        cat_system(sprintf('CAT_Central2Pial -equivolume -weight 1 "%s" "%s" "%s" 0', centralFile, ...
                            pbtFile, layer), 2);
                        cat_system(sprintf('CAT_DumpCurv "%s" "%s" 0 1', layer, curvatureFile), 2);
                    end
                end
            end
            %% 4. sample all maps at the equi-volume mid-GM depth (one vol2surf batch, one resampling call for all)
            if ~isempty(todo)
                % vol2surf: median of the maps at the equi-volume mid-GM depth
                % (startpoint = endpoint = 0: the single equi-volume depth halfway through GM)
                vol2surfJob          = struct();
                vol2surfJob.data_vol = cellfun(@(tag) ...
                    fullfile(volumeFolder, [strrep(tag, 'R1EqVol050_', 'R1_') '.nii']), tags(todo), ...
                    'UniformOutput', false)';
                vol2surfJob.data_mesh_lh  = {fullfile(cat12Folder, sprintf('lh.central.%s.gii', base))};
                vol2surfJob.sample        = {'median'};
                vol2surfJob.interp        = {'linear'};
                vol2surfJob.datafieldname = 'EqVol050';
                vol2surfJob.mapping.rel_equivol_mapping = ...
                    struct('class', 'GM', 'startpoint', 0, 'steps', 1, 'endpoint', 0);
                matlabbatch = {};
                matlabbatch{1}.spm.tools.cat.stools.vol2surf = vol2surfJob;
                % vol2surf writes one file per map and hemisphere; it returns the left ones, the right ones are named
                % alike with 'rh'
                jobOutput  = spm_jobman('run', matlabbatch);
                leftInputs = jobOutput{1}.lh(:);
                % curvature regression: unsmoothed R1 against the unsmoothed curvature on the subject's mesh (both
                % hemispheres), before resampling
                curvatureNative = [read_tex(cnat{1}); read_tex(cnat{2})];
                for i = 1:numel(leftInputs)
                    rightInput     = fullfile(fileparts(leftInputs{i}), ['rh' extractAfter(spm_file(leftInputs{i}, ...
                        'filename'), 2)]);
                    % R1 of both hemispheres stacked (left first), as the curvature
                    hemisphereR1   = {read_tex(leftInputs{i}), read_tex(rightInput)};
                    surfaceR1      = [hemisphereR1{1}; hemisphereR1{2}];
                    isValid        = isfinite(surfaceR1) & isfinite(curvatureNative) & surfaceR1 > 0;
                    curvatureTerms = curvatureNative(isValid) .^ (1:options.CurvOrder);
                    % least squares R1 = sum_k beta_k curvature^k + constant, with the powers of the curvature centred,
                    % so that removing them keeps the mean R1
                    curvatureTerms      = curvatureTerms - mean(curvatureTerms, 1);
                    beta                = [curvatureTerms, ones(nnz(isValid), 1)] \ surfaceR1(isValid);
                    surfaceR1(isValid)  = surfaceR1(isValid) - curvatureTerms * beta(1:options.CurvOrder);
                    surfaceR1(~isValid) = NaN;
                    % written back per hemisphere as EqVol050cc (curvature-corrected)
                    output              = {leftInputs{i}, rightInput};
                    for hemisphere = 1:2
                        output{hemisphere} = strrep(output{hemisphere}, '.EqVol050_', '.EqVol050cc_');
                        hemisphereVertices = (hemisphere - 1) * numel(hemisphereR1{1}) ...
                            + (1:numel(hemisphereR1{hemisphere}));
                        cat_io_FreeSurfer('write_surf_data', output{hemisphere}, surfaceR1(hemisphereVertices));
                    end
                    leftInputs{i} = output{1};
                end
                % resample to the 164k average mesh and smooth FWHM mm on the surface
                job = struct('data_surf', {leftInputs}, 'fwhm_surf', options.FWHM, 'verb', 0, 'mesh32k', 0, ...
                    'merge_hemi', 1, 'nproc', 0, 'lazy', 0);
                resampled = cat_surf_resamp(job);
                % save the samples (NaN where not valid)
                for i = 1:numel(todo)
                    R1Vertex      = read_gifti_data(resampled.sample.Psdata{i});
                    R1Vertex(~(isfinite(R1Vertex) & R1Vertex > 0)) = NaN;
                    save(gifti(struct('cdata', single(R1Vertex))), finals{todo(i)});
                    delete(resampled.sample.Psdata{i}, strrep(resampled.sample.Psdata{i}, '.gii', '.dat'));
                end
            end
            fprintf('%s: surfaces done (%.0f min)\n', subject{1}, toc(started) / 60);
        end
        end

        function sd_volumes(config, options)
        %SD_VOLUMES Voxel-wise SD over the protocols of the R1 maps, per model (Figures 8, S5-S9).
        %   er1.cortex_maps.sd_volumes(config)
        %   er1.cortex_maps.sd_volumes(config, Name, Value)
        %
        %   Reads, per subject, the R1 maps of er1.cortex_maps.cortical_surfaces step 2 (each protocol rigidly
        %   registered to the reference series and resliced into its grid) and writes, per model (M0, MB, MBc, M0E, ME),
        %   the voxel-wise SD over the protocols. Brain mask: GM + WM + CSF of the CAT12 segmentation of the reference
        %   ME map (p1 + p2 + p3 > 0.5), covered (R1 > 0) by every protocol; SD outside it is NaN. Each R1 map is first
        %   smoothed within the mask (normalised convolution: smooth(R1 .* mask) ./ smooth(mask), Gaussian; 6 mm as on
        %   the surface).
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'    subjects (default all three)
        %     'Set'         '900' (default: A-E900 in the C900 grid of session 1) or '600' (A-C600 in the C600 grid of
        %                   session 2)
        %     'FWHM'        smoothing [mm] (default 6)
        %     'Overwrite'   true remakes maps that exist (default false)
        %
        %   Outputs (files)
        %     <out>/cat12/<sub>/[ses-2_C600/]vol/s<FWHM>SD<set>CSF_<model>.nii
        %
        %   Reads: <out>/cat12/<sub>/[ses-2_C600/]vol/R1_<protocol>_<model>.nii; CAT12 p1-p3 of the reference.
        %
        %   See also er1.cortex_maps.cortical_surfaces, fig_maps.volume.

        arguments
            config (1, 1) struct  = er1.config.setup()
            options.Subjects cell = {'sub-01', 'sub-02', 'sub-03'}
            options.Set (1, :) char {mustBeMember(options.Set, {'900', '600'})} = '900'
            options.FWHM (1, 1) double {mustBePositive} = 6
            options.Overwrite (1, 1) logical            = false
        end
        addpath(config.spm);

        % protocols, folder and CAT12 name of the set
        models = {'M0', 'MB', 'MBc', 'M0E', 'ME'};
        if strcmp(options.Set, '900')
            protocolNames = {'A900', 'B900', 'C900', 'D900', 'E900'};
            tag           = '';
            base          = @(name) ['R1_' name];
        else
            protocolNames = {'A600', 'B600', 'C600'};
            tag           = 'ses-2_C600';
            base          = @(name) ['R1_' name '_ses2_C600'];
        end
        cat12Derivatives = dir(fullfile(config.work, 'cat12', 'derivatives', 'CAT*'));

        for subject = options.Subjects
            % mask from the CAT12 tissue maps of the reference: GM + WM + CSF, p > 0.5
            volumeFolder      = fullfile(config.work, 'cat12', subject{1}, tag, 'vol');
            cat12Folder       = fullfile(cat12Derivatives(1).folder, cat12Derivatives(1).name, subject{1}, tag);
            probabilityFile   = @(iTissue) fullfile(cat12Folder, sprintf('p%d%s.nii', iTissue, base(subject{1})));
            probabilityVolume = spm_vol(probabilityFile(1));
            mask              = spm_read_vols(probabilityVolume) + spm_read_vols(spm_vol(probabilityFile(2))) ...
                + spm_read_vols(spm_vol(probabilityFile(3))) > 0.5;
            fwhmVoxels        = options.FWHM ./ sqrt(sum(probabilityVolume.mat(1:3, 1:3) .^ 2)); % FWHM in voxels

            % per model: the maps of all protocols, normalised smoothing within the covered mask, SD over protocols
            for model = models
                output = fullfile(volumeFolder, sprintf('s%gSD%sCSF_%s.nii', options.FWHM, options.Set, model{1}));
                if isfile(output) && ~options.Overwrite
                    continue
                end
                % the resliced maps of all protocols; they must be in the grid of the tissue maps
                R1Maps = zeros([probabilityVolume.dim numel(protocolNames)]);
                for k = 1:numel(protocolNames)
                    R1Volume = spm_vol(fullfile(volumeFolder, sprintf('R1_%s_%s.nii', protocolNames{k}, model{1})));
                    assert(isequal(R1Volume.dim, probabilityVolume.dim) ...
                        && max(abs(R1Volume.mat(:) - probabilityVolume.mat(:))) < 1e-4, ...
                        'grid mismatch: %s', R1Volume.fname);
                    R1Maps(:, :, :, k) = spm_read_vols(R1Volume);
                end
                cover = mask & all(isfinite(R1Maps) & R1Maps > 0, 4);         % brain covered by every protocol
                % normalised smoothing: smooth(R1 .* cover) ./ smooth(cover)
                R1Maps(~repmat(cover, [1 1 1 numel(protocolNames)])) = 0;
                coverSmooth = smooth_3d(double(cover), fwhmVoxels);
                for k = 1:numel(protocolNames)
                    R1Maps(:, :, :, k) = smooth_3d(R1Maps(:, :, :, k), fwhmVoxels) ./ coverSmooth;
                end
                sdVolume = std(R1Maps, 0, 4);
                if nnz(mask & ~cover) > 0
                    fprintf('%s %s: %d brain voxels not covered by all protocols\n', subject{1}, model{1}, ...
                        nnz(mask & ~cover));
                end
                write(probabilityVolume, output, sdVolume, cover, sprintf('SD of R1 over %s, %s, FWHM %g mm', ...
                    strjoin(protocolNames, ' '), model{1}, options.FWHM));
                fprintf('%s %s %s FWHM %g: median SD in brain %.4f\n', subject{1}, options.Set, model{1}, ...
                    options.FWHM, median(sdVolume(cover)));
            end
        end
        end

        function result = eta_thickness(config, options)
        %ETA_THICKNESS CAT12 cortical thickness and tissue volumes of one series against a constant eta.
        %   er1.cortex_maps.eta_thickness(config)
        %   er1.cortex_maps.eta_thickness(config, Name, Value)
        %   result = er1.cortex_maps.eta_thickness(config, 'Collect', true)
        %
        %   Recomputes the R1 map of the series with the Sa2RAGE B1+ and each constant eta of 'Eta'
        %   (er1.model.constant_eta_r1, look-ups of er1.eta_checks.eta_sweep) and runs CAT12 on it (segmentation and
        %   surfaces, as er1.cortex_maps.cortical_surfaces step 1); eta NaN takes the ME map (Sa2RAGE B1+, eta(R1)) as
        %   the reference. Per run, the CAT12 thickness of both hemispheres is resampled to the 164k average mesh. The
        %   runs of one call go in parallel processes. With 'Collect', all finished runs are read.
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'    subjects (default all three)
        %     'Eta'         the constant eta values (default [0.96:-0.01:0.80, NaN])
        %     'Series'      the series (default 'C900')
        %     'Session'     its session (default 'ses-1')
        %     'FWHM'        smoothing of the thickness on the surface [mm] (default 6)
        %     'Collect'     true reads the finished runs instead of running CAT12 (default false)
        %
        %   Outputs
        %     result        with Collect: global mean and SD of the thickness, GM, WM and CSF volumes and TIV (CAT12
        %                   report), and the median over the cortex of the resampled thickness, per subject and eta
        %     files         <out>/cat12/<sub>/etascan/R1_<sub>_eta<100 eta>.nii (and _etaR1), the CAT12 output in
        %                   <out>/cat12/derivatives/CAT*/<sub>/, s<FWHM>.mesh.thickness.<name>.gii; with Collect:
        %                   results/eta_thickness.json
        %
        %   Reads: the complex images; derivatives B1inMP2RAGE, B1valid, head mask, ATR1DEtaR1 of the series.
        %
        %   See also er1.cortex_maps.cortical_surfaces, er1.model.constant_eta_r1.

        arguments
            config (1, 1) struct           = er1.config.setup()
            options.Subjects cell          = {'sub-01', 'sub-02', 'sub-03'}
            options.Eta double             = [0.96:-0.01:0.80, NaN]
            options.Series (1, :) char     = 'C900'
            options.Session (1, :) char    = 'ses-1'
            options.FWHM (1, 1) double     = 6
            options.Collect (1, 1) logical = false
        end
        addpath(config.spm, fullfile(config.spm, 'toolbox', 'CAT'));
        spm('defaults', 'fmri');
        spm_jobman('initcfg');
        cat_get_defaults('extopts.expertgui', 2);
        % settings: series and subjects; one CAT12 run per subject and eta in cat12/<sub>/etascan
        parameters = er1.config.analysis(config);
        protocols  = er1.config.protocols(config, 'Session', options.Session);
        protocol   = protocols(strcmp({protocols.name}, options.Series));
        result     = struct();
        for subject = options.Subjects
            root = fullfile(config.work, 'cat12', subject{1}, 'etascan');
            if ~exist(root, 'dir')
                mkdir(root);
            end
            % per eta: collect the results, or make the R1 map, run CAT12 and resample the thickness
            for eta = options.Eta
                name = run_name(subject{1}, eta);
                if options.Collect
                    result = collect(config, result, root, subject{1}, name, eta, options.FWHM);
                    continue
                end
                started = tic;
                thick   = fullfile(root, sprintf('s%g.mesh.thickness.%s.gii', options.FWHM, name));
                if isfile(thick)
                    continue
                end
                %% R1 map and CAT12
                cat12Folder = cat12_report_folder(config, name);
                if isempty(cat12Folder)
                    % R1 with this constant eta (eta NaN: the ME map), written as CAT12 input
                    reference = er1.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1');
                    R1Volume  = spm_vol(reference);
                    if isnan(eta)
                        R1Map = spm_read_vols(R1Volume);
                    else
                        R1Map = er1.model.constant_eta_r1(config, subject{1}, protocol, eta);
                    end
                    R1Map(~isfinite(R1Map) | R1Map < 0) = 0;
                    cat12Input       = fullfile(root, [name '.nii']);
                    R1Volume.fname   = cat12Input;
                    R1Volume.dt      = [spm_type('float32') 0];
                    R1Volume.pinfo   = [1; 0; 0];
                    R1Volume.descrip = sprintf('R1 %s eta %g', options.Series, eta);
                    spm_write_vol(R1Volume, R1Map);
                    % CAT12 segmentation with surfaces, as in cortical_surfaces
                    catJob                      = struct();
                    catJob.data                 = {[cat12Input ',1']};
                    catJob.nproc                = 0;
                    catJob.opts.tpm             = {fullfile(spm('dir'), 'tpm', 'TPM.nii')};
                    catJob.opts.affreg          = 'mni';
                    catJob.output.surface       = 1;
                    catJob.output.ROImenu.noROI = struct([]);
                    catJob.output.GM.native     = 1;
                    catJob.output.WM.native     = 1;
                    catJob.output.CSF.native    = 1;
                    catJob.output.warps         = [0 0];
                    matlabbatch                 = {};
                    matlabbatch{1}.spm.tools.cat.estwrite = catJob;
                    spm_jobman('run', matlabbatch);
                    cat12Folder = cat12_report_folder(config, name);
                end
                %% thickness on the average mesh
                % (given the left hemisphere, cat_surf_resamp also takes the right one and merges them)
                job = struct('data_surf', {{fullfile(cat12Folder, sprintf('lh.thickness.%s', name))}}, ...
                    'fwhm_surf', options.FWHM, 'verb', 0, 'mesh32k', 0, 'merge_hemi', 1, 'nproc', 0, 'lazy', 0);
                resampled = cat_surf_resamp(job);
                save(gifti(struct('cdata', single(read_gifti_data(resampled.sample.Psdata{1})))), thick);
                delete(resampled.sample.Psdata{1}, strrep(resampled.sample.Psdata{1}, '.gii', '.dat'));
                fprintf('%s eta %g: done (%.0f min)\n', subject{1}, eta, toc(started) / 60);
            end
        end
        % all collected measures in one JSON
        if options.Collect
            writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', 'eta_thickness.json'));
        end
        end

    end
end

% --- local functions ---

function data = read_gifti_data(file)
% Data of a resampled CAT12 GIFTI. Its external .dat file is named relative to the GIFTI's folder, and gifti reads it
% relative to the current folder, so the function works in that folder (restored on exit).
here    = cd(fileparts(file));
restore = onCleanup(@() cd(here));
surface = gifti(file);
data    = double(surface.cdata(:));
end

function values = read_tex(file)
% Values of a CAT12 native-mesh texture, as a column.
values = double(cat_io_FreeSurfer('read_surf_data', file));
values = values(:);
end

function folder = cat12_folder(config, base)
% Folder of the CAT12 surfaces named base ('' if CAT12 has not run).
matches = dir(fullfile(config.work, 'cat12', '**', sprintf('lh.central.%s.gii', base)));
folder  = '';
if ~isempty(matches)
    folder = matches(1).folder;
end
end

function file = model_file(config, subject, protocol, model)
% R1 map of one series for model M0, MB, M0E or ME (desc of the atr-toolbox derivative).
switch model
    case 'M0'
        file = er1.data.derivative(config, subject, protocol, 'ATR1D');
    case 'MB'
        file = er1.data.derivative(config, subject, protocol, 'ATR1DB1c');
    case 'ME'
        file = er1.data.derivative(config, subject, protocol, 'ATR1DEtaR1');
    case 'M0E'
        file = er1.data.derivative(config, subject, protocol, 'ATR1DEtaR1noB1');
end
end

function smoothed = smooth_3d(volume, fwhmVoxels)
% Gaussian smoothing of a volume (SPM), FWHM in voxels.
smoothed = zeros(size(volume));
spm_smooth(volume, smoothed, fwhmVoxels);
end

function write(templateVolume, fileName, Y, mask, descrip)
% Writes Y (NaN outside the mask) as float32 in the grid of templateVolume.
Y(~mask)             = NaN;
outputVolume         = templateVolume;
outputVolume.fname   = fileName;
outputVolume.dt      = [spm_type('float32') 0];
outputVolume.pinfo   = [1; 0; 0];
outputVolume.descrip = descrip;
spm_write_vol(outputVolume, Y);
end

function name = run_name(subject, eta)
% Name of the CAT12 run of one subject and eta: R1_<sub>_eta<100 eta>, or R1_<sub>_etaR1 for the ME map (eta NaN).
if isnan(eta)
    name = sprintf('R1_%s_etaR1', subject);
else
    name = sprintf('R1_%s_eta%03d', subject, round(100 * eta));
end
end

function result = collect(config, result, root, subject, name, eta, fwhm)
% CAT12 report measures and the median resampled thickness of one finished run
cat12Folder = cat12_report_folder(config, name);
thick       = fullfile(root, sprintf('s%g.mesh.thickness.%s.gii', fwhm, name));
if isempty(cat12Folder) || ~isfile(thick)
    return
end
% CAT12 report: mean thickness, tissue volumes and TIV; median thickness on the cortex mask of the mesh
report   = cat_io_xml(fullfile(cat12Folder, sprintf('cat_%s.xml', name)));
measures = report.subjectmeasures;
% cell when read from CAT's .mat cache, array from the xml
thickness = measures.dist_thickness;
if iscell(thickness)
    thickness = thickness{1};
end
% cortex mask of the 164k average mesh (CAT12 templates), both hemispheres
templateFolder  = fullfile(config.spm, 'toolbox', 'CAT', 'templates_surfaces');
cortex          = [read_mask(fullfile(templateFolder, 'lh.mask')); read_mask(fullfile(templateFolder, 'rh.mask'))];
thicknessValues = double(gifti(thick).cdata);
thicknessValues = thicknessValues(1:numel(cortex));
% one entry per run; vol_abs_CGW holds the absolute CSF, GM and WM volumes
entry           = struct('eta', eta, 'thicknessMean', thickness(1), 'thicknessSD', thickness(2), ...
    'thicknessMedianMesh', median(thicknessValues(cortex & isfinite(thicknessValues))), ...
    'volCSF', measures.vol_abs_CGW(1), 'volGM', measures.vol_abs_CGW(2), 'volWM', measures.vol_abs_CGW(3), ...
    'TIV', measures.vol_TIV);
field = matlab.lang.makeValidName(subject);
if isfield(result, field)
    result.(field)(end + 1) = entry;
else
    result.(field) = entry;
end
end

function mask = read_mask(file)
% Logical mask of a CAT12 surface mask file (FreeSurfer format, or a text file as fallback).
try
    mask = cat_io_FreeSurfer('read_surf_data', file);
catch
    mask = spm_load(file);
end
mask = mask(:) > 0.5;
end

function folder = cat12_report_folder(config, base)
% Folder of the CAT12 run named base, found by its report ('' if CAT12 has not run).
matches = dir(fullfile(config.work, 'cat12', '**', sprintf('cat_%s.xml', base)));
folder  = '';
if ~isempty(matches)
    folder = matches(1).folder;
end
end
