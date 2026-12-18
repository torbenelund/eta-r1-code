classdef b1_source
%B1_SOURCE Eta paper, analysis: B1+ fitted from the MP2RAGE protocols themselves, against the Sa2RAGE map (Figure S10).
%   Static methods, one per step, called as er1.b1_source.<name>(config, ...); help er1.b1_source.<name> gives the
%   details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function self_b1_fit(config, options)
        %SELF_B1_FIT B1+ fitted from the five 0.9 mm MP2RAGE protocols, without the Sa2RAGE (Figure S10).
        %   er1.b1_source.self_b1_fit(config)
        %   er1.b1_source.self_b1_fit(config, Name, Value)
        %
        %   Fits, per subject and voxel of GM + WM (ses-1, C900 grid of the CAT12 results, p1 + p2 > 0.5), the scale k
        %   of the Sa2RAGE B1+ map at which the five protocols A900-E900 give the most similar R1 (model ME,
        %   leave-one-subject-out eta(R1) line): the R1 maps are smoothed within the mask and turned into ATR with the
        %   Sa2RAGE B1+, then looked up again with k B1+ for every k of 'KGrid' (Newton steps on the ATR), and the k of
        %   minimal variance over the protocols is found by a parabola. The map k B1map, smoothed within the mask, is
        %   the MP2RAGE-derived B1+.
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'    subjects (default all three)
        %     'FWHM'        smoothing [mm] (default 6)
        %     'KGrid'       the scales k (default 0.60:0.01:1.55)
        %
        %   Outputs (files)
        %     results/loo_b1/<sub>/B1_self5_s6.nii   read by er1.b1_source.self_b1_600_maps
        %
        %   Reads: <out>/cat12/<sub>/vol/R1_<protocol>_ME.nii (er1.cortex_maps.cortical_surfaces), the CAT12 tissue
        %   maps, the Sa2RAGE B1+ of C900 (ses-1), results/eta_line.json.
        %
        %   See also er1.b1_source.self_b1_600_maps, er1.b1_source.b1_source_numbers.

        arguments
            config (1, 1) struct        = er1.config.setup()
            options.Subjects cell       = {'sub-01', 'sub-02', 'sub-03'}
            options.FWHM (1, 1) double  = 6
            options.KGrid (1, :) double = 0.60:0.01:1.55
        end
        addpath(config.spm);

        % --- settings: protocols, k grid and the (R1, B1+) grid of the ATR look-up ---
        etaLine       = jsondecode(fileread(fullfile(config.work, 'results', 'eta_line.json')));
        protocolNames = {'A900', 'B900', 'C900', 'D900', 'E900'};
        nProtocols    = numel(protocolNames);
        session       = 'ses-1';
        protocols     = er1.config.protocols(config, 'Session', session);
        K             = options.KGrid;
        nK            = numel(K);
        stepK         = K(2) - K(1);
        R1Grid        = (0.15:0.005:3.6)';
        B1Grid        = 0.3:0.01:2.0;
        % every (R1, B1+) pair of the grid, for the ATR tables
        [R1Mesh, B1Mesh] = ndgrid(R1Grid, B1Grid);
        % the CAT12 run (folder CAT<version>) with the tissue probabilities of the R1 maps
        cat12Derivatives = dir(fullfile(config.work, 'cat12', 'derivatives', 'CAT*'));

        for i = 1:numel(options.Subjects)
            subject = options.Subjects{i};
            started = tic;
            % eta(R1) line fitted without this subject, clamped to the R1 range of the anchors
            lineLeaveOneOut = etaLine.leaveOut.(matlab.lang.makeValidName(subject));
            etaOf           = @(R1Value) lineLeaveOneOut.intercept + lineLeaveOneOut.slope * min(max(R1Value, ...
                etaLine.anchorR1(1)), etaLine.anchorR1(2));
            cat12Folder  = fullfile(cat12Derivatives(1).folder, cat12Derivatives(1).name, subject);
            volumeFolder = fullfile(config.work, 'cat12', subject, 'vol');
            outputFolder = fullfile(config.work, 'results', 'loo_b1', subject);
            if ~isfolder(outputFolder)
                mkdir(outputFolder);
            end

            % --- the five ME maps, the Sa2RAGE B1+ and the mask: GM + WM where every map and the B1+ are valid ---
            % all maps are in the C900 grid (CAT12 volume folder); prob(iTissue): CAT12 tissue probability p1 (GM),
            % p2 (WM)
            R1Volume = spm_vol(fullfile(volumeFolder, 'R1_C900_ME.nii'));
            prob     = @(iTissue) spm_read_vols(spm_vol(fullfile(cat12Folder, sprintf('p%dR1_%s.nii', iTissue, ...
                subject))));
            B1       = spm_read_vols(spm_vol(er1.data.series_file(config, subject, [session '/C900'], ...
                'B1inMP2RAGE_B1map')));
            R1Maps   = zeros([R1Volume.dim nProtocols]);
            for iProtocol = 1:nProtocols
                R1Maps(:, :, :, iProtocol) = spm_read_vols(spm_vol(fullfile(volumeFolder, sprintf('R1_%s_ME.nii', ...
                    protocolNames{iProtocol}))));
            end
            isValid = all(isfinite(R1Maps) & R1Maps > 0, 4) & B1 > 0.3;
            fitMask = prob(1) + prob(2) > 0.5 & isValid;

            % --- per protocol: ATR on the (R1, B1+) grid and its slope dATR/dR1 ---
            % atrOf{iProtocol}(R1, B1) and slopeOf{iProtocol}(R1, B1) interpolate the tables; the ATR is a phase-like
            % quantity in [-0.5, 0.5), so differences are wrapped (wrap_half)
            atrOf   = cell(1, nProtocols);
            slopeOf = cell(1, nProtocols);
            for iProtocol = 1:nProtocols
                protocol         = protocols(strcmp({protocols.name}, protocolNames{iProtocol}));
                [~, side]        = er1.data.recon_files(config, subject, protocol);
                sequence         = er1.model.sequence(side);
                atrOfR1            = @(R1Value) atr_of(sequence, R1Value, etaOf(R1Value), B1Mesh);
                stepR1             = 1e-3;
                atrOf{iProtocol}   = griddedInterpolant(R1Mesh, B1Mesh, atrOfR1(R1Mesh), 'linear', 'nearest');
                % central difference of the ATR over R1
                slopeOf{iProtocol} = griddedInterpolant(R1Mesh, B1Mesh, ...
                    wrap_half(atrOfR1(R1Mesh + stepR1) - atrOfR1(R1Mesh - stepR1)) / (2 * stepR1), ...
                    'linear', 'nearest');
            end

            % --- smoothed R1 maps within the mask, and their ATR with the Sa2RAGE B1+ ---
            % Gaussian SD in voxels; smoothing normalised by the smoothed mask (weightSmooth), so that voxels outside
            % the mask do not pull the values down
            sigmaVoxels  = options.FWHM ./ sqrt(sum(R1Volume.mat(1:3, 1:3) .^ 2)) / sqrt(8 * log(2));
            weightSmooth = imgaussfilt3(double(fitMask), sigmaVoxels);
            nVoxels      = nnz(fitMask);
            % R1Protocol(voxel, protocol): smoothed R1; atrTarget: the ATR that R1 has with the Sa2RAGE B1+, which
            % every look-up at a scaled B1+ below must reproduce
            R1Protocol   = zeros(nVoxels, nProtocols);
            atrTarget    = R1Protocol;
            B1Clamped    = clamp_b1(B1(fitMask), B1Grid);
            for iProtocol = 1:nProtocols
                R1Smoothed              = R1Maps(:, :, :, iProtocol);
                R1Smoothed(~fitMask)    = 0;
                R1Smoothed              = imgaussfilt3(R1Smoothed, sigmaVoxels) ./ max(weightSmooth, eps);
                R1Protocol(:, iProtocol) = R1Smoothed(fitMask);
                atrTarget(:, iProtocol)  = atrOf{iProtocol}(clamp_r1(R1Protocol(:, iProtocol), R1Grid), B1Clamped);
            end

            % --- R1 of every protocol at k x B1+, for every k: Newton steps, each k starting from its neighbour ---
            % R1PerK(voxel, protocol, k): the R1 whose ATR at B1+ = k B1map equals atrTarget
            R1PerK   = zeros(nVoxels, nProtocols, nK, 'single');
            [~, iK1] = min(abs(K - 1));
            for order = {iK1:nK, iK1:-1:1}                                % from k = 1 up, then down
                R1Value = R1Protocol;
                for j = order{1}
                    B1Scaled = clamp_b1(K(j) * B1Clamped, B1Grid);
                    for iProtocol = 1:nProtocols
                        % four Newton steps on ATR(R1) = atrTarget, starting from the R1 of the previous k
                        R1Iterate = R1Value(:, iProtocol);
                        for iteration = 1:4
                            R1Clamped = clamp_r1(R1Iterate, R1Grid);
                            R1Iterate = R1Clamped - wrap_half(atrOf{iProtocol}(R1Clamped, B1Scaled) ...
                                - atrTarget(:, iProtocol)) ./ slopeOf{iProtocol}(R1Clamped, B1Scaled);
                        end
                        R1Value(:, iProtocol) = clamp_r1(R1Iterate, R1Grid);
                    end
                    R1PerK(:, :, j) = R1Value;
                end
            end

            % --- k of minimal variance over the five protocols; B1+ = k x B1map, smoothed within the mask ---
            kVoxel = fit_k(squeeze(var(R1PerK, 1, 2)), K, stepK);
            clear R1PerK
            % the MP2RAGE-derived B1+ map (NaN outside the mask), written as float32 in the C900 grid
            B1Self             = nan(R1Volume.dim);
            B1Self(fitMask)    = smooth_in(kVoxel .* B1(fitMask), fitMask, sigmaVoxels, weightSmooth);
            outputVolume       = R1Volume;
            outputVolume.dt    = [16 0];
            outputVolume.pinfo = [1; 0; 0];
            outputVolume.fname = fullfile(outputFolder, 'B1_self5_s6.nii');
            spm_write_vol(outputVolume, B1Self);
            fprintf('%s: MP2RAGE-derived B1+ written (%.0f s)\n', subject, toc(started));
        end
        end

        function self_b1_600_maps(config, options)
        %SELF_B1_600_MAPS 0.6 mm R1 maps of model ME with a B1+ fitted from MP2RAGE alone (Figure S10).
        %   er1.b1_source.self_b1_600_maps(config)
        %   er1.b1_source.self_b1_600_maps(config, Name, Value)
        %
        %   Replaces, for A600, B600 and C600 of session 2 (C600 grid, <out>/cat12/<sub>/ses-2_C600/vol), the Sa2RAGE
        %   B1+ by the B1+ fitted from the five 0.9 mm MP2RAGE protocols of session 1 (er1.b1_source.self_b1_fit):
        %     1. k = B1self / B1map(ses-1) is carried out of GM + WM by normalised Gaussian smoothing ('FillFWHM'; k = 1
        %        where there is no support), and B1+ = k B1map(ses-1) (1 where the Sa2RAGE map is not valid);
        %     2. this map is sampled on the C600 grid after a rigid NMI coregistration of the ses-1 C900 |INV2| to the
        %        C600 |INV2|;
        %     3. the model ME map of each protocol (eta(R1), pooled line) is turned back into ATR with the main B1+ (B1+
        %        = 1 where not valid, as in the toolbox) and looked up again with the new B1+ (Newton steps on the ATR);
        %     4. the cross-protocol SD of the three maps after smoothing in GM + WM + CSF (as
        %        er1.cortex_maps.sd_volumes, Set '600').
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'    subjects (default all three)
        %     'FWHM'        smoothing of the R1 maps [mm] (default 6)
        %     'FillFWHM'    smoothing that carries k out of GM + WM [mm] (default 15)
        %
        %   Outputs (files in <out>/cat12/<sub>/ses-2_C600self5/vol)
        %     R1_<protocol>_ME.nii, s<FWHM>SD600CSF_ME.nii, B1_self5_inC600.nii, B1_main_inC600.nii
        %
        %   See also er1.b1_source.self_b1_fit, er1.b1_source.b1_source_numbers, fig_maps.b1_source_maps.

        arguments
            config (1, 1) struct           = er1.config.setup()
            options.Subjects cell          = {'sub-01', 'sub-02', 'sub-03'}
            options.FWHM (1, 1) double     = 6
            options.FillFWHM (1, 1) double = 15
        end
        addpath(config.spm);

        % --- settings: the pooled eta(R1) line (model ME), the protocols and the grids of the ATR look-up ---
        session    = 'ses-2';
        etaLine    = jsondecode(fileread(fullfile(config.work, 'results', 'eta_line.json')));
        linePooled = etaLine.pooled;
        etaOf      = @(R1Value) linePooled.intercept + linePooled.slope * min(max(R1Value, etaLine.anchorR1(1)), ...
            etaLine.anchorR1(2));
        protocolNames            = {'A600', 'B600', 'C600'};
        protocols                = er1.config.protocols(config, 'Session', session);
        R1Grid                   = (0.15:0.005:3.6)';
        B1Grid                   = 0.3:0.01:2.0;
        [R1Mesh, B1Mesh]         = ndgrid(R1Grid, B1Grid);
        cat12Derivatives         = dir(fullfile(config.work, 'cat12', 'derivatives', 'CAT*'));
        % rigid NMI coregistration: sampling [mm] and tolerances (translations [mm], rotations [rad])
        coregistrationParameters = struct('cost_fun', 'nmi', 'sep', [4 2], ...
            'tol', [0.02 0.02 0.02 0.001 0.001 0.001]);
        % FWHM in voxels of a volume
        fwhmVoxels               = @(R1Volume, fwhm) fwhm ./ sqrt(sum(R1Volume.mat(1:3, 1:3) .^ 2));

        for i = 1:numel(options.Subjects)
            subject      = options.Subjects{i};
            started      = tic;
            inputFolder  = fullfile(config.work, 'cat12', subject, 'ses-2_C600', 'vol');
            outputFolder = fullfile(config.work, 'cat12', subject, 'ses-2_C600self5', 'vol');
            if ~isfolder(outputFolder)
                mkdir(outputFolder);
            end
            % a derivative of a ses-2 series, and of the ses-1 C900 series
            seriesFile   = @(acquisition, desc) er1.data.series_file(config, subject, [session '/' acquisition], desc);
            ses1File     = @(desc) er1.data.series_file(config, subject, 'ses-1/C900', desc);
            targetVolume = spm_vol(fullfile(inputFolder, 'R1_C600_ME.nii'));                      % target grid (C600)

            % --- the main Sa2RAGE B1+ of C600 (1 where not valid) ---
            B1MainC600                    = spm_read_vols(spm_vol(seriesFile('C600', 'B1inMP2RAGE_B1map')));
            B1MainC600(~(B1MainC600 > 0)) = 1;

            % --- 1. MP2RAGE B1+ in the ses-1 grid: ratio k to the Sa2RAGE map, filled outside GM + WM ---
            % k = MP2RAGE B1+ / Sa2RAGE B1+ where both exist (kMask)
            selfB1Volume   = spm_vol(fullfile(config.work, 'results', 'loo_b1', subject, 'B1_self5_s6.nii'));
            B1Self5        = spm_read_vols(selfB1Volume);
            B1             = spm_read_vols(spm_vol(ses1File('B1inMP2RAGE_B1map')));
            validB1        = B1 > 0.3 & isfinite(B1);
            kMask          = isfinite(B1Self5) & validB1;
            b1Ratio        = zeros(selfB1Volume.dim);
            b1Ratio(kMask) = B1Self5(kMask) ./ B1(kMask);
            % outside kMask: k from normalised Gaussian smoothing of the known k (1 where there is no support)
            sigmaFill   = fwhmVoxels(selfB1Volume, options.FillFWHM) / sqrt(8 * log(2));        % Gaussian SD in voxels
            ratioWeight = imgaussfilt3(double(kMask), sigmaFill);
            ratioFilled = imgaussfilt3(b1Ratio, sigmaFill) ./ max(ratioWeight, eps);
            ratioFilled(ratioWeight < 1e-3) = 1;
            b1Ratio(~kMask) = ratioFilled(~kMask);
            % the MP2RAGE-derived B1+ everywhere: k times the Sa2RAGE map (1 where the Sa2RAGE map is not valid)
            B1Full           = b1Ratio .* B1;
            B1Full(~validB1) = 1;
            fprintf('%s self5: median k in GM+WM %.3f, filled %.3f\n', subject, median(b1Ratio(kMask)), ...
                median(b1Ratio(~kMask & validB1)));

            % --- 2. rigid coregistration ses-1 C900 -> C600 (|INV2|, NMI) and trilinear sampling on the C600 grid ---
            session1Volume  = spm_vol(ses1File('mag_inv2'));
            rigidParameters = spm_coreg(spm_vol(seriesFile('C600', 'mag_inv2')), session1Volume, ...
                coregistrationParameters);
            fprintf('%s ses-1 -> C600 rigid: %s\n', subject, ...
                sprintf('%.2f ', [rigidParameters(1:3) rigidParameters(4:6) * 180 / pi]));
            % C600 voxel -> world -> ses-1 world (rigid transform) -> ses-1 C900 voxel
            [iGrid, jGrid, kGrid] = ndgrid(1:targetVolume.dim(1), 1:targetVolume.dim(2), 1:targetVolume.dim(3));
            coordinates           = (session1Volume.mat \ spm_matrix(rigidParameters(:)') * targetVolume.mat) ...
                * [iGrid(:) jGrid(:) kGrid(:) ones(numel(iGrid), 1)]';
            clear iGrid jGrid kGrid
            B1SelfC600 = reshape(spm_sample_vol(B1Full, coordinates(1, :), coordinates(2, :), coordinates(3, :), ...
                1), targetVolume.dim);
            clear coordinates
            B1SelfC600(~(B1SelfC600 > 0)) = 1;
            % both B1+ maps in the C600 grid, float32
            B1Volume       = targetVolume;
            B1Volume.dt    = [16 0];
            B1Volume.pinfo = [1; 0; 0];
            B1Volume.fname = fullfile(outputFolder, 'B1_self5_inC600.nii');
            spm_write_vol(B1Volume, B1SelfC600);
            B1Volume.fname = fullfile(outputFolder, 'B1_main_inC600.nii');
            spm_write_vol(B1Volume, B1MainC600);

            % --- 3. per protocol: ATR of the ME map with the main B1+, looked up again with the new B1+ ---
            for iProtocol = 1:3
                protocol  = protocols(strcmp({protocols.name}, protocolNames{iProtocol}));
                [~, side] = er1.data.recon_files(config, subject, protocol);
                sequence  = er1.model.sequence(side);
                % ATR on the (R1, B1+) grid and its slope dATR/dR1 (central difference, wrapped)
                atrOfR1 = @(R1Value) atr_of(sequence, R1Value, etaOf(R1Value), B1Mesh);
                stepR1  = 1e-3;
                atrOf   = griddedInterpolant(R1Mesh, B1Mesh, atrOfR1(R1Mesh), 'linear', 'nearest');
                slopeOf = griddedInterpolant(R1Mesh, B1Mesh, ...
                    wrap_half(atrOfR1(R1Mesh + stepR1) - atrOfR1(R1Mesh - stepR1)) / (2 * stepR1), ...
                    'linear', 'nearest');
                % the ATR each voxel had with the main B1+; Newton steps to the R1 with the same ATR at the new B1+
                R1Volume = spm_vol(fullfile(inputFolder, sprintf('R1_%s_ME.nii', protocolNames{iProtocol})));
                R1Data   = spm_read_vols(R1Volume);
                isValid  = isfinite(R1Data) & R1Data > 0;
                R1Start  = clamp_r1(R1Data(isValid), R1Grid);
                atrMain  = atrOf(R1Start, clamp_b1(B1MainC600(isValid), B1Grid));
                B1Scaled = clamp_b1(B1SelfC600(isValid), B1Grid);
                R1Value  = R1Start;
                for iteration = 1:8
                    R1Clamped = clamp_r1(R1Value, R1Grid);
                    R1Value   = R1Clamped - wrap_half(atrOf(R1Clamped, B1Scaled) - atrMain) ./ slopeOf(R1Clamped, ...
                        B1Scaled);
                end
                R1Output           = R1Data;
                R1Output(isValid)  = clamp_r1(R1Value, R1Grid);
                outputVolume       = R1Volume;
                outputVolume.fname = fullfile(outputFolder, sprintf('R1_%s_ME.nii', protocolNames{iProtocol}));
                outputVolume.dt    = [16 0];
                outputVolume.pinfo = [1; 0; 0];
                spm_write_vol(outputVolume, R1Output);
            end

            % --- 4. SD over the three protocols after smoothing in GM + WM + CSF ---
            % (as er1.cortex_maps.sd_volumes Set '600', CSF true)
            cat12Folder = fullfile(cat12Derivatives(1).folder, cat12Derivatives(1).name, subject, 'ses-2_C600');
            base        = ['R1_' subject '_ses2_C600'];
            % prob: summed CAT12 tissue probabilities; brain = GM + WM, mask = GM + WM + CSF (> 0.5)
            prob        = 0;
            for iTissue = 1:3                                                       % CAT12 tissue probabilities p1-p3
                prob = prob + spm_read_vols(spm_vol(fullfile(cat12Folder, sprintf('p%d%s.nii', iTissue, base))));
                if iTissue == 2
                    brain = prob > 0.5;                                           % GM + WM
                end
            end
            mask = prob > 0.5;                                                  % GM + WM + CSF
            fprintf('%s B1+ self5 / main in GM+WM+CSF: median %.3f, 5-95%% %.3f-%.3f\n', subject, ...
                median(B1SelfC600(mask) ./ B1MainC600(mask)), prctile(B1SelfC600(mask) ./ B1MainC600(mask), [5 95]));
            % the three corrected maps
            fwhmInVoxels = fwhmVoxels(targetVolume, options.FWHM);
            R1Data       = zeros([targetVolume.dim 3]);
            for iProtocol = 1:3
                R1Data(:, :, :, iProtocol) = spm_read_vols(spm_vol(fullfile(outputFolder, sprintf('R1_%s_ME.nii', ...
                    protocolNames{iProtocol}))));
            end
            % normalised smoothing inside the voxels where all three maps are valid, then the SD over the protocols
            cover = mask & all(isfinite(R1Data) & R1Data > 0, 4);
            R1Data(~repmat(cover, [1 1 1 3])) = 0;
            coverSmooth = zeros(targetVolume.dim);
            spm_smooth(double(cover), coverSmooth, fwhmInVoxels);
            for iProtocol = 1:3
                smoothedProtocol = zeros(targetVolume.dim);
                spm_smooth(R1Data(:, :, :, iProtocol), smoothedProtocol, fwhmInVoxels);
                R1Data(:, :, :, iProtocol) = smoothedProtocol ./ coverSmooth;
            end
            SDMap                = std(R1Data, 0, 4);
            SDMap(~cover)        = NaN;
            sdOutputVolume       = B1Volume;
            sdOutputVolume.fname = fullfile(outputFolder, sprintf('s%gSD600CSF_ME.nii', options.FWHM));
            spm_write_vol(sdOutputVolume, SDMap);
            % comparison with the SD of the Sa2RAGE-corrected maps
            sdOriginal = spm_read_vols(spm_vol(fullfile(inputFolder, sprintf('s%gSD600CSF_ME.nii', options.FWHM))));
            fprintf( ...
                '%s ME median SD (%g mm) GM+WM+CSF: main %.4f, self5 %.4f | GM+WM: main %.4f, self5 %.4f s^-1\n', ...
                subject, options.FWHM, median(sdOriginal(cover), 'omitnan'), median(SDMap(cover)), ...
                median(sdOriginal(cover & brain), 'omitnan'), median(SDMap(cover & brain)));
            fprintf('%s done (%.0f s)\n', subject, toc(started));
        end
        end

        function output = b1_source_numbers(config, options)
        %B1_SOURCE_NUMBERS Where the 0.6 mm protocols disagree, and what an MP2RAGE-derived B1+ changes.
        %   output = er1.b1_source.b1_source_numbers(config)
        %   output = er1.b1_source.b1_source_numbers(config, Name, Value)
        %
        %   For A600, B600 and C600 (model ME) in the C600 grid, with B1+ from the session-2 Sa2RAGE and from the five
        %   0.9 mm MP2RAGE protocols of session 1 (er1.b1_source.self_b1_600_maps), the R1 maps are smoothed within
        %   GM + WM + CSF (as er1.cortex_maps.sd_volumes) and, in the voxels with the highest cross-protocol SD under
        %   Sa2RAGE B1+ (top 'TopPct' %), the following are computed per subject:
        %     shareB       fraction of the summed squared deviations from the protocol mean carried by B600 (and A, C)
        %     BA, CA       median of the voxel-wise differences B600 - A600 and C600 - A600 [s^-1], for both B1+ maps
        %     sdTop        median SD in these voxels, for both maps; stillTop: share of them still above the threshold
        %     sdAll        median SD in the whole mask, for both maps
        %     b1Top/b1All  median Sa2RAGE B1+ in these voxels / in the mask
        %     dip          local drop of B1+: at each brain voxel, the maximum of B1+ over brain voxels within
        %                  'DipRadius' divided by B1+, minus 1 [%]; for the smoothed and the unsmoothed Sa2RAGE map and
        %                  the MP2RAGE-derived map: median and share above 'DipPct', in the top voxels and the rest
        %   and the look-up sensitivity dR1/dln(B1+) of the three protocols (pooled eta line) at R1 = 'R1Sens' and
        %   B1+ = 'B1Sens', and (sensTissue) at each subject's GM and WM median R1 and median Sa2RAGE B1+ of the 0.6 mm
        %   session.
        %
        %   Inputs
        %     config         struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'     subjects (default all three)
        %     'FWHM'         smoothing [mm] (default 6)
        %     'TopPct'       share of voxels with the highest SD [%] (default 2)
        %     'R1Sens'       R1 of the sensitivity [s^-1] (default 1.0)
        %     'B1Sens'       B1+ of the sensitivity (default 0.85)
        %     'DipRadius'    radius of the local maximum [mm] (default 10)
        %     'DipPct'       threshold of a dip [%] (default 10)
        %
        %   Outputs
        %     output         struct of the numbers above
        %     file           results/b1source_600.json
        %
        %   Reads: <out>/cat12/<sub>/ses-2_C600[self5]/vol; results/eta_numbers.json, results/eta_line.json.
        %
        %   See also er1.b1_source.self_b1_600_maps, fig_maps.b1_source_maps, er1.numbers.eta_keys.

        arguments
            config (1, 1) struct            = er1.config.setup()
            options.Subjects cell           = {'sub-01', 'sub-02', 'sub-03'}
            options.FWHM (1, 1) double      = 6
            options.TopPct (1, 1) double    = 2
            options.R1Sens (1, 1) double    = 1.0
            options.B1Sens (1, 1) double    = 0.85
            options.DipRadius (1, 1) double = 10
            options.DipPct (1, 1) double    = 10
        end
        addpath(config.spm);
        % the two B1+ sources: Sa2RAGE (pipeline maps) and MP2RAGE-derived (self_b1_600_maps)
        protocolNames = {'A600', 'B600', 'C600'};
        source        = {'ses-2_C600', 'ses-2_C600self5'};
        tag           = {'sa2', 'mp2'};
        output        = struct();
        for i = 1:numel(options.Subjects)
            subject      = options.Subjects{i};
            subjectField = matlab.lang.makeValidName(subject);
            dipResults   = struct();
            % top voxels: the highest smoothed cross-protocol SD under the Sa2RAGE B1+
            sdName      = sprintf('s%gSD600CSF_ME.nii', options.FWHM);
            sdSa2rage   = spm_read_vols(spm_vol(fullfile(config.work, 'cat12', subject, source{1}, 'vol', sdName)));
            cover       = isfinite(sdSa2rage);
            sdThreshold = prctile(sdSa2rage(cover), 100 - options.TopPct);
            top         = cover & sdSa2rage > sdThreshold;
            % per source: smoothed maps of the three protocols in the top voxels; share of B600, differences, SD
            % (tag sa2 = Sa2RAGE B1+, mp2 = MP2RAGE-derived B1+)
            for k = 1:2
                volumeFolder = fullfile(config.work, 'cat12', subject, source{k}, 'vol');
                R1Volume     = spm_vol(fullfile(volumeFolder, 'R1_C600_ME.nii'));
                fwhmInVoxels = options.FWHM ./ sqrt(sum(R1Volume.mat(1:3, 1:3) .^ 2));
                coverSmooth  = zeros(R1Volume.dim);
                spm_smooth(double(cover), coverSmooth, fwhmInVoxels);
                R1Data       = zeros([R1Volume.dim 3]);
                for iProtocol = 1:3
                    R1Columns         = spm_read_vols(spm_vol(fullfile(volumeFolder, sprintf('R1_%s_ME.nii', ...
                        protocolNames{iProtocol}))));
                    R1Columns(~cover) = 0;
                    smoothedProtocol  = zeros(R1Volume.dim);
                    spm_smooth(R1Columns, smoothedProtocol, fwhmInVoxels);
                    R1Data(:, :, :, iProtocol) = smoothedProtocol ./ coverSmooth;
                end
                % one column per protocol (A, B, C), one row per top voxel; deviation from the protocol mean
                R1Columns = reshape(R1Data, [], 3);
                R1Columns = R1Columns(top(:), :);
                deviation = R1Columns - mean(R1Columns, 2);
                dipResults.(tag{k}).share = sum(deviation .^ 2) / sum(deviation(:) .^ 2);            % A, B, C
                dipResults.(tag{k}).BA    = median(R1Columns(:, 2) - R1Columns(:, 1));
                dipResults.(tag{k}).CA    = median(R1Columns(:, 3) - R1Columns(:, 1));
                sdVolume = spm_read_vols(spm_vol(fullfile(volumeFolder, sprintf('s%gSD600CSF_ME.nii', options.FWHM))));
                dipResults.(tag{k}).sdTop    = median(sdVolume(top));
                dipResults.(tag{k}).sdAll    = median(sdVolume(cover));
                dipResults.(tag{k}).stillTop = mean(sdVolume(top) > sdThreshold);
            end
            % B1+ maps (C600 grid): Sa2RAGE as written by the pipeline, MP2RAGE-derived as written by
            % er1.b1_source.self_b1_600_maps; the Sa2RAGE B1+ in the top voxels and in the mask
            B1Volume  = spm_vol(er1.data.series_file(config, subject, 'ses-2/C600', 'B1inMP2RAGE_B1map'));
            B1Sa2rage = spm_read_vols(B1Volume);
            B1Mp2rage = spm_read_vols(spm_vol(fullfile(config.work, 'cat12', subject, source{2}, 'vol', ...
                'B1_self5_inC600.nii')));
            voxelMm               = sqrt(sum(B1Volume.mat(1:3, 1:3) .^ 2));
            dipResults.b1Top      = median(B1Sa2rage(top & B1Sa2rage > 0));
            dipResults.b1All      = median(B1Sa2rage(cover & B1Sa2rage > 0));
            dipResults.invalidTop = mean(~(B1Sa2rage(top) > 0));
            % Sa2RAGE map smoothed FWHM mm over its valid voxels (normalised)
            isValid             = B1Sa2rage > 0 & isfinite(B1Sa2rage);
            valid               = cover & isValid;
            sigmaVoxels         = options.FWHM ./ voxelMm / sqrt(8 * log(2));
            B1Zeroed            = B1Sa2rage;
            B1Zeroed(~isValid)  = 0;
            B1Sa2rageSmooth     = imgaussfilt3(B1Zeroed, sigmaVoxels) ...
                ./ max(imgaussfilt3(double(isValid), sigmaVoxels), eps);
            % spherical neighbourhood of radius DipRadius mm
            radiusVoxels                = round(options.DipRadius ./ voxelMm);
            [offsetI, offsetJ, offsetK] = ndgrid(-radiusVoxels(1):radiusVoxels(1), ...
                -radiusVoxels(2):radiusVoxels(2), -radiusVoxels(3):radiusVoxels(3));
            neighbourhood = (offsetI * voxelMm(1)) .^ 2 + (offsetJ * voxelMm(2)) .^ 2 ...
                + (offsetK * voxelMm(3)) .^ 2 <= options.DipRadius ^ 2;
            clear offsetI offsetJ offsetK
            % local drop of B1+: neighbourhood maximum over the value, minus 1 [%]; imdilate with the ball gives the
            % neighbourhood maximum, and voxels outside the mask are set to -Inf so they never are the maximum
            % (maps: smoothed Sa2RAGE, unsmoothed Sa2RAGE, MP2RAGE-derived)
            dipMaps = {'sa2s6', B1Sa2rageSmooth; 'sa2raw', B1Sa2rage; 'mp2', B1Mp2rage};
            for k = 1:size(dipMaps, 1)
                B1Map          = dipMaps{k, 2};
                B1Map(~valid)  = -Inf;
                dipPercent     = 100 * (imdilate(B1Map, neighbourhood) ./ B1Map - 1);
                dipTop     = dipPercent(top & valid);
                dipRest    = dipPercent(valid & ~top);
                dipResults.dip.(dipMaps{k, 1}) = struct('medTop', median(dipTop), 'medRest', median(dipRest), ...
                    'fracTop', mean(dipTop > options.DipPct), 'fracRest', mean(dipRest > options.DipPct));
            end
            dipResults.nTop       = nnz(top);
            dipResults.threshold  = sdThreshold;
            output.(subjectField) = dipResults;
            % log: Sa2RAGE -> MP2RAGE-derived B1+
            fprintf(['%s: share A/B/C %.2f %.2f %.2f -> %.2f %.2f %.2f; B-A %+.3f -> %+.3f; C-A %+.3f -> %+.3f; ' ...
                'sdTop %.4f -> %.4f (still %.2f); sdAll %.4f -> %.4f\n'], subject, ...
                dipResults.sa2.share, dipResults.mp2.share, ...
                dipResults.sa2.BA, dipResults.mp2.BA, dipResults.sa2.CA, dipResults.mp2.CA, ...
                dipResults.sa2.sdTop, dipResults.mp2.sdTop, dipResults.mp2.stillTop, ...
                dipResults.sa2.sdAll, dipResults.mp2.sdAll);
            fprintf(['%s: B1 top %.3f all %.3f (invalid top %.3f); drop > %g%% within %g mm, top/rest: ' ...
                'Sa2RAGE %g mm %.2f/%.2f, raw %.2f/%.2f, MP2RAGE %.2f/%.2f\n'], subject, ...
                dipResults.b1Top, dipResults.b1All, dipResults.invalidTop, ...
                options.DipPct, options.DipRadius, options.FWHM, ...
                dipResults.dip.sa2s6.fracTop, dipResults.dip.sa2s6.fracRest, ...
                dipResults.dip.sa2raw.fracTop, dipResults.dip.sa2raw.fracRest, ...
                dipResults.dip.mp2.fracTop, dipResults.dip.mp2.fracRest);
        end
        % look-up sensitivity dR1/dln(B1+) at a fixed point, and at each subject's tissue medians
        output.sens = sensitivity(config, options.R1Sens, options.B1Sens, protocolNames);
        fprintf('dR1/dln(B1+) at R1 %.1f, B1+ %.2f: A %+.3f B %+.3f C %+.3f s^-1\n', options.R1Sens, options.B1Sens, ...
            output.sens.A600, output.sens.B600, output.sens.C600);
        output.dipRadius = options.DipRadius;
        output.dipPct    = options.DipPct;
        % the sensitivity at each subject's GM and WM: mean ME median R1 and median B1+ over the three protocols
        etaNumbers = jsondecode(fileread(fullfile(config.work, 'results', 'eta_numbers.json')));
        for i = 1:numel(options.Subjects)
            subjectField   = matlab.lang.makeValidName(options.Subjects{i});
            sessionMedians = etaNumbers.medians.(subjectField).ses2;
            for tissue = {'GM', 'WM'}
                R1Tissue = mean(cellfun(@(protocolName) sessionMedians.(protocolName).ME.(tissue{1}), protocolNames));
                B1Tissue = median(cellfun(@(protocolName) sessionMedians.(protocolName).B1.(tissue{1}), ...
                    protocolNames));
                output.sensTissue.(subjectField).(tissue{1})    = sensitivity(config, R1Tissue, B1Tissue, ...
                    protocolNames);
                output.sensTissue.(subjectField).(tissue{1}).R1 = R1Tissue;
                output.sensTissue.(subjectField).(tissue{1}).B1 = B1Tissue;
                tissueSensitivity = output.sensTissue.(subjectField).(tissue{1});
                fprintf('%s %s (R1 %.3f, B1+ %.3f): dR1/dln(B1+) A %+.3f B %+.3f C %+.3f\n', options.Subjects{i}, ...
                    tissue{1}, R1Tissue, B1Tissue, ...
                    tissueSensitivity.A600, tissueSensitivity.B600, tissueSensitivity.C600);
            end
        end
        % settings, for the record
        output.topPct = options.TopPct;
        output.fwhm   = options.FWHM;
        output.r1Sens = options.R1Sens;
        output.b1Sens = options.B1Sens;
        writelines(jsonencode(output, 'PrettyPrint', true), fullfile(config.work, 'results', 'b1source_600.json'));
        end

    end
end

% --- local functions ---

function smoothedValues = smooth_in(values, mask, sigma, weightSmoothed)
% Gaussian smoothing of values given in the mask voxels, normalised by the smoothed mask (weightSmoothed), returned in
% the mask voxels.
smoothedVolume       = zeros(size(mask));
smoothedVolume(mask) = values;
smoothedVolume       = imgaussfilt3(smoothedVolume, sigma) ./ max(weightSmoothed, eps);
smoothedValues       = smoothedVolume(mask);
end

function [k, edge] = fit_k(variances, K, stepK)
% k of minimal variance per voxel: parabola through the grid minimum and its neighbours; edge: minimum on the grid edge
% variances(voxel, k): one row per voxel; the neighbours of a column are nVoxels elements away in linear index
nVoxels        = size(variances, 1);
nK             = numel(K);
[~, jMin]      = min(variances, [], 2);
jMiddle        = min(max(jMin, 2), nK - 1);
indexMiddle    = sub2ind(size(variances), (1:nVoxels)', jMiddle);
varianceLeft   = variances(indexMiddle - nVoxels);
varianceMiddle = variances(indexMiddle);
varianceRight  = variances(indexMiddle + nVoxels);
curvature      = varianceLeft - 2 * varianceMiddle + varianceRight;
offset         = 0.5 * (varianceLeft - varianceRight) ./ curvature;
% vertex of the parabola, kept only when the parabola opens upwards and the vertex lies within one step
offset(~(curvature > 0) | abs(offset) > 1) = 0;
k    = K(jMiddle)' + offset * stepK;
edge = jMin == 1 | jMin == nK;
end


function R1 = clamp_r1(R1, R1Grid)
% R1 limited to the range of the grid.
R1 = min(max(R1, R1Grid(1)), R1Grid(end));
end

function B1 = clamp_b1(B1, B1Grid)
% B1+ limited to the range of the grid.
B1 = min(max(B1, B1Grid(1)), B1Grid(end));
end

function atrValue = atr_of(sequence, R1, eta, B1)
% ATR of the sequence for every element of R1, eta and B1+ (arrays of one size); the result has the size of R1.
S                = atr.model.signal(sequence, R1(:), 'B1', B1(:), 'Eta', eta(:));
[~, ~, atrValue] = atr.model.contrasts(S(:, 1), S(:, 2));
atrValue         = reshape(atrValue, size(R1));
end

function difference = wrap_half(difference)
% A difference of ATR values wrapped into [-0.5, 0.5), as the ATR is periodic with period 1.
difference = mod(difference + 0.5, 1) - 0.5;
end

function result = sensitivity(config, R1Tissue, B1Tissue, protocolNames)
% dR1/dln(B1+) of the look-up (model ME, pooled eta line) by re-lookup after a 5 % change of B1+
etaLine    = jsondecode(fileread(fullfile(config.work, 'results', 'eta_line.json')));
pooledLine = etaLine.pooled;
eta        = @(R1Value) pooledLine.intercept + pooledLine.slope * min(max(R1Value, etaLine.anchorR1(1)), ...
    etaLine.anchorR1(2));
protocols  = er1.config.protocols(config, 'Session', 'ses-2');
R1Grid     = (0.15:0.0005:3)';
% per protocol: the R1 at which the ATR equals that of (r1, b1) when B1+ is 5 % higher (sub-02 sidecars)
for iProtocol = 1:numel(protocolNames)
    protocol    = protocols(strcmp({protocols.name}, protocolNames{iProtocol}));
    [~, side]   = er1.data.recon_files(config, 'sub-02', protocol);
    sequence    = er1.model.sequence(side);
    atrOf       = @(R1Value, B1Value) atr_of(sequence, R1Value, eta(R1Value), B1Value);
    atrTissue   = atrOf(R1Tissue, B1Tissue);
    % ATR on the R1 grid with B1+ 5 % higher (B1+ expanded to the size of the grid); the R1 of the closest ATR
    % (difference wrapped)
    atrHigherB1 = atrOf(R1Grid, B1Tissue * 1.05 + 0 * R1Grid);
    [~, i]      = min(abs(mod(atrHigherB1 - atrTissue + 0.5, 1) - 0.5));
    result.(protocolNames{iProtocol}) = (R1Grid(i) - R1Tissue) / log(1.05);
end
end
