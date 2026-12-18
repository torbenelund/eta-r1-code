classdef eta_spatial
%ETA_SPATIAL Eta paper, pipeline: regional eta, voxel-wise eta maps and the slab profile.
%   Static methods, one per step, called as er1.eta_spatial.<name>(config, ...); help er1.eta_spatial.<name> gives the
%   details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function eta_regions(config, options)
        %ETA_REGIONS Atlas labels in every series and regional medians for the region analysis (Figure 9).
        %   er1.eta_spatial.eta_regions(config)
        %   er1.eta_spatial.eta_regions(config, Name, Value)
        %
        %   Per subject and session:
        %   (1) Neuromorphometrics labels (SPM tpm) in the native grid of every series: SPM unified segmentation of the
        %       reference series' clipped R1 map writing only the inverse deformation, the atlas pulled into the
        %       reference grid (nearest neighbour), rigid coregistration (NMI) of each series' |INV2| to the reference
        %       |INV2|, labels sampled nearest-neighbour on each series' grid;
        %   (2) per series and region (label & c3 < 0.1 & c1 + c2 > 0.9 of the series' own R1 segmentation;
        %       pseudo-labels 1001 = GM c1 > 0.9, 1002 = WM c2 > 0.9; brain c1 + c2 + c3 > 0.5): the median ATR R1 with
        %       the Sa2RAGE B1+ for every constant eta of the grid ("const"), the medians of the maps M0, MB (eta 0.96),
        %       ME and of the voxel eta of ME, the voxel count and the median B1+.
        %   er1.numbers.regions_analysis fits the regional eta from these medians.
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Sessions'    sessions (default {'ses-1', 'ses-2'})
        %     'Subjects'    subjects (default all three)
        %     'Overwrite'   true remakes the tables (default false; the atlas is kept if it exists)
        %
        %   Outputs (files)
        %     derivatives desc-neuromorphometrics dseg of every series
        %     results/eta_regions_<ses>_<sub>.csv   protocol, model, eta, label, n, median, median_B1
        %
        %   Reads: the complex images; derivatives ATR1DB1c, |INV2|, R1seg c1-c3, B1inMP2RAGE, ATR1D, ATR1DEtaR1 and
        %   eta.
        %
        %   See also er1.numbers.regions_analysis.

        arguments
            config (1, 1) struct             = er1.config.setup()
            options.Sessions cell            = {'ses-1', 'ses-2'}
            options.Subjects cell            = {'sub-01', 'sub-02', 'sub-03'}
            options.Overwrite (1, 1) logical = false
        end
        addpath(config.spm);
        spm('defaults', 'fmri');
        spm_jobman('initcfg');
        % settings: eta grid and look-up grids of the region scan
        parameters       = er1.config.analysis(config);
        regionParameters = parameters.etaRegionScan;
        etas             = er1.util.grid(regionParameters.etaGrid);
        B1Grid           = er1.util.grid(regionParameters.B1Grid);
        R1Grid           = (regionParameters.R1Range(1):regionParameters.R1Step:regionParameters.R1Range(2))';
        % one CSV per session and subject; existing files are kept unless Overwrite
        for session = options.Sessions
            % the protocols of this session that enter the region analysis; the first is the reference series
            names     = regionParameters.protocols.(strrep(session{1}, '-', '_'))(:)';
            protocols = er1.config.protocols(config, 'Session', session{1});
            for subject = options.Subjects
                file = fullfile(config.work, 'results', sprintf('eta_regions_%s_%s.csv', session{1}, subject{1}));
                if isfile(file) && ~options.Overwrite
                    continue
                end
                started = tic;
                % atlas labels warped into the reference series (first protocol), its |INV2| as registration target
                % (selectedProtocols: the protocol structs of the listed names, in the listed order)
                selectedProtocols = arrayfun(@(k) protocols(strcmp({protocols.name}, names{k})), 1:numel(names));
                atlasVolume       = reference_atlas(config, subject{1}, selectedProtocols(1), parameters);
                magnitudeFile     = @(protocol) er1.data.derivative(config, subject{1}, protocol, 'mag', ...
                    'Suffix', 'inv2');
                referenceVolume   = spm_vol(magnitudeFile(selectedProtocols(1)));
                csvLines          = "protocol,model,eta,label,n,median,median_B1";
                % per series: labels resampled into its grid, then regional medians of the maps and of the eta scan
                for iProtocol = 1:numel(selectedProtocols)
                    protocol       = selectedProtocols(iProtocol);
                    labelFile      = er1.data.output_file(config, subject{1}, protocol, 'neuromorphometrics', ...
                        'Suffix', 'dseg');
                    protocolVolume = spm_vol(magnitudeFile(protocol));
                    % rigid registration (NMI) of the series |INV2| to the reference |INV2|;
                    % x holds the six rigid-body parameters (3 translations [mm], 3 rotations [rad]), zero for the
                    % reference itself
                    if iProtocol == 1
                        x = zeros(1, 6);
                    else
                        x = spm_coreg(referenceVolume, protocolVolume, struct('cost_fun', 'nmi', 'sep', ...
                            regionParameters.coregSep, 'tol', ...
                            parameters.b1Correction.coregTol));
                    end
                    % the transform maps a voxel (i, j, k) of this series to a voxel of the atlas image:
                    % series voxel -> world (protocolVolume.mat) -> reference world (inverse rigid transform x)
                    % -> atlas voxel (atlasVolume.mat \)
                    transform   = atlasVolume.mat \ inv(spm_matrix(x(:)')) * protocolVolume.mat;
                    [i, j, k]   = ndgrid(1:protocolVolume.dim(1), 1:protocolVolume.dim(2), 1:protocolVolume.dim(3));
                    coordinates = transform * [i(:) j(:) k(:) ones(numel(i), 1)]';
                    clear i j k
                    % atlas label at every voxel of the series (interpolation order 0 = nearest neighbour)
                    labelVolume = reshape(round(spm_sample_vol(atlasVolume, coordinates(1, :), coordinates(2, :), ...
                        coordinates(3, :), 0)), protocolVolume.dim);
                    clear coordinates
                    % labels of this series, written as derivative (int16, unscaled)
                    info                       = niftiinfo(protocolVolume.fname);
                    info.Datatype              = 'int16';
                    info.BitsPerPixel          = 16;
                    info.MultiplicativeScaling = 1;
                    info.AdditiveOffset        = 0;
                    niftiwrite(int16(labelVolume), labelFile, info);
                    % tissue probabilities c1 (GM), c2 (WM), c3 (CSF) of the series' own R1 segmentation
                    probabilities = arrayfun(@(iTissue) double(er1.data.read(er1.data.tissue_file(config, ...
                        subject{1}, protocol, iTissue))), 1:3, ...
                        'UniformOutput', false);
                    % labels count only in parenchyma (GM + WM, little CSF), so that the regions are not mixed with CSF
                    parenchyma = probabilities{3} < 0.1 ...
                        & (probabilities{1} + probabilities{2}) > parameters.tissueThreshold;
                    % all medians are taken over brain voxels; index lists them, and every vector below is over index
                    index              = find((probabilities{1} + probabilities{2} + probabilities{3}) ...
                        > parameters.brainThreshold);
                    labels             = zeros(size(labelVolume));
                    labels(parenchyma) = labelVolume(parenchyma);
                    labelValues        = labels(index);
                    gmMask             = probabilities{1}(index) > parameters.tissueThreshold;
                    wmMask             = probabilities{2}(index) > parameters.tissueThreshold;
                    clear probabilities labels
                    % voxel groups: every atlas label, plus all GM (pseudo-label 1001) and all WM (1002);
                    % selected{iGroup} is the logical mask of the group over the brain voxels
                    groups   = [num2cell(unique(labelValues(labelValues > 0))') {1001 1002}];
                    selected = cell(size(groups));
                    for iGroup = 1:numel(groups)
                        switch groups{iGroup}
                            case 1001
                                selected{iGroup} = gmMask;
                            case 1002
                                selected{iGroup} = wmMask;
                            otherwise
                                selected{iGroup} = labelValues == groups{iGroup};
                        end
                    end
                    % Sa2RAGE B1+ of the brain voxels, two versions:
                    % B1Raw    as in the B1+ map (0 where the map is not valid)
                    % B1Voxels 1 where the map is not valid, clamped to the B1+ grid of the look-up tables
                    B1       = double(er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                        'B1inMP2RAGE', 'Suffix', 'B1map')));
                    B1Raw    = B1(index);
                    B1Voxels = B1Raw;
                    B1Voxels(B1Voxels <= 0) = 1;
                    B1Voxels = min(max(B1Voxels, B1Grid(1)), B1Grid(end));

                    % --- regional medians of the R1 and eta maps that atr-toolbox wrote for this series ---
                    % One row per model, columns:
                    %   1 model name in the CSV
                    %   2 desc entity of the derivative (the toolbox method)
                    %   3 suffix of the derivative
                    %   4 B1+ whose regional median goes into the median_B1 column
                    % The models:
                    %   M0    ATR R1 without B1+ correction (B1+ = 1) and a constant eta (0.96)
                    %   MB    ATR R1 with the Sa2RAGE B1+ and a constant eta (0.96)
                    %   ME    ATR R1 with the Sa2RAGE B1+ and eta(R1), solved self-consistently per voxel
                    %   etaME the voxel eta that model ME used (eta(R1) at the voxel's R1)
                    maps = {
                        'M0',    'ATR1D',      'R1map', B1Raw
                        'MB',    'ATR1DB1c',   'R1map', B1Raw
                        'ME',    'ATR1DEtaR1', 'R1map', B1Voxels
                        'etaME', 'ATR1DEtaR1', 'eta',   B1Voxels};
                    for iMap = 1:size(maps, 1)
                        [modelName, desc, suffix, B1Column] = maps{iMap, :};
                        mapFile   = er1.data.derivative(config, subject{1}, protocol, desc, 'Suffix', suffix);
                        mapValues = double(er1.data.read(mapFile));
                        % one CSV line per voxel group (eta column NaN: the eta is not a constant of the model)
                        newLines  = group_lines(protocol.name, modelName, NaN, mapValues(index), selected, groups, ...
                            B1Column);
                        csvLines  = [csvLines; newLines]; %#ok<AGROW>
                    end

                    % --- regional medians of R1 at each constant eta of the grid (model 'const') ---
                    % ATR of the complex images in the brain voxels
                    [recon, side] = er1.data.recon_files(config, subject{1}, protocol);
                    [I1, I2]      = er1.data.read_complex(recon);
                    [~, ~, ATR]   = atr.model.contrasts(I1, I2);
                    atrVoxels     = ATR(index);
                    clear I1 I2 ATR
                    % look-up tables of this series for every (B1+, eta) of the grids; bank(:, iEta) holds the tables
                    % of all B1+ at one eta
                    bank = er1.model.lookup_table_bank(side, struct('B1', B1Grid, 'eta', etas, 'R1', R1Grid));
                    % R1 of every brain voxel at this eta (B1+-corrected look-up), then one CSV line per voxel group
                    for iEta = 1:numel(etas)
                        R1       = er1.model.lookup_b1(atrVoxels, B1Voxels, bank(:, iEta), B1Grid);
                        csvLines = [csvLines; group_lines(protocol.name, 'const', etas(iEta), R1, selected, groups, ...
                            B1Voxels)]; %#ok<AGROW>
                    end
                    fprintf('%s %s %s: coregistration shift %s mm\n', subject{1}, session{1}, protocol.name, ...
                        mat2str(x(1:3), 3));
                end
                writelines(csvLines, file);
                fprintf('%s %s: regions done, %.1f min\n', subject{1}, session{1}, toc(started) / 60);
            end
        end
        end

        function eta_map(config, options)
        %ETA_MAP Voxel-wise effective inversion efficiency from the five 0.9 mm protocols (Figure S2).
        %   er1.eta_spatial.eta_map(config)
        %   er1.eta_spatial.eta_map(config, Name, Value)
        %
        %   Per subject, the eta at which the five protocols of ses-1 agree in every voxel:
        %   (1) for each protocol and each eta of a grid, the ATR R1 with the Sa2RAGE B1+ (B1+ = 1 outside the valid
        %       B1+ mask; linear in B1+ between tables) in the protocol's own grid, within the head mask and a 3-voxel
        %       dilation of the brain (c1 + c2 + c3 > 0.05);
        %   (2) the R1(eta) maps of the other protocols moved to the grid of the reference (the first protocol; rigid
        %       SPM coregistration of |INV2|, trilinear; voxels whose trilinear support leaves the computed mask are
        %       dropped);
        %   (3) cost(eta) = variance of R1 across the protocols; raw map: the minimum per voxel (parabolic refinement);
        %       smoothed map: the cost of every eta smoothed (Gaussian, FWHM, normalised in the head mask) before the
        %       minimum is taken; curvature map (second derivative at the minimum over the cost there) and the SD there.
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'    subjects (default all three)
        %     'FWHM'        smoothing of the cost [mm] (default 5)
        %     'Overwrite'   true remakes maps that exist (default false)
        %
        %   Outputs (files)
        %     derivatives of the reference series: desc-etamap{Raw,Smooth<fwhm>mm,Curv<fwhm>mm,MinSD<fwhm>mm} etamap
        %
        %   Reads: the complex images; derivatives |INV2|, head mask, R1seg c1-c3, B1inMP2RAGE, B1valid.
        %
        %   See also er1.eta_fit.eta_scan, er1.model.lookup_table_bank, er1.model.lookup_b1.

        arguments
            config (1, 1) struct             = er1.config.setup()
            options.Subjects cell            = {'sub-01', 'sub-02', 'sub-03'}
            options.FWHM (1, 1) double       = 5
            options.Overwrite (1, 1) logical = false
        end
        addpath(config.spm);
        spm('defaults', 'fmri');
        % settings: eta grid, look-up grids, the protocols and the output files
        parameters        = er1.config.analysis(config);
        mapParameters     = parameters.etaMap;
        etaGrid           = er1.util.grid(mapParameters.etaGrid);
        B1Grid            = er1.util.grid(mapParameters.B1Grid);
        R1Grid            = (mapParameters.R1Range(1):mapParameters.R1Step:mapParameters.R1Range(2))';
        nEta              = numel(etaGrid);
        protocols         = er1.config.protocols(config, 'Session', 'ses-1');
        names             = mapParameters.protocols(:)';
        selectedProtocols = arrayfun(@(k) protocols(strcmp({protocols.name}, names{k})), 1:numel(names));
        magnitudeFile     = @(subject, protocol) er1.data.derivative(config, subject, protocol, 'mag', ...
            'Suffix', 'inv2');
        headFile          = @(subject, protocol) er1.data.derivative(config, subject, protocol, 'head', ...
            'Suffix', 'mask');
        tag               = sprintf('%gmm', options.FWHM);
        % per subject: R1 of every protocol at every eta, in the voxels of the reference grid
        for subject = options.Subjects
            outFile = @(kind) er1.data.output_file(config, subject{1}, selectedProtocols(1), ['etamap' kind], ...
                'Suffix', 'etamap');
            if isfile(outFile(['Smooth' tag])) && ~options.Overwrite
                continue
            end
            % head voxels of the reference (first protocol) and their voxel coordinates (homogeneous, 4 x nVoxels);
            % all maps of this subject are made in these voxels
            started         = tic;
            referenceVolume = spm_vol(magnitudeFile(subject{1}, selectedProtocols(1)));
            head            = spm_read_vols(spm_vol(headFile(subject{1}, selectedProtocols(1)))) > 0.5;
            index           = find(head);
            [iVoxel, jVoxel, kVoxel] = ind2sub(referenceVolume.dim, index);
            voxelCoordinates         = [iVoxel jVoxel kVoxel ones(numel(iVoxel), 1)]';
            clear iVoxel jVoxel kVoxel
            % R1(voxel, eta, protocol): R1 of every reference head voxel at every eta of the grid, per protocol
            R1 = zeros(numel(index), nEta, numel(selectedProtocols), 'single');
            % per protocol: R1 at every eta in its own grid, then moved to the reference grid
            for iProtocol = 1:numel(selectedProtocols)
                % ATR of this protocol (computed in its own grid; the ATR itself is never interpolated)
                protocol      = selectedProtocols(iProtocol);
                [recon, side] = er1.data.recon_files(config, subject{1}, protocol);
                [I1, I2]      = er1.data.read_complex(recon);
                [~, ~, ATR]   = atr.model.contrasts(I1, I2);
                clear I1 I2
                % head mask of this protocol, limited to a 3-voxel dilation of the tissue (GM + WM + CSF > 0.05):
                % convolution with a ball of radius 3 voxels is > 0 within 3 voxels of any tissue voxel
                headMask  = er1.data.read(headFile(subject{1}, protocol)) > 0;
                tissueSum = 0;
                for n = 1:3
                    tissueSum = tissueSum + er1.data.read(er1.data.tissue_file(config, subject{1}, protocol, n));
                end
                [offsetX, offsetY, offsetZ] = ndgrid(-3:3);
                headMask = headMask & convn(double(tissueSum > 0.05), ...
                    double(offsetX .^ 2 + offsetY .^ 2 + offsetZ .^ 2 <= 9), 'same') > 0;
                % Sa2RAGE B1+, 1 where not valid
                B1    = double(er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                    'B1inMP2RAGE', 'Suffix', 'B1map')));
                valid = er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                    'B1valid', 'Suffix', 'mask')) > 0.5;
                B1(~valid | B1 <= 0) = 1;
                % R1 at every eta in the head voxels of this protocol; bank(:, iEta) holds the look-up tables of all
                % B1+ at one eta, and er1.model.lookup_b1 interpolates linearly in B1+ between them
                headIndex = find(headMask);
                bank      = er1.model.lookup_table_bank(side, struct('B1', B1Grid, 'eta', etaGrid, 'R1', R1Grid));
                R1Head    = zeros(numel(headIndex), nEta, 'single');
                for iEta = 1:nEta
                    R1Head(:, iEta) = er1.model.lookup_b1(ATR(headIndex), B1(headIndex), bank(:, iEta), B1Grid);
                end
                % the reference itself: copy its head voxels into the rows of R1 (voxels outside its own mask: NaN)
                if iProtocol == 1
                    [~, locationInHead]  = ismember(index, headIndex);
                    inside               = locationInHead > 0;
                    temporary            = nan(numel(index), nEta, 'single');
                    temporary(inside, :) = R1Head(locationInHead(inside), :);
                    R1(:, :, iProtocol)  = temporary;
                else
                    % other protocols: rigid NMI registration of |INV2| to the reference |INV2| (x: 3 translations [mm],
                    % 3 rotations [rad])
                    protocolVolume = spm_vol(magnitudeFile(subject{1}, protocol));
                    x              = spm_coreg(referenceVolume, protocolVolume, struct('cost_fun', 'nmi', 'sep', ...
                        mapParameters.coregSep, 'tol', ...
                        parameters.b1Correction.coregTol));
                    % position of every reference head voxel in the voxel grid of this protocol:
                    % reference voxel -> reference world -> protocol world (rigid transform x) -> protocol voxel
                    coordinates  = (protocolVolume.mat \ spm_matrix(x(:)') * referenceVolume.mat) * voxelCoordinates;
                    % support: trilinear interpolation of the protocol's head mask (1 inside, 0 outside); it is 1 only
                    % where all eight neighbours used by the interpolation are inside the mask
                    sampleVolume = zeros(size(ATR));
                    sampleVolume(headIndex) = 1;
                    support      = spm_sample_vol(sampleVolume, coordinates(1, :), coordinates(2, :), ...
                        coordinates(3, :), 1)';
                    % R1 of each eta, put back into a volume and sampled trilinearly at the reference voxels
                    for iEta = 1:nEta
                        sampleVolume(:)         = 0;
                        sampleVolume(headIndex) = R1Head(:, iEta);
                        R1(:, iEta, iProtocol)  = spm_sample_vol(sampleVolume, coordinates(1, :), coordinates(2, :), ...
                            coordinates(3, :), 1)';
                    end
                    % voxels not fully inside the other protocol's head mask are left out
                    R1(support < 0.999, :, iProtocol) = NaN;
                    fprintf('%s %s -> %s: translation %s mm\n', subject{1}, protocol.name, ...
                        selectedProtocols(1).name, mat2str(x(1:3), 3));
                end
                clear ATR R1Head sampleVolume
            end
            % --- eta of best agreement ---
            % cost(voxel, eta): variance of R1 over the protocols; only voxels where every protocol has a value
            cost = var(R1, 0, 3);
            clear R1
            keep  = all(isfinite(cost), 2);
            cost  = cost(keep, :);
            index = index(keep);
            % header of the output maps: the reference grid, single precision, unscaled
            output                       = niftiinfo(referenceVolume.fname);
            output.Datatype              = 'single';
            output.BitsPerPixel          = 32;
            output.MultiplicativeScaling = 1;
            output.AdditiveOffset        = 0;
            % raw eta map: parabolic minimum of the cost over the eta grid, voxel by voxel
            etaImage        = zeros(referenceVolume.dim, 'single');
            etaRaw          = argmin_parabola(cost, etaGrid);
            etaImage(index) = etaRaw;
            niftiwrite(etaImage, outFile('Raw'), output);
            % smoothed eta map: the cost of every eta smoothed (FWHM mm) before the minimum is taken;
            % dividing by the smoothed head indicator normalises the smoothing at the edge of the head
            voxelSize            = sqrt(sum(referenceVolume.mat(1:3, 1:3) .^ 2));
            headIndicator        = zeros(referenceVolume.dim);
            headIndicator(index) = 1;
            headSmoothed         = zeros(referenceVolume.dim);
            spm_smooth(headIndicator, headSmoothed, options.FWHM ./ voxelSize);
            % smoothed(voxel, eta): normalised smoothed cost
            smoothed = zeros(size(cost), 'single');
            for iEta = 1:nEta
                costVolume        = zeros(referenceVolume.dim);
                costVolume(index) = cost(:, iEta);
                smoothedValues    = zeros(referenceVolume.dim);
                spm_smooth(costVolume, smoothedValues, options.FWHM ./ voxelSize);
                smoothedValues    = smoothedValues ./ max(headSmoothed, eps);
                smoothed(:, iEta) = smoothedValues(index);
            end
            % minimum of the smoothed cost, then three maps: the eta at the minimum; the curvature of the cost relative
            % to its minimum (how sharply eta is determined); the cross-protocol SD at the minimum
            [etaSmoothed, costMin, curvature] = argmin_parabola(smoothed, etaGrid);
            etaImage(:)     = 0;
            etaImage(index) = etaSmoothed;
            niftiwrite(etaImage, outFile(['Smooth' tag]), output);
            etaImage(:)     = 0;
            etaImage(index) = curvature ./ max(costMin, eps);
            niftiwrite(etaImage, outFile(['Curv' tag]), output);
            etaImage(:)     = 0;
            etaImage(index) = sqrt(costMin);
            niftiwrite(etaImage, outFile(['MinSD' tag]), output);
            fprintf('%s: eta maps written (%d voxels), %.1f min\n', subject{1}, numel(index), toc(started) / 60);
        end
        end

        function slab_profile(config, options)
        %SLAB_PROFILE Flip-angle scale along the slab, slab-selective against non-selective excitation (Figure S1).
        %   er1.eta_spatial.slab_profile(config)
        %   er1.eta_spatial.slab_profile(config, Name, Value)
        %
        %   Estimates, per subject and session, the scale k(u) of the Sa2RAGE B1+ map that makes the five 0.9 mm
        %   protocols agree, as a function of the position u along the slab (partition) axis. A slab profile of the
        %   excitation that the Sa2RAGE map does not capture scales the flip angles of all protocols alike,
        %   FA_eff = k(u) B1map FA. For each series (own grid; ATR is never interpolated) the GM (c1 > 0.9) and WM
        %   (c2 > 0.9) voxels with a valid B1+ are binned by their normalised partition position
        %   u = (i - (N + 1) / 2) / N (NIfTI dimension 1); in each bin (at least 500 voxels; up to nSample sampled) the
        %   ATR R1 at B1+ = k B1map and the subject's tissue eta is computed for every k of a grid, and k(u) minimises
        %   the summed cross-protocol SD of the GM and WM medians. Axis 'AP' bins along NIfTI dimension 2 instead,
        %   using only the central slab (|u| < uLimit), so that k(u) does not enter.
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Sessions'    sessions (default {'ses-0', 'ses-1'}: slab-selective and non-selective)
        %     'Subjects'    subjects (default all three)
        %     'Axes'        bin axes (default {'LR', 'AP'})
        %     'EtaTissue'   struct sub_01 = [GM WM], ... that replaces the GM and WM anchors of er1.eta_fit.eta_scan
        %
        %   Outputs (files)
        %     results/eta_slab_profile_<ses>_<sub>[_AP].json   K, uedges, med, nvox, kbest, kGM, kWM, eta, slab mm
        %
        %   Reads: the complex images; derivatives B1inMP2RAGE, B1valid, R1seg c1, c2; results/eta_anchors_ses-1.csv.
        %
        %   See also er1.eta_fit.eta_scan, er1.model.lookup_table_bank, er1.model.lookup_b1.

        arguments
            config (1, 1) struct     = er1.config.setup()
            options.Sessions cell    = {'ses-0', 'ses-1'}
            options.Subjects cell    = {'sub-01', 'sub-02', 'sub-03'}
            options.Axes cell        = {'LR', 'AP'}
            options.EtaTissue struct = struct()
        end
        % settings: grid of the flip-angle scale k, bins of the position u along the slab, look-up grids
        parameters     = er1.config.analysis(config);
        slabParameters = parameters.slabProfile;
        K              = er1.util.grid(slabParameters.kGrid);
        uEdges         = er1.util.grid(slabParameters.uEdges);
        B1Grid         = er1.util.grid(slabParameters.B1Grid);
        R1Grid         = (slabParameters.R1Range(1):slabParameters.R1Step:slabParameters.R1Range(2))';
        nBins          = numel(uEdges) - 1;
        % GM and WM eta of each subject (tissue anchors of er1.eta_fit.eta_scan)
        anchors = readtable(er1.data.result_file(config, 'eta_anchors_ses-1.csv'), 'TextType', 'string');
        if isnumeric(anchors.subject)
            anchors.subject = compose("sub-%02d", anchors.subject);
        end
        for session = options.Sessions
            protocols         = er1.config.protocols(config, 'Session', session{1});
            selectedProtocols = arrayfun(@(k) protocols(strcmp({protocols.name}, slabParameters.protocols{k})), ...
                1:numel(slabParameters.protocols));
            for subject = options.Subjects
                % eta = [GM WM] of this subject, unless given by the option EtaTissue
                subjectAnchors = anchors(anchors.subject == subject{1}, :);
                eta            = [subjectAnchors.eta(subjectAnchors.tissue == "GM"), ...
                    subjectAnchors.eta(subjectAnchors.tissue == "WM")];
                if isfield(options.EtaTissue, matlab.lang.makeValidName(subject{1}))
                    eta = options.EtaTissue.(matlab.lang.makeValidName(subject{1}));
                end
                % profile along the slab axis (LR) or, for comparison, along AP
                for ax = options.Axes
                    % same random voxel samples in every run (SPM may have switched to the legacy generator)
                    rng('default');
                    rng(slabParameters.seed);
                    % medians(protocol, tissue (1 GM, 2 WM), bin, k): median R1 of the sampled voxels at scale K(k)
                    % nVoxels(protocol, tissue, bin): voxels in the bin before sampling
                    medians = nan(numel(selectedProtocols), 2, nBins, numel(K));
                    nVoxels = zeros(numel(selectedProtocols), 2, nBins);
                    for iProtocol = 1:numel(selectedProtocols)
                        % ATR, B1+ (with its valid mask) and GM, WM probabilities of this series, all in its own grid
                        protocol       = selectedProtocols(iProtocol);
                        [recon, side]  = er1.data.recon_files(config, subject{1}, protocol);
                        [I1, I2, info] = er1.data.read_complex(recon);
                        [~, ~, ATR]    = atr.model.contrasts(I1, I2);
                        clear I1 I2
                        B1      = double(er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                            'B1inMP2RAGE', 'Suffix', 'B1map')));
                        B1Valid = er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                            'B1valid', 'Suffix', 'mask')) > 0.5;
                        tissueProbability = arrayfun(@(n) er1.data.read(er1.data.tissue_file(config, subject{1}, ...
                            protocol, n)), 1:2, ...
                            'UniformOutput', false);
                        % u: position along the first (slab) axis as a fraction of the slab, -0.5 to 0.5;
                        % U is u for every voxel of the volume
                        nRead = size(ATR, 1);
                        u     = ((1:nRead)' - (nRead + 1) / 2) / nRead;
                        U     = repmat(u, [1 size(ATR, 2) size(ATR, 3)]);
                        % AP: position along the second axis instead (U replaced), within the central part of the slab
                        % only (|u| < uLimit), so that the slab profile k(u) does not enter
                        if strcmp(ax{1}, 'AP')
                            nPhase  = size(ATR, 2);
                            v       = ((1:nPhase) - (nPhase + 1) / 2) / nPhase;
                            B1Valid = B1Valid & abs(U) < slabParameters.uLimit;
                            U       = repmat(v, [nRead 1 size(ATR, 3)]);
                        end
                        % per tissue and position bin: median R1 of a random sample of voxels at each scale k,
                        % looked up with the tissue's eta and B1+ = k * B1map
                        for iTissue = 1:2
                            bank = er1.model.lookup_table_bank(side, struct('B1', B1Grid, 'eta', eta(iTissue), ...
                                'R1', R1Grid));
                            mask = tissueProbability{iTissue} > parameters.tissueThreshold & B1Valid;
                            for iBin = 1:nBins
                                % voxels of this tissue in the bin; bins with fewer than nMin voxels stay NaN
                                index = find(mask & U >= uEdges(iBin) & U < uEdges(iBin + 1));
                                nVoxels(iProtocol, iTissue, iBin) = numel(index);
                                if numel(index) < slabParameters.nMin
                                    continue
                                end
                                % at most nSample voxels, drawn at random
                                index = index(randperm(numel(index), min(slabParameters.nSample, numel(index))));
                                for iK = 1:numel(K)
                                    medians(iProtocol, iTissue, iBin, iK) = median(er1.model.lookup_b1(ATR(index), ...
                                        K(iK) * B1(index), ...
                                        bank, B1Grid));
                                end
                            end
                        end
                        fprintf('%s %s %s %s done\n', subject{1}, session{1}, protocol.name, ax{1});
                    end
                    % --- per bin: the k at which the protocols agree best ---
                    % sd(tissue, bin, k): SD of the median R1 over the protocols; cost(bin, k): GM SD + WM SD
                    sd   = reshape(std(medians, 0, 1), 2, nBins, numel(K));
                    cost = reshape(sum(sd, 1), nBins, numel(K));
                    [kBest, kBestGm, kBestWm] = deal(nan(1, nBins));
                    % the k of the smallest cost (GM + WM), and of the smallest SD of each tissue alone;
                    % bins without data in every protocol stay NaN
                    for iBin = 1:nBins
                        if all(isfinite(cost(iBin, :)))
                            [~, i]      = min(cost(iBin, :));
                            kBest(iBin) = K(i);
                        end
                        sdGm = squeeze(sd(1, iBin, :));
                        sdWm = squeeze(sd(2, iBin, :));
                        if all(isfinite(sdGm))
                            [~, i]        = min(sdGm);
                            kBestGm(iBin) = K(i);
                        end
                        if all(isfinite(sdWm))
                            [~, i]        = min(sdWm);
                            kBestWm(iBin) = K(i);
                        end
                    end
                    % save the profile; the AP profile gets a suffix
                    slab   = nRead * sqrt(sum(info.Transform.T(1:3, 1) .^ 2));      % slab thickness [mm]
                    output = struct('subject', subject{1}, 'session', session{1}, ...
                        'protocols', {slabParameters.protocols}, 'axis', ax{1}, ...
                        'eta', eta, 'K', K, 'uedges', uEdges, 'med', medians, 'nvox', nVoxels, ...
                        'kbest', kBest, 'kGM', kBestGm, 'kWM', kBestWm, 'slabThickness_mm', slab);
                    suffix = '';
                    if strcmp(ax{1}, 'AP')
                        suffix = '_AP';
                    end
                    jsonFile = sprintf('eta_slab_profile_%s_%s%s.json', session{1}, subject{1}, suffix);
                    writelines(jsonencode(output), fullfile(config.work, 'results', jsonFile));
                    % log: bin centre and best k of every bin
                    uCentres = 0.5 * (uEdges(1:end - 1) + uEdges(2:end));
                    binText  = arrayfun(@(uCentre, k) sprintf('%+.2f:%.2f', uCentre, k), uCentres, kBest, ...
                        'UniformOutput', false);
                    fprintf('%s %s %s k(u): %s\n', subject{1}, session{1}, ax{1}, strjoin(binText, ' '));
                end
            end
        end
        end

    end
end

% --- local functions ---

function atlasVolume = reference_atlas(config, subject, reference, parameters)
% Atlas labels in the reference series' grid, via the inverse deformation of an SPM segmentation of its clipped R1.
file = er1.data.output_file(config, subject, reference, 'neuromorphometrics', 'Suffix', 'atlasref');
% not yet made: SPM segmentation of the clipped R1 map, then the atlas pulled into native space
if ~isfile(file)
    % scratch folder, removed when the function ends (also after an error)
    work = tempname(fullfile(config.work, 'tmp'));
    mkdir(work);
    removeWork = onCleanup(@() rmdir(work, 's'));
    % R1 map (B1+-corrected) clipped to a plausible range, so that outliers do not disturb the segmentation
    source      = er1.data.derivative(config, subject, reference, 'ATR1DB1c');
    info        = niftiinfo(source);
    clippedFile = fullfile(work, 'R1clip.nii');
    niftiwrite(single(min(max(niftiread(info), parameters.segmentation.clip(1)), parameters.segmentation.clip(2))), ...
        clippedFile, info);
    % SPM unified segmentation with the six SPM tissue priors; only the inverse deformation (iy_) is written
    tissueProbabilityMapFile               = fullfile(spm('dir'), 'tpm', 'TPM.nii');
    m.spm.spatial.preproc.channel.vols     = {[clippedFile ',1']};
    m.spm.spatial.preproc.channel.biasreg  = parameters.segmentation.biasReg;
    m.spm.spatial.preproc.channel.biasfwhm = parameters.segmentation.biasFwhm;
    m.spm.spatial.preproc.channel.write    = [0 0];
    for k = 1:6
        m.spm.spatial.preproc.tissue(k).tpm    = {sprintf('%s,%d', tissueProbabilityMapFile, k)};
        m.spm.spatial.preproc.tissue(k).ngaus  = parameters.segmentation.nGauss(k);
        m.spm.spatial.preproc.tissue(k).native = [0 0];
        m.spm.spatial.preproc.tissue(k).warped = [0 0];
    end
    m.spm.spatial.preproc.warp.mrf     = 1;
    m.spm.spatial.preproc.warp.cleanup = 1;
    m.spm.spatial.preproc.warp.reg     = [0 0.001 0.5 0.05 0.2];
    m.spm.spatial.preproc.warp.affreg  = 'mni';
    m.spm.spatial.preproc.warp.fwhm    = 0;
    m.spm.spatial.preproc.warp.samp    = 3;
    m.spm.spatial.preproc.warp.write   = [1 0];
    spm_jobman('run', {m});
    clear m
    % Neuromorphometrics labels pulled into native space with the inverse deformation (interp 0 = nearest neighbour)
    m.spm.util.defs.comp{1}.def        = {fullfile(work, 'iy_R1clip.nii')};
    m.spm.util.defs.out{1}.pull.fnames = {fullfile(spm('dir'), 'tpm', 'labels_Neuromorphometrics.nii')};
    m.spm.util.defs.out{1}.pull.savedir.saveusr = {work};
    m.spm.util.defs.out{1}.pull.interp          = 0;
    m.spm.util.defs.out{1}.pull.mask            = 0;
    m.spm.util.defs.out{1}.pull.fwhm            = [0 0 0];
    m.spm.util.defs.out{1}.pull.prefix          = 'w';
    spm_jobman('run', {m});
    movefile(fullfile(work, 'wlabels_Neuromorphometrics.nii'), file);
    clear removeWork
end
atlasVolume = spm_vol(file);
end

function csvLines = group_lines(protocol, model, eta, R1, selected, groups, B1Voxels)
% One CSV line per voxel group: protocol, model, eta, label, voxel count, median R1, median B1+ (empty groups skipped).
csvLines = strings(0, 1);
for iGroup = 1:numel(groups)
    groupMask = selected{iGroup};
    if nnz(groupMask) == 0
        continue
    end
    csvLines(end + 1, 1) = sprintf('%s,%s,%.3f,%d,%d,%.5f,%.4f', protocol, model, eta, groups{iGroup}, ...
        nnz(groupMask), median(R1(groupMask)), median(B1Voxels(groupMask))); %#ok<AGROW>
end
end

function [etaMin, costMin, curvature] = argmin_parabola(cost, etaGrid)
% Minimum of each row of cost over etaGrid, refined by a parabola through three points.
% Also returns the cost at the grid minimum and the second derivative of the cost there.
[costMin, iMinimum] = min(cost, [], 2);
nGrid               = numel(etaGrid);
step                = etaGrid(2) - etaGrid(1);
iMiddle             = min(max(iMinimum, 2), nGrid - 1);
iRow                = (1:size(cost, 1))';
% cost at the grid minimum and its two neighbours (one step inside at the grid edges)
costLeft   = cost(sub2ind(size(cost), iRow, iMiddle - 1));
costMiddle = cost(sub2ind(size(cost), iRow, iMiddle));
costRight  = cost(sub2ind(size(cost), iRow, iMiddle + 1));
% vertex of the parabola through the three points, at most one grid step away
curvatureNumerator = costLeft - 2 * costMiddle + costRight;
offset             = 0.5 * (costLeft - costRight) ./ curvatureNumerator;
offset(~isfinite(offset) | abs(offset) > 1) = 0;
etaMin = etaGrid(iMiddle)' + offset * step;
% minima at the grid edges stay there
etaMin(iMinimum == 1)     = etaGrid(1);
etaMin(iMinimum == nGrid) = etaGrid(end);
curvature = double(curvatureNumerator) / step ^ 2;
costMin   = double(costMin);
end
