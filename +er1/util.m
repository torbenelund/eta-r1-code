classdef util
%UTIL Smoothing, percentiles and the receive-field fit of the proton density.
%   Static functions, called as <package>.util.<name>(...); help <package>.util.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function output = gauss_smooth(volumeData, sigmaVoxels)
        %GAUSS_SMOOTH Separable Gaussian smoothing of a 3D volume with zero padding.
        %   output = er1.util.gauss_smooth(volumeData, sigmaVoxels) convolves with a Gaussian of standard
        %   deviation sigmaVoxels
        %   (one value per dimension, in voxels), truncated at 4 sigma; outside the volume the data are zero. Divide by
        %   the smoothed mask for a normalised convolution.

        arguments
            volumeData (:, :, :) double
            sigmaVoxels (1, 3) double {mustBePositive}
        end
        output = volumeData;
        % one 1D convolution per dimension (the Gaussian is separable)
        for dimension = 1:3
            halfWidth        = ceil(4 * sigmaVoxels(dimension));
            offsets          = -halfWidth:halfWidth;
            kernel           = exp(-offsets .^ 2 / (2 * sigmaVoxels(dimension) ^ 2));
            kernel           = kernel / sum(kernel);
            shape            = ones(1, 3);
            shape(dimension) = numel(kernel);
            output           = convn(output, reshape(kernel, shape), 'same');
        end
        end

        function values = percentile(x, percents)
        %PERCENTILE Percentiles with linear interpolation between order statistics (numpy's default method).
        %   values = er1.util.percentile(x, percents) uses the position (n - 1) * percents / 100 in the sorted data, as
        %   numpy.percentile; MATLAB's prctile uses a different definition, which gives slightly different values for
        %   small samples.

        % sorted data without NaN; 1-based position of each percentile
        x        = sort(double(x(:)));
        x        = x(~isnan(x));
        nValues  = numel(x);
        position = (nValues - 1) * percents(:)' / 100 + 1;
        low      = floor(position);
        high     = min(low + 1, nValues);
        % linear interpolation between the neighbouring order statistics
        values = x(low)' + (position - low) .* (x(high)' - x(low)');
        values = reshape(values, size(percents));
        end

        function [pdTissue, receiveField] = fit_receive(signalRatio, mask, weights, pure, sigmaVoxels, iterations)
        %FIT_RECEIVE Tissue PD (GM = 1) and a smooth receive field from the radius ratio q = |s| / |S_model(R1)|.
        %   [pdTissue, receiveField] = er1.util.fit_receive(signalRatio, mask, weights, pure, sigmaVoxels, iterations)
        %   with signalRatio, weights (n x 3, tissue fractions normalised to sum 1) and pure (n x 3 logical, c_t >
        %   threshold) for the n voxels of mask (in find order) iterates A = smooth(signalRatio / PD_v) / smooth(mask)
        %   (Gaussian, sigmaVoxels voxels, at half resolution),
        %   PD_t = median(q / A) in the pure voxels of tissue t, PD_v = weights * PD_t, with PD_GM = 1. A is returned at
        %   the mask voxels. Also used for Figure 4 of the ATR paper.
        %
        %   See also er1.util.smooth_half.

        arguments
            signalRatio (:, 1) double
            mask logical
            weights (:, 3) double
            pure (:, 3) logical
            sigmaVoxels (1, 3) double
            iterations (1, 1) double {mustBeInteger, mustBePositive}
        end
        % mask voxels, the smoothed mask (normalises the smoothing) and equal PD in all tissues to start
        index      = find(mask);
        maskSmooth = er1.util.smooth_half(double(mask), sigmaVoxels);
        pdTissue   = ones(1, 3);
        for iteration = 1:iterations
            % PD of each voxel from its tissue fractions
            pdVoxel            = weights * pdTissue';
            ratioVolume        = zeros(size(mask));
            ratioVolume(index) = signalRatio ./ pdVoxel;
            % receive field: normalised smoothing of q / PD inside the mask
            receiveField = er1.util.smooth_half(ratioVolume, sigmaVoxels) ./ max(maskSmooth, 1e-6);
            receiveField = receiveField(index);
            % tissue PD: median of q / A in the pure voxels, relative to GM
            pdTissue = arrayfun(@(iTissue) median(signalRatio(pure(:, iTissue)) ./ receiveField(pure(:, iTissue))), ...
                1:3);
            pdTissue = pdTissue / pdTissue(1);
        end
        end

        function output = smooth_half(volumeData, sigmaVoxels)
        %SMOOTH_HALF Gaussian smoothing at half resolution (2 x 2 x 2 block mean, smoothing, nearest upsampling).
        %   output = er1.util.smooth_half(volumeData, sigmaVoxels) smooths volumeData with a Gaussian of
        %   sigmaVoxels voxels
        %   (full-resolution units), the receive field is smooth on the 10 mm scale, so this is accurate and eight times
        %   cheaper. A trailing odd slice in any dimension is left at 0.
        %
        %   See also er1.util.fit_receive, er1.util.gauss_smooth.

        % 2 x 2 x 2 block mean on the even part of the volume
        volumeSize = size(volumeData);
        even       = volumeSize - mod(volumeSize, 2);
        halfVolume = volumeData(1:even(1), 1:even(2), 1:even(3));
        halfVolume = reshape(halfVolume, 2, even(1) / 2, 2, even(2) / 2, 2, even(3) / 2);
        halfVolume = squeeze(mean(mean(mean(halfVolume, 1), 3), 5));
        % smooth at half resolution, then copy each value back to its 8 voxels
        halfVolume = er1.util.gauss_smooth(halfVolume, sigmaVoxels / 2);
        output     = zeros(volumeSize);
        output(1:even(1), 1:even(2), 1:even(3)) = repelem(halfVolume, 2, 2, 2);
        end

        function [B1Smooth, etaSmooth, x, y, binWeight] = eta_vs_b1_smooth(vsB1Results, iSubject, iTissue, ...
            vsB1Parameters)
        %ETA_VS_B1_SMOOTH Smoothed best common eta against B1+ for one subject and tissue (Figure 3a and its keys).
        %   [B1Smooth, etaSmooth, x, y, binWeight] = er1.util.eta_vs_b1_smooth(vsB1Results, iSubject, iTissue,
        %   vsB1Parameters) takes the result of eta_checks.eta_vs_b1 (vsB1Results), subject index iSubject, tissue index
        %   iTissue and the etaVsB1 settings vsB1Parameters. Bins enter when every protocol has at least
        %   vsB1Parameters.nMinPer004 voxels per 0.04 of B1+ (scaled with the bin width). The curve is a
        %   Gaussian-weighted mean over the bin centres (SD vsB1Parameters.smoothSD in B1+), each bin weighted by its
        %   voxel count (smallest protocol); B1Smooth spans the used bins; etaSmooth is NaN farther than smoothSD from
        %   every used bin (gaps). x, y, binWeight are the used bin centres, their best eta and their weights.
        %
        %   See also eta_checks.eta_vs_b1, fig_curves.b1_pulse, eta_keys.

        % voxels per bin (smallest protocol) and best eta; bins with enough voxels in every protocol
        voxelCounts = squeeze(min(vsB1Results.cnt(iSubject, :, iTissue, :), [], 2))';
        etaBest     = squeeze(vsB1Results.best(iSubject, iTissue, :))';
        isUsed  = voxelCounts >= vsB1Parameters.nMinPer004 * (vsB1Results.edges(2) - vsB1Results.edges(1)) / 0.04 ...
            & isfinite(etaBest);
        x         = vsB1Results.centres(isUsed);
        y         = etaBest(isUsed);
        binWeight = voxelCounts(isUsed);
        if isempty(x)                                   % no bin with enough voxels
            [B1Smooth, etaSmooth] = deal(zeros(1, 0));
            return
        end
        % Gaussian kernel in B1+, each bin weighted by its voxel count
        B1Smooth  = linspace(min(x), max(x), 200);
        K         = exp(-0.5 * ((B1Smooth(:) - x(:)') / vsB1Parameters.smoothSD) .^ 2) .* binWeight(:)';
        etaSmooth = ((K * y(:)) ./ sum(K, 2))';
        % no curve across gaps without bins
        etaSmooth(min(abs(B1Smooth(:) - x(:)'), [], 2)' > vsB1Parameters.smoothSD) = NaN;
        end

    end
end
