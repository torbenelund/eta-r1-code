classdef util
%UTIL Grids, smoothing, percentiles, turning points and the receive-field fit of the proton density.
%   er1.util.grid              row vector of a [first step last] grid, with exact end points
%   er1.util.gauss_smooth      separable Gaussian smoothing of a volume
%   er1.util.smooth_half       Gaussian smoothing at half resolution
%   er1.util.percentile        percentiles as numpy computes them
%   er1.util.turning_points    where a sampled curve changes direction (UNI folds, DSR kinks)
%   er1.util.fit_receive       tissue PD and a smooth receive field
%   er1.util.eta_vs_b1_smooth  smoothed best eta against B1+ (Figure 3a)
%   help er1.util.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function gridValues = grid(specification)
        %GRID Row vector of a grid given as [first step last], with exact end points.
        %   gridValues = er1.util.grid(specification)
        %
        %   Computed as first + k step (k = 0, 1, ...), so the values do not drift as with first:step:last.
        %
        %   Inputs
        %     specification   [first step last], e.g. a B1Grid or etaGrid of config/analysis.json
        %
        %   Outputs
        %     gridValues      1 x n row vector

        arguments
            specification (1, 3) double
        end
        first      = specification(1);
        step       = specification(2);
        last       = specification(3);
        gridValues = first + (0:round((last - first) / step)) * step;
        end

        function output = gauss_smooth(volumeData, sigmaVoxels)
        %GAUSS_SMOOTH Separable Gaussian smoothing of a 3-D volume with zero padding.
        %   output = er1.util.gauss_smooth(volumeData, sigmaVoxels)
        %
        %   The Gaussian is truncated at 4 sigma; outside the volume the data are zero. Divide by the smoothed mask for
        %   a normalised convolution.
        %
        %   Inputs
        %     volumeData    3-D double array
        %     sigmaVoxels   1 x 3, standard deviation of the Gaussian in voxels, per dimension
        %
        %   Outputs
        %     output        the smoothed volume, the size of volumeData
        %
        %   See also er1.util.smooth_half.

        arguments
            volumeData (:, :, :) double
            sigmaVoxels (1, 3) double {mustBePositive}
        end
        output = volumeData;
        % one 1-D convolution per dimension (the Gaussian is separable)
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

        function output = smooth_half(volumeData, sigmaVoxels)
        %SMOOTH_HALF Gaussian smoothing at half resolution (2 x 2 x 2 block mean, smoothing, nearest upsampling).
        %   output = er1.util.smooth_half(volumeData, sigmaVoxels)
        %
        %   The receive field is smooth on the 10 mm scale, so this is accurate and eight times cheaper than
        %   er1.util.gauss_smooth. A trailing odd slice in any dimension is left at 0.
        %
        %   Inputs
        %     volumeData    3-D double array
        %     sigmaVoxels   1 x 3, standard deviation of the Gaussian in full-resolution voxels
        %
        %   Outputs
        %     output        the smoothed volume, the size of volumeData
        %
        %   See also er1.util.fit_receive, er1.util.gauss_smooth.

        % --- 2 x 2 x 2 block mean on the even part of the volume ---

        arguments
            volumeData {mustBeNumeric}
            sigmaVoxels (1, 3) {mustBeNumeric}
        end
        volumeSize = size(volumeData);
        even       = volumeSize - mod(volumeSize, 2);
        halfVolume = volumeData(1:even(1), 1:even(2), 1:even(3));
        halfVolume = reshape(halfVolume, 2, even(1) / 2, 2, even(2) / 2, 2, even(3) / 2);
        halfVolume = squeeze(mean(mean(mean(halfVolume, 1), 3), 5));

        % --- smooth at half resolution, then copy each value back to its 8 voxels ---
        halfVolume = er1.util.gauss_smooth(halfVolume, sigmaVoxels / 2);
        output     = zeros(volumeSize);
        output(1:even(1), 1:even(2), 1:even(3)) = repelem(halfVolume, 2, 2, 2);
        end

        function values = percentile(data, percents)
        %PERCENTILE Percentiles with linear interpolation between order statistics (numpy's default method).
        %   values = er1.util.percentile(data, percents)
        %
        %   Uses the position (n - 1) * percents / 100 in the sorted data, as numpy.percentile; MATLAB's prctile uses
        %   another definition, which gives slightly different values for small samples. NaN is ignored.
        %
        %   Inputs
        %     data       array of values
        %     percents   array of percents, 0 to 100
        %
        %   Outputs
        %     values     the percentiles, the size of percents

        % --- sorted data without NaN; 1-based position of each percentile ---

        arguments
            data {mustBeNumeric}
            percents {mustBeNumeric}
        end
        sorted   = sort(double(data(:)));
        sorted   = sorted(~isnan(sorted));
        nValues  = numel(sorted);
        position = (nValues - 1) * percents(:)' / 100 + 1;
        iLow     = floor(position);
        iHigh    = min(iLow + 1, nValues);

        % --- linear interpolation between the neighbouring order statistics ---
        values = sorted(iLow)' + (position - iLow) .* (sorted(iHigh)' - sorted(iLow)');
        values = reshape(values, size(percents));
        end

        function index = turning_points(curve)
        %TURNING_POINTS Indices where a sampled curve changes direction (UNI folds, DSR kinks).
        %   index = er1.util.turning_points(curve)
        %
        %   Inputs
        %     curve    vector of samples
        %
        %   Outputs
        %     index    column of the indices k (2 .. numel(curve) - 1) where the sign of diff(curve) changes between
        %              k - 1 -> k and k -> k + 1

        arguments
            curve {mustBeNumeric, mustBeVector}
        end
        curve = curve(:);
        index = find(diff(sign(diff(curve))) ~= 0) + 1;
        end

        function [pdTissue, receiveField] = fit_receive(signalRatio, mask, weights, pure, options)
        %FIT_RECEIVE Tissue PD (GM = 1) and a smooth receive field from the radius ratio q = |s| / |S_model(R1)|.
        %   [pdTissue, receiveField] = er1.util.fit_receive(signalRatio, mask, weights, pure, ...
        %       'SigmaVoxels', sigmaVoxels, 'Iterations', iterations)
        %
        %   Iterates A = smooth(q / PD_v) / smooth(mask) (Gaussian at half resolution), PD_t = median(q / A) in the
        %   pure voxels of tissue t, PD_v = weights * PD_t, with PD_GM = 1. Also used for Figure 4 of the ATR paper.
        %
        %   Inputs
        %     signalRatio    n x 1, q of the n voxels of mask (in find order)
        %     mask           3-D logical array, the voxels of the fit
        %     weights        n x 3, tissue fractions (GM, WM, CSF) normalised to sum 1
        %     pure           n x 3 logical, voxels of a single tissue (probability above a threshold)
        %
        %   Options (both required)
        %     'SigmaVoxels'  1 x 3, standard deviation of the smoothing in voxels
        %     'Iterations'   number of iterations
        %
        %   Outputs
        %     pdTissue       1 x 3, PD of GM, WM and CSF relative to GM
        %     receiveField   n x 1, A at the mask voxels
        %
        %   See also er1.util.smooth_half.

        arguments
            signalRatio (:, 1) double
            mask logical
            weights (:, 3) double
            pure (:, 3) {mustBeA(pure, 'logical')}
            options.SigmaVoxels (1, 3) double {mustBePositive}
            options.Iterations (1, 1) double {mustBeInteger, mustBePositive}
        end
        % both options are required
        if ~isfield(options, 'SigmaVoxels') || ~isfield(options, 'Iterations')
            error('er1:fit_receive', 'The options SigmaVoxels and Iterations are required.');
        end
        sigmaVoxels = options.SigmaVoxels;
        iterations  = options.Iterations;
        % --- mask voxels, the smoothed mask (normalises the smoothing) and equal PD in all tissues to start ---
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

        function [B1Smooth, etaSmooth, B1Bins, etaBins, binWeight] = eta_vs_b1_smooth(vsB1Results, iSubject, ...
            iTissue, vsB1Parameters)
        %ETA_VS_B1_SMOOTH Smoothed best common eta against B1+ for one subject and tissue (Figure 3a and its keys).
        %   [B1Smooth, etaSmooth, B1Bins, etaBins, binWeight] = er1.util.eta_vs_b1_smooth(vsB1Results, iSubject,
        %       iTissue, vsB1Parameters)
        %
        %   Bins enter when every protocol has at least nMinPer004 voxels per 0.04 of B1+ (scaled with the bin width).
        %   The curve is a Gaussian-weighted mean over the bin centres (SD smoothSD in B1+), each bin weighted by its
        %   voxel count (smallest protocol).
        %
        %   Inputs
        %     vsB1Results      result of er1.eta_checks.eta_vs_b1 (fields cnt, best, edges, centres)
        %     iSubject         subject index
        %     iTissue          tissue index
        %     vsB1Parameters   the etaVsB1 settings of config/analysis.json (nMinPer004, smoothSD)
        %
        %   Outputs
        %     B1Smooth         1 x 200, B1+ of the curve, spanning the used bins (empty without used bins)
        %     etaSmooth        1 x 200, the smoothed eta; NaN farther than smoothSD from every used bin (gaps)
        %     B1Bins, etaBins  the used bin centres and their best eta
        %     binWeight        their weights (voxel count of the smallest protocol)
        %
        %   See also er1.eta_checks.eta_vs_b1, fig_curves.b1_pulse, er1.numbers.eta_keys.

        arguments
            vsB1Results (1, 1) struct
            iSubject (1, 1) double {mustBeInteger, mustBePositive}
            iTissue (1, 1) double {mustBeInteger, mustBePositive}
            vsB1Parameters (1, 1) struct
        end

        % --- voxels per bin (smallest protocol) and best eta; bins with enough voxels in every protocol ---
        voxelCounts = squeeze(min(vsB1Results.cnt(iSubject, :, iTissue, :), [], 2))';
        etaBest     = squeeze(vsB1Results.best(iSubject, iTissue, :))';
        isUsed      = voxelCounts >= vsB1Parameters.nMinPer004 * (vsB1Results.edges(2) - vsB1Results.edges(1)) ...
            / 0.04 & isfinite(etaBest);
        B1Bins      = vsB1Results.centres(isUsed);
        etaBins     = etaBest(isUsed);
        binWeight   = voxelCounts(isUsed);
        if isempty(B1Bins)
            [B1Smooth, etaSmooth] = deal(zeros(1, 0));
            return
        end

        % --- Gaussian kernel in B1+, each bin weighted by its voxel count ---
        B1Smooth      = linspace(min(B1Bins), max(B1Bins), 200);
        kernelWeights = exp(-0.5 * ((B1Smooth(:) - B1Bins(:)') / vsB1Parameters.smoothSD) .^ 2) .* binWeight(:)';
        etaSmooth     = ((kernelWeights * etaBins(:)) ./ sum(kernelWeights, 2))';

        % --- no curve across gaps without bins ---
        etaSmooth(min(abs(B1Smooth(:) - B1Bins(:)'), [], 2)' > vsB1Parameters.smoothSD) = NaN;
        end

    end
end
