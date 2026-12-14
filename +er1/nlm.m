classdef nlm
%NLM Noise estimates and noise-matched non-local-means filtering.
%   Static functions, called as <package>.nlm.<name>(...); help <package>.nlm.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function output = filter_c1(R1, noiseSD, filterStrength, searchRadius, options)
        %FILTER_C1 Sigma-normalised non-local means with centre weight 1 (patch 3^3, search (2 searchRadius + 1)^3).
        %   output = er1.nlm.filter_c1(R1, noiseSD, filterStrength, searchRadius) filters the map R1 with the noise map
        %   noiseSD (same size). For each
        %   neighbour j in the search window, D = patch mean of (R_i - R_j)^2 / (S_i^2 + S_j^2) (D ~ 1 for equal
        %   underlying values), w = exp(-max(D - 1, 0) / h^2) <= 1, and output = (R1 + sum w R_j) / (1 + sum w). The
        %   centre weight is 1 (not the largest neighbour weight, as in classic NLM): when every neighbour patch is
        %   dissimilar, an underflowing weight then only means "no contribution", and noiseSD -> 0 returns R1
        %   unfiltered. With the classic centre weight, denormal weights quantised R1 to ratios of small integers
        %   (spikes in the histograms). er1.nlm.filter_c1(..., 'Mask', M) uses only voxels with M true as neighbours
        %   (weight 0 otherwise). Without it, a voxel excluded by a large noiseSD (e.g. outside the head) gets D ~ 0 and
        %   so weight 1 for every neighbour, and its value (0 in the toolbox) is averaged into the tissue next to it.

        arguments
            R1 (:, :, :) {mustBeNumeric}
            noiseSD (:, :, :) {mustBeNumeric}
            filterStrength (1, 1) double                                            = 0.15
            searchRadius (1, 1) double {mustBeInteger, mustBePositive} = 2
            options.Mask logical                                          = true(0)
        end
        if isempty(options.Mask)
            options.Mask = true(size(R1));
        end
        % pad all volumes by the search radius + 1 (patch half-width)
        R1          = single(R1);
        noiseSD     = single(noiseSD);
        volumeSize  = size(R1);
        padWidth    = searchRadius + 1;
        R1Padded    = padarray(R1, [padWidth padWidth padWidth], 'replicate');
        noisePadded = padarray(noiseSD, [padWidth padWidth padWidth], 'replicate');
        maskPadded  = padarray(single(options.Mask), [padWidth padWidth padWidth], 'replicate');
        % the centre voxel enters with weight 1; numerator/denominator accumulate the weighted sum
        box         = ones(3, 3, 3, 'single') / 27;
        numerator   = R1;
        denominator = ones(volumeSize, 'single');
        inner       = {padWidth + 1:volumeSize(1) + padWidth, padWidth + 1:volumeSize(2) + padWidth, ...
            padWidth + 1:volumeSize(3) + padWidth};
        for dz = -searchRadius:searchRadius
            for dy = -searchRadius:searchRadius
                for dx = -searchRadius:searchRadius
                    % skip the centre (already in numerator and denominator)
                    if dx == 0 && dy == 0 && dz == 0
                        continue
                    end
                    % neighbour at offset (dx, dy, dz)
                    R1Shifted    = circshift(R1Padded, [-dx -dy -dz]);
                    noiseShifted = circshift(noisePadded, [-dx -dy -dz]);
                    maskShifted  = circshift(maskPadded, [-dx -dy -dz]);
                    % patch distance normalised by the noise of both voxels (3^3 mean)
                    distance   = convn((R1Padded - R1Shifted) .^ 2 ./ (noisePadded .^ 2 + noiseShifted .^ 2), box, ...
                        'same');
                    % weight: 1 up to the expected distance of noise alone, then decaying;
                    % neighbours outside the mask get 0
                    weight      = exp(-max(distance(inner{:}) - 1, 0) / filterStrength ^ 2) .* maskShifted(inner{:});
                    numerator   = numerator + weight .* R1Shifted(inner{:});
                    denominator = denominator + weight;
                end
            end
        end
        output = numerator ./ denominator;
        end

        function sigma = first_difference_noise(R1, mask)
        %FIRST_DIFFERENCE_NOISE Noise SD from the differences of neighbouring voxels within a mask.
        %   sigma = er1.nlm.first_difference_noise(R1, mask) takes the differences R1 - R1(shifted by one voxel) along
        %   each axis where both voxels lie in mask, and returns the robust SD (1.4826 MAD) divided by sqrt(2). After
        %   filtering, neighbours are correlated, so this underestimates the noise; er1.nlm.robust_sd of the map is used
        %   to match.

        arguments
            R1 (:, :, :)
            mask (:, :, :) logical
        end
        differences = [];
        % differences of neighbours along each axis where both are in the mask
        for ax = 1:3
            shift       = [0 0 0];
            shift(ax)   = 1;
            both        = mask & circshift(mask, shift);
            difference  = R1 - circshift(R1, shift);
            differences = [differences; difference(both)]; %#ok<AGROW>
        end
        % robust SD of the differences; / sqrt(2) for the noise of one voxel
        sigma = 1.4826 * median(abs(differences - median(differences))) / sqrt(2);
        end

        function [noiseSD, sigma, R1Reference] = noise_map(R1, gmProbability, wmProbability, coreThreshold)
        %NOISE_MAP Noise map of an R1 map for the NLM filter, linear in R1 between the GM and WM noise.
        %   [noiseSD, sigma, R1Reference] = er1.nlm.noise_map(R1, gmProbability, wmProbability, coreThreshold) estimates
        %   the noise in the GM and WM cores (gmProbability or wmProbability > coreThreshold) from first differences
        %   (er1.nlm.first_difference_noise) and their median R1, and
        %   returns noiseSD = sigma_GM + (sigma_WM - sigma_GM) (medfilt3(R1) - R1_GM) / (R1_WM - R1_GM), limited to
        %   [0.5 min(sigma), 2 max(sigma)]. sigma = [GM WM], R1Reference = [GM WM].

        arguments
            R1 (:, :, :) single
            gmProbability (:, :, :)
            wmProbability (:, :, :)
            coreThreshold (1, 1) double = 0.95
        end
        sigma       = zeros(1, 2);
        R1Reference = zeros(1, 2);
        % noise and median R1 in the GM and WM cores
        cores = {gmProbability > coreThreshold, wmProbability > coreThreshold};
        for iTissue = 1:2
            sigma(iTissue)       = er1.nlm.first_difference_noise(R1, cores{iTissue});
            R1Reference(iTissue) = median(R1(cores{iTissue}));
        end
        % noise linear in the (median-filtered) R1 between the two cores, clamped to [0.5 min, 2 max]
        noiseSD = sigma(1) + (sigma(2) - sigma(1)) ...
            * (medfilt3(R1) - R1Reference(1)) / (R1Reference(2) - R1Reference(1));
        noiseSD = min(max(noiseSD, 0.5 * min(sigma)), 2 * max(sigma));
        end

        function robustSD = robust_sd(x)
        %ROBUST_SD Robust standard deviation, 1.4826 times the median absolute deviation from the median.

        robustSD = 1.4826 * median(abs(x - median(x)));
        end

    end
end
