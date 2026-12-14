classdef model
%MODEL MP2RAGE and Sa2RAGE signal model, look-up tables and eta.
%   Static functions, called as <package>.model.<name>(...); help <package>.model.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function [uni, dsr, atrValue] = contrasts(I1, I2)
        %CONTRASTS UNI, DSR and ATR of two inversion images (real model signals or complex images).
        %   [uni, dsr, atrValue] = er1.model.contrasts(I1, I2)
        %     uni = Re(conj(I1) I2) / (|I1|^2 + |I2|^2)
        %     dsr = (|I1| - |I2|) / (2 (|I1| + |I2|))
        %     atr = atan2(2 Re(conj(I1) I2), |I2|^2 - |I1|^2) / (2 pi), in (-1/2, 1/2]
        %   Voxels with |I1| = |I2| = 0 give 0.
        %
        %   See also er1.model.mp2rage_signal.

        % UNI = Re(I1* I2) / (|I1|^2 + |I2|^2); DSR from the magnitudes; ATR = angle of the pair / 2 pi
        crossTerm = real(conj(I1) .* I2);
        mag1      = abs(I1);
        mag2      = abs(I2);
        powerSum  = mag1 .^ 2 + mag2 .^ 2;
        uni       = crossTerm ./ powerSum;
        dsr       = (mag1 - mag2) ./ (2 * (mag1 + mag2));
        atrValue  = atan2(2 * crossTerm, mag2 .^ 2 - mag1 .^ 2) / (2 * pi);
        % no signal: contrasts 0
        uni(powerSum == 0) = 0;
        dsr(powerSum == 0) = 0;
        end

        function S = mp2rage_signal(TR, TI, nPart, ES, FA, R1, eta)
        %MP2RAGE_SIGNAL Closed-form MP2RAGE signals of the two inversion images (Marques et al. 2010).
        %   S = er1.model.mp2rage_signal(TR, TI, nPart, ES, FA, R1, eta) returns the signed signals S = [S1 S2]
        %   (numel(R1) x 2, M0 = 1) for one protocol and a vector of R1 values. Vectorised form of MPRAGEfunc
        %   ('normal' sequence, two images), with the same expressions.
        %
        %   Inputs
        %     TR     repetition time of the inversion module [s]
        %     TI     [TI1 TI2] inversion times [s]
        %     nPart  [nBefore nAfter] readout pulses before and after the k-space centre
        %     ES     echo spacing [s]
        %     FA     [FA1 FA2] flip angles [deg], already scaled by the local B1+
        %            (1 x 2, or numel(R1) x 2 for a B1+ per R1)
        %     R1     longitudinal relaxation rates [1/s], any shape
        %     eta    inversion efficiency (scalar, or one value per R1)
        %
        %   Example
        %     S = er1.model.mp2rage_signal(5, [0.5 1.9], [48 96], 7.26e-3, [3 5], 0.02:0.01:5, 0.96);
        %
        %   See also er1.model.contrasts, er1.model.turning_points.

        % readout pulses before and after the k-space centre; flip angles in radians
        T1      = 1 ./ R1(:);
        eta     = eta(:);
        nBefore = nPart(1);
        nAfter  = nPart(2);
        nTotal  = nBefore + nAfter;
        if isvector(FA)
            alpha = FA(:)' * pi / 180;                         % 1 x 2
        else
            alpha = FA * pi / 180;                             % numel(R1) x 2
        end
        % relaxation per echo spacing, free recovery in the three gaps (before, between, after the readouts)
        E1    = exp(-ES ./ T1);
        TD    = [TI(1) - nBefore * ES, TI(2) - TI(1) - nTotal * ES, TR - TI(2) - nAfter * ES];
        ETD   = exp(-TD ./ T1);                                  % recovery between the blocks, numel(R1) x 3
        cosE1 = cos(alpha) .* E1;                              % numel(R1) x 2

        % steady-state Mz before the inversion: one TR of recovery and two readout trains
        numerator = 1 - ETD(:, 1);
        for k = 1:2
            numerator = numerator .* cosE1(:, k) .^ nTotal ...
                + (1 - E1) .* (1 - cosE1(:, k) .^ nTotal) ./ (1 - cosE1(:, k));
            numerator = numerator .* ETD(:, k + 1) + (1 - ETD(:, k + 1));
        end
        % the inversion (efficiency eta) closes the cycle
        MzSteadyState = numerator ./ (1 + eta .* (cosE1(:, 1) .* cosE1(:, 2)) .^ nTotal .* prod(ETD, 2));

        % INV1: inversion, recovery to the centre of readout train 1; signal at the centre
        Mz = (-eta .* MzSteadyState .* ETD(:, 1) + (1 - ETD(:, 1))) .* cosE1(:, 1) .^ nBefore ...
            + (1 - E1) .* (1 - cosE1(:, 1) .^ nBefore) ./ (1 - cosE1(:, 1));
        S       = zeros(numel(T1), 2);
        S(:, 1) = sin(alpha(:, 1)) .* Mz;
        % rest of train 1, recovery to train 2, and its centre: INV2
        Mz = Mz .* cosE1(:, 1) .^ nAfter + (1 - E1) .* (1 - cosE1(:, 1) .^ nAfter) ./ (1 - cosE1(:, 1));
        Mz = (Mz .* ETD(:, 2) + (1 - ETD(:, 2))) .* cosE1(:, 2) .^ nBefore ...
            + (1 - E1) .* (1 - cosE1(:, 2) .^ nBefore) ./ (1 - cosE1(:, 2));
        S(:, 2) = sin(alpha(:, 2)) .* Mz;
        end

        function Mz = sa2rage_saturation_mz(B1, df, T, f1)
        %SA2RAGE_SAT_MZ Longitudinal magnetisation after a rectangular saturation pulse off resonance.
        %   Mz = er1.model.sa2rage_saturation_mz(B1, df, T, f1): pulse of duration T [s] and nutation frequency f1 [Hz]
        %   at B1+ = 1 (Sa2RAGE: 2.0 ms, 125 Hz), relative B1+ B1 and off-resonance df [Hz] (arrays broadcast). On
        %   resonance Mz = cos(B1 pi/2).
        %     Mz = nz^2 + (1 - nz^2) cos(2 pi feff T),  feff = sqrt((f1 B1)^2 + df^2),  nz = df / feff.
        %
        %   See also eta_keys (B1+ of the Sa2RAGE saturation pulse).

        % effective field of the off-resonant pulse and the share along z
        feff = sqrt((f1 * B1) .^ 2 + df .^ 2);
        nz2  = (df ./ feff) .^ 2;
        Mz   = nz2 + (1 - nz2) .* cos(2 * pi * feff * T);
        end

        function index = turning_points(y)
        %TURNING_POINTS Indices where a sampled curve changes direction (UNI folds, DSR kinks).
        %   index = er1.model.turning_points(y) returns the indices k (2..numel(y)-1) where the sign of diff(y)
        %   changes between k-1 -> k and k -> k+1.

        y     = y(:);
        index = find(diff(sign(diff(y))) ~= 0) + 1;
        end

        function [R1, outOfRange] = apply_lookup_table(atrValue, lookupTable)
        %APPLY_LUT R1 from ATR with the monotonic ATR segment of a look-up table (circular look-up).
        %   [R1, outOfRange] = er1.model.apply_lookup_table(atrValue, lookupTable) moves each ATR value to the period of
        %   the table (ATR is circular), assigns values in the part of the circle not covered by the table to the
        %   nearest end (split at the middle of the gap; flagged in outOfRange) and interpolates linearly.
        %
        %   See also er1.model.build_lookup_table.

        % monotonic ATR segment of the table, ascending
        lookupTableATR = lookupTable.ATRUnwrapped(lookupTable.ATRValid);
        lookupTableR1  = lookupTable.R1Vector(lookupTable.ATRValid);
        if lookupTableATR(end) < lookupTableATR(1)
            lookupTableATR = flipud(lookupTableATR);
            lookupTableR1  = flipud(lookupTableR1);
        end
        % ATR is circular: map the value into [low, low + 1) and split the gap outside the segment in the middle
        low        = lookupTableATR(1);
        high       = lookupTableATR(end);
        atrWrapped = low + mod(double(atrValue) - low, 1);
        gapMiddle  = high + (1 - (high - low)) / 2;
        atrWrapped(atrWrapped > gapMiddle) = atrWrapped(atrWrapped > gapMiddle) - 1;
        % a > high;|values in the gap are clamped to the ends of the segment
        outOfRange = atrWrapped < low | atrWrapped > high;
        atrWrapped = min(max(atrWrapped, low), high);
        R1         = interp1(lookupTableATR, lookupTableR1, atrWrapped, 'linear');
        R1(isnan(atrValue)) = NaN;
        end

        function lookupTable = build_lookup_table(S, R1)
        %BUILD_LUT Look-up table of UNI, DSR and ATR versus R1 from model signals, with the branches used by
        %   the look-ups.
        %   lookupTable = er1.model.build_lookup_table(S, R1) takes the model signals S = [S1 S2] (numel(R1) x 2) and
        %   returns a struct with
        %     R1Vector, UNI, DSR, ATRVector   the contrasts on the R1 grid
        %     ATRUnwrapped, ATRValid          the unwrapped ATR and its monotonic segment containing R1 = 1 s^-1
        %     ATRValidR1Range, ATRFoldR1      the R1 range of that segment and the R1 of the ATR turning points
        %     uniU, uniR, UNIbranchR1         the monotonic UNI branch containing R1 = 1 s^-1, sorted by UNI,
        %                                     and its R1 range
        %
        %   See also er1.model.apply_lookup_table.

        arguments
            S (:, 2) double
            R1 (:, 1) double
        end
        % contrasts of the model and the unwrapped ATR
        [lookupTable.UNI, lookupTable.DSR, lookupTable.ATRVector] = er1.model.contrasts(S(:, 1), S(:, 2));
        lookupTable.R1Vector     = R1;
        lookupTable.ATRUnwrapped = unwrap(2 * pi * lookupTable.ATRVector) / (2 * pi);
        % the monotonic ATR segment that contains R1 = 1 s^-1 (brain tissue)
        direction              = sign(diff(lookupTable.ATRUnwrapped));
        direction(direction == 0) = 1;
        turns           = find(diff(direction) ~= 0) + 1;
        edges           = [1; turns(:); numel(R1)];
        [~, iReference] = min(abs(R1 - 1));
        segment         = find(edges(1:end - 1) <= iReference, 1, 'last');
        lookupTable.ATRValid = false(size(R1));
        lookupTable.ATRValid(edges(segment):edges(segment + 1)) = true;
        lookupTable.ATRValidR1Range = R1(edges(segment:segment + 1))';
        lookupTable.ATRFoldR1       = R1(turns);
        % the monotonic UNI branch that contains R1 = 1 s^-1 (for the UNI look-up)
        slopeSign = sign(diff(lookupTable.UNI));
        slopeSign(slopeSign == 0) = 1;
        breaks = [0; find(slopeSign(2:end) ~= slopeSign(1:end - 1)); numel(slopeSign)] + 1;
        branch = find(breaks(1:end - 1) <= iReference & iReference <= breaks(2:end), 1);
        range  = breaks(branch):breaks(branch + 1);
        [lookupTable.uniU, order] = sort(lookupTable.UNI(range));
        lookupTable.uniR          = R1(range(order));
        lookupTable.UNIbranchR1   = R1(range([1 end]))';
        end

        function R1Map = constant_eta_r1(config, subject, protocol, eta, parameters)
        %CONST_ETA_R1 ATR R1 of one series with the Sa2RAGE B1+ and one constant inversion efficiency.
        %   R1Map = er1.model.constant_eta_r1(config, subject, protocol, eta, parameters) recomputes, from the recon
        %   (complex INV1/INV2), the ATR R1 map of the series protocol (er1.io.protocols entry) of the subject with the
        %   Sa2RAGE B1+ in the MP2RAGE grid (B1+ = 1 outside B1valid) and the constant eta, using the look-ups and grids
        %   of the constant-eta sweep (parameters.etaSweep, eta_checks.eta_sweep). Head voxels only (head mask); zero
        %   elsewhere. Grid of the recon (as the ATR1DB1c map).
        %
        %   See also er1.model.lookup_table_bank, er1.model.lookup_b1, cortex_maps.cortical_surfaces,
        %   cortex_maps.eta_thickness.

        % B1+ and R1 grids of the look-ups
        sweepParameters = parameters.etaSweep;
        B1Grid          = sweepParameters.B1Grid(1) ...
            + (0:round((sweepParameters.B1Grid(3) - sweepParameters.B1Grid(1)) / sweepParameters.B1Grid(2))) ...
            * sweepParameters.B1Grid(2);
        R1Grid        = (sweepParameters.R1Range(1):sweepParameters.R1Step:sweepParameters.R1Range(2))';
        [recon, side] = er1.io.recon_files(config, subject, protocol);
        % ATR of the complex images
        I1          = complex(double(niftiread(recon.inv1Real)), double(niftiread(recon.inv1Imag)));
        I2          = complex(double(niftiread(recon.inv2Real)), double(niftiread(recon.inv2Imag)));
        [~, ~, ATR] = er1.model.contrasts(I1, I2);
        clear I1 I2
        % Sa2RAGE B1+ in the MP2RAGE grid; 1 where it is not valid
        B1    = double(er1.io.read_nifti(er1.io.find_derivative(config, subject, protocol, 'B1inMP2RAGE', 'B1map')));
        valid = er1.io.read_nifti(er1.io.find_derivative(config, subject, protocol, 'B1valid', 'mask')) > 0.5;
        B1(~valid | B1 <= 0) = 1;
        % look-up in the head mask, with a table per B1+ of the grid at this eta
        head        = find(er1.io.read_nifti(er1.io.find_derivative(config, subject, protocol, 'head', 'mask')) > 0.5);
        bank        = er1.model.lookup_table_bank(side, B1Grid, eta, R1Grid);
        R1Map       = zeros(size(ATR));
        R1Map(head) = er1.model.lookup_b1(ATR(head), B1(head), bank(:, 1), B1Grid);
        end

        function R1 = lookup_b1(atrValue, B1, tables, B1Grid)
        %LOOKUP_B1 ATR look-up with a voxel B1+, linear in B1+ between the tables of a B1+ grid.
        %   R1 = er1.model.lookup_b1(atrValue, B1, tables, B1Grid) with tables a cell vector of
        %   er1.model.build_lookup_table tables on B1Grid (one column of er1.model.lookup_table_bank) returns, per
        %   voxel, (1 - w) R1(table k) + w R1(table k + 1), where B1Grid(k) <= B1 < B1Grid(k + 1); B1+ is clipped to the
        %   grid. Same arithmetic as the B1+-corrected maps of atr-toolbox and the eta scans (eta_fit.eta_scan).
        %
        %   See also er1.model.lookup_table_bank, er1.model.apply_lookup_table.

        arguments
            atrValue (:, 1) double
            B1 (:, 1) double
            tables cell
            B1Grid (1, :) double
        end
        % B1+ clamped to the grid; lower table index and the weight of the upper one
        B1Clamped   = min(max(B1, B1Grid(1)), B1Grid(end));
        step        = B1Grid(2) - B1Grid(1);
        lower       = min(floor((B1Clamped - B1Grid(1)) / step) + 1, numel(B1Grid) - 1);
        weightUpper = (B1Clamped - B1Grid(lower)') / step;
        R1          = zeros(numel(atrValue), 1);
        % each table contributes to the voxels for which it is the lower or the upper neighbour
        for iB1 = unique([lower; lower + 1])'
            selected     = [find(lower == iB1); find(lower == iB1 - 1)];
            weight       = [1 - weightUpper(lower == iB1); weightUpper(lower == iB1 - 1)];
            R1(selected) = R1(selected) + weight .* er1.model.apply_lookup_table(atrValue(selected), tables{iB1});
        end
        end

        function bank = lookup_table_bank(side, B1Grid, etaGrid, R1Grid)
        %LUT_BANK ATR look-up tables of a series for every (B1+, eta) of two grids.
        %   bank = er1.model.lookup_table_bank(side, B1Grid, etaGrid, R1Grid) returns a numel(B1Grid) x numel(etaGrid)
        %   cell array of er1.model.build_lookup_table tables, with the sequence parameters of side
        %   (er1.io.recon_files), the flip angles scaled by B1+ and inversion efficiency eta. Used with
        %   er1.model.lookup_b1 by the eta scans of the companion paper.
        %
        %   See also er1.model.lookup_b1, er1.model.build_lookup_table.

        arguments
            side (1, 1) struct
            B1Grid (1, :) double
            etaGrid (1, :) double
            R1Grid (:, 1) double
        end
        % sequence parameters from the sidecar (s, deg); partitions before and after the centre
        TR    = side.RepetitionTimePreparation_s;
        TI    = side.InversionTime_ms(:)' / 1e3;
        FA    = side.FlipAngle_deg(:)';
        ES    = side.EchoSpacing_ms / 1e3;
        nPart = side.Matrix(3) * [side.PartialFourier.slice - 0.5, 0.5];
        % one table per B1+ (scales the flip angles) and eta
        bank  = cell(numel(B1Grid), numel(etaGrid));
        for iB1 = 1:numel(B1Grid)
            for iEta = 1:numel(etaGrid)
                S               = er1.model.mp2rage_signal(TR, TI, nPart, ES, B1Grid(iB1) * FA, R1Grid, etaGrid(iEta));
                bank{iB1, iEta} = er1.model.build_lookup_table(S, R1Grid);
            end
        end
        end

    end
end
