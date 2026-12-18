classdef model
%MODEL Signal-model steps of the eta paper on top of atr.model: look-up banks, B1+ look-ups and Sa2RAGE saturation.
%   er1.model.sequence               sequence struct of atr.model from the sidecar facts of a series
%   er1.model.lookup_table_bank      ATR look-up tables for every (B1+, eta) of two grids
%   er1.model.lookup_b1              ATR look-up with a voxel B1+, linear between the tables of a B1+ grid
%   er1.model.constant_eta_r1        ATR R1 map of a series with the Sa2RAGE B1+ and one constant eta
%   er1.model.sa2rage_saturation_mz  Mz after the off-resonant saturation pulse of Sa2RAGE
%   help er1.model.<name> gives the details of each. The MP2RAGE signal, the contrasts and the look-up tables
%   themselves are those of atr-toolbox (atr.model.signal, atr.model.contrasts, atr.model.lookup_table,
%   atr.model.apply_atr).

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function sequence = sequence(side)
        %SEQUENCE Sequence struct of atr.model from the sidecar facts of a series.
        %   sequence = er1.model.sequence(side)
        %
        %   Inputs
        %     side       sequence parameters of er1.data.recon_files
        %
        %   Outputs
        %     sequence   struct for atr.model.signal: .TR [s], .TI (1 x 2) [s], .FA (1 x 2) [deg], .ES [s], .nPart
        %                (readout pulses before and after the k-space centre, from the partial Fourier factor)
        %
        %   See also atr.model.signal, er1.data.recon_files.

        arguments
            side (1, 1) struct
        end
        sequence = struct('TR', side.RepetitionTimePreparation_s, ...
            'TI', side.InversionTime_ms(:)' / 1e3, ...
            'FA', side.FlipAngle_deg(:)', ...
            'ES', side.EchoSpacing_ms / 1e3, ...
            'nPart', side.Matrix(3) * [side.PartialFourier.slice - 0.5, 0.5]);
        end

        function bank = lookup_table_bank(side, grids)
        %LOOKUP_TABLE_BANK ATR look-up tables of a series for every (B1+, eta) of two grids.
        %   bank = er1.model.lookup_table_bank(side, grids)
        %
        %   Each table is atr.model.lookup_table of the signal with the flip angles scaled by B1+ and inversion
        %   efficiency eta. Used with er1.model.lookup_b1 by the eta scans.
        %
        %   Inputs
        %     side      sequence parameters of the series (er1.data.recon_files)
        %     grids     struct of the grids:
        %       .B1     1 x nB1, relative B1+ of the tables
        %       .eta    1 x nEta, inversion efficiencies of the tables
        %       .R1     nR1 x 1, the R1 grid of every table [1/s]
        %
        %   Outputs
        %     bank      nB1 x nEta cell array of look-up tables
        %
        %   See also er1.model.lookup_b1, atr.model.lookup_table.

        arguments
            side (1, 1) struct
            grids (1, 1) struct {mustHaveGrids}
        end
        B1Grid   = double(grids.B1);
        etaGrid  = double(grids.eta);
        R1Grid   = double(grids.R1);
        sequence = er1.model.sequence(side);
        bank     = cell(numel(B1Grid), numel(etaGrid));
        for iB1 = 1:numel(B1Grid)
            for iEta = 1:numel(etaGrid)
                signals         = atr.model.signal(sequence, R1Grid, 'B1', B1Grid(iB1), 'Eta', etaGrid(iEta));
                bank{iB1, iEta} = atr.model.lookup_table(signals, R1Grid);
            end
        end
        end

        function R1 = lookup_b1(atrValue, B1, tables, B1Grid)
        %LOOKUP_B1 ATR look-up with a voxel B1+, linear in B1+ between the tables of a B1+ grid.
        %   R1 = er1.model.lookup_b1(atrValue, B1, tables, B1Grid)
        %
        %   Per voxel R1 = (1 - w) R1(table k) + w R1(table k + 1), where B1Grid(k) <= B1 < B1Grid(k + 1); B1+ is
        %   clipped to the grid. The same arithmetic as the B1+-corrected maps of atr.lookup, with tables made once.
        %
        %   Inputs
        %     atrValue   nVoxels x 1, ATR of the voxels
        %     B1         nVoxels x 1, relative B1+ of the voxels
        %     tables     cell vector of look-up tables on B1Grid (one column of er1.model.lookup_table_bank)
        %     B1Grid     1 x nB1, relative B1+ of the tables (equal steps)
        %
        %   Outputs
        %     R1         nVoxels x 1, R1 [1/s]
        %
        %   See also er1.model.lookup_table_bank, atr.model.apply_atr, atr.lookup.

        arguments
            atrValue (:, 1) double
            B1 (:, 1) double
            tables cell
            B1Grid (1, :) double
        end
        % --- B1+ clamped to the grid; lower table index and the weight of the upper one ---
        B1Clamped   = min(max(B1, B1Grid(1)), B1Grid(end));
        step        = B1Grid(2) - B1Grid(1);
        iLower      = min(floor((B1Clamped - B1Grid(1)) / step) + 1, numel(B1Grid) - 1);
        weightUpper = (B1Clamped - B1Grid(iLower)') / step;

        % --- each table contributes to the voxels for which it is the lower or the upper neighbour ---
        R1 = zeros(numel(atrValue), 1);
        for iB1 = unique([iLower; iLower + 1])'
            selected     = [find(iLower == iB1); find(iLower == iB1 - 1)];
            weight       = [1 - weightUpper(iLower == iB1); weightUpper(iLower == iB1 - 1)];
            R1(selected) = R1(selected) + weight .* atr.model.apply_atr(atrValue(selected), tables{iB1});
        end
        end

        function R1Map = constant_eta_r1(config, subject, protocol, eta)
        %CONSTANT_ETA_R1 ATR R1 map of one series with the Sa2RAGE B1+ and one constant inversion efficiency.
        %   R1Map = er1.model.constant_eta_r1(config, subject, protocol, eta)
        %
        %   Recomputes the ATR R1 map from the complex INV1/INV2 images, with the Sa2RAGE B1+ in the MP2RAGE grid
        %   (B1+ = 1 outside B1valid) and the constant eta, using the look-ups and grids of the constant-eta sweep
        %   (etaSweep of config/analysis.json, er1.eta_checks.eta_sweep). Head voxels only; zero elsewhere. Grid of the
        %   reconstruction, as the ATR1DB1c map.
        %
        %   Inputs
        %     config       struct of paths (er1.config.setup)
        %     subject      e.g. 'sub-02'
        %     protocol     protocol struct (er1.config.protocols)
        %     eta          the inversion efficiency
        %
        %   Outputs
        %     R1Map        3-D double array, R1 [1/s]
        %
        %   See also er1.model.lookup_table_bank, er1.model.lookup_b1, er1.cortex_maps.cortical_surfaces.

        arguments
            config (1, 1) struct
            subject {mustBeTextScalar}
            protocol (1, 1) struct
            eta (1, 1) double {mustBePositive}
        end
        % --- B1+ and R1 grids of the look-ups ---
        sweepParameters = er1.config.analysis(config).etaSweep;
        B1Grid          = er1.util.grid(sweepParameters.B1Grid);
        R1Grid          = (sweepParameters.R1Range(1):sweepParameters.R1Step:sweepParameters.R1Range(2))';

        % --- ATR of the complex images ---
        [recon, side] = er1.data.recon_files(config, subject, protocol);
        [I1, I2]      = er1.data.read_complex(recon);
        [~, ~, ATR]   = atr.model.contrasts(I1, I2);
        clear I1 I2

        % --- Sa2RAGE B1+ in the MP2RAGE grid; 1 where it is not valid ---
        B1    = double(er1.data.read(er1.data.derivative(config, subject, protocol, 'B1inMP2RAGE', 'Suffix', 'B1map')));
        valid = er1.data.read_mask(er1.data.derivative(config, subject, protocol, 'B1valid', 'Suffix', 'mask'));
        B1(~valid | B1 <= 0) = 1;

        % --- look-up in the head mask, with a table per B1+ of the grid at this eta ---
        head        = find(er1.data.read_mask(er1.data.derivative(config, subject, protocol, 'head', ...
            'Suffix', 'mask')));
        bank        = er1.model.lookup_table_bank(side, struct('B1', B1Grid, 'eta', eta, 'R1', R1Grid));
        R1Map       = zeros(size(ATR));
        R1Map(head) = er1.model.lookup_b1(ATR(head), B1(head), bank(:, 1), B1Grid);
        end

        function Mz = sa2rage_saturation_mz(B1, options)
        %SA2RAGE_SATURATION_MZ Longitudinal magnetisation after a rectangular saturation pulse off resonance.
        %   Mz = er1.model.sa2rage_saturation_mz(B1)
        %   Mz = er1.model.sa2rage_saturation_mz(B1, Name, Value)
        %
        %   Mz = nz^2 + (1 - nz^2) cos(2 pi feff T), feff = sqrt((f1 B1)^2 + df^2), nz = df / feff. On resonance
        %   Mz = cos(B1 pi/2) for the Sa2RAGE pulse (2.0 ms, 125 Hz).
        %
        %   Inputs
        %     B1                    relative B1+ (array)
        %
        %   Options
        %     'OffResonance'        off-resonance df [Hz] (default 0; arrays broadcast with B1)
        %     'Duration'            pulse duration T [s] (default 2e-3, the Sa2RAGE pulse)
        %     'NutationFrequency'   nutation frequency f1 at B1+ = 1 [Hz] (default 125, the Sa2RAGE pulse)
        %
        %   Outputs
        %     Mz                    longitudinal magnetisation after the pulse (M0 = 1)
        %
        %   See also er1.numbers.eta_keys.

        arguments
            B1 {mustBeNumeric}
            options.OffResonance {mustBeNumeric}                    = 0
            options.Duration (1, 1) double {mustBePositive}          = 2e-3
            options.NutationFrequency (1, 1) double {mustBePositive} = 125
        end
        offResonance      = options.OffResonance;
        duration          = options.Duration;
        nutationFrequency = options.NutationFrequency;

        % effective field of the off-resonant pulse and the share along z
        effectiveFrequency = sqrt((nutationFrequency * B1) .^ 2 + offResonance .^ 2);
        zShare             = (offResonance ./ effectiveFrequency) .^ 2;
        Mz                 = zShare + (1 - zShare) .* cos(2 * pi * effectiveFrequency * duration);
        end

    end
end

% --- local functions ---

function mustHaveGrids(grids)
% Validator of lookup_table_bank: grids has numeric rows .B1 and .eta and a numeric column .R1.
isValid = all(isfield(grids, {'B1', 'eta', 'R1'})) && isrow(grids.B1) && isrow(grids.eta) && iscolumn(grids.R1) ...
    && isnumeric(grids.B1) && isnumeric(grids.eta) && isnumeric(grids.R1);
if ~isValid
    error('er1:model:grids', 'grids needs numeric rows .B1 and .eta and a numeric column .R1.');
end
end
