classdef eta_fit
%ETA_FIT Eta paper, pipeline: the eta scans, the pooled eta(R1) line and the R1 maps of model ME.
%   Static methods, one per step, called as er1.eta_fit.<name>(config, ...); help er1.eta_fit.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function scan = eta_scan(config, options)
        %ETA_SCAN Which (B1+ scale k, inversion efficiency eta) makes the protocols of a session agree?
        %   scan = er1.eta_fit.eta_scan(config)
        %   scan = er1.eta_fit.eta_scan(config, Name, Value)
        %
        %   Scans, per subject and tissue, a global scale k of the Sa2RAGE B1+ map (a calibration error of the Sa2RAGE
        %   or its model) and the inversion efficiency eta of the ATR look-up. For every series of the session (each in
        %   its own grid: ATR is never interpolated) a random sample of nSample voxels with a valid B1+ is taken per
        %   tissue (CSF: c3 > 0.95 and R1 < 0.4 in the B1+-corrected ATR map of the toolbox; GM: c1 > 0.9; WM: c2 > 0.9)
        %   and converted to R1 at B1+ = k B1map and eta (er1.model.lookup_b1); the median per series and the
        %   cross-protocol SD are stored for every (k, eta). Part 2 derives the eta(R1) anchors of each subject (k = 1):
        %   for each tissue the eta that minimises the cross-protocol variance of the medians (interpolated on a 0.001
        %   grid) and the mean R1 there, with their range over leave-one-protocol-out folds and a cross-subject test.
        %   er1.eta_fit.eta_line fits the eta(R1) lines through these anchors. Grids and sample sizes: etaScan of
        %   config/analysis.json.
        %
        %   Inputs
        %     config        struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Session'     'ses-1' (default) or 'ses-2' (the 0.6 mm session with its C900)
        %     'Subjects'    subjects (default all three)
        %     'UseB1'       false sets B1+ = 1 everywhere (default true)
        %
        %   Outputs
        %     scan          struct of the scan: K, eta, the medians and SDs per subject, tissue, protocol, k and eta
        %     files         results/eta_kscan_<ses>[_noB1].{mat,txt}; with UseB1 also
        %                   results/eta_anchors_<ses>.{csv,txt}
        %
        %   Reads: the complex images and sidecars; derivatives B1inMP2RAGE, B1valid, ATR1DB1c, R1seg c1-c3.
        %
        %   See also er1.eta_fit.eta_line, er1.model.lookup_table_bank, er1.model.lookup_b1.

        arguments
            config (1, 1) struct         = er1.config.setup()
            options.Subjects cell        = {'sub-01', 'sub-02', 'sub-03'}
            options.UseB1 (1, 1) logical = true

            options.Session (1, :) char {mustBeMember(options.Session, {'ses-1', 'ses-2'})} = 'ses-1'
        end
        % settings: grids of the B1+ scale k and of eta, look-up grids, protocols of the session
        parameters     = er1.config.analysis(config);
        scanParameters = parameters.etaScan;
        K              = er1.util.grid(scanParameters.kGrid);
        etaValues      = er1.util.grid(scanParameters.etaGrid);
        B1Grid         = er1.util.grid(scanParameters.B1Grid);
        R1Grid         = (scanParameters.R1Range(1):scanParameters.R1Step:scanParameters.R1Range(2))';
        names          = scanParameters.protocols.(strrep(options.Session, '-', '_'))(:)';
        protocols      = er1.config.protocols(config, 'Session', options.Session);
        tissues        = {'CSF', 'GM', 'WM'};
        % fixed random sample of voxels per tissue (reproducible)
        rng('default');                                 % SPM may have switched to the legacy generator
        rng(scanParameters.seed);
        % medians(subject, protocol, tissue, k, eta): median R1 of the tissue sample
        medians = nan(numel(options.Subjects), numel(names), numel(tissues), numel(K), numel(etaValues));
        for iSubject = 1:numel(options.Subjects)
            subject = options.Subjects{iSubject};
            for iProtocol = 1:numel(names)
                % complex ATR of this protocol
                protocol      = protocols(strcmp({protocols.name}, names{iProtocol}));
                [recon, side] = er1.data.recon_files(config, subject, protocol);
                [I1, I2]      = er1.data.read_complex(recon);
                [~, ~, ATR]   = atr.model.contrasts(I1, I2);
                clear I1 I2
                % Sa2RAGE B1+ and the R1 map used for the CSF mask; without B1+: B1+ = 1 everywhere
                if options.UseB1
                    B1        = double(er1.data.read(er1.data.derivative(config, subject, protocol, ...
                        'B1inMP2RAGE', 'Suffix', 'B1map')));
                    B1Valid   = er1.data.read(er1.data.derivative(config, subject, protocol, ...
                        'B1valid', 'Suffix', 'mask')) > 0.5;
                    R1Csf     = er1.data.read(er1.data.derivative(config, subject, protocol, 'ATR1DB1c'));
                else
                    B1      = ones(size(ATR));
                    B1Valid = true(size(ATR));
                    R1Csf   = er1.data.read(er1.data.derivative(config, subject, protocol, 'ATR1D'));
                end
                % tissue masks: CSF (strict threshold and low R1, so that no tissue is mixed in), GM, WM
                tissueProbability = arrayfun(@(n) er1.data.read(er1.data.tissue_file(config, subject, protocol, n)), ...
                    1:3, 'UniformOutput', false);
                masks             = {
                    tissueProbability{3} > scanParameters.csfThreshold & R1Csf < scanParameters.csfMaxR1, ...
                    tissueProbability{1} > parameters.tissueThreshold, ...
                    tissueProbability{2} > parameters.tissueThreshold};
                % median R1 of each tissue sample for every (k, eta): look-ups for all eta, B1+ scaled by k;
                % bank(:, iEta) holds the tables of all B1+ at one eta
                bank = er1.model.lookup_table_bank(side, struct('B1', B1Grid, 'eta', etaValues, 'R1', R1Grid));
                for iTissue = 1:numel(tissues)
                    % a random sample of at most nSample voxels with a valid B1+
                    index     = find(masks{iTissue} & B1Valid);
                    index     = index(randperm(numel(index), min(scanParameters.nSample, numel(index))));
                    atrVoxels = ATR(index);
                    B1Voxel   = B1(index);
                    for iK = 1:numel(K)
                        for iEta = 1:numel(etaValues)
                            medians(iSubject, iProtocol, iTissue, iK, iEta) = median(er1.model.lookup_b1( ...
                                atrVoxels, K(iK) * B1Voxel, bank(:, iEta), B1Grid));
                        end
                    end
                end
                fprintf('%s %s %s done\n', subject, options.Session, names{iProtocol});
            end
        end
        % cross-protocol SD of the medians; save the scan, its summary and (with B1+) the tissue anchors
        % sd(subject, tissue, k, eta): SD over the protocols (dimension 2 of medians)
        sd   = reshape(std(medians, 0, 2), numel(options.Subjects), numel(tissues), numel(K), numel(etaValues));
        scan = struct('med', medians, 'sd', sd, 'K', K, 'E', etaValues, 'protocols', {names}, 'tissues', {tissues}, ...
            'subjects', {options.Subjects}, 'session', options.Session, 'useB1', options.UseB1);
        suffix = '';
        if ~options.UseB1
            suffix = '_noB1';
        end
        save(fullfile(config.work, 'results', sprintf('eta_kscan_%s%s.mat', options.Session, suffix)), ...
            '-struct', 'scan');
        writelines(scan_text(scan), fullfile(config.work, 'results', ...
            sprintf('eta_kscan_%s%s.txt', options.Session, suffix)));
        if options.UseB1
            anchors(config, scan);
        end
        end

        function etaLine = eta_line(config)
        %ETA_LINE The linear eta(R1) lines used for the corrected maps (model ME).
        %   etaLine = er1.eta_fit.eta_line(config)
        %
        %   Fits the effective inversion efficiency eta(R1) = a + b R1 through the tissue anchors of
        %   er1.eta_fit.eta_scan (CSF, GM and WM of three subjects): the line pooled over the three subjects (applied at
        %   0.6 mm) and, for each subject, the line fitted on the other two (leave-one-subject-out, applied at 0.9 mm).
        %   Each line is stored as its two anchors at R1 = anchorR1 (0.05 and 2.0 s^-1), between which atr-toolbox
        %   interpolates and outside which it is constant. Also stored: the line through each subject's own three
        %   anchors and the RMS residual of the pooled line.
        %
        %   Inputs
        %     config     struct of paths (default: er1.config.setup())
        %
        %   Outputs
        %     etaLine    struct of the lines (pooled, leave-one-subject-out, per subject) and the residual
        %     file       results/eta_line.json
        %
        %   Reads: results/eta_anchors_ses-1.csv (er1.eta_fit.eta_scan).
        %
        %   See also er1.eta_fit.eta_scan, atr.eta.make_line.

        arguments
            config (1, 1) struct = er1.config.setup()
        end
        protocolConfig    = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'protocols.json')));
        subjects          = cellstr(protocolConfig.subjects)';
        etaLine           = struct();
        etaLine.x_comment = ['eta(R1) = intercept + slope R1, stored as anchors at anchorR1 (constant outside). ' ...
            'pooled: all three subjects (0.6 mm maps); leaveOut.<subject>: fitted without that subject (its 0.9 mm ' ...
            'maps); own.<subject>: through that subject''s three anchors (reported only).'];
        etaLine.anchorR1  = [0.05 2.0];
        etaLine.source    = 'fit: results/eta_anchors_ses-1.csv (eta_scan)';

        % pooled line through all nine anchors, and its RMS residual (polyfit gives [slope intercept])
        anchorTable        = readtable(fullfile(config.work, 'results', 'eta_anchors_ses-1.csv'), 'TextType', 'string');
        lineCoefficients   = polyfit(anchorTable.R1, anchorTable.eta, 1);
        etaLine.pooled     = line_struct(lineCoefficients, etaLine.anchorR1);
        etaLine.pooled.rms = sqrt(mean((anchorTable.eta - polyval(lineCoefficients, anchorTable.R1)) .^ 2));

        % per subject: the line without that subject (leave-one-subject-out) and the line through its own anchors
        for subject = subjects
            isOther = anchorTable.subject ~= subject{1};
            key     = matlab.lang.makeValidName(subject{1});            % sub-01 -> sub_01 (struct field)
            etaLine.leaveOut.(key) = line_struct(polyfit(anchorTable.R1(isOther), anchorTable.eta(isOther), 1), ...
                etaLine.anchorR1);
            etaLine.own.(key)      = line_struct(polyfit(anchorTable.R1(~isOther), anchorTable.eta(~isOther), 1), ...
                etaLine.anchorR1);
        end

        % JSON field names cannot start with '_' in MATLAB: x_comment is renamed on writing
        jsonText = jsonencode(etaLine, 'PrettyPrint', true);
        jsonText = strrep(jsonText, '"x_comment"', '"_comment"');
        writelines(jsonText, fullfile(config.work, 'results', 'eta_line.json'));
        fprintf('eta(R1) line (anchors): eta = %.4f %+.4f R1\n', etaLine.pooled.intercept, etaLine.pooled.slope);
        end

        function eta_tissue(config, options)
        %ETA_TISSUE ATR R1 with the Sa2RAGE B1+ and one inversion efficiency per tissue.
        %   er1.eta_fit.eta_tissue(config)
        %   er1.eta_fit.eta_tissue(config, Name, Value)
        %
        %   For every 0.9 mm series of ses-1, the ATR R1 with a voxel eta that mixes the subject's tissue eta by the
        %   tissue fractions of the R1 segmentation, eta = (c3 eta_CSF + c1 eta_GM + c2 eta_WM) / (c1 + c2 + c3) (the
        %   default eta where c1 + c2 + c3 < 0.05), with the tissue eta of er1.eta_fit.eta_scan (the subject's own
        %   anchors) and the B1+ of the toolbox (B1+ <= 0 set to 1). R1 is bilinear in (B1+, eta) between look-up tables
        %   on the grids of config/analysis.json (etaTissue).
        %
        %   Inputs
        %     config         struct of paths (default: er1.config.setup())
        %
        %   Options
        %     'Subjects'     subjects (default all three)
        %     'Protocols'    series (default the five 0.9 mm protocols and C900Normal)
        %     'Overwrite'    true remakes maps that exist (default false)
        %     'EtaTissue'    struct sub_01 = [CSF GM WM], ... that replaces the anchors (default: the anchors)
        %
        %   Outputs (files)
        %     derivatives desc-ATR1DEta R1map of every series
        %
        %   Reads: the complex images and sidecars; derivatives B1inMP2RAGE, head mask, R1seg c1-c3;
        %   results/eta_anchors_ses-1.csv.
        %
        %   See also er1.eta_fit.eta_scan, er1.eta_fit.eta_line.

        arguments
            config (1, 1) struct             = er1.config.setup()
            options.Subjects cell            = {'sub-01', 'sub-02', 'sub-03'}
            options.Protocols cell           = {'A900', 'B900', 'C900', 'D900', 'E900', 'C900Normal'}
            options.Overwrite (1, 1) logical = false
            options.EtaTissue struct         = struct()
        end
        % settings: grids of B1+, eta and R1 of the bilinear look-up; the tissue eta of each subject
        parameters       = er1.config.analysis(config);
        tissueParameters = parameters.etaTissue;
        B1Grid           = er1.util.grid(tissueParameters.B1Grid);
        etaGrid          = er1.util.grid(tissueParameters.etaGrid);
        R1Grid           = (tissueParameters.R1Range(1):tissueParameters.R1Step:tissueParameters.R1Range(2))';
        grids            = struct('B1', B1Grid, 'eta', etaGrid, 'R1', R1Grid);
        anchors          = readtable(er1.data.result_file(config, 'eta_anchors_ses-1.csv'), 'TextType', 'string');
        if isnumeric(anchors.subject)
            anchors.subject = compose("sub-%02d", anchors.subject);
        end
        protocols = er1.config.protocols(config, 'Session', 'ses-1');
        for subject = options.Subjects
            % tissue eta [CSF GM WM] of this subject, unless given by the option EtaTissue
            subjectAnchors = anchors(anchors.subject == subject{1}, :);
            etaTissue      = [subjectAnchors.eta(subjectAnchors.tissue == "CSF"), ...
                subjectAnchors.eta(subjectAnchors.tissue == "GM"), subjectAnchors.eta(subjectAnchors.tissue == "WM")];
            if isfield(options.EtaTissue, matlab.lang.makeValidName(subject{1}))
                etaTissue = options.EtaTissue.(matlab.lang.makeValidName(subject{1}));
            end
            % per protocol: one map, skipped if it exists
            for name = options.Protocols
                protocol = protocols(strcmp({protocols.name}, name{1}));
                outFile  = er1.data.output_file(config, subject{1}, protocol, 'ATR1DEta');
                if isfile(outFile) && ~options.Overwrite
                    continue
                end
                % complex ATR of this protocol
                started        = tic;
                [recon, side]  = er1.data.recon_files(config, subject{1}, protocol);
                [I1, I2, info] = er1.data.read_complex(recon);
                [~, ~, ATR]    = atr.model.contrasts(I1, I2);
                clear I1 I2
                % eta per voxel: tissue eta weighted by the tissue probabilities (config eta outside the brain)
                tissueProbability = arrayfun(@(n) double(er1.data.read(er1.data.tissue_file(config, subject{1}, ...
                    protocol, n))), 1:3, 'UniformOutput', false);
                total             = tissueProbability{1} + tissueProbability{2} + tissueProbability{3};
                eta               = (tissueProbability{3} * etaTissue(1) + tissueProbability{1} * etaTissue(2) ...
                    + tissueProbability{2} * etaTissue(3)) ./ max(total, eps);
                eta(total < 0.05) = parameters.eta;
                % R1 in the head, bilinear in B1+ and eta between look-ups (B1+ = 1 where not valid)
                head     = er1.data.read_mask(er1.data.derivative(config, subject{1}, protocol, 'head', ...
                    'Suffix', 'mask'));
                index    = find(head);
                B1       = double(er1.data.read(er1.data.derivative(config, subject{1}, protocol, ...
                    'B1inMP2RAGE', 'Suffix', 'B1map')));
                B1Voxels = B1(index);
                B1Voxels(B1Voxels <= 0) = 1;
                R1       = bilinear(ATR(index), B1Voxels, eta(index), side, grids);
                % write as single, no scaling
                output                       = info;
                output.Datatype              = 'single';
                output.BitsPerPixel          = 32;
                output.MultiplicativeScaling = 1;
                output.AdditiveOffset        = 0;
                R1Image        = zeros(size(ATR));
                R1Image(index) = R1;
                niftiwrite(single(R1Image), outFile, output);
                fprintf('%s %s: eta CSF/GM/WM %s, %.0f s\n', subject{1}, name{1}, mat2str(etaTissue, 4), toc(started));
            end
        end
        end

    end
end

% --- local functions ---

function textLines = scan_text(scan)
% Text summary of the scan: per subject and tissue the best (k, eta), the best eta at k = 1 and the SD at k = 1,
% eta 0.96; per subject the joint GM + WM optimum.
atK1      = abs(scan.K - 1) < 1e-9;
atEta096  = abs(scan.E - 0.96) < 1e-9;
textLines = sprintf("Cross-protocol SD of tissue medians [s^-1] (%s, protocols %s), B1+ scale k x eta", ...
    scan.session, strjoin(scan.protocols, ' '));
for iSubject = 1:numel(scan.subjects)
    for iTissue = 1:numel(scan.tissues)
        % sdGrid(k, eta) of this subject and tissue; the overall minimum and the minimum over eta at k = 1
        sdGrid             = reshape(scan.sd(iSubject, iTissue, :, :), numel(scan.K), numel(scan.E));
        [sdMin, i]         = min(sdGrid(:));
        [iK, iEta]         = ind2sub(size(sdGrid), i);
        [sdAtK1, iEtaAtK1] = min(sdGrid(atK1, :));
        textLines(end + 1) = sprintf(['%s %-3s best k %.3f eta %.3f (SD %.4f) | at k = 1: best eta %.3f (SD %.4f) ' ...
            '| k = 1, eta 0.96: SD %.4f'], ...
            scan.subjects{iSubject}, scan.tissues{iTissue}, scan.K(iK), scan.E(iEta), sdMin, ...
            scan.E(iEtaAtK1), sdAtK1, sdGrid(atK1, atEta096)); %#ok<AGROW>
        textLines(end + 1) = "      medians at best: " + ...
            sprintf('%.3f ', squeeze(scan.med(iSubject, :, iTissue, iK, iEta))); %#ok<AGROW>
    end
end
% joint GM + WM optimum per subject: the k with the smallest summed minimal SDs (tissues 2 = GM, 3 = WM)
for iSubject = 1:numel(scan.subjects)
    sdGm            = reshape(scan.sd(iSubject, 2, :, :), numel(scan.K), numel(scan.E));
    sdWm            = reshape(scan.sd(iSubject, 3, :, :), numel(scan.K), numel(scan.E));
    [minGm, iEtaGm] = min(sdGm, [], 2);
    [minWm, iEtaWm] = min(sdWm, [], 2);
    [~, iK]         = min(minGm + minWm);
    textLines(end + 1) = sprintf('%s joint GM+WM: k %.3f, eta GM %.3f, eta WM %.3f (SD GM %.4f, WM %.4f)', ...
        scan.subjects{iSubject}, scan.K(iK), scan.E(iEtaGm(iK)), scan.E(iEtaWm(iK)), ...
        minGm(iK), minWm(iK)); %#ok<AGROW>
end
end

function anchors(config, scan)
% eta(R1) anchors per subject and tissue at k = 1: results/eta_anchors_<ses>.{csv,txt}.
iK         = find(abs(scan.K - 1) < 1e-9);
nSubjects  = numel(scan.subjects);
nProtocols = numel(scan.protocols);
nTissue    = numel(scan.tissues);
% tissue medians at k = 1, interpolated on a fine eta grid
etaFine    = (min(scan.E):0.001:max(scan.E))';
medianFine = zeros(nSubjects, nProtocols, nTissue, numel(etaFine));
for iSubject = 1:nSubjects
    for iProtocol = 1:nProtocols
        for iTissue = 1:nTissue
            medianFine(iSubject, iProtocol, iTissue, :) = interp1(scan.E(:), ...
                squeeze(scan.med(iSubject, iProtocol, iTissue, iK, :)), etaFine, 'linear');
        end
    end
end
% anchor (eta, R1) of each subject and tissue, and its range over the leave-one-protocol-out folds
[etaAnchor, R1Anchor, etaLow, etaHigh, R1Low, R1High] = deal(zeros(nSubjects, nTissue));
for iSubject = 1:nSubjects
    for iTissue = 1:nTissue
        [etaAnchor(iSubject, iTissue), R1Anchor(iSubject, iTissue)] = anchor(medianFine(iSubject, :, iTissue, :), ...
            etaFine);
        % the anchor again with each protocol left out
        [etaLeaveOneOut, R1LeaveOneOut] = deal(zeros(nProtocols, 1));
        for leftOut = 1:nProtocols
            keptProtocols = setdiff(1:nProtocols, leftOut);
            [etaLeaveOneOut(leftOut), R1LeaveOneOut(leftOut)] = anchor(medianFine(iSubject, keptProtocols, iTissue, ...
                :), etaFine);
        end
        etaLow(iSubject, iTissue)  = min(etaLeaveOneOut);
        etaHigh(iSubject, iTissue) = max(etaLeaveOneOut);
        R1Low(iSubject, iTissue)   = min(R1LeaveOneOut);
        R1High(iSubject, iTissue)  = max(R1LeaveOneOut);
    end
end
% table of the anchors (read by eta_line, eta_tissue, slab_profile and the figures)
[subjectGrid, tissueGrid] = ndgrid(scan.subjects, scan.tissues);
anchorTable = table(string(subjectGrid(:)), string(tissueGrid(:)), R1Anchor(:), etaAnchor(:), ...
    R1Low(:), R1High(:), etaLow(:), etaHigh(:), ...
    'VariableNames', {'subject', 'tissue', 'R1', 'eta', 'R1_lo', 'R1_hi', 'eta_lo', 'eta_hi'});
anchorTable = sortrows(anchorTable, 'subject', 'ascend');                     % subject-major, tissues in scan order
writetable(anchorTable, fullfile(config.work, 'results', sprintf('eta_anchors_%s.csv', scan.session)));
% text summary: anchors, linear fits and the cross-subject test
textLines = sprintf("eta(R1) anchors per subject, all protocols (%s), k = 1; " + ...
    "[min max] over leave-one-protocol-out folds", strjoin(scan.protocols, ' '));
for iSubject = 1:nSubjects
    subjectLabel = string(scan.subjects{iSubject});
    for iTissue = 1:nTissue
        subjectLabel = subjectLabel + sprintf(' | %s R1 %.3f eta %.3f [%.3f %.3f]', scan.tissues{iTissue}, ...
            R1Anchor(iSubject, iTissue), etaAnchor(iSubject, iTissue), ...
            etaLow(iSubject, iTissue), etaHigh(iSubject, iTissue));
    end
    textLines(end + 1) = subjectLabel; %#ok<AGROW>
end
% the pooled line and the line through each subject's own three anchors
lineCoefficients   = polyfit(R1Anchor(:), etaAnchor(:), 1);
textLines(end + 1) = sprintf('pooled linear fit over all anchors: eta = %.3f %+.3f * R1  (residual RMS %.4f)', ...
    lineCoefficients(2), lineCoefficients(1), ...
    sqrt(mean((etaAnchor(:) - polyval(lineCoefficients, R1Anchor(:))) .^ 2)));
% cross-subject test: SD with the subject's own eta against the mean eta of the other two
for iSubject = 1:nSubjects
    subjectLine = polyfit(R1Anchor(iSubject, :), etaAnchor(iSubject, :), 1);
    textLines(end + 1) = sprintf('  %s linear through its 3 anchors: eta = %.3f %+.3f * R1', ...
        scan.subjects{iSubject}, subjectLine(2), subjectLine(1)); %#ok<AGROW>
end
textLines(end + 1) = "Cross-subject: cross-protocol SD of tissue medians [s^-1] with own eta vs eta from the " + ...
    "other two subjects (mean)";
for iSubject = 1:nSubjects
    subjectLabel = string(scan.subjects{iSubject});
    others       = setdiff(1:nSubjects, iSubject);
    for iTissue = 1:nTissue
        % the fine-grid eta closest to the own anchor and to the mean anchor of the others
        [~, jOwn]    = min(abs(etaFine - etaAnchor(iSubject, iTissue)));
        [~, jOthers] = min(abs(etaFine - mean(etaAnchor(others, iTissue))));
        subjectLabel = subjectLabel + sprintf(' | %s own %.4f others %.4f (eta %.3f)', scan.tissues{iTissue}, ...
            std(medianFine(iSubject, :, iTissue, jOwn)), std(medianFine(iSubject, :, iTissue, jOthers)), ...
            mean(etaAnchor(others, iTissue)));
    end
    textLines(end + 1) = subjectLabel; %#ok<AGROW>
end
writelines(textLines, fullfile(config.work, 'results', sprintf('eta_anchors_%s.txt', scan.session)));
fprintf('%s\n', textLines);
end

function [etaMin, R1Mean] = anchor(medianFine, etaFine)
% eta of minimal cross-protocol variance and the mean R1 there (medianFine: 1 x protocols x 1 x eta).
variances     = squeeze(var(medianFine, 0, 2));
[~, iMinimum] = min(variances);
etaMin        = etaFine(iMinimum);
R1Mean        = mean(medianFine(1, :, 1, iMinimum));
end

function etaLine = line_struct(coefficients, anchorR1)
% Line of polyfit coefficients [slope intercept] as a struct, with its eta at the anchor R1 values.
etaLine = struct('intercept', coefficients(2), 'slope', coefficients(1), ...
    'anchorEta', polyval(coefficients, anchorR1));
end

function R1 = bilinear(atrValue, B1, eta, side, grids)
% Look-up bilinear in (B1+, eta) on grids (.B1, .eta, .R1), building only the tables that are used.
B1Grid  = grids.B1;
etaGrid = grids.eta;
R1Grid  = grids.R1;
% sequence parameters of this protocol
sequence = er1.model.sequence(side);
% grid cell and weights of every voxel in (B1+, eta): bin index of the lower corner, and the weight of the upper
% corner (0 at the lower, 1 at the upper grid point)
B1        = min(max(B1, B1Grid(1)), B1Grid(end));
eta       = min(max(eta, etaGrid(1)), etaGrid(end));
stepB1    = B1Grid(2) - B1Grid(1);
stepEta   = etaGrid(2) - etaGrid(1);
binB1     = min(floor((B1 - B1Grid(1)) / stepB1) + 1, numel(B1Grid) - 1);
binEta    = min(floor((eta - etaGrid(1)) / stepEta) + 1, numel(etaGrid) - 1);
weightB1  = (B1 - B1Grid(binB1)') / stepB1;
weightEta = (eta - etaGrid(binEta)') / stepEta;
R1        = zeros(numel(atrValue), 1);
% sum over the four corners of the cell; one look-up table per corner in use
for dB1 = 0:1
    for dEta = 0:1
        % weight of this corner: w for the upper grid point, 1 - w for the lower, in each direction
        weight    = (dB1 * weightB1 + (1 - dB1) * (1 - weightB1)) ...
            .* (dEta * weightEta + (1 - dEta) * (1 - weightEta));
        cornerB1  = binB1 + dB1;
        cornerEta = binEta + dEta;
        for jB1 = unique(cornerB1)'
            for jEta = unique(cornerEta(cornerB1 == jB1))'
                % the voxels at this corner: R1 from the table of (B1Grid(jB1), etaGrid(jEta)), weighted
                selected     = find(cornerB1 == jB1 & cornerEta == jEta);
                S            = atr.model.signal(sequence, R1Grid, 'B1', B1Grid(jB1), 'Eta', etaGrid(jEta));
                lookupTable  = atr.model.lookup_table(S, R1Grid);
                R1(selected) = R1(selected) + weight(selected) .* atr.model.apply_atr(atrValue(selected), ...
                    lookupTable);
            end
        end
    end
end
end
