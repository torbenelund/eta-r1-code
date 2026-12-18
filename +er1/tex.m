classdef tex
%TEX LaTeX output of the eta paper: number keys, table bodies and the collected key file.
%   er1.tex.num            a number (or vector) with a fixed number of decimals
%   er1.tex.ordinal        ordinal of a number ('10th')
%   er1.tex.write_keys     \atrset{key}{value} lines of one step
%   er1.tex.write_table    body of a LaTeX table
%   er1.tex.collect_keys   all key files into tex/atr_keys.tex, which the manuscript inputs
%   er1.tex.read_keys      the keys of a key file
%   help er1.tex.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function formatted = num(values, decimals)
        %NUM A number for the manuscript with a fixed number of decimals.
        %   formatted = er1.tex.num(values)
        %   formatted = er1.tex.num(values, decimals)
        %
        %   Rounding is half away from zero; no exponent is written.
        %
        %   Inputs
        %     values      a number, or a vector of numbers
        %     decimals    number of decimals (default 2)
        %
        %   Outputs
        %     formatted   char, e.g. '0.42' for er1.tex.num(0.4185, 2); the values of a vector joined with ', '

        arguments
            values double
            decimals (1, 1) double {mustBeInteger, mustBeNonnegative} = 2
        end
        parts     = arrayfun(@(value) sprintf('%.*f', decimals, round(value, decimals)), values, ...
            'UniformOutput', false);
        formatted = strjoin(parts, ', ');
        end

        function ordinalText = ordinal(number)
        %ORDINAL English ordinal of a number.
        %   ordinalText = er1.tex.ordinal(number)
        %
        %   Inputs
        %     number        a whole number, e.g. a percentile
        %
        %   Outputs
        %     ordinalText   char: '1st', '2nd', '3rd', '4th', '11th', '90th', ...

        arguments
            number (1, 1) {mustBeNumeric, mustBeNonnegative}
        end
        suffix = 'th';
        if mod(number, 100) < 11 || mod(number, 100) > 13
            switch mod(number, 10)
                case 1
                    suffix = 'st';
                case 2
                    suffix = 'nd';
                case 3
                    suffix = 'rd';
            end
        end
        ordinalText = sprintf('%g%s', number, suffix);
        end

        function write_keys(file, keys, source)
        %WRITE_KEYS Number keys for the manuscripts as \atrset{key}{value} lines.
        %   er1.tex.write_keys(file, keys, source)
        %
        %   The manuscript prints a value with \atr{key}, so every number in the text comes from the MATLAB output.
        %
        %   Inputs
        %     file     output .tex file; its folder is created if needed
        %     keys     N x 2 cell array {key, value}, the value already formatted as text (see er1.tex.num); keys may
        %              hold letters, digits and / . _ -
        %     source   name of the step, written in the header line
        %
        %   Example
        %     er1.tex.write_keys('keys_protocols.tex', {'folds/count', '11'}, 'protocol_table');

        arguments
            file (1, :) char
            keys (:, 2) cell
            source (1, :) char
        end
        make_folder(file);

        % --- header (source and date), then one \atrset line per key ---
        texLines    = cell(size(keys, 1) + 2, 1);
        texLines{1} = header_line(source);
        texLines{2} = '%';
        for iKey = 1:size(keys, 1)
            if ~isempty(regexp(keys{iKey, 1}, '[^A-Za-z0-9/._-]', 'once'))
                error('er1:tex', 'Invalid key "%s".', keys{iKey, 1});
            end
            texLines{iKey + 2} = sprintf('\\atrset{%s}{%s}', keys{iKey, 1}, keys{iKey, 2});
        end
        writelines(string(texLines), file);
        end

        function write_table(file, rows, source)
        %WRITE_TABLE Body of a LaTeX table (rows only; the manuscript keeps caption, header and rules).
        %   er1.tex.write_table(file, rows, source)
        %
        %   Inputs
        %     file     output .tex file, which the manuscript includes with \input; its folder is created if needed
        %     rows     cell array of table rows without the trailing \\; an entry '\midrule' is written as is
        %     source   name of the step, written in the header line

        arguments
            file (1, :) char
            rows cell
            source (1, :) char
        end
        make_folder(file);

        % --- header, then the rows; every row but \midrule ends with \\ ---
        texLines    = cell(numel(rows) + 1, 1);
        texLines{1} = header_line(source);
        for iRow = 1:numel(rows)
            if startsWith(rows{iRow}, '\midrule')
                texLines{iRow + 1} = rows{iRow};
            else
                texLines{iRow + 1} = [rows{iRow} ' \\'];
            end
        end
        writelines(string(texLines), file);
        end

        function file = collect_keys(config)
        %COLLECT_KEYS All key files of the steps into tex/atr_keys.tex, which the manuscript er1.inputs.
        %   file = er1.tex.collect_keys(config)
        %
        %   Reads <work>/tex/keys_*.tex in name order; a key defined in two files is an error. The manuscript loads
        %   the result after atr_keys_macros.tex (\atrset, \atr).
        %
        %   Inputs
        %     config   struct of paths (er1.config.setup)
        %
        %   Outputs
        %     file     name of the collected key file, <work>/tex/atr_keys.tex

        arguments
            config (1, 1) struct
        end
        texFolder = fullfile(config.work, 'tex');
        files     = dir(fullfile(texFolder, 'keys_*.tex'));
        texLines  = {sprintf('%% Generated by collect_keys on %s from %d key files. Do not edit.', ...
            char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), numel(files))};

        % --- every \atrset line of every file, with the file it came from ---
        seen = containers.Map();
        for entry = files'
            content           = readlines(fullfile(entry.folder, entry.name));
            texLines{end + 1} = sprintf('%% --- %s', entry.name); %#ok<AGROW>
            for iLine = 1:numel(content)
                key = regexp(content(iLine), '^\\atrset\{([^}]*)\}', 'tokens', 'once');
                if isempty(key)
                    continue
                end
                key = char(key{1});
                if isKey(seen, key)
                    error('er1:keys', 'Key "%s" is defined in %s and %s.', key, seen(key), entry.name);
                end
                seen(key)         = entry.name;
                texLines{end + 1} = char(content(iLine)); %#ok<AGROW>
            end
        end
        file = fullfile(texFolder, 'atr_keys.tex');
        writelines(string(texLines(:)), file);
        end

        function keySet = read_keys(file)
        %READ_KEYS The keys of a key file (\atrset{key}{value} lines).
        %   keySet = er1.tex.read_keys(file)
        %
        %   Inputs
        %     file     name of a .tex file of \atrset lines
        %
        %   Outputs
        %     keySet   struct with .keys (cell of key names, in file order) and .map (containers.Map key -> value
        %              text, as printed in the paper)

        arguments
            file {mustBeTextScalar}
        end
        fileLines   = readlines(file);
        tokens      = regexp(fileLines, '^\\atrset\{([^}]*)\}\{(.*)\}\s*$', 'tokens', 'once');
        tokens      = tokens(~cellfun(@isempty, tokens));
        keySet.keys = cellfun(@(token) char(token(1)), tokens, 'UniformOutput', false);
        keySet.map  = containers.Map(keySet.keys, cellfun(@(token) char(token(2)), tokens, 'UniformOutput', false));
        end

    end
end

% =====================================================================================================================

function make_folder(file)
% Make the folder of a file if it does not exist.
outputFolder = fileparts(file);
if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end
end

function headerLine = header_line(source)
% First line of a generated .tex file: its source and date.
headerLine = sprintf('%% Generated by %s on %s. Do not edit; rerun the function instead.', source, ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
end
