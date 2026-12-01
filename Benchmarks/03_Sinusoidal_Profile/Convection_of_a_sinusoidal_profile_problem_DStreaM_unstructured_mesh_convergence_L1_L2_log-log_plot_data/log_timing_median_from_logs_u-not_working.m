% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389
function S = log_timing_median_from_logs_u(pattern, sigdigits, doPrintLatex)
% log_timing_median_from_logs_u  Parse timing logs and report median time per radius R.
%
% Supports lines like:
%   rC_1.Nx_31.Ny_31 ... time=0.002933315000s
% and also legacy:
%   range=1 ... time=0.00293
%
% Usage:
%   S = log_timing_median_from_logs_u("log_UI_Common_1e-8_run_*", 3, true);

    if nargin < 1 || strlength(pattern) == 0
        pattern = "log_UI_Common_1e-8_run_*";
    end
    if nargin < 2 || isempty(sigdigits)
        sigdigits = 3;
    end
    if nargin < 3
        doPrintLatex = false;
    end

    files = dir(pattern);
    if isempty(files)
        error("No files found for pattern: %s", pattern);
    end

    % deterministic order
    [~, idx] = sort({files.name});
    files = files(idx);

    R = [];
    t = [];

    % Regex 1: your current format (dot after R)
    % Example: rC_1.Nx_31... time=0.002933315000s
    re_rc = '^\s*rC[_=]?\s*(\d+)\s*\.?.*?\btime\s*=\s*([0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?)\s*s?\s*$';

    % Regex 2: legacy format
    re_range = '\brange\s*=\s*(\d+).*?\btime\s*=\s*([0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?)';

    for i = 1:numel(files)
        txt = fileread(files(i).name);

        % Split into lines robustly
        lines = regexp(txt, '\r\n|\n|\r', 'split');

        for k = 1:numel(lines)
            L = lines{k};

            tok = regexp(L, re_rc, 'tokens', 'once');
            if isempty(tok)
                tok = regexp(L, re_range, 'tokens', 'once');
            end

            if ~isempty(tok)
                R(end+1,1) = str2double(tok{1}); %#ok<AGROW>
                t(end+1,1) = str2double(tok{2}); %#ok<AGROW>
            end
        end
    end

    if isempty(R)
        % Helpful debug print
        firstFile = files(1).name;
        txt1 = fileread(firstFile);
        lines1 = regexp(txt1, '\r\n|\n|\r', 'split');
        nshow = min(5, numel(lines1));
        preview = strjoin(lines1(1:nshow), newline);
        error(['No (R,time) pairs were found in the matched files.' newline ...
               'Expected patterns like "rC_1.Nx_... time=0.00123s" or "range=1 ... time=0.00123".' newline ...
               'First lines of the first matched file (%s):' newline '%s'], firstFile, preview);
    end

    % Build summary table
    Rs = unique(R);
    n = numel(Rs);

    median_s   = zeros(n,1);
    nRuns      = zeros(n,1);
    median_str = strings(n,1);

    for i = 1:n
        rr = Rs(i);
        tr = t(R == rr);

        nRuns(i)    = numel(tr);
        median_s(i) = median(tr);

        fmt = sprintf('%%.%dg', sigdigits); % significant digits
        median_str(i) = string(sprintf(fmt, median_s(i)));
    end

    S = table(Rs, nRuns, median_s, median_str, ...
              'VariableNames', {'R','nRuns','median_s','median_str'});

    disp(S);

    if doPrintLatex
        fprintf('\nLaTeX rows (R & median_time):\n');
        for i = 1:n
            fprintf('%d & %s \\\\\n', S.R(i), S.median_str(i));
        end
    end
end
