% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389
function S = log_timing_mode_from_logs_TVD(pattern, decimals, doPrintLatex)
% log_timing_mode_from_logs_TVD
% Parse TVD log files and compute timing statistics per scheme:
%   nRuns, binned mode (rounded), median, mean, std, min, max.
%
% Expected line format includes:
%   <SchemeName> ... time=0.001234s
% Example:
%   Upwind ... time=0.000022662000s
%
% Usage:
%   S = log_timing_mode_from_logs_TVD("log_e-8_run_*", 7, false);
%   S = log_timing_mode_from_logs_TVD("log_e-8_run_*", 7, true);  % prints LaTeX rows (Scheme & median)

    if nargin < 1 || strlength(pattern) == 0
        pattern = "log_e-8_run_*";
    end
    if nargin < 2 || isempty(decimals)
        decimals = 7; % rounding digits for binned mode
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

    % time=...s  (supports e/E scientific notation, optional trailing 's')
    re_time = 'time\s*=\s*([0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?)\s*s?';

    % Store times per scheme in a map
    times = containers.Map('KeyType','char','ValueType','any');

    for i = 1:numel(files)
        txt = fileread(files(i).name);
        lines = regexp(txt, '\r\n|\n|\r', 'split');

        for k = 1:numel(lines)
            L = strtrim(lines{k});
            if isempty(L)
                continue;
            end
            % Skip known non-scheme lines (adjust if needed)
            if startsWith(L, "area_", "IgnoreCase", true)
                continue;
            end

            % Must contain time=
            if ~contains(L, "time=", "IgnoreCase", true)
                continue;
            end

            % Scheme name = first token
            tokScheme = regexp(L, '^\s*(\S+)', 'tokens', 'once');
            if isempty(tokScheme)
                continue;
            end
            scheme = tokScheme{1};

            % Heuristic: schemes start with a letter (avoid catching random numeric lines)
            if isempty(regexp(scheme, '^[A-Za-z]', 'once'))
                continue;
            end

            tokTime = regexp(L, re_time, 'tokens', 'once');
            if isempty(tokTime)
                continue;
            end
            t = str2double(tokTime{1});
            if ~isfinite(t)
                continue;
            end

            if isKey(times, scheme)
                times(scheme) = [times(scheme), t];
            else
                times(scheme) = t;
            end
        end
    end

    schemes = keys(times);
    if isempty(schemes)
        error("No (scheme,time) pairs were found in the matched files.");
    end
    schemes = sort(string(schemes));

    % Build output table
    n = numel(schemes);
    Scheme      = strings(n,1);
    nRuns       = zeros(n,1);
    mode_time_s = zeros(n,1);
    mode_count  = zeros(n,1);
    median_s    = zeros(n,1);
    mean_s      = zeros(n,1);
    std_s       = zeros(n,1);
    min_s       = zeros(n,1);
    max_s       = zeros(n,1);

    for i = 1:n
        sc = char(schemes(i));
        t = times(sc);
        t = t(:);

        Scheme(i)   = string(sc);
        nRuns(i)    = numel(t);
        median_s(i) = median(t);
        mean_s(i)   = mean(t);
        std_s(i)    = std(t);     % MATLAB default = sample std (N-1)
        min_s(i)    = min(t);
        max_s(i)    = max(t);

        % Binned/rounded mode (continuous data => approximate mode)
        tr = round(t, decimals);
        [u, ~, ic] = unique(tr);          % u sorted ascending
        counts = accumarray(ic, 1);
        [mode_count(i), imax] = max(counts); % first max => smallest u among ties
        mode_time_s(i) = u(imax);
    end

    S = table(Scheme, nRuns, mode_time_s, mode_count, median_s, mean_s, std_s, min_s, max_s);

    disp(S);

    if doPrintLatex
        fprintf('\nLaTeX rows (Scheme & median, 3 sig. digits):\n');
        for i = 1:height(S)
            fprintf('%s & %.3g \\\\\n', S.Scheme(i), S.median_s(i));
        end
    end
end
