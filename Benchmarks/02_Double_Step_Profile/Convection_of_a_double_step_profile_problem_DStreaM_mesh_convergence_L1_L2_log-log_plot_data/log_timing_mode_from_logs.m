% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389
function S = log_timing_mode_from_logs(pattern, decimals)
% log_timing_mode_from_logs  Compute binned/rounded mode of solver times from log files.
%
% Usage:
%   S = log_timing_mode_from_logs("log_UI_Common_1e-8_run_*", 7);
%
% Notes:
%   - For continuous timings, exact mode is typically meaningless.
%   - We compute a "rounded mode" after rounding to 'decimals' digits.
%
% Output:
%   S: table with columns:
%      R, nRuns, mode_time_s, mode_count, median_s, mean_s, std_s, min_s, max_s

    if nargin < 1 || strlength(pattern) == 0
        pattern = "log_UI_Common_1e-8_run_*";
    end
    if nargin < 2
        decimals = 4; % 1e-4 s bins by default
    end

    files = dir(pattern);
    if isempty(files)
        error("No files found for pattern: %s", pattern);
    end

    % Sort files by name to keep deterministic run order
    [~, idxSort] = sort({files.name});
    files = files(idxSort);

    % Parse: each match has 'range=...' and 'time=...'
    expr = 'range\s*=\s*(\d+)[^\n]*?time\s*=\s*([0-9.eE+\-]+)';

    runIdx = [];
    R = [];
    t = [];

    for i = 1:numel(files)
        txt = fileread(files(i).name);
        tok = regexp(txt, expr, 'tokens');

        for k = 1:numel(tok)
            runIdx(end+1,1) = i; %#ok<AGROW>
            R(end+1,1)      = str2double(tok{k}{1}); %#ok<AGROW>
            t(end+1,1)      = str2double(tok{k}{2}); %#ok<AGROW>
        end
    end

    T = table(runIdx, R, t, 'VariableNames', {'runIdx','R','time_s'});

    Rs = unique(T.R);
    rows = zeros(numel(Rs), 9);

    for i = 1:numel(Rs)
        rr = Rs(i);
        tr = T.time_s(T.R == rr);

        % Rounded/binned mode
        trr = round(tr, decimals);
        [u, ~, ic] = unique(trr);
        counts = accumarray(ic, 1);
        [mode_count, imax] = max(counts);
        mode_time = u(imax);

        rows(i,:) = [rr, numel(tr), mode_time, mode_count, ...
                     median(tr), mean(tr), std(tr), min(tr), max(tr)];
    end

    S = array2table(rows, 'VariableNames', ...
        {'R','nRuns','mode_time_s','mode_count','median_s','mean_s','std_s','min_s','max_s'});

    % Nice formatting in Command Window
    disp(S);

    % If you want to export:
    % writetable(S, "timing_mode_summary.csv");
end
 
