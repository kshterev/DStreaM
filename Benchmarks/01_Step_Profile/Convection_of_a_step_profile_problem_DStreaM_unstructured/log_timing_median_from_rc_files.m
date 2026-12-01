% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389
function S = log_timing_median_from_rc_files(pattern, sigdigits, doPrintLatex)
% log_timing_median_from_rc_files  Median timing per rC file (R from filename).
%
% Expected filenames like:
%   log_UI_Common_1e-8_rC_1, ..., log_UI_Common_1e-8_rC_5
%
% Expected line fragments like:
%   ... time=0.002933315000s
%
% Usage:
%   S = log_timing_median_from_rc_files("log_UI_Common_1e-8_rC_*", 3, true);

    if nargin < 1 || strlength(pattern) == 0
        pattern = "log_UI_Common_1e-8_rC_*";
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

    % Extract R from filename: ... rC_5 ...
    re_R_from_name = 'rC[_\-]?(\d+)';
    % Extract time from text: time=0.0123s or time=1.2e-3s
    re_time = 'time\s*=\s*([0-9]*\.?[0-9]+(?:[eE][+\-]?\d+)?)\s*s?';

    R_list = [];
    nRuns  = [];
    med_s  = [];

    for i = 1:numel(files)
        fname = files(i).name;

        tokR = regexp(fname, re_R_from_name, 'tokens', 'once');
        if isempty(tokR)
            warning("Skipping file (cannot parse R): %s", fname);
            continue;
        end
        R = str2double(tokR{1});

        txt = fileread(fname);
        tokT = regexp(txt, re_time, 'tokens');
        if isempty(tokT)
            warning("No times found in file: %s", fname);
            continue;
        end

        t = cellfun(@(c) str2double(c{1}), tokT);

        R_list(end+1,1) = R; %#ok<AGROW>
        nRuns(end+1,1)  = numel(t); %#ok<AGROW>
        med_s(end+1,1)  = median(t); %#ok<AGROW>
    end

    if isempty(R_list)
        error("No valid (R,time) data found in matched files.");
    end

    % Sort by R
    [R_list, ord] = sort(R_list);
    nRuns = nRuns(ord);
    med_s = med_s(ord);

    fmt = sprintf('%%.%dg', sigdigits);
    med_str = strings(numel(R_list),1);
    for i = 1:numel(R_list)
        med_str(i) = string(sprintf(fmt, med_s(i)));
    end

    S = table(R_list, nRuns, med_s, med_str, ...
              'VariableNames', {'R','nRuns','median_s','median_str'});

    disp(S);

    if doPrintLatex
        fprintf('\nLaTeX rows (R & median_time):\n');
        for i = 1:height(S)
            fprintf('%d & %s \\\\\n', S.R(i), S.median_str(i));
        end
    end
end
 
