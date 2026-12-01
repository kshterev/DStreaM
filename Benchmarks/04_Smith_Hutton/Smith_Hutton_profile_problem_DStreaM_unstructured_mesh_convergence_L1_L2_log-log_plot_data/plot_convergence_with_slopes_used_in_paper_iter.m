% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389
clear;
% close all;
% clc;

%% Plot mesh-convergence curves (L1/L2) and compute measured slopes
% This script expects each log file to be a whitespace-separated numeric table.
% Column convention used here (edit if your logs differ):
%   col 1: L1 error
%   col 2: L2 error
%   col 3: (optional) Linf error
%   col 4: compute time [s]
%   col 5: mesh size h
%   col 6 (or last): number of iterations Iter
%
% Convergence rate p is fitted from:  E(h) ~ C h^p  (least-squares in log-log space)

%% ---------------- USER SETTINGS ----------------
% Main folders (edit these two paths to point to your logs)
base_dir_structured   = '../Smith_Hutton_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data';
% base_dir_structured   = '../Smith_Hutton_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data_Va_eq_V0';
base_dir_unstructured = './';
base_dir_tvd          = '../Smith_Hutton_profile_problem_TVD_mesh_convergence_L1_L2_log-log_plot_data';
base_dir_tvd_e_10          = '../Smith_Hutton_profile_problem_TVD_mesh_convergence_L1_L2_log-log_plot_data_Max_change_1e-10';

% Filenames (without extension) inside the folders above
% (Edit ONLY the right-hand side if your filenames differ)
files = { ...
    'Upwind',          fullfile(base_dir_tvd,          'log_e-8_no_area_Upwind'); ...
    'DStreaM R1',      fullfile(base_dir_structured,   'log_UT_Common_1e-8_R1'); ...
    'DStreaM R2',      fullfile(base_dir_structured,   'log_UT_Common_1e-8_R2'); ...
    'DStreaM R3',      fullfile(base_dir_structured,   'log_UT_Common_1e-8_R3'); ...
    'DStreaM R4',      fullfile(base_dir_structured,   'log_UT_Common_1e-8_R4'); ...
    'DStreaM R1 (U)',  fullfile(base_dir_unstructured, 'log_UT_Common_1e-8_no_area_R1'); ...
    'DStreaM R2 (U)',  fullfile(base_dir_unstructured, 'log_UT_Common_1e-8_no_area_R2'); ...
    'DStreaM R3 (U)',  fullfile(base_dir_unstructured, 'log_UT_Common_1e-8_no_area_R3'); ...
    'DStreaM R4 (U)',  fullfile(base_dir_unstructured, 'log_UT_Common_1e-8_no_area_R4'); ...
    'DStreaM R5 (U)',  fullfile(base_dir_unstructured, 'log_UT_Common_1e-8_no_area_R5'); ...
    'Minmod',          fullfile(base_dir_tvd,          'log_e-8_no_area_Minmod'); ...
    'QUICK',           fullfile(base_dir_tvd,          'log_e-8_no_area_QUICK'); ...
%     'Minmod e-10',     fullfile(base_dir_tvd_e_10,     'log_e-10_no_area_Minmod'); ...
%     'QUICK e-10',      fullfile(base_dir_tvd_e_10,     'log_e-10_no_area_QUICK'); ...
%     'SUPERBEE',        fullfile(base_dir_tvd,          'log_e-8_no_area_SUPERBEE') ...
    };

% Which columns to plot:
col_L1   = 1;
col_L2   = 2;
col_time = 4;
col_h    = 5;

col_iter = 0;  % 0 = use last column in each file (Iter)
% Fit settings for measured slopes
N_fit_finest = 4;   % fit on N_fit_finest smallest-h points (typical: 3 or 4)

% Figure/export settings
Figure_FontSize     = 24;
dpi_for_print       = '-r300';
picture_file_format = '-djpeg';
picture_file_ext    = 'jpg';

% Visual style
dark_green = [0, 0.25, 0];

line_spec = { ...
    'k>-',  ... % Upwind
    'ks-', 'k^-', 'kd-', 'kv-', ... % DStreaM R1..R4
    's--', '^--', 'd--', 'v--', '<--', ... % DStreaM (U) markers; color set explicitly
    'ks--', 'k^--', 'kd--' ... % Minmod, QUICK, SUPERBEE
    };

marker_face = { ...
    [0.2 0.2 0.2], ... % Upwind
    [0.2 0.2 0.2], [0.2 0.2 0.2], [0.2 0.2 0.2], [0.2 0.2 0.2], ... % DStreaM R1..R4
    dark_green, dark_green, dark_green, dark_green, dark_green, ... % DStreaM (U)
    [1 1 1], [1 1 1], [1 1 1] ... % TVD
    };

LineWidth_variable = 2 * ones(size(files,1), 1);
MarkerSize_value   = 12;

%% ---------------- LOAD DATA ----------------
legend_cases = files(:,1);
case_paths   = files(:,2);
N_cases      = numel(legend_cases);

cases_data = cell(N_cases,1);
for i = 1:N_cases
    cases_data{i} = load_numeric_matrix(case_paths{i});
end

% Mesh size vector h (assumed common across cases)
h = cases_data{2}(:, col_h);

% Basic consistency check
for i = 2:N_cases
    if size(cases_data{i},1) ~= numel(h)
        warning('Case "%s" has %d rows, but h has %d rows. Check the log files.', ...
            legend_cases{i}, size(cases_data{i},1), numel(h));
    end
end

%% ---------------- COMPUTE SLOPES ----------------
pL1 = nan(N_cases,1);
pL2 = nan(N_cases,1);

for i = 1:N_cases
    pL1(i) = fit_slope_loglog(h, cases_data{i}(:, col_L1), N_fit_finest);
    pL2(i) = fit_slope_loglog(h, cases_data{i}(:, col_L2), N_fit_finest);
end

% Print slopes to console
fprintf('\nMeasured convergence rates (fit on %d finest meshes):\n', N_fit_finest);
fprintf('%-18s   p(L1)    p(L2)\n', 'Case');
fprintf('%s\n', repmat('-', 1, 18+3+7+3+7));
for i = 1:N_cases
    fprintf('%-18s   %6.3f   %6.3f\n', legend_cases{i}, pL1(i), pL2(i));
end

% Also save slopes to a text file (optional)
slopes_filename = 'Smith_Hutton_profile_measured_slopes.txt';
fid = fopen(slopes_filename,'w');
fprintf(fid, 'Measured convergence rates (fit on %d finest meshes)\n', N_fit_finest);
fprintf(fid, '%-18s   p(L1)    p(L2)\n', 'Case');
fprintf(fid, '%s\n', repmat('-', 1, 18+3+7+3+7));
for i = 1:N_cases
    fprintf(fid, '%-18s   %6.3f   %6.3f\n', legend_cases{i}, pL1(i), pL2(i));
end
fclose(fid);

%% ---------------- PLOT ----------------
plots = { ...
    col_L1,   'L^1 error',        'Smith_Hutton_profile_L1_error'; ...
    col_L2,   'L^2 error',        'Smith_Hutton_profile_L2_error'; ...
    col_time, 'Compute time, [s]','Smith_Hutton_profile_compute_time'; ...
    col_iter, 'Number of iterations','Smith_Hutton_profile_iterations' ...
    };

for k = 1:size(plots,1)
    colY     = plots{k,1};
    y_label  = plots{k,2};
    out_name = plots{k,3};

    fig = figure('visible','on', 'Position', [50 50 1280 720], 'Name', y_label);
    hold on; grid on;

    isIterPlot = (colY == col_iter);

    hPlot = gobjects(N_cases,1);
    if isIterPlot
        hPlot_used = gobjects(0);
        legend_used = {};
    end
    for i = 1:N_cases
        if colY == col_iter

            % Iter is stored as the last column in each file

            y = cases_data{i}(:, end);

            % Basic sanity check: Iter should be positive and (nearly) integer

            if any(~isfinite(y)) || any(y <= 0) || (max(abs(y - round(y))) > 1e-6)

                % If this case has no Iter column (older logs), skip it in this plot

                continue;

            end

            y = round(y);

        else

            y = cases_data{i}(:, colY);

        end
        % Default line spec
        spec = line_spec{i};

        % For unstructured DStreaM (cases 6..10): set explicit dark green color
        if i >= 6 && i <= 10
            hPlot(i) = plot(h, y, spec, ...
                'LineWidth', LineWidth_variable(i), ...
                'MarkerSize', MarkerSize_value, ...
                'MarkerFaceColor', marker_face{i}, ...
                'MarkerEdgeColor', marker_face{i}, ...
                'Color', dark_green);
        else
            hPlot(i) = plot(h, y, spec, ...
                'LineWidth', LineWidth_variable(i), ...
                'MarkerSize', MarkerSize_value, ...
                'MarkerFaceColor', marker_face{i});
        end
    if isIterPlot
        hPlot_used(end+1,1) = hPlot(i);
        legend_used{end+1,1} = legend_cases{i};
    end
end

    % Axes settings (log-log)
    set(gca,'XDir','reverse');
    set(gca,'XScale','log');
    if isIterPlot
        set(gca,'YScale','linear');
    else
        set(gca,'YScale','log');
    end
    xlabel('Mesh size h');
    ylabel(y_label);

    set(gca,'FontSize', Figure_FontSize);

    % Legend: usually show it only on compute-time plot to keep paper compact
%     if colY == col_time
        if isIterPlot
        legend(hPlot_used, legend_used, 'Location', 'eastoutside');
    else
        legend(hPlot, legend_cases, 'Location', 'eastoutside');
    end
%     end

    % Save
    print(dpi_for_print, picture_file_format, out_name);
    saveas(fig, out_name, 'fig');
end

fprintf('\nSaved slopes table to "%s"\n', slopes_filename);

%% ---------------- LOCAL FUNCTIONS ----------------
function A = load_numeric_matrix(file_path)
    if ~exist(file_path, 'file')
        error('File not found: %s\nEdit the paths near the top of the script.', file_path);
    end
    try
        A = readmatrix(file_path);
    catch
        % Fallback for older formatting
        A = dlmread(file_path);
    end
    if isempty(A) || ~isnumeric(A)
        error('Failed to read numeric data from: %s', file_path);
    end
end

function p = fit_slope_loglog(h, E, Nfit)
    ok = isfinite(h) & isfinite(E) & (h > 0) & (E > 0);
    h = h(ok); E = E(ok);

    if numel(h) < 2
        p = NaN;
        return;
    end

    % Sort so "finest meshes" = smallest h
    [hS, idx] = sort(h, 'ascend');
    ES = E(idx);

    Nfit = min(Nfit, numel(hS));
    hF = hS(1:Nfit);
    EF = ES(1:Nfit);

    c = polyfit(log(hF), log(EF), 1);
    p = c(1);
end