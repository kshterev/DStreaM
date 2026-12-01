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
%
% Convergence rate p is fitted from:  E(h) ~ C h^p  (least-squares in log-log space)


%% Get data for DStreaM unstructured
stencil_radius = [1 2 3 4 5];
files_mesh = {
  '.Nx_21.Ny_11.txt'  
  '.Nx_41.Ny_21.txt'  
  '.Nx_81.Ny_41.txt'  
  '.Nx_161.Ny_81.txt'  
  '.Nx_321.Ny_161.txt'  
};

clear m_DStreaMU
for i_r = 1:length(stencil_radius)
    clear data_tmp;
    for i_mesh = 1:length(files_mesh)
        filename = strcat('fi.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});

        data_tmp(i_mesh) = Read_Data_Smith_Hutton_conservation_unstructured_function(filename);       
    end
    
    m_DStreaMU{i_r} = data_tmp;
    clear data_tmp;
end

%% Get data for DStreaM
path = '../Smith_Hutton_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data/';
% path = '../Smith_Hutton_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data_old/';
stencil_radius = [1 2 3 4];
files_mesh = {
  '.Nx_21.Ny_11.txt'  
  '.Nx_41.Ny_21.txt'  
  '.Nx_81.Ny_41.txt'  
  '.Nx_161.Ny_81.txt'  
  '.Nx_321.Ny_161.txt'  
};

clear m_DStreaM
for i_r = 1:length(stencil_radius)
    clear data_tmp;
    for i_mesh = 1:length(files_mesh)
        fi_fname = strcat(path,'fi.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});
        u_fname = strcat(path,'u.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});
        v_fname = strcat(path,'v.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});
        x_fname = strcat(path,'x.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});
        y_fname = strcat(path,'y.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});

        data_tmp(i_mesh) = Read_Data_Smith_Hutton_conservation_function(fi_fname,u_fname,v_fname,x_fname,y_fname);
    end
    
    m_DStreaM{i_r} = data_tmp;
    clear data_tmp;
end

%% Get data for TVD
path = '../Smith_Hutton_profile_problem_TVD_mesh_convergence_L1_L2_log-log_plot_data/';
stencil_radius = [1 2 3];
files_mesh = {
  '.Nx_21.Ny_11.txt'  
  '.Nx_41.Ny_21.txt'  
  '.Nx_81.Ny_41.txt'  
  '.Nx_161.Ny_81.txt'  
  '.Nx_321.Ny_161.txt'  
};

clear m_TVD h_TVD
for i_r = 1:length(stencil_radius)
    clear data_tmp h_tmp;
    for i_mesh = 1:length(files_mesh)
        fi_fname = strcat(path,'fi.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});
        u_fname = strcat(path,'u.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});
        v_fname = strcat(path,'v.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});
        x_fname = strcat(path,'x.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});
        y_fname = strcat(path,'y.rC_',num2str(stencil_radius(i_r)),files_mesh{i_mesh});

        [data_tmp(i_mesh) h_tmp(i_mesh)] = Read_Data_Smith_Hutton_conservation_function(fi_fname,u_fname,v_fname,x_fname,y_fname);
    end
    
    m_TVD{i_r} = data_tmp;
    h_TVD{i_r} = h_tmp;
    clear data_tmp h_tmp;
end

%%
legend_cases = {
    'Upwind'
    'DStreaM R1'
    'DStreaM R2'
    'DStreaM R3'
    'DStreaM R4'
    'DStreaM R1 (U)'
    'DStreaM R2 (U)'
    'DStreaM R3 (U)'
    'DStreaM R4 (U)'
    'DStreaM R5 (U)'
    'Minmod'
    'QUICK'
    };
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

LineWidth_variable = 2 * ones(size(legend_cases,1), 1);
MarkerSize_value   = 12;


%% ---------------- PLOT ----------------
plot_name = 'Smith_Hutton_profile_conservation'

% Visual style
dark_green = [0, 0.25, 0];

fig = figure('visible','on', 'Position', [50 50 1280 720], 'Name', 'Conservation');
hold on; grid on;

i=1;   plot(h_TVD{1}, m_TVD{1},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i}); % Upwind
i=i+1; plot(h_TVD{1}, m_DStreaM{1},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i}); % DStreaM R1
i=i+1; plot(h_TVD{1}, m_DStreaM{2},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i}); % DStreaM R2
i=i+1; plot(h_TVD{1}, m_DStreaM{3},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i}); % DStreaM R3
i=i+1; plot(h_TVD{1}, m_DStreaM{4},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i}); % DStreaM R4
i=i+1; plot(h_TVD{1}, m_DStreaMU{1},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i},'Color', dark_green); % DStreaM R1 (U)
i=i+1; plot(h_TVD{1}, m_DStreaMU{2},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i},'Color', dark_green); % DStreaM R2 (U)
i=i+1; plot(h_TVD{1}, m_DStreaMU{3},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i},'Color', dark_green); % DStreaM R3 (U)
i=i+1; plot(h_TVD{1}, m_DStreaMU{4},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i},'Color', dark_green); % DStreaM R4 (U)
i=i+1; plot(h_TVD{1}, m_DStreaMU{5},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i},'Color', dark_green); % DStreaM R5 (U)
i=i+1; plot(h_TVD{2}, m_TVD{2},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i}); % Minomd
i=i+1; plot(h_TVD{3}, m_TVD{3},line_spec{i},'LineWidth', LineWidth_variable(i), 'MarkerSize', MarkerSize_value, 'MarkerFaceColor', marker_face{i}); % QUICK

% Axes settings (log-log)
set(gca,'XDir','reverse');
set(gca,'XScale','log');
set(gca,'YScale','log');

xlabel('Mesh size h');
ylabel('Global conservation error, E_{cons}');

set(gca,'FontSize', Figure_FontSize);

% Legend: usually show it only on compute-time plot to keep paper compact
%     if colY == col_time
legend(legend_cases, 'Location', 'eastoutside');
%     end

% Save
print(dpi_for_print, picture_file_format, plot_name);
saveas(fig, plot_name, 'fig');
