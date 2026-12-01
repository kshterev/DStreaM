% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389

clear all;
% close all;

% To plot streamlines
to_plot_streamlines=1;

% Number of stream lines in half of axes x [x y z]
N_SL=[20 0 20 ];

% DStreaM data
DStreaMR1_file = '../Convection_of_a_double_step_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data/log_UT_Common_1e-8_no_area_R1';
DStreaMR2_file = '../Convection_of_a_double_step_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data/log_UT_Common_1e-8_no_area_R2';
DStreaMR3_file = '../Convection_of_a_double_step_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data/log_UT_Common_1e-8_no_area_R3';
DStreaMR4_file = '../Convection_of_a_double_step_profile_problem_DStreaM_mesh_convergence_L1_L2_log-log_plot_data/log_UT_Common_1e-8_no_area_R4';

% DstreaM unstructured mesh data
DStreaMR1U_file = 'log_UT_Common_1e-8_no_area_R1';
DStreaMR2U_file = 'log_UT_Common_1e-8_no_area_R2';
DStreaMR3U_file = 'log_UT_Common_1e-8_no_area_R3';
DStreaMR4U_file = 'log_UT_Common_1e-8_no_area_R4';
DStreaMR5U_file = 'log_UT_Common_1e-8_no_area_R5';

% TVD data
Upwind_file = '../Convection_of_a_double_step_profile_problem_TVD_mesh_convergence_L1_L2_log-log_plot_data/log_e-8_no_area_Upwind';
Minmod_file = '../Convection_of_a_double_step_profile_problem_TVD_mesh_convergence_L1_L2_log-log_plot_data/log_e-8_no_area_Minmod';
QUICK_file = '../Convection_of_a_double_step_profile_problem_TVD_mesh_convergence_L1_L2_log-log_plot_data/log_e-8_no_area_QUICK';
SUPERBEE_file = '../Convection_of_a_double_step_profile_problem_TVD_mesh_convergence_L1_L2_log-log_plot_data/log_e-8_no_area_SUPERBEE';

% Read data
DStreaMR1_data = textread(DStreaMR1_file);
DStreaMR2_data = textread(DStreaMR2_file);
DStreaMR3_data = textread(DStreaMR3_file);
DStreaMR4_data = textread(DStreaMR4_file);

DStreaMR1U_data = textread(DStreaMR1U_file);
DStreaMR2U_data = textread(DStreaMR2U_file);
DStreaMR3U_data = textread(DStreaMR3U_file);
DStreaMR4U_data = textread(DStreaMR4U_file);
DStreaMR5U_data = textread(DStreaMR5U_file);

Upwind_data = textread(Upwind_file);
Minmod_data = textread(Minmod_file);
QUICK_data = textread(QUICK_file);
SUPERBEE_data = textread(SUPERBEE_file);

% Get steps (they are the same and written in DStreaMR1_data)
h = DStreaMR1_data(:,5);

% Set descriptions for each case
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
                'SUPERBEE'
                };
            

% Number of problems in cell array path
N_problems = length(legend_cases);

% Option for save picture: dpi, file format and extention
% dpi for commant print
% dpi_for_print='-r150';
% dpi_for_print='-r300';
dpi_for_print='-r600';

% picture file format
picture_file_format='-djpeg'; picture_file_extention='jpg'; %this are for jpeg file format
% picture_file_format='-dmeta'; picture_file_extention='emf'; %this are for emf file format (vector)
% picture_file_format='-depsc'; picture_file_extention='eps'; %this are for eps file format (vector)
% picture_file_format='-dtiff'; picture_file_extention='tif'; %this are for tiff file format


%% Plot data
% Specifying Line Styles and Colors - this is page in MATLAB help
colors_and_line_types = {'k>-' ...
    'sk-' '^k-' 'dk-' 'k^-' ...
    'sg--' '^g--' 'dg--' 'g^--' 'g<--' ...
    'sk--' '^k--' 'dk--' 'k^--' 'k>--' 'k<--'};
% colors_and_line_types = {'k-' 'k-s' 'k--' 'k-' 'c-' 'r-'};

% Color of item
% 'none' - this is default and mean none color
% [1 1 1] - white
% [0 0 0] - black
% MarkerFaceColor_data = {'none', 'none', 'none', 'none', 'none', 'none', 'none', [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
% MarkerFaceColor_data = {'none', [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
MarkerFaceColor_data = {[0.2,0.2,0.2], ...
    [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], ...
    [0,0.25,0], [0,0.25,0], [0,0.25,0], [0,0.25,0], [0,0.25,0], ...
    [1 1 1], [1 1 1], [1 1 1], [1 0 0], [1 0 0], [1 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
% To_make_second_plot_with_only_Markers = [1 1 0 0 0 0];
% Kind_of_markers_and_colors = {'k^' 'ks' 'k--' 'k-' 'c-' 'r-'};
Plot_every_n_data = [1 1 ...
    1 1 1 1 ...
    1 1 1 1 1 ...
    1 1 1 1 1 1 1 1 1 1 1];
% ColorsLineTypesMarkets_for_Legend = {'k-^' 'k-s' 'k--' 'k-' 'c-' 'r-'};

LineWidth_variable = [2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2];


%% Make figure
Figure_FontSize=24;
dpi_for_print='-r300';
% dpi_for_print='-r600';

for Lplot = [1,2,4]
    if(Lplot < 4)
        figure_name = strcat('L', num2str(Lplot), ' error');
    else
        figure_name = 'Compute time, [s]';
    end
    
    fig = figure('visible','on', 'Position', [1 1 1280 720], 'Name', figure_name); %turns visibility of figure off
    hold on;
    grid on;

    ip=1;    plot(h,Upwind_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,DStreaMR1_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,DStreaMR2_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,DStreaMR3_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,DStreaMR4_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});

    ip=ip+1; plot(h,DStreaMR1U_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip}, 'MarkerEdgeColor', MarkerFaceColor_data{ip}, 'Color', MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,DStreaMR2U_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip}, 'MarkerEdgeColor', MarkerFaceColor_data{ip}, 'Color', MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,DStreaMR3U_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip}, 'MarkerEdgeColor', MarkerFaceColor_data{ip}, 'Color', MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,DStreaMR4U_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip}, 'MarkerEdgeColor', MarkerFaceColor_data{ip}, 'Color', MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,DStreaMR5U_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip}, 'MarkerEdgeColor', MarkerFaceColor_data{ip}, 'Color', MarkerFaceColor_data{ip});

    ip=ip+1; plot(h,Minmod_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,QUICK_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
    ip=ip+1; plot(h,SUPERBEE_data(:,Lplot),colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});

    % Set axis
    set(gca,'XDir','reverse');
    set(gca, 'XScale', 'log')
    set(gca, 'YScale', 'log')

    % Set axis labels
    xlabel('Mesh size h');
    if(Lplot < 4)
        ylabel(strcat('L^', num2str(Lplot), ' error'));
        picture_filename = strcat('Convection_of_a_double_step_profile_L', num2str(Lplot), '_error');
    else
        ylabel('Compute time, [s]');
        picture_filename = 'Convection_of_a_double_step_profile_Compute_time';
    end
    
     if(Lplot == 4)
    %     legend(legend_cases,'Location','southwest');
        legend(legend_cases,'Location','eastoutside');
    %     legend(legend_cases,'Location','westoutside');
     end
     
    % Set axis limits
%     xlim([min(h) max(h)]);
    % axis([0 1 0 2]);
    % axis equal;

    % Set axis ticks
    % ax = gca;
    % ax.XTick = [0 0.25 0.5 0.75 1];
    % ax.YTick = [0 0.5 1 1.5 2];

    % Format fontsize
    set(gca,'FontSize', Figure_FontSize);

    % Save figure to file
    print(dpi_for_print, picture_file_format, picture_filename);
    saveas(fig,picture_filename,'fig');
end
