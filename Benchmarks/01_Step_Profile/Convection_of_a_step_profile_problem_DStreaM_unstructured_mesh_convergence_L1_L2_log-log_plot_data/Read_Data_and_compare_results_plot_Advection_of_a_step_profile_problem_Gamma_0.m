% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389

clear all;
% close all;

% To plot streamlines
to_plot_streamlines=1;

% Number of stream lines in half of axes x [x y z]
N_SL=[20 0 20 ];

% Read input data
path = {
        '../Convection_of_a_step_profile_problem_TVD/'
        '../Convection_of_a_step_profile_problem/'
        '../Convection_of_a_step_profile_problem/'
        '../Convection_of_a_step_profile_problem/'
        '../Convection_of_a_step_profile_problem/'
        '../Convection_of_a_step_profile_problem/'
%         './'
%         './'
%         './'
%         './'
%         './'
        '../Convection_of_a_step_profile_problem_TVD/'
        '../Convection_of_a_step_profile_problem_TVD/'
        '../Convection_of_a_step_profile_problem_TVD/'
        };
% Set descriptions for each case
legend_cases = {
                'Upwind'
                'UI range 1'
                'UI range 2'
                'UI range 3'
                'UI range 4'
                'UI range 5'
                
                'Min-Mod'
                'TVD-QUICK'
                'SUPERBEE'
                };
            

            
            
            
% Number of nodes in mesh according file names
% Nx_read_data=[21 41 81 161 21 41 81 161 21 41 81 161];
% Ny_read_data=[11 21 41  81 11 21 41  81 11 21 41  81];

range_read_data=[1 1 2 3 4 5 2 3 4 1 6 7];

% Nx_read_data=[31 31 31 31 31 31 31 31 31 41 81 201  501 41 161 401 1001 161 161];
% Ny_read_data=[31 31 31 31 31 31 31 31 31 41 81 201  501 21  81 201  501  81  81];

Nx_read_data=[31 37 37 37 37 37 31 31 31 37 37 37 37 41 81 201  501 41 161 401 1001 161 161];
Ny_read_data=[31 37 37 37 37 37 31 31 31 37 37 37 37 41 81 201  501 21  81 201  501  81  81];


% Set boundaries of computational domain
x_b=-0.034;
x_e=1.034;
x_b=0;
x_e=1;
x_b=-0.05;
x_e=1;
y_b=-0.05;
y_e=1;

u_SH_const=0.8;%1.0;
v_SH_const=1.0;%0.8;
% exact slution slope line y_exact(x) = a_exact * x
a_exact = v_SH_const / u_SH_const;
% samll value when chech coordinates
epsilon_coordinates=1e-12;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Smith and Hutton problem exact solution
clear x_SH y_SH u_SH v_SH phi_SH

to_Plot_Smith_Hutton_problem=1;

% Number of points for Smith and Hutton problem
Nx_exact_Smith_Hutton_problem=501;
Ny_exact_Smith_Hutton_problem=501;

% Set boundaries of computational domain
x_b_SH=x_b;
x_e_SH=x_e;
y_b_SH=y_b;
y_e_SH=y_e;

alpha_SH=1000;

% Mesh for Smith and Hutton problem
for i=1:Nx_exact_Smith_Hutton_problem
    x_SH(i) = x_b_SH + (i - 1) * (x_e_SH - x_b_SH) / (Nx_exact_Smith_Hutton_problem - 1);
end

for j=1:Ny_exact_Smith_Hutton_problem
    y_SH(j) = y_b_SH + (j - 1) * (y_e_SH - y_b_SH) / (Ny_exact_Smith_Hutton_problem - 1);
end

% Solutions for u,v, and phi for Smith and Hutton problem
for(j=1:Ny_exact_Smith_Hutton_problem)
    for(i=1:Nx_exact_Smith_Hutton_problem)
        u_SH(i,j) = u_SH_const;
        v_SH(i,j) = v_SH_const;
        
        if(a_exact * x_SH(i) <= y_SH(j))
            phi_SH(i,j) = 1.0;
        else
            phi_SH(i,j) = 0.0;
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Number of problems in cell array path
N_problems = length(path);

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


% this function read data and compare results from 2D convection diffusion
% code with Upwind Integration scheme.
% Receive:
%       path - path to the files

for(ip = 1:N_problems)
    %Read data
    phi_data_from_file(ip) = {textread(strcat(path{ip},'fi.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
    u_data_from_file(ip)   = {textread(strcat(path{ip},'u.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
    v_data_from_file(ip)   = {textread(strcat(path{ip},'v.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
    x_data_from_file(ip)   = {textread(strcat(path{ip},'x.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
    y_data_from_file(ip)   = {textread(strcat(path{ip},'y.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
    
%     Sector_number_data_from_file(ip) = {textread(strcat(path{ip}, 'Sector_number.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
    Sector_number_data_from_file(ip) = {zeros(Nx_read_data(ip)+5,Ny_read_data(ip)+5)};
end

% Take only data from computational domain and boundaries
clear Nx Ny;
for(ip = 1:N_problems)
    clear phi_tmp u_tmp v_tmp x_tmp y_tmp Sector_number_tmp size_x size_y;
    size_x=size(x_data_from_file{ip});
    size_y=size(y_data_from_file{ip});

    % Find boundaies of computational domain
    i_boundary_comp_domain=[1 1];
    for i=1:size_x(1)
        if((x_data_from_file{ip}(i) - x_b) < epsilon_coordinates)
            % This is boundary at x_b
            i_boundary_comp_domain(1) = i;
        end
        if((x_data_from_file{ip}(i) - x_e) < epsilon_coordinates)
            % This is boundary at x_e
            i_boundary_comp_domain(2) = i;
        end
    end


    j_boundary_comp_domain=[1 1];
    for j=1:size_y(1)
        if((y_data_from_file{ip}(j) - y_b) < epsilon_coordinates)
            % This is boundary at y_b
            j_boundary_comp_domain(1) = j;
        end
        if((y_data_from_file{ip}(j) - y_e) < epsilon_coordinates)
            % This is boundary at y_e
            j_boundary_comp_domain(2) = j;
        end
    end

    % Set number of elements of arrays in computational domain
    Nx(ip)=i_boundary_comp_domain(2)-i_boundary_comp_domain(1)+1;
    Ny(ip)=j_boundary_comp_domain(2)-j_boundary_comp_domain(1)+1;
    
    % Set index of tmp arrays
    j_tmp=0;
    for j=j_boundary_comp_domain(1):j_boundary_comp_domain(2)
        if(((y_b - epsilon_coordinates) <= y_data_from_file{ip}(j)) & (y_data_from_file{ip}(j) <= (y_e + epsilon_coordinates)))
            j_tmp = j_tmp + 1;
            i_tmp=0;
            for i=i_boundary_comp_domain(1):i_boundary_comp_domain(2)
                if(((x_b - epsilon_coordinates) <= x_data_from_file{ip}(i)) & (x_data_from_file{ip}(i) <= (x_e + epsilon_coordinates)))
                    i_tmp = i_tmp + 1;
                    phi_tmp(i_tmp,j_tmp)=phi_data_from_file{ip}(i,j);
                    u_tmp(i_tmp,j_tmp)=u_data_from_file{ip}(i,j);
                    v_tmp(i_tmp,j_tmp)=v_data_from_file{ip}(i,j);
                    x_tmp(i_tmp)=x_data_from_file{ip}(i);
                    y_tmp(j_tmp)=y_data_from_file{ip}(j);
                    Sector_number_tmp(i_tmp,j_tmp)=Sector_number_data_from_file{ip}(i,j);
                end
            end
        end
    end

    phi(ip)={phi_tmp};
    u(ip)={u_tmp};
    v(ip)={v_tmp};
    x(ip)={x_tmp};
    y(ip)={y_tmp};
    Sector_number(ip)={Sector_number_tmp};
    
    clear phi_tmp u_tmp v_tmp x_tmp y_tmp Sector_number_tmp size_x size_y;
end

% Input Smith and Hutton problem exact solution in solutions
if to_Plot_Smith_Hutton_problem==1
    path_tmp=path;
    legend_cases_tmp=legend_cases;
    Nx_read_data_tmp=Nx_read_data;
    Ny_read_data_tmp=Ny_read_data;
    Nx_tmp=Nx;
    Ny_tmp=Ny;
    N_problems=N_problems+1;
    
    phi_tmp=phi;
    u_tmp=u;
    v_tmp=v;
    x_tmp=x;
    y_tmp=y;
    Sector_number_tmp=Sector_number;
    
    clear path legend_cases Nx_read_data Ny_read_data phi u v x y Sector_number
    
    % Set variables for exact solution
    ip=1;
    path{ip}='./';
    legend_cases{ip}='Exact solution';
    Nx_read_data(ip)=Nx_exact_Smith_Hutton_problem;
    Ny_read_data(ip)=Ny_exact_Smith_Hutton_problem;
    Nx(ip)=Nx_exact_Smith_Hutton_problem;
    Ny(ip)=Ny_exact_Smith_Hutton_problem;
    
    phi(ip)={phi_SH};
    u(ip)={u_SH};
    v(ip)={v_SH};
    x(ip)={x_SH};
    y(ip)={y_SH};
    Sector_number(ip)={zeros(Nx_read_data(ip),Ny_read_data(ip))};

    
    for(ip = 2:N_problems)
        path{ip}=path_tmp{ip-1};
        legend_cases{ip}=legend_cases_tmp{ip-1};
        Nx_read_data(ip)=Nx_read_data_tmp(ip-1);
        Ny_read_data(ip)=Ny_read_data_tmp(ip-1);
        Nx(ip)=Nx_tmp(ip-1);
        Ny(ip)=Ny_tmp(ip-1);
        
        phi(ip)={phi_tmp{ip-1}};
        u(ip)={u_tmp{ip-1}};
        v(ip)={v_tmp{ip-1}};
        x(ip)={x_tmp{ip-1}};
        y(ip)={y_tmp{ip-1}};
        Sector_number(ip)={Sector_number_tmp{ip-1}};
   end
    
    clear path_tmp legend_cases_tmp Nx_read_data_tmp Nx_read_data_tmp Ny_read_data_tmp Nx_tmp Ny_tmp phi_tmp u_tmp v_tmp x_tmp y_tmp Sector_number_tmp
end

%% Plot data
% Specifying Line Styles and Colors - this is page in MATLAB help
colors_and_line_types = {'k--' 'k>-' 'sk-' '^k-' 'dk-' 'k^-' 'k<-' 'sr--' '^r--' 'dr--' 'k^--' 'k>--' 'k<--'};
% colors_and_line_types = {'k-' 'k-s' 'k--' 'k-' 'c-' 'r-'};

% Color of item
% 'none' - this is default and mean none color
% [1 1 1] - white
% [0 0 0] - black
% MarkerFaceColor_data = {'none', 'none', 'none', 'none', 'none', 'none', 'none', [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
% MarkerFaceColor_data = {'none', [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
MarkerFaceColor_data = {'none', [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
% To_make_second_plot_with_only_Markers = [1 1 0 0 0 0];
% Kind_of_markers_and_colors = {'k^' 'ks' 'k--' 'k-' 'c-' 'r-'};
Plot_every_n_data = [1 1 1 1 1 1 1 1 1 1 1 1 1];
% ColorsLineTypesMarkets_for_Legend = {'k-^' 'k-s' 'k--' 'k-' 'c-' 'r-'};

LineWidth_variable = [2 2 2 2 2 2 2 2 2 2 2];

%% Secion at y=0.8
y_plot = 0.8;

% Make figure
plot_y0 = figure;
hold on;
grid on;

for(ip = 1:N_problems)
    for(j = 1:Ny(ip)-1)
        if((y{ip}(j) <= y_plot) && (y_plot <= y{ip}(j+1)))
            j_plot = j;
        end
    end
%     y{ip}(j_plot)
    plot(x{ip}, phi{ip}(:,j_plot), colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
%     legend_cases_y0{ip}=strcat(legend_cases{ip},' at y=',num2str(y{ip}(j_plot)));
    legend_cases_y0{ip}=strcat(legend_cases{ip});
end


% Set axis labels
% title('Section at y=0');
xlabel('x');
ylabel('\phi');
% legend(legend_cases_y0,'Location','northwest');
legend(legend_cases_y0,'Location','southwest');
% Set axis limits
axis([0 1 0 1]);
% axis equal;

% Set axis ticks
ax = gca;
ax.XTick = [0 0.25 0.5 0.75 1];
ax.YTick = [0 0.5 1 1.5 2];

% Format
% Format fontsize
set(gca,'fontsize',28);
% Maximize figure.
% set(gcf, 'Position', get(0,'Screensize'));
% Set figure size 1024 768
set(gcf, 'Position', [0 0 1024 768]);
% Expand axes to fill figure
T = get(gca,'tightinset'); set(gca,'position',[T(1) T(2) 1-T(1)-T(3) 1-T(2)-T(4)]);
% set(gca,'Unit','normalized','Position',[0 0 1.5 1.5]);

% Save figure to file
picture_filename = strcat('Convection_of_a_step_profile_problem.', picture_file_extention);
print(dpi_for_print, picture_file_format, picture_filename);

%% Secion at diadonal X-X
% Make figure
plot_yEqMx = figure;
hold on;
grid on;

for(ip = 1:N_problems)
    i_plot_begin = 1;%floor(Nx(ip)) + 1;
    
    % Set coordinates to the section
    clear coordinates_plot phi_plot;
    for j=Ny(ip):-1:1
        i=max(1,i_plot_begin+(Ny(ip)-j));
        coordinates_plot(i)=sqrt(x{ip}(i)^2 + (y{ip}(Ny(ip)) - y{ip}(j))^2);
        phi_plot(i) = phi{ip}(i,j);
    end
%     plot(x{ip}, phi{ip}(:,j_plot), colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 20);
    plot(coordinates_plot, phi_plot, colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 20);
    legend_cases_yEqx{ip}=strcat(legend_cases{ip});
    
    clear coordinates_plot phi_plot;
end

% Set axis labels
% title('Section at y=0');
xlabel('x');
ylabel('\phi');
legend(legend_cases_yEqx);
% Set axis limits
axis([0 1 0 1]);

% Set axis ticks
ax = gca;
ax.XTick = [0 0.25 0.5 0.75 1];
ax.YTick = [0 0.5 1 1.5 2];

% Format
% Format fontsize
set(gca,'fontsize',32);
% Maximize figure.
% set(gcf, 'Position', get(0,'Screensize'));
% Set figure size 1024 768
set(gcf, 'Position', [0 0 1024 1024]);
% Expand axes to fill figure
T = get(gca,'tightinset'); set(gca,'position',[T(1) T(2) 1-T(1)-T(3) 1-T(2)-T(4)]);
% set(gca,'Unit','normalized','Position',[0 0 1.5 1.5]);

% Save figure to file
picture_filename = strcat('Diagonal_', picture_file_extention);
print(dpi_for_print, picture_file_format, picture_filename);

%% Secion at y=0
j_plot = 1;

% Make figure
plot_y0 = figure;
hold on;
grid on;

for(ip = 1:N_problems)
    plot(x{ip}, phi{ip}(:,j_plot), colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 20);
%     legend_cases_y0{ip}=strcat(legend_cases{ip},' at y=',num2str(y{ip}(j_plot)));
    legend_cases_y0{ip}=strcat(legend_cases{ip});
end


% Set axis labels
% title('Section at y=0');
xlabel('x');
ylabel('\phi');
legend(legend_cases_y0);
% Set axis limits
axis([0 1 0 2]);

% Set axis ticks
ax = gca;
ax.XTick = [0 0.25 0.5 0.75 1];
ax.YTick = [0 0.5 1 1.5 2];

% Format
% Format fontsize
set(gca,'fontsize',32);
% Maximize figure.
% set(gcf, 'Position', get(0,'Screensize'));
% Set figure size 1024 768
set(gcf, 'Position', [0 0 1024 768]);
% Expand axes to fill figure
T = get(gca,'tightinset'); set(gca,'position',[T(1) T(2) 1-T(1)-T(3) 1-T(2)-T(4)]);
% set(gca,'Unit','normalized','Position',[0 0 1.5 1.5]);

% Save figure to file
picture_filename = strcat('y0.', picture_file_extention);
print(dpi_for_print, picture_file_format, picture_filename);

%% Secion at y=-x
% Make figure
plot_yEqMx = figure;
hold on;
grid on;

for(ip = 1:N_problems)
    i_plot_begin = floor(Nx(ip)/2) + 1;
    
    % Set coordinates to the section
    clear coordinates_plot phi_plot;
    for j=1:Ny(ip)
        i=max(1,i_plot_begin-1-j);
        coordinates_plot(j)=sqrt(x{ip}(i)^2 + y{ip}(j)^2);
        phi_plot(j) = phi{ip}(i,j);
    end
        
    plot(coordinates_plot, phi_plot, colors_and_line_types{ip}, 'LineWidth', 2);
    legend_cases_yEqx{ip}=strcat(legend_cases{ip});
    
    clear coordinates_plot phi_plot;
end

title('Section at y=-x');
xlabel('x');
ylabel('y');
legend(legend_cases_yEqx);

% Save figure to file
picture_filename = strcat('yEqMx.', picture_file_extention);
print(dpi_for_print, picture_file_format, picture_filename);

%% Secion at x=0
% Make figure
plot_x0 = figure;
hold on;
grid on;

for(ip = 1:N_problems)
    i_plot = floor(Nx(ip)/2) + 1;
    plot(y{ip}, phi{ip}(i_plot,:), colors_and_line_types{ip}, 'LineWidth', 2);
    legend_cases_x0{ip}=strcat(legend_cases{ip},' at x=',num2str(x{ip}(i_plot)));
end

title('Section at x=0');
xlabel('x');
ylabel('y');
legend(legend_cases_x0);

% Save figure to file
picture_filename = strcat('x0.', picture_file_extention);
print(dpi_for_print, picture_file_format, picture_filename);


%% Secion at y=x
% Make figure
plot_yEqx = figure;
hold on;
grid on;

for(ip = 1:N_problems)
    i_plot_begin = floor(Nx(ip)/2) + 1;
    
    % Set coordinates to the section
    clear coordinates_plot phi_plot;
    for j=1:Ny(ip)-1
        i=i_plot_begin-1+j;
        coordinates_plot(j)=sqrt(x{ip}(i)^2 + y{ip}(j)^2);
        phi_plot(j) = phi{ip}(i,j);
    end
        
    plot(coordinates_plot, phi_plot, colors_and_line_types{ip}, 'LineWidth', 2);
    legend_cases_yEqx{ip}=strcat(legend_cases{ip});
    
    clear coordinates_plot phi_plot;
end

title('Section at y=x');
xlabel('x');
ylabel('y');
legend(legend_cases_yEqx);

% Save figure to file
picture_filename = strcat('yEqx.', picture_file_extention);
print(dpi_for_print, picture_file_format, picture_filename);

%% Plot field of each case
for(ip = 1:N_problems)
    clear X Y
    [X Y] = meshgrid(x{ip},y{ip});
    
    figure;
    hold on;
    
    imagesc(x{ip},y{ip},phi{ip}');
    set(gca,'Ydir','Normal')
    colorbar;
    colormap jet;
    axis equal % set the axes aspect ratio
    
    % for nice view number of ponts at the x axes must be 21
    Nx_quiver_max=min(21,ceil(0.5*Nx(ip)-2));
    quiver_step=ceil((Nx(ip)-2)/Nx_quiver_max);
    i_quiver=1:quiver_step:Nx(ip)-2;
    j_quiver=1:quiver_step:Ny(ip)-2;
%     quiver(X, Y, u{ip}', v{ip}','k');
    quiver(X(j_quiver,i_quiver), Y(j_quiver,i_quiver), u{ip}(i_quiver,j_quiver)', v{ip}(i_quiver,j_quiver)','k');
    
    % Plot Streamlines
    if(to_plot_streamlines == true)
        clear stream_vector_x stream_vector_y stream_vector_x_x_v stream_vector_y_y_v start_X start_Y start_X_x_v start_Y_y_v
        step_ss_x = floor(0.5 * Nx(ip) / N_SL(1));
        step_ss_y = floor(0.5 * Ny(ip) / N_SL(2));
        
        Nx_beg_sl = 1;
        Nx_end_sl = length(x{ip});

        Ny_beg_sl = 1;
        Ny_end_sl = length(y{ip});


        if step_ss_x == 0
            stream_vector_x = Nx_beg_sl;
            i = stream_vector_x;
            stream_vector_x_x_v(i) = x{ip}(i);
        else
            stream_vector_x = Nx_beg_sl:step_ss_x:Nx_end_sl - Nx_beg_sl + 1;

            for i = Nx_beg_sl:step_ss_x:Nx_end_sl
                i_m = (i - Nx_beg_sl) / step_ss_x + 1;
                stream_vector_x_x_v(i_m) = x{ip}(i);
            end
        end


        if step_ss_y == 0 
            stream_vector_y = Ny_beg_sl;
            j=stream_vector_y;
            stream_vector_y_y_v(j) = y{ip}(j);
        else
            stream_vector_y = Ny_beg_sl:step_ss_y:Ny_end_sl - Ny_beg_sl + 1;
            
            for j = Ny_beg_sl:step_ss_y:Ny_end_sl
                j_m = (j - Ny_beg_sl) / step_ss_y + 1;
                stream_vector_y_y_v(j_m) = y{ip}(j);
            end
        end


        [start_X start_Y] = meshgrid(stream_vector_x, stream_vector_y);
        [start_X_x_v start_Y_y_v] = meshgrid(stream_vector_x_x_v, stream_vector_y_y_v);

    %    stream_uv = streamline(stream2(u', v', start_X, start_Y));
        stream_uv = streamline(stream2(X, Y, u{ip}', v{ip}', start_X_x_v, start_Y_y_v));

    end
    
    %Plot axis in limits     
%     axis([x_b x_e y_b y_e]);
    
    title(strcat(legend_cases{ip}));
    xlabel('x');
    ylabel('y');

    %save figure to file
    picture_filename = strcat('phi.', legend_cases{ip}, '.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.',picture_file_extention);
    print(dpi_for_print, picture_file_format, picture_filename);
end

%% Calculate conservation of each case
clear hx hy mass_flow_rate_in mass_flow_rate_out
% Secion at y=0.8
y_plot = 0.8;

% % Make figure
% plot_y0 = figure;
% hold on;
% grid on;
1
for(ip = 1:N_problems)
    for(j = 1:Ny(ip)-1)
        if((y{ip}(j) <= y_plot) && (y_plot <= y{ip}(j+1)))
            j_plot = j;
        end
    end
    
    j_plot = Ny(ip)-1;
    % Constant steps
    ip;
    hx(ip) = x{ip}(3) - x{ip}(2);
    hy(ip) = y{ip}(3) - y{ip}(2);
    y{ip}(j_plot);
    
    mass_flow_rate_in(ip) = 0;
    mass_flow_rate_out(ip) = 0;
    
    % Best conservation for UpWind
    i_beg = 2;
    j_beg = 4;
    % Best conservation for DStreaMs
    i_beg = 1;
    j_beg = 1;
%     % Best conservation for exact and TVDs
%     i_beg = 2;
%     j_beg = 3;
    % Calculate inflow: sum of left and bottom boundaries
    i = i_beg;
    for j = j_beg:j_plot
        mass_flow_rate_in(ip) = mass_flow_rate_in(ip) + hy(ip)*u{ip}(i,j)*phi{ip}(i,j);
    end
    
    j = j_beg;
    for i = i_beg:Nx(ip)-1
        mass_flow_rate_in(ip) = mass_flow_rate_in(ip) + hx(ip)*v{ip}(i,j)*phi{ip}(i,j);
    end
    
    % Calculate outflow: sum of right and top boundaries
    i = Nx(ip)-1;
    for j = j_beg:j_plot
        mass_flow_rate_out(ip) = mass_flow_rate_out(ip) + hy(ip)*u{ip}(i,j)*phi{ip}(i,j);
    end
    
    j = j_plot;
    for i = i_beg:Nx(ip)-1
        mass_flow_rate_out(ip) = mass_flow_rate_out(ip) + hx(ip)*v{ip}(i,j)*phi{ip}(i,j);
    end
    
    
%     plot(x{ip}, phi{ip}(:,j_plot), colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
% %     legend_cases_y0{ip}=strcat(legend_cases{ip},' at y=',num2str(y{ip}(j_plot)));
%     legend_cases_y0{ip}=strcat(legend_cases{ip});
end

mass_flow_rate_in
mass_flow_rate_out

mass_flow_rate_out-mass_flow_rate_in



%% Calculate conservation of each case - Smith-Hutten problem
clear hx hy mass_flow_rate_in mass_flow_rate_out

1
for(ip = 1:N_problems)
%     for(j = 1:Ny(ip)-1)
%         if((y{ip}(j) <= y_plot) && (y_plot <= y{ip}(j+1)))
%             j_plot = j;
%         end
%     end
    
    % Constant steps
    ip;
    hx(ip) = x{ip}(3) - x{ip}(2);
    hy(ip) = y{ip}(3) - y{ip}(2);
%     y{ip}(j_plot);
    
    mass_flow_rate_in(ip) = 0;
    mass_flow_rate_out(ip) = 0;
    mass_flow_rate_in_i(ip) = 0;
    mass_flow_rate_in_j(ip) = 0;
    mass_flow_rate_out_i(ip) = 0;
    mass_flow_rate_out_j(ip) = 0;
    
    % Inlet boundary
    i_beg = 2;
    i_end = Nx(ip) - 1;
    
    j_beg = 1;
    j_end = Ny(ip) - 4;

    j_check = 1;
    
    % Calculate inflow: sum of left and bottom boundaries
    i = i_beg;
    for j = j_beg:j_end-1 %exlude the final cell as it is not calculated
        mass_flow_rate_in_i(ip) = mass_flow_rate_in_i(ip) + hy(ip)*u{ip}(i,j)*phi{ip}(i,j);
    end
    
    j = j_beg;
    for i = i_beg:i_end
        mass_flow_rate_in_j(ip) = mass_flow_rate_in_j(ip) + hx(ip)*v{ip}(i,j)*phi{ip}(i,j);
    end
    
    % Calculate outflow: sum of right and top boundaries
    i = i_end;
    for j = j_beg:j_end
        mass_flow_rate_out_i(ip) = mass_flow_rate_out_i(ip) + hy(ip)*u{ip}(i,j)*phi{ip}(i,j);
    end
    
    j = j_end;
    for i = i_beg+1:i_end %exlude the first cell as it is not calculated
        mass_flow_rate_out_j(ip) = mass_flow_rate_out_j(ip) + hx(ip)*v{ip}(i,j)*phi{ip}(i,j);
    end
    
    
    %phi_mean = mean(mean(phi{ip}(i_beg:i_end,j_beg:j_end)));
    
end

mass_flow_rate_in_i
mass_flow_rate_in_j
mass_flow_rate_out_i
mass_flow_rate_out_j

mass_flow_rate_in = mass_flow_rate_in_i + mass_flow_rate_in_j
mass_flow_rate_out = mass_flow_rate_out_i + mass_flow_rate_out_j


mass_flow_rate_in - mass_flow_rate_out
