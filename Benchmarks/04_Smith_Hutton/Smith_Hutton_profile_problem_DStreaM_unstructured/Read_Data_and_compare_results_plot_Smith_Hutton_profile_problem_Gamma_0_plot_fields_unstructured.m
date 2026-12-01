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
        '../Smith_Hutton_profile_problem_TVD/'
        '../Smith_Hutton_profile_problem_DStreaM/'
        '../Smith_Hutton_profile_problem_DStreaM/'
        '../Smith_Hutton_profile_problem_DStreaM/'
        '../Smith_Hutton_profile_problem_DStreaM/'
        '../Smith_Hutton_profile_problem_DStreaM/'
        './'
        './'
        './'
        './'
        './'
        '../Smith_Hutton_profile_problem_TVD/'
        '../Smith_Hutton_profile_problem_TVD/'
        '../Smith_Hutton_profile_problem_TVD/'
        };

% Set descriptions for each case
legend_cases = {
                'Upwind'
                'DStreaM R1'
                'DStreaM R2'
                'DStreaM R3'
                'DStreaM R4'
                'DStreaM R5'
                
                'DStreaM R1 (U)'
                'DStreaM R2 (U)'
                'DStreaM R3 (U)'
                'DStreaM R4 (U)'
                'DStreaM R5 (U)'
                
                'Minmod'
                'QUICK'
                'SUPERBEE'
                };
            
% Data type
% 0 - Cartesian mesh
% 1 - DStreaM unstructured mesh
data_type = [0 0 0 0 0 0 1 1 1 1 1 0 0 0];
            
            
            
% Number of nodes in mesh according file names
% Nx_read_data=[21 41 81 161 21 41 81 161 21 41 81 161];
% Ny_read_data=[11 21 41  81 11 21 41  81 11 21 41  81];

range_read_data=[1 1 2 3 4 5 1 2 3 4 5 2 3 4 1 6 7];

% Nx_read_data=[31 31 31 31 31 31 31 31 31 41 81 201  501 41 161 401 1001 161 161];
% Ny_read_data=[31 31 31 31 31 31 31 31 31 41 81 201  501 21  81 201  501  81  81];

Nx_read_data=[41 41 41 41 41 41 41 41 41 41 41 41 41 41 37 37 37 37 41 81 201  501 41 161 401 1001 161 161];
Ny_read_data=[21 21 21 21 21 21 21 21 21 21 21 21 21 21 37 37 37 37 41 81 201  501 21  81 201  501  81  81];


% Set boundaries of computational domain
x_b=-0.034;
x_e=1.034;
x_b=0;
x_e=1;
x_b=-0.05;
x_e=1;
y_b=-0.05;
y_e=1;
x_b=-1;
x_e=1;
y_b=0;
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
for(i=1:Nx_exact_Smith_Hutton_problem)
    for(j=1:Ny_exact_Smith_Hutton_problem)
        u_SH(i,j)   =  2.0*y_SH(j)*(1.0 - x_SH(i)^2);
        v_SH(i,j)   = -2.0*x_SH(i)*(1.0 - y_SH(j)^2);
%         phi_SH(i,j) = 1.0 + tanh(alpha_SH*(2*x_SH(i) + 1));
        phi_SH(i,j) = 1.0 + tanh(alpha_SH*(-2.0*sqrt(x_SH(i)^2 + y_SH(j)^2 - x_SH(i)^2*y_SH(j)^2) + 1));
        
%         % Pure convection solution
%         radius1 = 0.5;
%         if(x_SH(i)^2 + y_SH(j)^2 < radius1^2)
%             phi_SH(i,j) = 1.0;% + tanh(alpha_SH*(-2.0*sqrt(x_SH(i)^2 + y_SH(j)^2 - x_SH(i)^2*y_SH(j)^2) + 1));
%         else
%             phi_SH(i,j) = 0.0;
%         end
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
    if(data_type(ip) == 0)
        % Cartesian mesh
        phi_data_from_file(ip) = {textread(strcat(path{ip},'fi.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
        u_data_from_file(ip)   = {textread(strcat(path{ip},'u.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
        v_data_from_file(ip)   = {textread(strcat(path{ip},'v.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
        x_data_from_file(ip)   = {textread(strcat(path{ip},'x.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
        y_data_from_file(ip)   = {textread(strcat(path{ip},'y.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};

    %     Sector_number_data_from_file(ip) = {textread(strcat(path{ip}, 'Sector_number.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt'))};
        Sector_number_data_from_file(ip) = {zeros(Nx_read_data(ip)+5,Ny_read_data(ip)+5)};
    end
end

% Take only data from computational domain and boundaries
clear Nx Ny;
for(ip = 1:N_problems)
    clear phi_tmp u_tmp v_tmp x_tmp y_tmp Sector_number_tmp size_x size_y;
    if(data_type(ip) == 0)
        % Cartesian mesh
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
    else %if(data_type(ip) == 1)
        % DStreaM unstructured mesh
        fname_tmp = strcat(path{ip},'fi.rC_',num2str(range_read_data(ip)),'.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.txt');

        A_tmp = readmatrix(fname_tmp, "FileType","text");
        A_tmp = A_tmp(~all(isnan(A_tmp),2), :);

        id_tmp = A_tmp(:,1);
        x_tmp = A_tmp(:,2);
        y_tmp = A_tmp(:,3);
        phi_tmp = A_tmp(:,4);
        u_tmp = A_tmp(:,5);
        v_tmp = A_tmp(:,6);
        
        phi(ip)={phi_tmp};
        u(ip)={u_tmp};
        v(ip)={v_tmp};
        x(ip)={x_tmp};
        y(ip)={y_tmp};
        Sector_number(ip)={0};
    end
    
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
    data_type_tmp=data_type;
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
    data_type(1) = 0;

    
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
        data_type(ip)=data_type_tmp(ip-1);
   end
    
    clear path_tmp legend_cases_tmp Nx_read_data_tmp Nx_read_data_tmp Ny_read_data_tmp Nx_tmp Ny_tmp phi_tmp u_tmp v_tmp x_tmp y_tmp Sector_number_tmp
end

%% Plot data
% Specifying Line Styles and Colors - this is page in MATLAB help
colors_and_line_types = {'k--' 'k>-' ...
    'sk-' '^k-' 'dk-' 'k^-' 'k<-' ...
    'sg--' '^g--' 'dg--' 'g^--' 'g<--' ...
    'sk--' '^k--' 'dk--' 'k^--' 'k>--' 'k<--'};
% colors_and_line_types = {'k-' 'k-s' 'k--' 'k-' 'c-' 'r-'};

% Color of item
% 'none' - this is default and mean none color
% [1 1 1] - white
% [0 0 0] - black
% MarkerFaceColor_data = {'none', 'none', 'none', 'none', 'none', 'none', 'none', [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
% MarkerFaceColor_data = {'none', [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [0.4,0.4,0.4], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [1 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
MarkerFaceColor_data = {'none', [0.2,0.2,0.2], ...
    [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], [0.2,0.2,0.2], ...
    [0,0.25,0], [0,0.25,0], [0,0.25,0], [0,0.25,0], [0,0.25,0], ...
    [1 1 1], [1 1 1], [1 1 1], [1 0 0], [1 0 0], [1 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0], [0 0 0]};
% To_make_second_plot_with_only_Markers = [1 1 0 0 0 0];
% Kind_of_markers_and_colors = {'k^' 'ks' 'k--' 'k-' 'c-' 'r-'};
Plot_every_n_data = [1 1 ...
    1 1 1 1 1 ...
    10 10 10 10 10 ...
    1 1 1 1 1 1 1 1 1 1 1];
% ColorsLineTypesMarkets_for_Legend = {'k-^' 'k-s' 'k--' 'k-' 'c-' 'r-'};

LineWidth_variable = [2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2];

% Secion at y=0.8
y_plot = 0.0;

% Make figure
plot_y0 = figure;
% plot_y0 = figure('visible','on', 'Position', [1 1 1280 720]); %turns visibility of figure off
hold on;
grid on;

for(ip = 1:N_problems)
    if(data_type(ip) == 0)
    % Cartesian mesh
        for(j = 1:Ny(ip)-1)
            if((y{ip}(j) <= y_plot) && (y_plot <= y{ip}(j+1)))
                j_plot = j;
            end
        end
    
    %     y{ip}(j_plot)
        plot(x{ip}, phi{ip}(:,j_plot), colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16,'MarkerFaceColor',MarkerFaceColor_data{ip});
    else %if(data_type(ip) == 1)
        % DStreaM unstructured mesh
        y_sec = y_plot;
        Nline = 600;
        x_line = linspace(min(x{ip}), max(x{ip}), Nline);
        y_line = y_sec*ones(size(x_line));

        % Piecewise-linear interpolation over the (unstructured) nodal cloud.
        % Note: if you have the true mesh connectivity from Gmsh, use it instead
        % of relying on the internal Delaunay triangulation.
        F = scatteredInterpolant(x{ip}, y{ip}, phi{ip}, 'linear', 'none');
        f_line = F(x_line, y_line);

        ok_line = ~isnan(f_line);

        %plot(x_line(ok_line), f_line(ok_line), 'k-x', 'LineWidth', 2);
        plot(x_line(ok_line), f_line(ok_line), colors_and_line_types{ip}, 'LineWidth', LineWidth_variable(ip), 'MarkerSize', 16, 'MarkerFaceColor', MarkerFaceColor_data{ip},...
            'Color', MarkerFaceColor_data{ip}, 'MarkerIndices', 1:15:nnz(ok_line));
    end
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
axis([0 1 0 2]);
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
set(gcf, 'Position', [0 0 1024 800]);
% Expand axes to fill figure
T = get(gca,'tightinset'); set(gca,'position',[T(1) T(2) 1-T(1)-T(3) 1-T(2)-T(4)]);
% set(gca,'Unit','normalized','Position',[0 0 1.5 1.5]);

% % Save figure to file
% picture_filename = strcat('Smith_Hutton_profile_problem.', picture_file_extention);
% print(dpi_for_print, picture_file_format, picture_filename);
% 
% h = gcf; % or the handle you created earlier
% savefig(h, 'Smith_Hutton_profile_problem.fig');

%% Plot field of each case
Figure_FontSize=24;
dpi_for_print='-r300';
% dpi_for_print='-r600';

for(ip = 1)%:N_problems)
%     figure;
    fig = figure('Name',strcat(legend_cases{ip}),'visible','on', 'Position', [1 1 1024 520]); %turns visibility of figure off
    hold on;
    
    if(data_type(ip) == 0)
        % Cartesian mesh
        clear X Y
        [X Y] = meshgrid(x{ip},y{ip});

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
        
    else %if(data_type(ip) == 1)
        % DStreaM unstructured mesh
        x0 = x{ip};
        y0 = y{ip};
        f0 = phi{ip};
        
        dt  = delaunayTriangulation(x0, y0);
        tri = dt.ConnectivityList;

        % 3D plot
        %trisurf(tri, x0, y0, zeros(size(x0)), f0, 'EdgeColor','none');
        % 2D pot to see quiver and streamlines
        trisurf(tri, x0, y0, zeros(size(x0)), f0, 'EdgeColor','none');
        view(2);
        axis equal tight;
        colormap(jet);
        colorbar;
%         title(strcat('Field on Delaunay triangulation (jet), ',fname), 'Interpreter','none');

        % Plot velocity vectors (quiver) and streamlines:
        % stream2/streamline require gridded data, so interpolate the
        % scattered (x0,y0,u,v) field onto a regular grid.

        % --- Bounds from data (avoids empty corners) ---
        xmin = min(x0); xmax = max(x0);
        ymin = min(y0); ymax = max(y0);
%         xmin = -0.5; xmax = 0;
%         ymin = 0; ymax = 0.25;

        % --- Interpolants (no NaNs outside hull) ---
        Fu = scatteredInterpolant(x0, y0, u{ip}(:), 'natural', 'linear');
        Fv = scatteredInterpolant(x0, y0, v{ip}(:), 'natural', 'linear');
%         Fu = u{ip};
%         Fv = v{ip};

        % ---------- Quiver grid (coarser, more arrows) ----------
        Nx_quiver = 15;    % e.g. 41
        Ny_quiver = 7;    % e.g. 21
        xq = linspace(xmin, xmax, Nx_quiver);
        yq = linspace(ymin, ymax, Ny_quiver);
        [Xq, Yq] = meshgrid(xq, yq);
        Uq = Fu(Xq, Yq);
        Vq = Fv(Xq, Yq);

        quiver(Xq, Yq, Uq, Vq, 'k', 'AutoScale','on', 'AutoScaleFactor', 0.8, 'LineWidth', 3);

        % ---------- Streamline grid (fine) ----------
        Nx_stream = 41;   % increase if you want smoother streamlines
        Ny_stream = 20;
        xg = linspace(xmin, xmax, Nx_stream);
        yg = linspace(ymin, ymax, Ny_stream);
        [Xg, Yg] = meshgrid(xg, yg);
        Ug = Fu(Xg, Yg);
        Vg = Fv(Xg, Yg);

        to_plot_streamlines = true; % make sure this is ON

        if to_plot_streamlines
            % Starting points (increase counts for denser streamlines)
            Nslx = 40;
            Nsly = 2;
            sx = linspace(xmin, xmax, Nslx);
            sy = linspace(ymin, ymax, Nsly);
            [SX, SY] = meshgrid(sx, sy);

            streams = stream2(Xg, Yg, Ug, Vg, SX(:), SY(:));
            hsl = streamline(streams);
            set(hsl, 'Color', 'k', 'LineWidth', 3);
        end

    end
    
%     axis equal tight;
    
    %Plot axis in limits     
    axis([x_b x_e y_b y_e]);
    
%     title(strcat(legend_cases{ip}));
    xlabel('x');
    ylabel('y');

    set(gca,'FontSize', Figure_FontSize);

    %save figure to file
    picture_filename = strcat('phi.', legend_cases{ip}, '.Nx_',num2str(Nx_read_data(ip)),'.Ny_',num2str(Ny_read_data(ip)),'.',picture_file_extention);
%     picture_filename = strcat('phi.', legend_cases{ip}, '.',picture_file_extention);
    print(dpi_for_print, picture_file_format, picture_filename);
end