% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389
function mass_flow_rate = Read_Data_Smith_Hutton_conservation_unstructured_function(fname)
% % Step profilr
% Receive fname = 'fi.rC_1.Nx_21.Ny_11.txt';
% Return is mass conservation
% fname = 'fi.rC_1.Nx_41.Ny_21.txt';
% fname = 'fi.rC_4.Nx_41.Ny_21.txt';
% fname = 'fi.rC_4.Nx_321.Ny_161.txt';

A = readmatrix(fname, "FileType","text");
A = A(~all(isnan(A),2), :);

id = A(:,1); x = A(:,2); y = A(:,3); f = A(:,4);
% Plot fi_sol
% f = A(:,10);
% Plot error
% f = A(:,11);

% Sort by node id (optional)
[~,p] = sort(id);
x = x(p); y = y(p); f = f(p);

% Remove invalid values (NaN/Inf)
ok = isfinite(x) & isfinite(y) & isfinite(f);
x0 = x(ok); y0 = y(ok); f0 = f(ok);

% --- Scatter plot ---
if(0)
    figure;
    scatter(x0, y0, 30, f0, 'filled');
    axis equal tight;
    colormap(jet); colorbar;
    title(strcat('Nodal field (scatter, jet), ',fname), 'Interpreter','none');
end

% --- Delaunay-based triangulated plot ---
if(0)
    dt  = delaunayTriangulation(x0, y0);
    tri = dt.ConnectivityList;

    figure;
    trisurf(tri, x0, y0, f0, 'EdgeColor','none');
    view(2); axis equal tight;
    colormap(jet); colorbar;
    title(strcat('Field on Delaunay triangulation (jet), ',fname), 'Interpreter','none');
end

% --- Profile extraction on an unstructured mesh: phi(x, y=y_sec) ---
if(0)
    y_sec = 0.0;
    Nline = 600;
    x_line = linspace(min(x0), max(x0), Nline);
    y_line = y_sec*ones(size(x_line));

    % Piecewise-linear interpolation over the (unstructured) nodal cloud.
    % Note: if you have the true mesh connectivity from Gmsh, use it instead
    % of relying on the internal Delaunay triangulation.
    F = scatteredInterpolant(x0, y0, f0, 'linear', 'none');
    f_line = F(x_line, y_line);

    ok_line = ~isnan(f_line);

    figure;
    plot(x_line(ok_line), f_line(ok_line), 'k-', 'LineWidth', 2);
    grid on;
    xlabel('x');
    ylabel('\phi(x, y=0.8)');
    title(sprintf('Profile at y = %.3g, %s', y_sec, fname), 'Interpreter','none');
end

% Calculate conservation of each case - Smith-Hutten problem
clear mass_flow_rate_in mass_flow_rate_out

for(ip = 1:1)%N_problems)
    ip;
    % Set boundary locations
    x_b = 0.0;
    x_b = -1.0;
    x_e = 1;
    y_b = 0;
    y_e = 1;
    
    mass_flow_rate_in(ip) = 0;
    mass_flow_rate_out(ip) = 0;
    mass_flow_rate_in_i(ip) = 0;
    mass_flow_rate_in_j(ip) = 0;
    mass_flow_rate_out_i(ip) = 0;
    mass_flow_rate_out_j(ip) = 0;
    epsilon = 1e-12;
    
    for(i=1:size(A,1))
        % Inlet boundary
        if(A(i,7) == 0 || A(i,7) == 1)
            % The node is on boundary
            if(abs(x(i) - x_b) < epsilon)
                % The node is at x_b
                % Spatial step which corresponds to this node
                h_local = A(i,9);
                % Normal velocity to the boundary
                Vn_local = A(i,5);
                mass_flow_rate_in_i(ip) = mass_flow_rate_in_i(ip) + h_local*Vn_local*f(i);
            end
            
            if(abs(x(i) - x_e) < epsilon)
                % The node is at x_e
                % Spatial step which corresponds to this node
                h_local = A(i,9);
                % Normal velocity to the boundary
                Vn_local = A(i,5);
                mass_flow_rate_out_i(ip) = mass_flow_rate_out_i(ip) + h_local*Vn_local*f(i);
            end
            
            if(abs(y(i) - y_b) < epsilon)
                % The node is at y_b
                % Spatial step which corresponds to this node
                h_local = A(i,8);
                % Normal velocity to the boundary
                Vn_local = A(i,6);
                mass_flow_rate_in_j(ip) = mass_flow_rate_in_j(ip) + h_local*Vn_local*f(i);
            end
            
            if(abs(y(i) - y_e) < epsilon)
                % The node is at y_e
                % Spatial step which corresponds to this node
                h_local = A(i,8);
                % Normal velocity to the boundary
                Vn_local = A(i,6);
                mass_flow_rate_out_j(ip) = mass_flow_rate_out_j(ip) + h_local*Vn_local*f(i);
            end
            
        end
    end
    
end

% mass_flow_rate_in_i
% mass_flow_rate_in_j
% mass_flow_rate_out_i
% mass_flow_rate_out_j

mass_flow_rate_in = mass_flow_rate_in_i + mass_flow_rate_in_j;
mass_flow_rate_out = mass_flow_rate_out_i + mass_flow_rate_out_j;


mass_flow_rate = abs(mass_flow_rate_in - mass_flow_rate_out);
