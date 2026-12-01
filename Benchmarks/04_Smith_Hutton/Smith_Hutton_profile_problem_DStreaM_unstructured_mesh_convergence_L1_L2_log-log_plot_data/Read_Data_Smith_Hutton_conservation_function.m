% SPDX-License-Identifier: MIT
% Copyright (c) 2025 Kiril St. Shterev
% Reference: https://doi.org/10.3390/math14030389
function [mass_flow_rate hx] = Read_Data_Smith_Hutton_conservation_unstructured_function(fi_fname,u_fname,v_fname,x_fname,y_fname)
% % Step profilr
% Receive:
% fi_fname = 'fi.rC_1.Nx_21.Ny_11.txt';
% u_fname = 'u.rC_1.Nx_21.Ny_11.txt';
% v_fname = 'v.rC_1.Nx_21.Ny_11.txt';
% x_fname = 'x.rC_1.Nx_21.Ny_11.txt';
% y_fname = 'y.rC_1.Nx_21.Ny_11.txt';
%
% Return is mass conservation

% Set boundaries of computational domain
x_b=-1;
x_e= 1;
y_b= 0;
y_e= 1;
% samll value when chech coordinates
epsilon_coordinates=1e-12;

%Read data
phi = textread(fi_fname);
u   = textread(u_fname);
v   = textread(v_fname);
x   = textread(x_fname);
y   = textread(y_fname);

Nx = length(x);
Ny = length(y);
%% Calculate conservation of each case
clear hx hy mass_flow_rate_in mass_flow_rate_out

x_b = -1;
x_e =  1;
y_b =  0;
y_e =  1;

hx = x(3) - x(2);
hy = y(3) - y(2);
% y(j_plot);
    
mass_flow_rate_in = 0;
mass_flow_rate_out = 0;

% Inlet boundary
i_beg1 = find(x_b<x,1);%1
i_end1 = find(0<x,1) - 1;%floor(Nx/2);
% Outlet boundary
i_beg2 = i_end1 + 1;
i_end2 = find(x_e<x,1) - 1;%Nx - 1;

j_check = find(y_b<y,1) - 1;%1;

% Calculate inflow: sum of left and bottom boundaries
j = j_check;
for i = i_beg1:i_end1
    mass_flow_rate_in = mass_flow_rate_in + hx*v(i,j)*phi(i,j);
%     mass_flow_rate_in = mass_flow_rate_in + hx*phi(i,j);
end

% Calculate outflow: sum of right and top boundaries
j = j_check;
for i = i_beg2:i_end2
    mass_flow_rate_out = mass_flow_rate_out + hx*v(i,j)*phi(i,j);
%     mass_flow_rate_out = mass_flow_rate_out + hx*phi(i,j);
end
    
mass_flow_rate_in;
mass_flow_rate_out;

mass_flow_rate = abs(mass_flow_rate_out + mass_flow_rate_in);
