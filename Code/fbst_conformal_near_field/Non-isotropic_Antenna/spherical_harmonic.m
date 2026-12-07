clc
clear
close all

%% This script is just for testing the spherical harmonic decomposition for antenna response

g = @(theta) (cos((pi/2)*cos(theta))./sin(theta)); % 
cos_func = @(theta) cos(theta);

%% sample points for theta 
num_pts = 100;
Theta_pts = linspace(pi/1000,pi-pi/1000,num_pts);

antenna_response = g(Theta_pts).'; % vector to reconstruct
antenna_response_dipole = nan_check_dipole(antenna_response);

deg = 12; % maximum degree of the legendre decomposition {0,1,2,...,deg}, total of deg+1 degrees
num_func = (deg+1)*(deg+2)/2;

basis_matrix = zeros(num_pts,num_func);
cnt=0;
for i=1:deg+1

    deg_curr = i-1;
    order_curr = deg_curr+1;
    temp_var = legendre(deg_curr,cos_func(Theta_pts),"norm").'; % matrix of dim num_pts x order_curr
    basis_matrix(:, cnt + (1:order_curr)) = temp_var; 
    cnt = cnt + order_curr;

end

alpha_coeff = (basis_matrix'*basis_matrix + 1e-5*eye(num_func))\(basis_matrix'*antenna_response_dipole);

fprintf("Reconstruction error : %.12f\n",norm(antenna_response_dipole - basis_matrix*alpha_coeff)/norm(antenna_response_dipole));


% supporting function

function [g] = nan_check_dipole(g_in)
    g_in(~isfinite(g_in))=0;
    g = g_in;
end