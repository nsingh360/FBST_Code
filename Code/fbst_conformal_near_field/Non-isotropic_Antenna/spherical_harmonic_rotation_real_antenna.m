clc
clear
close all

%% Spherical harmonic rotation for a REAL asymmetric antenna pattern
%
%  Loads a measured/simulated pattern from Antenna Toolbox (offset-fed patch)
%  saved by generate_asymmetric_antenna_response.m.
%
%  All spherical-harmonic expansions use the ORIGINAL (fixed) frame angles
%  (theta, phi).  Active rotation tilts the antenna axis to (theta_0, phi_0):
%       g_tilted(theta, phi) = sum_k beta_k psi_k(theta, phi)
%  with beta = D(R) alpha.
%
%  Run generate_asymmetric_antenna_response.m once before this script.

data_file = 'asymmetric_antenna_response.mat';
if ~isfile(data_file)
    error(['Missing %s. Run generate_asymmetric_antenna_response.m first ', ...
        '(requires Antenna Toolbox).'], data_file);
end

pattern_data = load(data_file);
theta_data = pattern_data.theta_grid;
phi_data = pattern_data.phi_grid;
g_field_data = pattern_data.g_field;
freq = pattern_data.freq;

if isfield(pattern_data, 'antenna_type')
    antenna_label = pattern_data.antenna_type;
else
    antenna_label = 'real antenna';
end

fprintf('Loaded pattern: %s at %.3f GHz\n', antenna_label, freq / 1e9);

%% Active rotation parameters (original frame)
theta_0 = pi / 6;
phi_0 = pi / 5;
rot_mat = [cos(phi_0)*cos(theta_0) -sin(phi_0) cos(phi_0)*sin(theta_0);...
           sin(phi_0)*cos(theta_0)  cos(phi_0) sin(phi_0)*sin(theta_0);...
          -sin(theta_0)             0         cos(theta_0)];

%% Sampling grid in the original frame
num_pts_theta = 100;
num_pts_phi = 100;
Theta_pts = linspace(pi/100, pi - pi/100, num_pts_theta);
Phi_pts = linspace(0, 2*pi * (1 - 1/num_pts_phi), num_pts_phi);
[Phi_pts, Theta_pts] = meshgrid(Phi_pts, Theta_pts);
Angle_coordinates = [Theta_pts(:) Phi_pts(:)];
num_pts = size(Angle_coordinates, 1);

%% True antenna response on the analysis grid (body / un-tilted frame)
antenna_response = evaluate_pattern_grid(Angle_coordinates, ...
    theta_data, phi_data, g_field_data);
antenna_response = sanitize_pattern(antenna_response);

deg = 12;
num_func = (deg + 1)^2;

basis_matrix = build_sh_basis(Angle_coordinates, deg);
alpha_coeff = (basis_matrix' * basis_matrix + 1e-5 * eye(num_func)) \ ...
              (basis_matrix' * antenna_response);
alpha_coeff = project_sh_coefficients_real(alpha_coeff, deg);
g_sh_orig = real(basis_matrix * alpha_coeff);

%% Wigner-D rotation: beta = D(R) alpha
beta_coeff = rotate_sh_coefficients_active(alpha_coeff, deg, rot_mat);
g_sh_tilted = real(basis_matrix * beta_coeff);

%% True tilted response on the original-frame grid
u_world_grid = sph_to_cart(Angle_coordinates);
u_body_grid = (rot_mat \ u_world_grid.').';
Angle_coordinates_body = cart_to_sph(u_body_grid);
g_true_tilted = evaluate_pattern_grid(Angle_coordinates_body, ...
    theta_data, phi_data, g_field_data);
g_true_tilted = sanitize_pattern(g_true_tilted);

%% Error metrics (relative L2 on the original-frame grid)
recon_err_orig = norm(antenna_response - g_sh_orig) / norm(antenna_response);
recon_err_tilted = norm(g_true_tilted - g_sh_tilted) / norm(g_true_tilted);

fprintf('\n--- Error metrics (original frame) ---\n');
fprintf('Pre-rotation  : ||g_true - SH(alpha)|| / ||g_true||           = %.12f\n', recon_err_orig);
fprintf('Post-rotation : ||g_true_tilted - SH(beta)|| / ||g_true_tilted|| = %.12f\n', recon_err_tilted);
fprintf('SH degree deg = %d (increase if errors are large)\n', deg);

%% Reshape for plotting
g_orig_grid = reshape(antenna_response, num_pts_theta, num_pts_phi);
g_true_tilted_grid = reshape(g_true_tilted, num_pts_theta, num_pts_phi);
g_sh_orig_grid = reshape(g_sh_orig, num_pts_theta, num_pts_phi);
g_sh_tilted_grid = reshape(g_sh_tilted, num_pts_theta, num_pts_phi);

%% 3D plots: true pattern before and after rotation
figure('Name', 'Real antenna: true response before and after rotation');
subplot(1, 2, 1);
plot_antenna_response_3d(Theta_pts, Phi_pts, g_orig_grid, ...
    sprintf('Before rotation: %s (true)', antenna_label), eye(3), 0, 0);
subplot(1, 2, 2);
plot_antenna_response_3d(Theta_pts, Phi_pts, g_true_tilted_grid, ...
    'After rotation: true tilted pattern', rot_mat, theta_0, phi_0);

%% 3D plots: SH approximation before and after rotation (original frame)
figure('Name', 'Real antenna: SH approximation before and after rotation');
subplot(1, 2, 1);
plot_antenna_response_3d(Theta_pts, Phi_pts, g_sh_orig_grid, ...
    sprintf('Before rotation: SH fit (deg=%d)', deg), eye(3), 0, 0);
subplot(1, 2, 2);
plot_antenna_response_3d(Theta_pts, Phi_pts, g_sh_tilted_grid, ...
    sprintf('After rotation: Wigner SH (deg=%d)', deg), rot_mat, theta_0, phi_0);

%% Supporting functions

function g = evaluate_pattern_grid(angle_coord, theta_grid, phi_grid, g_field)
% Interpolate stored pattern onto arbitrary (theta, phi) samples.
theta_q = angle_coord(:, 1);
phi_q = angle_coord(:, 2);
phi_q = mod(phi_q, 2 * pi);

g = interp2(phi_grid, theta_grid, g_field, phi_q, theta_q, 'linear', 0);
end

function g = sanitize_pattern(g_in)
g_in(~isfinite(g_in)) = 0;
g = max(g_in, 0);
end

function basis_matrix = build_sh_basis(angle_coord, deg)
num_pts = size(angle_coord, 1);
num_func = (deg + 1)^2;
basis_matrix = zeros(num_pts, num_func);
cos_evals = cos(angle_coord(:, 1));
cnt = 0;

for l = 0:deg
    block_len = 2 * l + 1;
    block = zeros(num_pts, block_len);
    P_lm = legendre(l, cos_evals.');

    for m = 0:l
        n_lm = sqrt((2 * l + 1) / (4 * pi) * factorial(l - m) / factorial(l + m));
        block(:, l + m + 1) = n_lm * P_lm(m + 1, :).' .* exp(1i * m * angle_coord(:, 2));
    end

    for m = 1:l
        block(:, l - m + 1) = (-1)^m * conj(block(:, l + m + 1));
    end

    basis_matrix(:, cnt + (1:block_len)) = block;
    cnt = cnt + block_len;
end
end

function beta_coeff = rotate_sh_coefficients_active(alpha_coeff, deg, rot_mat)
beta_coeff = zeros(size(alpha_coeff));
[euler_alpha, euler_beta, euler_gamma] = rotation_matrix_to_euler_zyz(rot_mat);
cnt = 0;

for l = 0:deg
    block_len = 2 * l + 1;
    idx = cnt + (1:block_len);
    D_l = wigner_D_matrix(l, euler_alpha, euler_beta, euler_gamma);
    beta_coeff(idx) = D_l * alpha_coeff(idx);
    cnt = cnt + block_len;
end
end

function D = wigner_D_matrix(l, alpha, beta, gamma)
mvals = (-l:l).';
nvals = (-l:l);
D = zeros(2 * l + 1);

for im = 1:(2 * l + 1)
    m_prime = mvals(im);
    for in = 1:(2 * l + 1)
        m = nvals(in);
        D(im, in) = exp(-1i * m_prime * alpha) * ...
            wigner_small_d(l, m_prime, m, beta) * exp(-1i * m * gamma);
    end
end
end

function [alpha, beta, gamma] = rotation_matrix_to_euler_zyz(R)
tol = 1e-12;
beta = acos(max(min(R(3, 3), 1), -1));

if abs(sin(beta)) < tol
    alpha = 0;
    gamma = atan2(-R(1, 2), R(1, 1));
else
    alpha = atan2(R(2, 3), R(1, 3));
    gamma = atan2(R(3, 2), -R(3, 1));
end

if alpha < 0
    alpha = alpha + 2 * pi;
end
if gamma < 0
    gamma = gamma + 2 * pi;
end
end

function u = sph_to_cart(angle_coord)
theta = angle_coord(:, 1);
phi = angle_coord(:, 2);
u = [sin(theta) .* cos(phi), sin(theta) .* sin(phi), cos(theta)];
end

function angle_coord = cart_to_sph(u)
u = u ./ vecnorm(u, 2, 2);
theta = acos(max(min(u(:, 3), 1), -1));
phi = atan2(u(:, 2), u(:, 1));
phi(phi < 0) = phi(phi < 0) + 2 * pi;
angle_coord = [theta phi];
end

function alpha_real = project_sh_coefficients_real(alpha_coeff, deg)
alpha_real = alpha_coeff;
cnt = 0;

for l = 0:deg
    block_len = 2 * l + 1;
    idx = cnt + (1:block_len);
    alpha_l = alpha_real(idx);
    alpha_l(l + 1) = real(alpha_l(l + 1));

    for m = 1:l
        idx_pos = l + m + 1;
        idx_neg = l - m + 1;
        alpha_avg = 0.5 * (alpha_l(idx_pos) + (-1)^m * conj(alpha_l(idx_neg)));
        alpha_l(idx_pos) = alpha_avg;
        alpha_l(idx_neg) = (-1)^m * conj(alpha_avg);
    end

    alpha_real(idx) = alpha_l;
    cnt = cnt + block_len;
end
end

function dmn = wigner_small_d(l, m_prime, m, beta)
prefactor = sqrt(factorial(l + m_prime) * factorial(l - m_prime) * ...
    factorial(l + m) * factorial(l - m));

dmn = 0;
smin = max(0, m - m_prime);
smax = min(l + m, l - m_prime);

for s = smin:smax
    denom = factorial(l + m - s) * factorial(s) * ...
        factorial(m_prime - m + s) * factorial(l - m_prime - s);

    dmn = dmn + (-1)^(m_prime - m + s) * prefactor / denom * ...
        (cos(beta / 2))^(2 * l + m - m_prime - 2 * s) * ...
        (sin(beta / 2))^(m_prime - m + 2 * s);
end
end

function plot_antenna_response_3d(Theta_pts, Phi_pts, pattern_grid, plot_title, rot_mat, theta_0, phi_0)
pattern_grid = max(pattern_grid, 0);
peak = max(pattern_grid(:));
if peak < 1e-12
    r_scale = ones(size(pattern_grid));
else
    r_scale = pattern_grid / peak;
end

X = r_scale .* sin(Theta_pts) .* cos(Phi_pts);
Y = r_scale .* sin(Theta_pts) .* sin(Phi_pts);
Z = r_scale .* cos(Theta_pts);

surf(X, Y, Z, pattern_grid, 'EdgeColor', 'none');
axis equal; grid on;
xlabel('x'); ylabel('y'); zlabel('z');
title(plot_title);
colorbar;
camlight headlight;
lighting gouraud;
view(135, 25);

if nargin >= 5 && ~isempty(rot_mat)
    hold on;
    u_axis = rot_mat * [0; 0; 1];
    quiver3(0, 0, 0, u_axis(1), u_axis(2), u_axis(3), 1.1, ...
        'LineWidth', 2, 'Color', 'k', 'MaxHeadSize', 0.4);
    plot3(u_axis(1), u_axis(2), u_axis(3), 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 6);
    if nargin >= 7
        text(u_axis(1), u_axis(2), u_axis(3), ...
            sprintf('  (\\theta_0,%\\phi_0)=(%.0f^\\circ,%.0f^\\circ)', ...
            rad2deg(theta_0), rad2deg(phi_0)), 'FontSize', 9);
    end
    hold off;
end
end
