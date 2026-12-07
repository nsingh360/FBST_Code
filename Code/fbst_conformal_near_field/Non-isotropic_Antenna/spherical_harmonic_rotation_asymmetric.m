clc
clear
close all

%% Wigner-D rotation test on a NON-phi-symmetric antenna pattern
%
%  Unlike the z-aligned dipole (phi-symmetric), this pattern has explicit
%  cos(2*phi) azimuth dependence before rotation.  After actively tilting
%  the pattern axis to (theta_0, phi_0), we still expand in the ORIGINAL
%  (theta, phi) basis:
%       g_tilted(theta, phi) = sum_k beta_k psi_k(theta, phi)
%  with beta = D(R) alpha.
%
%  Pattern (body / un-tilted frame):
%       g(theta, phi) = sin^2(theta) * cos(2*phi)
%  Peaks in the equatorial plane at phi = 0 and pi; zero at phi = pi/2, 3pi/2.

g = @(angle_coord) sin(angle_coord(:, 1)).^2 .* cos(2 * angle_coord(:, 2));

%% Active rotation: tilt pattern axis to (theta_0, phi_0) in the original frame
theta_0 = pi/6;
phi_0 = pi/5;
rot_mat = [cos(phi_0)*cos(theta_0) -sin(phi_0) cos(phi_0)*sin(theta_0);...
           sin(phi_0)*cos(theta_0)  cos(phi_0) sin(phi_0)*sin(theta_0);...
          -sin(theta_0)             0         cos(theta_0)];

%% Look directions in the original frame
theta_look = pi/3;
phi_look = pi/4;
u_look = [sin(theta_look)*cos(phi_look); sin(theta_look)*sin(phi_look); cos(theta_look)];
angle_body_look = cart_to_sph((rot_mat \ u_look).');

theta_look2 = pi/2.2;
phi_look2 = pi/7;
u_look2 = [sin(theta_look2)*cos(phi_look2); sin(theta_look2)*sin(phi_look2); cos(theta_look2)];
angle_body_look2 = cart_to_sph((rot_mat \ u_look2).');

%% Sampling grid in the original frame
num_pts_theta = 100;
num_pts_phi = 100;
Theta_pts = linspace(pi/100, pi - pi/100, num_pts_theta);
Phi_pts = linspace(0, 2*pi * (1 - 1/num_pts_phi), num_pts_phi);
[Phi_pts, Theta_pts] = meshgrid(Phi_pts, Theta_pts);
Angle_coordinates = [Theta_pts(:) Phi_pts(:)];
num_pts = size(Angle_coordinates, 1);

antenna_response = nan_check_pattern(g(Angle_coordinates));

deg = 2;
num_func = (deg + 1)^2;

basis_matrix = build_sh_basis(Angle_coordinates, deg);
alpha_coeff = (basis_matrix' * basis_matrix + 1e-5 * eye(num_func)) \ ...
              (basis_matrix' * antenna_response);
alpha_coeff = project_sh_coefficients_real(alpha_coeff, deg);

recon_err = norm(antenna_response - real(basis_matrix * alpha_coeff)) / norm(antenna_response);
fprintf("Original asymmetric pattern SH reconstruction error : %.12f\n", recon_err);

fprintf("Original pattern: significant |alpha_{l,m}| with m != 0 expected (l,m):\n");
report_nonzero_coefficients(alpha_coeff, deg);

%% Wigner-D coefficient rotation (active tilt)
beta_coeff = rotate_sh_coefficients_active(alpha_coeff, deg, rot_mat);

fprintf("Tilted pattern nonzero |beta_{l,m}| entries (l,m):\n");
report_nonzero_coefficients(beta_coeff, deg);

%% Evaluate tilted response on ORIGINAL-FRAME grid
g_wigner = real(basis_matrix * beta_coeff);

u_world_grid = sph_to_cart(Angle_coordinates);
u_body_grid = (rot_mat \ u_world_grid.').';
Angle_coordinates_body = cart_to_sph(u_body_grid);
g_true_tilted = nan_check_pattern(g(Angle_coordinates_body));

wigner_err = norm(g_true_tilted - g_wigner) / norm(g_true_tilted);
fprintf("Tilted pattern Wigner evaluation error (original-frame grid) : %.12f\n", wigner_err);

beta_direct = (basis_matrix' * basis_matrix + 1e-5 * eye(num_func)) \ ...
              (basis_matrix' * g_true_tilted);
beta_direct = project_sh_coefficients_real(beta_direct, deg);
direct_coeff_err = norm(beta_coeff - beta_direct) / norm(beta_direct);
fprintf("Coefficient mismatch ||beta_wigner - beta_direct|| / ||beta_direct|| : %.12f\n", direct_coeff_err);

%% Look-direction checks (psi evaluated at ORIGINAL-frame angles)
look_tests = [theta_look phi_look; theta_look2 phi_look2];
look_body = [angle_body_look; angle_body_look2];

for ik = 1:size(look_tests, 1)
    basis_look = build_sh_basis(look_tests(ik, :), deg);
    g_true_look = nan_check_pattern(g(look_body(ik, :)));
    g_wigner_look = real(basis_look * beta_coeff);
    g_orig_look = real(basis_look * alpha_coeff);
    g_direct_look = real(basis_look * beta_direct);

    fprintf("Look %d (theta,phi)=(%.2f,%.2f) deg:\n", ik, ...
        rad2deg(look_tests(ik, 1)), rad2deg(look_tests(ik, 2)));
    fprintf("  original alpha vs true (un-tilted at body angles) : abs %.4e rel %.4e\n", ...
        abs(g_orig_look - g_true_look), abs(g_orig_look - g_true_look) / max(abs(g_true_look), 1e-12));
    fprintf("  tilted beta*psi vs true                           : abs %.4e rel %.4e\n", ...
        abs(g_true_look - g_wigner_look), abs(g_true_look - g_wigner_look) / max(abs(g_true_look), 1e-12));
    fprintf("  tilted direct-SH vs true                        : abs %.4e rel %.4e\n", ...
        abs(g_true_look - g_direct_look), abs(g_true_look - g_direct_look) / max(abs(g_true_look), 1e-12));
end

%% Visualization
g_wigner_grid = reshape(g_wigner, num_pts_theta, num_pts_phi);
g_true_grid = reshape(g_true_tilted, num_pts_theta, num_pts_phi);
g_orig_grid = reshape(antenna_response, num_pts_theta, num_pts_phi);

figure('Name', '3D antenna response before and after rotation');
subplot(1, 2, 1);
plot_antenna_response_3d(Theta_pts, Phi_pts, g_orig_grid, ...
    'Before rotation: \sin^2(\theta)\cos(2\phi)', eye(3), 0, 0);
subplot(1, 2, 2);
plot_antenna_response_3d(Theta_pts, Phi_pts, g_true_grid, ...
    'After rotation: tilted pattern (ground truth)', rot_mat, theta_0, phi_0);

figure('Name', '3D tilted pattern: ground truth vs Wigner');
subplot(1, 2, 1);
plot_antenna_response_3d(Theta_pts, Phi_pts, g_true_grid, ...
    'Tilted pattern (ground truth)', rot_mat, theta_0, phi_0);
subplot(1, 2, 2);
plot_antenna_response_3d(Theta_pts, Phi_pts, g_wigner_grid, ...
    'Tilted pattern (Wigner \Sigma \beta_k \psi_k)', rot_mat, theta_0, phi_0);

figure('Name', 'Asymmetric pattern: original vs tilted');
subplot(1, 3, 1);
imagesc(rad2deg(Phi_pts(1, :)), rad2deg(Theta_pts(:, 1)), g_orig_grid);
axis xy; colorbar;
xlabel('\phi (deg)'); ylabel('\theta (deg)');
title('Original g(\theta,\phi)');

subplot(1, 3, 2);
imagesc(rad2deg(Phi_pts(1, :)), rad2deg(Theta_pts(:, 1)), g_true_grid);
axis xy; colorbar;
xlabel('\phi (deg)'); ylabel('\theta (deg)');
title('Tilted ground truth');

subplot(1, 3, 3);
imagesc(rad2deg(Phi_pts(1, :)), rad2deg(Theta_pts(:, 1)), g_wigner_grid);
axis xy; colorbar;
xlabel('\phi (deg)'); ylabel('\theta (deg)');
title('Tilted Wigner: \Sigma \beta_k \psi_k');

figure('Name', 'Asymmetric tilted reconstruction error');
err_grid = reshape(abs(g_true_tilted - g_wigner), num_pts_theta, num_pts_phi);
imagesc(rad2deg(Phi_pts(1, :)), rad2deg(Theta_pts(:, 1)), err_grid);
axis xy; colorbar;
xlabel('\phi (deg)'); ylabel('\theta (deg)');
title('|ground truth - Wigner|');
hold on;
plot(rad2deg(phi_0), rad2deg(theta_0), 'w+', 'MarkerSize', 12, 'LineWidth', 2);
hold off;

figure('Name', 'Equatorial cut theta = pi/2');
eq_mask = abs(Angle_coordinates(:, 1) - pi/2) < (pi / num_pts_theta);
phi_cut = Angle_coordinates(eq_mask, 2);
[~, ord] = sort(phi_cut);
phi_cut = phi_cut(ord);
g_orig_cut = antenna_response(eq_mask); g_orig_cut = g_orig_cut(ord);
g_true_cut = g_true_tilted(eq_mask); g_true_cut = g_true_cut(ord);
g_wigner_cut = g_wigner(eq_mask); g_wigner_cut = g_wigner_cut(ord);
plot(rad2deg(phi_cut), g_orig_cut, 'LineWidth', 1.5); hold on;
plot(rad2deg(phi_cut), g_true_cut, '--', 'LineWidth', 1.5);
plot(rad2deg(phi_cut), g_wigner_cut, ':', 'LineWidth', 1.5);
grid on; xlabel('\phi (deg)'); ylabel('g');
legend('Original', 'Tilted true', 'Tilted Wigner', 'Location', 'best');
title(sprintf('Equatorial cut, deg = %d', deg));

%% Supporting functions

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

function g = nan_check_pattern(g_in)
g_in(~isfinite(g_in)) = 0;
g = g_in;
end

function report_nonzero_coefficients(alpha_coeff, deg)
tol = 1e-8 * max(abs(alpha_coeff));
cnt = 0;
for l = 0:deg
    block_len = 2 * l + 1;
    idx = cnt + (1:block_len);
    alpha_l = alpha_coeff(idx);
    for im = 1:block_len
        m = im - l - 1;
        if abs(alpha_l(im)) > tol
            fprintf("  l = %d, m = %+d : |alpha| = %.6e\n", l, m, abs(alpha_l(im)));
        end
    end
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
