clc
clear
close all

%% Dipole antenna response
g = @(angle_coord) (cos((pi/2)*cos(angle_coord(:,1))) ./ sin(angle_coord(:,1))); % z-aligned dipole
% g = @(angle_coord) (cos(angle_coord(:,1))); % cosine patch 
% g = @(angle_coord) (1 + sin(angle_coord(:,1)).*cos(angle_coord(:,2))); % cardioid pattern
% g = @(angle_coord) sin(angle_coord(:, 2)).^2 .* ((cos(2 * angle_coord(:,
% 1)))); % hypothetical pattern
%% Learn the spherical Harmonic decomposition (Precompute)
num_pts_theta = 100;
num_pts_phi = 100;
Theta_pts = linspace(pi/100, pi - pi/100, num_pts_theta);
Phi_pts = linspace(0, 2*pi * (1 - 1/num_pts_phi), num_pts_phi);
[Phi_pts, Theta_pts] = meshgrid(Phi_pts, Theta_pts);
Angle_coordinates = [Theta_pts(:) Phi_pts(:)]; % num_pts x 2
num_pts = size(Angle_coordinates, 1);
antenna_response_dipole = g(Angle_coordinates);

deg = 2;
num_func = (deg + 1)^2;

basis_matrix = build_sh_basis(Angle_coordinates, deg);
alpha_coeff = (basis_matrix' * basis_matrix + 1e-5 * eye(num_func)) \ (basis_matrix' * antenna_response_dipole);
alpha_coeff = project_sh_coefficients_real(alpha_coeff, deg);
g_sh_orig = real(basis_matrix * alpha_coeff);

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.05;

M = 2^10; % \sqrt(M) x \sqrt(M) dimensional planar array
N = 2^5; % no. of samples
L = ceil(N); % no. of samples in frequency is 2*L+1
MN = M*N;
fc = 20e9;  % center frequency
c = physconst('LightSpeed');
Ws = 5e9; % to prevent spatial aliasing
fc_tilde = (fc+Ws); % adjustment for spatial aliasing
fc_norm = fc/fc_tilde;
lambda = c/(fc_tilde); % wavelngth
W = 5e9; % bandwidth
fs = 2*W; % sampling frequency
T = 1/fs;

m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;
R = 5*array_aperture; % radius of wrapping sphere

n = [0:N-1]/fs; % temporal sample vectors

%% Spherical mapping 
[X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2); % position of the sensor in the UPA
x_pos_sphere = X_pos(:);
y_pos_sphere = Y_pos(:);
z_pos_sphere = sqrt(R^2 - (x_pos_sphere.^2 + y_pos_sphere.^2))-R;
Z = reshape(z_pos_sphere, size(X_pos));
xyz_pos_sphere = [x_pos_sphere,y_pos_sphere,z_pos_sphere]; % position of the sensors on the Sphere

z_partial_x = -x_pos_sphere./sqrt(R^2 - (x_pos_sphere.^2 + y_pos_sphere.^2)); % partial derivartive wrt x
z_partial_y = -y_pos_sphere./sqrt(R^2 - (x_pos_sphere.^2 + y_pos_sphere.^2)); % partial derivative wrt y
z_partial_z = 1; % partial derivative wrt z
norm_fac = (z_partial_x.^2 + z_partial_y.^2 + z_partial_z.^2).^(0.5); 
norm_vec_conformal = [z_partial_x./norm_fac, z_partial_y./norm_fac, z_partial_z./norm_fac];

%% get all the sensor position in spherical angles
elevation_orientation_conformal = acos(norm_vec_conformal(:,3)); % elevation angle [0,pi]
azimuth_orientation_conformal = mod(atan2(norm_vec_conformal(:,2),norm_vec_conformal(:,1)),2*pi); % azimuth [0,2*pi]

%% construct the antenna response for the look direction
theta_look = pi/3;
phi_look = pi/6;
u_s = [sin(theta_look)*cos(phi_look);sin(theta_look)*sin(phi_look);cos(theta_look)];
psi_look = build_sh_basis([theta_look, phi_look], deg); % spherical harmonics for the look direction
g_planar = g([theta_look, phi_look]); % assuming a planar geometry all sensors share the same normal
g_conformal = zeros(M,1); % different look direction gain for each antenna in conformal wrapping
g_conformal_approx = zeros(M,1); % different look direction gain with spherical harmonic approximation
for i=1:M
    theta_m = elevation_orientation_conformal(i);
    phi_m = azimuth_orientation_conformal(i);
    rot_mat = [cos(phi_m)*cos(theta_m) -sin(phi_m) cos(phi_m)*sin(theta_m);...
           sin(phi_m)*cos(theta_m)  cos(phi_m) sin(phi_m)*sin(theta_m);...
          -sin(theta_m)             0         cos(theta_m)];

    %% True tilted response on the original-frame grid
    u_world_grid = sph_to_cart([theta_look, phi_look]);
    u_body_grid = (rot_mat \ u_world_grid.').';
    Angle_coordinates_body = cart_to_sph(u_body_grid);
    g_conformal(i) = g(Angle_coordinates_body);

    %% Spherical harmonic approx response 
    beta_coeff = rotate_sh_coefficients_active(alpha_coeff, deg, rot_mat);
    g_conformal_approx(i) = real(psi_look * beta_coeff);
end

gain_avg = mean(g_conformal);

%% create basis matrix for beamforming
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
tau_sphere = xyz_pos_sphere*u_s/c;
t_sphere = n - tau_sphere;
t_sphere = t_sphere(:);
demod_phase_sphere = repmat(exp(-1i*2*pi*fc*tau_sphere),N,1);
conformal_response = repmat(g_conformal,N,1);
conformal_response_approx = repmat(g_conformal_approx,N,1);
F_fourier_non_iso_planar = g_planar*(exp(1i*2*pi*t_sphere*freq_samples).*demod_phase_sphere); % basis function planar non-isotropic sensors
F_fourier_non_iso_conformal = (exp(1i*2*pi*t_sphere*freq_samples).*demod_phase_sphere).*conformal_response; % basis function conformal non-isotropic sensors

F_fourier_non_iso_conformal_approx = (exp(1i*2*pi*t_sphere*freq_samples).*demod_phase_sphere).*conformal_response_approx;

Phi_non_iso_planar = ((F_fourier_non_iso_planar'*F_fourier_non_iso_planar + 1e-5*eye(2*L+1))^(-1))*F_fourier_non_iso_planar';
Phi_non_iso_conformal = ((F_fourier_non_iso_conformal'*F_fourier_non_iso_conformal + 1e-5*eye(2*L+1))^(-1))*F_fourier_non_iso_conformal';
Phi_non_iso_conformal_approx = ((F_fourier_non_iso_conformal_approx'*F_fourier_non_iso_conformal_approx + 1e-5*eye(2*L+1))^(-1))*F_fourier_non_iso_conformal_approx';


trials = 4;
SNRs = -30:6:30;
n_sinusoids = 100;
SNR_planar_non_iso = zeros(trials,length(SNRs));
SNR_conformal_non_iso = zeros(trials,length(SNRs));
SNR_conformal_approx_non_iso = zeros(trials,length(SNRs));

psi_nyq = exp(1i*2*pi*n.'*freq_samples);

for ii=1:trials


    for jj = 1:length(SNRs)
        SNR_dB = SNRs(jj); % signal to noise ratio
        % a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2);
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_sphere);
        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        fprintf('Trial: %d, Set SNR: %.2f, Measured SNR: %.2f\n',ii,SNR_dB,SNR_check)

        s_demod = s.*demod_phase_sphere.*conformal_response;
        % s_demod2 = s2.*demod_phase;

        y = s_demod + noise;

        beta_conformal_non_iso = Phi_non_iso_conformal*y;
        beta_planar_non_iso = Phi_non_iso_planar*y;
        beta_conformal_approx_non_iso = Phi_non_iso_conformal_approx*y;

        y_nyq_conformal = psi_nyq*beta_conformal_non_iso;
        y_nyq_conformal_approx = psi_nyq*beta_conformal_approx_non_iso;
        y_nyq_planar = psi_nyq*beta_planar_non_iso;

        s_nyq = sig_gen(a,f,n_sinusoids,n.');

        SNR_planar_non_iso(ii,jj) = norm(s_nyq)/norm(y_nyq_planar-s_nyq);
        SNR_conformal_non_iso(ii,jj) = norm(s_nyq)/norm(s_nyq-y_nyq_conformal);
        SNR_conformal_approx_non_iso(ii,jj) = norm(s_nyq)/norm(s_nyq - y_nyq_conformal_approx);

    end
end

figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal_non_iso)/gain_avg),'-^','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)/gain_avg),'-^','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_planar_non_iso)/gain_avg),'-o','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
legend({'Ideal', 'FBST (Conformal Non-isotropic)','FBST (Conformal Non-isotropic approx)','FBST (Planar Non-isotropic)'},'Location','northwest','Interpreter','latex')



% path = "/Users/nakulsingh/Desktop/GaTech/fast_broadband/Code-FBST/Code/fbst_conformal/Non-isotropic_Antenna/upa_non_isotropic_data/";
% save(path+"cardoiod_0.mat","SNRs","M","SNR_planar_non_iso","SNR_conformal_approx_non_iso","SNR_conformal_non_iso");

%% supporting function

function basis_matrix = build_sh_basis(angle_coord, deg)
% Standard orthonormal complex spherical harmonics (Condon-Shortley phase)
%   Y_l^m(theta,phi) = N_lm P_l^m(cos theta) exp(i m phi)
%   N_lm = sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!)
% This matches the Wigner-D rotation convention.
num_pts = size(angle_coord, 1);
num_func = (deg + 1)^2;
basis_matrix = zeros(num_pts, num_func);
cos_evals = cos(angle_coord(:, 1));
cnt = 0;

for l = 0:deg
    block_len = 2 * l + 1;
    block = zeros(num_pts, block_len);
    P_lm = legendre(l, cos_evals.'); % (l+1) x num_pts, m = 0..l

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

function alpha_real = project_sh_coefficients_real(alpha_coeff, deg)
% Enforce conjugate symmetry so sum_{l,m} alpha_{l,m} Y_l^m is real-valued:
% alpha_{l,-m} = (-1)^m * conj(alpha_{l,m}),  alpha_{l,0} real.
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

function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*f(ii)*(t)));
    X = X + sig;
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

%% coefficient rotation functions 
function beta_coeff = rotate_sh_coefficients_active(alpha_coeff, deg, rot_mat)
% Active pattern rotation: dipole axis follows R, original frame stays fixed.
% g_tilted(u_world) = g_z(R^{-1} u_world) = sum_m beta_m Y_m(u_world)
% Spherical-harmonic addition theorem in this basis ordering gives
%       beta_l = D^l(R) * alpha_l   (NOT D(R^{-1}))
beta_coeff = zeros(size(alpha_coeff));
[euler_alpha, euler_beta, euler_gamma] = rotation_matrix_to_euler_zyz(rot_mat);
cnt = 0;

for l = 0:deg
    block_len = 2 * l + 1;
    idx = cnt + (1:block_len);
    alpha_l = alpha_coeff(idx);

    D_l = wigner_D_matrix(l, euler_alpha, euler_beta, euler_gamma);
    beta_coeff(idx) = D_l * alpha_l;

    cnt = cnt + block_len;
end
end

function D = wigner_D_matrix(l, alpha, beta, gamma)
% Wigner D-matrix D^l_{m',m} for R = R_z(alpha) R_y(beta) R_z(gamma).
% Row index m', column index m (both in {-l,...,l}).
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
% Return ZYZ Euler angles such that R = R_z(alpha) R_y(beta) R_z(gamma).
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

function dmn = wigner_small_d(l, m_prime, m, beta)
% Small Wigner d-matrix element d^l_{m',m}(beta) (real), standard z-y-z convention.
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