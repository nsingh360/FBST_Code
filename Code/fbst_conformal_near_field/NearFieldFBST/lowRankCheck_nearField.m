clear
clc
close all

%% 1) Adjust for spatial aliasing (fc change) (Done)
%% 2) Adjust for negative indices (only for K) (-B to B) (Done)
%% 3) Adjust for negative elevation angle (TODO)

%% NOTE: K is associated with sin(phi) and J with cos(phi) 
%% therefore for sampling phi in [-pi/2,pi/2] J always need to be positive.

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.05;

M = 2^12; % \sqrt(M) x \sqrt(M) dimensional planar array
N = 2^3; % no. of samples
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
R = 2*array_aperture; % radius of wrapping sphere

n = [0:N-1]/fs; % temporal sample vectors

%% look directions and matrices
theta_look = linspace(0,pi/2,2^3);
phi_look = linspace(-pi,pi,2^3);
[theta_mesh,phi_mesh] = meshgrid(theta_look,phi_look);
Thetas = theta_mesh(:);
Phis = phi_mesh(:);
% 
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
% F_fourier_near_field_approx = zeros(length(Thetas),length(freq_samples),MN);
F_fourier_near_field_true = zeros(length(Thetas),length(freq_samples),MN);
F_fourier_planar = zeros(length(Thetas),length(freq_samples),MN);

Lt = zeros(length(Thetas),length(freq_samples),M);

for i=1:length(Thetas)
    theta = Thetas(i);
    phi = Phis(i);


    %% approximate delays (planar array approx)
    [X_mesh, Y_mesh] = meshgrid(m,m);
    x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
    u_s = sin(theta)*[cos(phi);sin(phi)]; % normal vector for determining delays
    tau = x_pos*u_s/c; % relative delays to phase centermi
    t_array = n-tau; % delays across array and time
    t = t_array(:); %
    demod_phase = repmat(exp(-1i*2*pi*fc*tau),N,1);
    aa = exp(1i*2*pi*t*freq_samples).*demod_phase;
    F_fourier_planar(i,:,:) = (aa)';
    clear demod_phase X_mesh Y_mesh aa

    %% direct near field computation 
    x_m_term = sin(theta)^2*cos(phi)^2*(x_pos(:,1).^2)/(2*R*c);
    y_m_term = sin(theta)^2*sin(phi)^2*(x_pos(:,2).^2)/(2*R*c);
    xy_m_term = sin(theta)^2*cos(phi)*sin(phi)*(x_pos(:,1).*x_pos(:,2))/(R*c);
    L_low_rank = (exp(-1i*2*pi*x_m_term*(freq_samples+fc))).*(exp(-1i*2*pi*y_m_term*(freq_samples+fc)))...
        .*(exp(-1i*2*pi*xy_m_term*(freq_samples+fc)));
    Lt(i,:,:) = L_low_rank.';


    %% near field delay configuration (assuming fresnel approximation)
    [X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
    x_pos_n = X_pos(:);
    y_pos_n = Y_pos(:);
    s_vec_norm = x_pos_n.^2 + y_pos_n.^2;
    tau_fresnel_approx = -((x_pos*u_s).^2)/(2*R*c);
    tau_near_field = tau - tau_fresnel_approx;
    t_near_field = n - tau_near_field;
    t_near_field = t_near_field(:);
    demod_phase_near_field = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);
    F_fourier_near_field_true(i,:,:) = (exp(1i*2*pi*t_near_field*freq_samples).*demod_phase_near_field)';
    clear s_vec_norm demod_phase_near_field x_pos_n y_pos_n X_pos Y_pos x_pos

    % %% near field delay configuration (making simplification)
    % [X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
    % x_pos_n = X_pos(:);
    % y_pos_n = Y_pos(:);
    % s_vec_norm = x_pos_n.^2 + y_pos_n.^2;
    % tau_fresnel_approx = (s_vec_norm)/(2*R*c)- (s_vec_norm).*(sin(theta)^2)/(4*R*c);
    % tau_near_field = tau - tau_fresnel_approx;
    % t_near_field = n - tau_near_field;
    % t_near_field = t_near_field(:);
    % demod_phase_near_field = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);
    % F_fourier_near_field_approx(i,:,:) = (exp(1i*2*pi*t_near_field*freq_samples).*demod_phase_near_field)';
end

F_fourier_near_field_true = reshape(permute(F_fourier_near_field_true, [1 2 3]), length(Thetas)*length(freq_samples), MN);
% F_fourier_near_field_approx = reshape(permute(F_fourier_near_field_approx, [1 2 3]), length(Thetas)*length(freq_samples), MN);
F_fourier_planar = reshape(permute(F_fourier_planar, [1 2 3]), length(Thetas)*length(freq_samples), MN);

Lt = reshape(Lt,length(Thetas)*length(freq_samples),M);

F_diff = F_fourier_planar - F_fourier_near_field_true;
F_d = F_fourier_near_field_true./F_fourier_planar;
% 
rank_s = 6;
[Ud,Sd,Vd] = svds(F_d,rank_s);
clear F_diff 

F_approx_sphere = zeros(length(Thetas)*length(freq_samples), MN);
for r=1:rank_s
    Ur = Ud(:,r);
    Vr = Vd(:,r);
    F_approx_sphere = F_approx_sphere + Sd(r,r)*diag(Ur)*F_fourier_planar*diag(Vr');
end

