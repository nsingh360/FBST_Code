clear
clc
close all


%% set random number generator seed
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.05;

M = 2^12; % \sqrt(M) x \sqrt(M) dimensional planar array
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
[X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
x_pos_n = X_pos(:);
y_pos_n = Y_pos(:);
sensor_coord = [x_pos_n y_pos_n zeros(M,1)];
s_vec_norm = x_pos_n.^2 + y_pos_n.^2;

[X_mesh, Y_mesh] = meshgrid(m,m);
x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions

array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;
n = [0:N-1]/fs; % temporal sample vectors

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;

I = 1; % no. of sources

source_coords = zeros(I,3); % theta, phi and R
source_pos = zeros(I,3); % source position in xyz coordinate
tau_source_true = zeros(M,I); % source delays true spherical model
tau_source_fresnel = zeros(M,I); % source delays fresnel approximation
for i=1:I
    source_coords(i,1) = pi/3;
    if i==1
        source_coords(i,2) = pi/4;
        source_coords(i,3) = array_aperture/2;
    else
        source_coords(i,2) = 3*pi/4;
        source_coords(i,3) = array_aperture/2;
    end
    theta = source_coords(i,1);
    phi = source_coords(i,2);
    R = source_coords(i,3);
    u_s = sin(theta)*[cos(phi);sin(phi)];
    source_pos(i,:) = R*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
    tau_source_true(:,i) = flip(vecnorm(sensor_coord-(source_pos(i,:)),2,2)/c - R/c);
    tau_source_fresnel(:,i) = x_pos*u_s/c + s_vec_norm/(2*R*c) -((x_pos*u_s).^2)/(2*R*c);
end

theta_sweep = source_coords(:,1);%linspace(0,pi/2,M/2); % elevation sweep
phi_sweep = source_coords(:,2);%linspace(-pi,pi,M/2); % azimuth sweep
R_sweep = linspace(0,2*array_aperture,100); % range sweep

%% generated random source signal according to true delay statistics
n_sinusoids = 100;
SNR_dB = 30;
SIR_dB = [0, 0]; % assuming first signal is source
y_signal = zeros(MN,1);
for i=1:I
    tau_i = tau_source_fresnel(:,i);
    t_i = n - tau_i;
    t_i = t_i(:);
    a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
    f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
    demod_phase = repmat(exp(-1i*2*pi*fc*tau_i),N,1);
    s = sig_gen(a,f,n_sinusoids,t_i).*demod_phase;
    if i==1
        s = s/norm(s);
    else
        s = (10^(-SIR_dB(i-1)/20))*s/norm(s);
    end
    y_signal = y_signal + s;
end
sigma = (1/sqrt(MN))*10^(-SNR_dB/20);
noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
y_signal = y_signal + noise;

%% create beam vectors
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;

% beam_vectors_sweep = zeros(length(freq_samples),length(theta_sweep),length(phi_sweep),length(R_sweep));
net_coors = length(theta_sweep)*length(phi_sweep)*length(R_sweep);
x_val = zeros(net_coors,1);
y_val = zeros(net_coors,1);
z_val = zeros(net_coors,1);
func_val = zeros(net_coors,1);
cnt = 1;
for i = 1:length(theta_sweep)
    for j = 1:length(phi_sweep)
        for k = 1:length(R_sweep)

            theta_i = theta_sweep(i);
            phi_j = phi_sweep(j);
            R_k = R_sweep(k);
            fprintf("Theta: %.2f, Phi: %.2f, R: %.2f\n",theta_i,phi_j,R_k);
            u_s_ijk = sin(theta_i)*[cos(phi_j);sin(phi_j)];
            tau_curr = x_pos*u_s_ijk/c + s_vec_norm/(2*R_k*c) -((x_pos*u_s_ijk).^2)/(2*R_k*c);
            t_curr = n - tau_curr;
            t_curr = t_curr(:);
            demod_phase_curr = repmat(exp(-1i*2*pi*fc*tau_curr),N,1);
            % create basis 
            F_fresnel = exp(1i*2*pi*t_curr*freq_samples).*demod_phase_curr;
            func_val(cnt)  = norm(F_fresnel'*y_signal);
            x_val(cnt)  = R_k*sin(theta_i)*cos(phi_j);
            y_val(cnt)  = R_k*sin(theta_i)*sin(phi_j);
            z_val(cnt)  = R_k*cos(theta_i);
            cnt = cnt + 1;
        end
    end
end

f_db = db(func_val/max(func_val));
% mask = f_db > -10;
% plot
scatter3(x_val, y_val, z_val, 50, f_db, 'filled')
hold on
scatter3(source_pos(:,1),source_pos(:,2),source_pos(:,3),400,'r','Marker','x');
colorbar








%% supporting function
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end
