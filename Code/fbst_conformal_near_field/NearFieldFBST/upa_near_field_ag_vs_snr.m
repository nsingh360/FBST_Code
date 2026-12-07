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

M = 2^6; % \sqrt(M) x \sqrt(M) dimensional planar array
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
R = 2*array_aperture; % radius of wrapping sphere

n = [0:N-1]/fs; % temporal sample vectors
theta = pi/2;
phi = pi/2;

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;

%% planar approximation
[X_mesh, Y_mesh] = meshgrid(m,m);
x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
u_s = sin(theta)*[cos(phi);sin(phi)]; % normal vector for determining delays
tau = x_pos*u_s/c; % relative delays to phase centermi
t_planar = n - tau;
t_planar = t_planar(:);
demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);
F_basis_planar = exp(1i*2*pi*t_planar*freq_samples).*demod_phase_planar;
Phi_planar = ((F_basis_planar'*F_basis_planar + delta*eye(2*L+1))^(-1))*F_basis_planar';

%% near field delay configuration (assuming fresnel approximation)
[X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
x_pos_n = X_pos(:);
y_pos_n = Y_pos(:);
s_vec_norm = x_pos_n.^2 + y_pos_n.^2;
tau_fresnel_approx = s_vec_norm/(2*R*c) -((x_pos*u_s).^2)/(2*R*c);
tau_near_field = tau + tau_fresnel_approx;
t_near_field = n - tau_near_field;
t_near_field = t_near_field(:);
demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);
F_basis_fresnel = exp(1i*2*pi*t_near_field*freq_samples).*demod_phase_fresnel;
Phi_fresnel = ((F_basis_fresnel'*F_basis_fresnel + delta*eye(2*L+1))^(-1))*F_basis_fresnel';

%% true delay configuration (assuming perfect spherical wave)
sensor_coord = [x_pos_n y_pos_n zeros(M,1)];
source_coord = R*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
tau_spherical = flip(vecnorm(sensor_coord-(source_coord.'),2,2)/c - R/c);
t_spherical = n - tau_spherical;
t_spherical = t_spherical(:);
demod_phase_spherical = repmat(exp(-1i*2*pi*fc*tau_spherical),N,1);
F_basis_spherical = exp(1i*2*pi*t_spherical*freq_samples).*demod_phase_spherical;
Phi_spherical = ((F_basis_spherical'*F_basis_spherical + delta*eye(2*L+1))^(-1))*F_basis_spherical';

%% error bounds for fresnel and planar wave
x_m_max = array_aperture/2;
delta_max_planar = x_m_max^2/(2*R*c) + (x_m_max^2 + 2*R*x_m_max)^2/(8*R*R*R*c);
delta_max_fresnel = x_m_max^4/(8*(R^3)*c) + (x_m_max^3)/(2*R*R*c) + (x_m_max^2 + R*x_m_max).^3/(16*(R^5)*c);
error_planar = 4*(sin(pi*(fc+exp_fac*W)*delta_max_planar))^2;
error_fresnel = 4*(sin(pi*(fc+exp_fac*W)*delta_max_fresnel))^2;


%% low rank approximation
F_d = F_basis_fresnel./F_basis_planar;
% 
rank_s = 1;
[Ud,Sd,Vd] = svds(F_d,rank_s);
clear F_diff 

F_approx_sphere = zeros(MN,2*L+1);
for r=1:rank_s
    Ur = Ud(:,r);
    Vr = Vd(:,r);
    F_approx_sphere = F_approx_sphere + Sd(r,r)*diag(Ur)*F_basis_planar*diag(Vr');
end
Phi_approx = ((F_approx_sphere'*F_approx_sphere + delta*eye(2*L+1))^(-1))*F_approx_sphere';


%% equispaced sampled basis matrix
t_nyq = [0:N-1]/fs; % nyquist samples for testing
psi = exp(1i*2*pi*t_nyq'*freq_samples);

n_sinusoids = 100;
SNRs = -30:6:30;
trials = 5;
SNR_planar = zeros(trials, length(SNRs));
SNR_fresnel = zeros(trials, length(SNRs));
SNR_spherical = zeros(trials, length(SNRs));
SNR_approx = zeros(trials, length(SNRs));

for ii = 1:trials
    for jj = 1:length(SNRs)

        SNR_dB = SNRs(jj); % signal to noise ratio
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_spherical);
        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        fprintf('Trial: %d, Set SNR: %.2f, Measured SNR: %.2f\n',ii,SNR_dB,SNR_check)

        s_demod = s.*demod_phase_spherical;

        y = s_demod + noise;

        beta_planar = Phi_planar*y;
        beta_fresnel = Phi_fresnel*y;
        beta_spherical = Phi_spherical*y;
        beta_approx = Phi_approx*y;

        y_nyq_planar = psi*beta_planar;
        y_nyq_fresnel = psi*beta_fresnel;
        y_nyq_spherical = psi*beta_spherical;
        y_nyq_approx = psi*beta_approx;

        s_nyq = sig_gen(a,f,n_sinusoids,t_nyq');
        SNR_planar(ii,jj) = norm(s_nyq)/norm(s_nyq - y_nyq_planar);
        SNR_fresnel(ii,jj) = norm(s_nyq)/norm(s_nyq - y_nyq_fresnel);
        SNR_spherical(ii,jj) = norm(s_nyq)/norm(s_nyq - y_nyq_spherical);
        SNR_approx(ii,jj) = norm(s_nyq)/norm(s_nyq - y_nyq_approx);
    end
end

figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_spherical)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_fresnel)),'-^','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_planar)),'-^','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',12)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',12)
legend({'Ideal','Spherical Wave', 'Fresnel Approximation', 'Planar Wave','Low rank approx'},'Location','northwest','Interpreter','latex','FontSize',12)
% exportgraphics(gcf, 'ula_snr.pdf', 'ContentType', 'vector');


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end