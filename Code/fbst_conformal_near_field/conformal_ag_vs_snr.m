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

M = 2^8; % \sqrt(M) x \sqrt(M) dimensional planar array
N = 2^4; % no. of samples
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

%% look directions and matrices
theta_look = pi/4;%linspace(0,pi/2,8);
phi_look = pi/4;%linspace(-pi,pi,8);
[theta_mesh,phi_mesh] = meshgrid(theta_look,phi_look);
Thetas = theta_mesh(:);
Phis = phi_mesh(:);
% 
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
F_fourier_sphere = zeros(length(Thetas),length(freq_samples),MN);
F_fourier_planar = zeros(length(Thetas),length(freq_samples),MN);

for i=1:length(Thetas)
    theta = Thetas(i);
    phi = Phis(i);

    %% sphere sensor position
    [X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
    x_pos_sphere = X_pos(:);
    y_pos_sphere = Y_pos(:);
    z_pos_sphere = sqrt(R^2 - (x_pos_sphere.^2 + y_pos_sphere.^2))-R;
    Z = reshape(z_pos_sphere, size(X_pos));
    Z_planar = zeros(size(Z));
    u_s_sphere = [sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
    xyz_pos_sphere = [x_pos_sphere,y_pos_sphere,z_pos_sphere];
    tau_sphere = xyz_pos_sphere*u_s_sphere/c;
    t_sphere = n - tau_sphere;
    t_sphere = t_sphere(:);
    demod_phase_sphere = repmat(exp(-1i*2*pi*fc*tau_sphere),N,1);
    F_fourier_sphere(i,:,:) = (exp(1i*2*pi*t_sphere*freq_samples).*demod_phase_sphere)';

    %% approximate delays (planar array approx)
    [X_mesh, Y_mesh] = meshgrid(m,m);
    x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
    u_s = sin(theta)*[cos(phi);sin(phi)]; % normal vector for determining delays
    tau = x_pos*u_s/c; % relative delays to phase centermi
    t_array = n-tau; % delays across array and time
    t = t_array(:); %
    demod_phase = repmat(exp(-1i*2*pi*fc*tau),N,1);
    F_fourier_planar(i,:,:) = (exp(1i*2*pi*t*freq_samples).*demod_phase)';
end

F_fourier_sphere = reshape(permute(F_fourier_sphere, [1 2 3]), length(Thetas)*length(freq_samples), MN);
F_fourier_planar = reshape(permute(F_fourier_planar, [1 2 3]), length(Thetas)*length(freq_samples), MN);

F_diff = F_fourier_planar - F_fourier_sphere;
F_d = F_fourier_sphere./F_fourier_planar;

rank_s = 3;
[Ud,Sd,Vd] = svds(F_d,rank_s);

F_approx_sphere = zeros(length(Thetas)*length(freq_samples), MN);
for r=1:rank_s
    Ur = Ud(:,r);
    Vr = Vd(:,r);
    F_approx_sphere = F_approx_sphere + Sd(r,r)*diag(Ur)*F_fourier_planar*diag(Vr');
end
F_approx_sphere = F_approx_sphere';
F_fourier_planar = F_fourier_planar';

Phi_planar = ((F_fourier_planar'*F_fourier_planar + 1e-5*eye(2*L+1))^(-1))*F_fourier_planar';
Phi_sphere = ((F_approx_sphere'*F_approx_sphere + 1e-5*eye(2*L+1))^(-1))*F_approx_sphere';

trials = 4;
SNRs = -30:6:30;
n_sinusoids = 100;
SNR_conformal = zeros(trials,length(SNRs));
SNR_planar = zeros(trials,length(SNRs));

psi_nyq = exp(1i*2*pi*n.'*freq_samples);
Q=1;
for ii=1:trials


     for jj = 1:length(SNRs)
        SNR_dB = SNRs(jj); % signal to noise ratio
        % a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        a = (randn(n_sinusoids,Q) + 1i*randn(n_sinusoids,Q))/sqrt(2);
        f = W*(2*rand(n_sinusoids,Q)-1); % sinusoid frequencies
        s = sig_gen_block(a,f,n_sinusoids,t_sphere);
        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        fprintf('Trial: %d, Set SNR: %.2f, Measured SNR: %.2f\n',ii,SNR_dB,SNR_check)
    
        s_demod = s.*demod_phase_sphere;
        % s_demod2 = s2.*demod_phase;
        
        y = s_demod + noise;

        beta_conformal = Phi_sphere*y;
        beta_planar = Phi_planar*y;

        y_nyq_conformal = psi_nyq*beta_conformal;
        y_nyq_planar = psi_nyq*beta_planar;
        
        s_nyq = sig_gen(a,f,n_sinusoids,n.');

        SNR_planar(ii,jj) = norm(s_nyq)/norm(y_nyq_planar-s_nyq);
        SNR_conformal(ii,jj) = norm(s_nyq)/norm(s_nyq-y_nyq_conformal);
     end
end

figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal)),'-^','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_planar)),'-o','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
legend({'Ideal', 'FBST Conformal','FBST planar'},'Location','northwest','Interpreter','latex')


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*f(ii)*(t)));
    X = X + sig;
end
end

function [X] = sig_gen_block(a,f,n_sinusoids,t)
Q = size(a,2);
X = zeros(size(t,1),Q);
for q=1:Q
    for ii=1:n_sinusoids
        sig = (a(ii,q)*exp(1i*2*pi*f(ii,q)*(t)));
        X(:,q) = X(:,q) + sig;
    end
end
end

% forward operator for evaluating trace(U_l X)
function [v] = A_op(W_tensor,X)
v = zeros(size(W_tensor,1),1);
for i=1:size(W_tensor,1)
    v(i) = trace(squeeze(W_tensor(i,:,:))*X);
end
end

% conjugate operator for evaluating A(y)
function [X] = A_conj_op(W_tensor,y)
X = zeros(size(W_tensor,3),size(W_tensor,2));
for i=1:size(W_tensor,1)
    X = X +y(i)*squeeze(W_tensor(i,:,:))';
end
end



