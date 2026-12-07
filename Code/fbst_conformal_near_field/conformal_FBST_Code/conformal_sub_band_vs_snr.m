%% Subband processing for Conformal Spherical Array
clear
clc
close all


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

n = [0:N-1]/fs; % temporal sample vectors
B = 25;
num_basis = 2*L+1;
K = linspace(-B,B,2*B+1);
J = linspace(0,B,B+1);
k_idx = 39;
j_idx = 20;
theta = asin(sqrt(J(j_idx)^2 + K(k_idx)^2)/(B));
phi = asin(K(k_idx)/(sqrt(J(j_idx)^2 + K(k_idx)^2)));

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;

freq_resolution = fs/N; % frequency grid for sub-band beamformign

% radius
D_p = sqrt(2)*(sqrt(M)-1)*lambda/2;
a_0 = 5;
S = a_0*D_p; % radius of sphere array

v = [sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)]; % normal vector for determining delays

%% planar approximation
m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
[X_mesh, Y_mesh] = meshgrid(m,m);
x_pos = [X_mesh(:),Y_mesh(:),zeros(M,1)]*lambda/2; % sensor positions
tau_p = x_pos*v/c; % relative delays to phase centermi
t_p = n - tau_p;
t_p = t_p(:);

demod_phase_p = repmat(exp(-1i*2*pi*fc*tau_p),N,1);

%% spherical array
% vertical projection
Z = sqrt(S^2 - (x_pos(:,1).^2 + x_pos(:,2).^2)) - S;
xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

tau_s = xyz_pos*v/c; % relative delays to phase center
ts_array = n-tau_s; % delays across array and time
t_s = ts_array(:); 

demod_phase_s = repmat(exp(-1i*2*pi*fc*tau_s), N, 1);

%% precompute for low rank
num_beams = length(K)*length(J);
ux = zeros(num_beams,1);
uy= zeros(num_beams,1);
uz = zeros(num_beams,1);

cnt = 1;
for j = 1:length(J)
    for k = 1:length(K)
        sincos = J(j)/B; % sin(theta) cos(phi)
        sinsin = K(k)/B; % sin(theta) sin(phi)
        s2 = sincos^2 + sinsin^2;

        ux(cnt) = sincos;
        uy(cnt) = sinsin;
        uz(cnt) = sqrt(1 - s2); 

        cnt = cnt + 1;
    end
end
U_beams = [ux, uy, uz].'; 

%% equispaced sampled basis matrix
n_sinusoids = 100;

%% simulation specifications
trials = 2;
SNRs = -30:6:30;
SNR_subband_p = zeros(trials,length(SNRs));
SNR_subband_s = zeros(trials,length(SNRs));

for ii=1:trials
    for jj=1:length(SNRs)

        SNR_dB = SNRs(jj); % signal to noise ratio
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_s);
        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        fprintf('Trial: %d, Set SNR: %.2f, Measured SNR: %.2f\n',ii,SNR_dB,SNR_check)

        y = s + noise;

        y_2d = reshape(y,[M,N]);
        y_3d = reshape(y_2d, [sqrt(M),sqrt(M),N]);

        %% subband
        % subband FFT across array elements 
        Y_f = fft(y_2d.').'; % mth column for mth array sample
        Y_f_3d = reshape(Y_f, [sqrt(M),sqrt(M),N]);

        %% subband processing - spherical array
        X_transform_subband_s = zeros(2*B+1, B+1, N);
        
        Rpos = xyz_pos;  % M x 3 positions on spherical cap
        
        for nn = 0:N-1
            % current RF frequency for bin nn
            if nn < N/2
                f_curr = nn*freq_resolution;
            else
                f_curr = (nn)*freq_resolution - N*freq_resolution;
            end
            k_curr = 2*pi*f_curr/c;
        
            % frequency snapshot across sensors for this bin
            y_freq = Y_f(:, nn+1);
        
            % Steering
            A_beams = exp(-1i * k_curr * (Rpos * U_beams)); 
        
            % Beam outputs
            y_beams = (A_beams' * y_freq) / M;
        
            tmp = y_beams;
            X_transform_subband_s(:,:,nn+1) = reshape(tmp, [2*B+1, B+1]);
        end
        
        % IFFT across subbands (time)
        Y_time_beamspace_s = ifft(X_transform_subband_s, [], 3);
        y_nyq_subband_s = squeeze(Y_time_beamspace_s(k_idx, j_idx, :));
        
        % SNR for spherical-geometry (far-field) beamformer
        s_nyq = sig_gen(a,f,n_sinusoids,n.');
        SNR_subband_s(ii,jj) = norm(s_nyq) / norm(s_nyq - y_nyq_subband_s);

    end
end

figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
%plot(SNRs,db(mean(SNR_subband_p)),'-*','LineWidth',1)
hold on
plot(SNRs,db(mean(SNR_subband_s)),'-*','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',11)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',11)
legend({'Ideal','Sub band processing' ,'Sub band processing LR'},'Location','northwest','Interpreter','latex','FontSize',11)
% exportgraphics(gcf, 'ula_snr.pdf', 'ContentType', 'vector');


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end