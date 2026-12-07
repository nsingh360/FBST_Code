clear
clc
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

B = 2^6; % no. of beams
M = 2^7; % array size
N = 2^10; % no. of samples
L = ceil(N); % no. of samples in frequency is 2*L
num_basis = 2*L+1;
exp_fac = 1.005; % factor to include freqs slightly out of band;
MN = M*N;

Theta = zeros(2*B+1,1);
idx = 100;%2*B;%randi(B,1);
for i=1:2*B+1
    Theta(i) = acos((i-1-B)/B);
end

fc = 20e9;  % center frequency
Ws = 5e9; % to prevent spacial aliasing
c = physconst('LightSpeed');
fc_tilde = (fc+Ws); % adjustment for spatial aliasing
fc_norm = fc/fc_tilde;
lambda = c/(fc+Ws); % wavelngth
eta = lambda/(2*c);
W = 5e9; % bandwidth
fs = 2*W; % sampling frequency
T = 1/fs;
phi = pi/3; % ULA cannot resolve in phi just for source init
theta = Theta(idx);
m = [(-M/2+1/2):(M/2-1/2)]';
x_pos = m*lambda/2; % sensor positions
u_s = cos(theta); % normal vector for determining delays

freq_resolution = fs/N; % frequency grid for sub-band beamformign
n_sinusoids = 100; % number of sinusoids in signal

array_aperture = (M-1)*lambda/2;
a_0 = 20;
R = 274.5;%a_0*array_aperture; % radius of wrapping sphere

n = [0:N-1]/fs; % temporal sample vectors

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;


%% planar approximation
tau = x_pos*u_s/c; % relative delays to phase centermi
t_planar = n - tau;
t_planar = t_planar(:);
demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);


%% near field delay configuration (assuming fresnel approximation)
s_vec_norm = x_pos.^2;
tau_fresnel_approx = -((x_pos*u_s).^2)/(2*R*c) + s_vec_norm/(2*R*c) ;
tau_near_field = tau + tau_fresnel_approx;
t_near_field = n - tau_near_field;
t_near_field = t_near_field(:);
demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);


%% true delay configuration (assuming perfect spherical wave)
sensor_coord = [zeros(M,1) zeros(M,1) x_pos];
source_coord = R*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
tau_spherical = flip(vecnorm(sensor_coord-(source_coord.'),2,2)/c - R/c);
t_spherical = n - tau_spherical;
t_spherical = t_spherical(:);
demod_phase_spherical = repmat(exp(-1i*2*pi*fc*tau_spherical),N,1);


%% precompute low rank corrections
num_beams = 2*B+1;
L1_approx = zeros(M,num_basis*num_beams);
L1_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)));
L2_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)));
L3_rank = ceil(sqrt(M)/(a_0*2*sqrt(2)))+2;

r_rank = 6;
U_corr = zeros(N,num_beams,r_rank); % a low rank approx for each frequency bin
V_corr = zeros(N,M,r_rank);
S_corr = zeros(N,r_rank);


for nn=0:N-1
    if nn<N/2
         f_curr = fc + nn*freq_resolution;
    elseif nn>=N/2
        f_curr = fc + (nn)*freq_resolution - N*freq_resolution;
    end
    L1_approx = zeros(M,num_beams);
    cnt = 1;
    for j =1:num_beams
            cos_theta = cos(Theta(j));

            L1_approx(:,cnt) = exp(1i*2*pi*(x_pos.^2)*(cos_theta^2)*(f_curr)/(2*R*c));

            cnt = cnt +1;
    end
    L_correction = L1_approx;
    [Uu,Ss,Vv] = svds(L_correction',r_rank);
    U_corr(nn+1,:,:) = Uu;
    S_corr(nn+1,:) = diag(Ss(1:r_rank,1:r_rank));
    V_corr(nn+1,:,:) = conj(Vv);
end


%% equispaced sampled basis matrix
t_nyq = [0:N-1]/fs; % nyquist samples for testing
psi = exp(1i*2*pi*t_nyq'*freq_samples);


%% simulation specifications
trials = 20;
SNRs = -30:6:30;
SNR_subband_far_field = zeros(trials,length(SNRs));
SNR_subband_near_field = zeros(trials,length(SNRs));

for ii=1:trials
    for jj=1:length(SNRs)

        SNR_dB = SNRs(jj); % signal to noise ratio
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_near_field);
        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        fprintf('Trial: %d, Set SNR: %.2f, Measured SNR: %.2f\n',ii,SNR_dB,SNR_check)

        s_demod = s.*demod_phase_fresnel;

        y = s_demod + noise;

        y_2d = reshape(y,[M,N]);
        %% sub-band beamforming (far field)
        % subband FFT across array elements 
        Y_f = fft(y_2d.'); % mth column for mth array sample

        Y_freq_beamspace = zeros(N,2*B+1);
        beam_list = linspace(0,2*B,2*B+1);

        for nn=0:N-1
            ym = Y_f(nn+1,:).';
            if nn<N/2
                f_curr = fc + nn*freq_resolution;
            elseif nn>=N/2
                f_curr = fc + (nn)*freq_resolution - N*freq_resolution;
            end
            W_czt = exp(1i*pi*f_curr/((fc+W)*B));
            A_czt = exp(1i*pi*f_curr/(fc+W));
            coeff2 = exp(1i*pi*f_curr*(M/2-1/2)/(fc+W));
            coeff1 = exp(-1i*pi*f_curr*((M/2-1/2)/(fc+W))*(beam_list/B)).';
            temp_var = czt(ym,2*B+1,W_czt,A_czt);
            Y_freq_beamspace(nn+1,:) = coeff2*temp_var.*coeff1;
        end

        Y_time_beamspace = ifft(Y_freq_beamspace);
        Y_bf = Y_time_beamspace(:,idx)/M; % 

        s_nyq = sig_gen(a,f,n_sinusoids,t_nyq');

        %% subband processing (near field - fresnel approximation)
        X_transform_subband_near_field = zeros(N,2*B+1);

        for rr = 1:r_rank

            for nn=0:N-1
                vr = reshape(V_corr(nn+1,:,rr),[M,1]);
                ur = reshape(U_corr(nn+1,:,rr),[num_beams,1]);
                sr = S_corr(nn+1,rr,1);

                ym = vr.*(Y_f(nn+1,:).');
                if nn<N/2
                    f_curr = fc + nn*freq_resolution;
                elseif nn>=N/2
                    f_curr = fc + (nn)*freq_resolution - N*freq_resolution;
                end
                phase_fac = ((m*lambda/2).^2/(2*R*c));
                phase_vec = exp(1i*2*pi*(f_curr)*phase_fac);
                W_czt = exp(1i*pi*f_curr/((fc+W)*B));
                A_czt = exp(1i*pi*f_curr/(fc+W));
                coeff2 = exp(1i*pi*f_curr*(M/2-1/2)/(fc+W));
                coeff1 = exp(-1i*pi*f_curr*((M/2-1/2)/(fc+W))*(beam_list/B)).';
                temp_var = czt(ym.*phase_vec,2*B+1,W_czt,A_czt);
                Y_freq_beamspace(nn+1,:) = coeff2*temp_var.*coeff1;

                X_transform_subband_near_field(nn+1,:) = X_transform_subband_near_field(nn+1,:) + (sr*ur.*(Y_freq_beamspace(nn+1,:).')).';
            end
            % beams for each frequency bin sequentially
        end
        % take ifft back across all beams
        Y_time_beamspace = ifft(X_transform_subband_near_field);
        Y_bf_near_field = Y_time_beamspace(:,idx)/M; %


        SNR_subband_far_field(ii,jj) = norm(s_nyq)/norm(Y_bf - s_nyq);
        SNR_subband_near_field(ii,jj) = norm(s_nyq)/norm(Y_bf_near_field - s_nyq);
    end
end

figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_subband_far_field)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_subband_near_field)),'-*','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',12)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',12)
legend({'Ideal','sub band far field','sub band near field'},'Location','northwest','Interpreter','latex','FontSize',11)


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end
