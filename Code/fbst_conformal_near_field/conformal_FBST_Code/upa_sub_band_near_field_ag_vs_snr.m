clear
clc
close all

%% This code intergrates the low rank update method for mutlibeamforming with UPA in case of nearfield.

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.05;

M = 2^10; % \sqrt(M) x \sqrt(M) dimensional planar array
N = 2^10; % no. of samples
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
a_0 = 10;
R = 2.5;%a_0*array_aperture; % radius of wrapping sphere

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
% 
% %% Non-uniform (u,v) sampling for FBST
% %% FBST order for UPA: 1. First over freq_samples, then over J, then over K
% B = 64;
% J_beams = linspace(0,B,B+1); % sin(theta)cos(phi)
% K_beams = linspace(-B,B,2*B+1); % sin(theta)sin(phi)
% theta_beams = zeros(length(K_beams),zeros(J_beams));
% phi_beams = zeros(length(K_beams),zeros(J_beams));


%% planar approximation
[X_mesh, Y_mesh] = meshgrid(m,m);
x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
u_s = sin(theta)*[cos(phi);sin(phi)]; % normal vector for determining delays
tau = x_pos*u_s/c; % relative delays to phase centermi
t_planar = n - tau;
t_planar = t_planar(:);
demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);

%% near field delay configuration (assuming fresnel approximation)
[X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
x_pos_n = X_pos(:);
y_pos_n = Y_pos(:);
s_vec_norm = x_pos_n.^2 + y_pos_n.^2;
tau_fresnel_approx = -((x_pos*u_s).^2)/(2*R*c) + s_vec_norm/(2*R*c) ; %%IGNORE OFFSET for debug
tau_near_field = tau + tau_fresnel_approx;
t_near_field = n - tau_near_field;
t_near_field = t_near_field(:);
demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);

%% true delay configuration (assuming perfect spherical wave)
sensor_coord = [x_pos_n y_pos_n zeros(M,1)];
source_coord = R*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
tau_spherical = flip(vecnorm(sensor_coord-(source_coord.'),2,2)/c - R/c);
t_spherical = n - tau_spherical;
t_spherical = t_spherical(:);
demod_phase_spherical = repmat(exp(-1i*2*pi*fc*tau_spherical),N,1);

%% precompute low rank corrections
num_beams = length(K)*length(J);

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
    L2_approx = zeros(M,num_beams);
    L3_approx = zeros(M,num_beams);
    cnt = 1;
    for j =1:length(J)
        for k=1:length(K)
            sinsin = K(k)/B;
            sincos = J(j)/B;
    
            % u_s = [sincos;sinsin]; % normal vector for determining delays
            % tau = x_pos*u_s/c; % relative delays to phase centermi
            % t_planar = n - tau;
            % t_planar = t_planar(:);
            % demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);
            % F_beamspace_planar(cnt*num_basis+1:(cnt+1)*num_basis,:) = (exp(1i*2*pi*t_planar*freq_samples).*demod_phase_planar)'; % far field planar beam
    
    
            L1_approx(:,cnt) =  exp(1i*2*pi*(x_pos_n.^2)*(sincos^2)*(f_curr)/(2*R*c));
            L2_approx(:,cnt) = exp(1i*2*pi*(y_pos_n.^2)*(sinsin^2)*(f_curr)/(2*R*c));
            L3_approx(:,cnt) =  exp(1i*4*pi*(y_pos_n.*x_pos_n)*(sinsin*sincos)*(f_curr)/(2*R*c));

            cnt = cnt +1;
        end
    end
    L_correction = L1_approx.*L2_approx.*L3_approx;
    [Uu,Ss,Vv] = svds(L_correction',r_rank);
    U_corr(nn+1,:,:) = Uu;
    S_corr(nn+1,:) = diag(Ss(1:r_rank,1:r_rank));
    V_corr(nn+1,:,:) = conj(Vv);
end

% r_rank = 6;%L1_rank*L2_rank*L3_rank;
% L_correction = L1_approx.*L2_approx.*L3_approx;
% [U_corr,S_corr,V_corr] = svds(L_correction',r_rank);
% V_corr = conj(repmat(V_corr,N,1)); % MNxr matrix



%% equispaced sampled basis matrix
t_nyq = [0:N-1]/fs; % nyquist samples for testing
psi = exp(1i*2*pi*t_nyq'*freq_samples);

n_sinusoids = 100;

%% simulation specifications
trials = 2;
SNRs = -30:10:30;
SNR_subband_far_field = zeros(trials,length(SNRs));
SNR_subband_near_field = zeros(trials,length(SNRs));

for ii=1:trials
    for jj=1:length(SNRs)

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

        s_nyq = sig_gen(a,f,n_sinusoids,t_nyq');


        y_2d = reshape(y,[M,N]);
        y_3d = reshape(y_2d, [sqrt(M),sqrt(M),N]);

        %% subband far field
        % subband FFT across array elements 
        Y_f = fft(y_2d.').'; % mth column for mth array sample
        Y_f_3d = reshape(Y_f, [sqrt(M),sqrt(M),N]);

        X_transform_subband = zeros(2*B+1,B+1,N);
        beam_list2 = linspace(0,B,B+1);
        beam_list1 = linspace(0,2*B,2*B+1);
        Y_nb = zeros(N,1);
        f_set = zeros(N,1);

        % beams for each frequency bin sequentially
        for nn=0:N-1
            y_array_space = Y_f_3d(:,:,nn+1).';
            if nn<N/2
                f_curr = fc + nn*freq_resolution;
            elseif nn>=N/2
                f_curr = fc + (nn)*freq_resolution - N*freq_resolution;
            end
            f_set(nn+1) = f_curr;
            % phase_fac = ((m*lambda/2).^2/(2*R*c)).';
            % phase_vec = exp(1i*2*pi*(f_curr)*phase_fac);
            % take czt for each column of y_array space first
            A_czt2 = 1;%exp(1i*pi*f_curr/(fc+W));
            W_czt2 = exp(1i*pi*f_curr/((fc+W)*B));
            coeff2_1 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list2/B)).';
            temp_var = czt(y_array_space,B+1,W_czt2,A_czt2);
            temp_var = (temp_var.*coeff2_1).';

            % take czt for  each column of temp_var second
            A_czt1 = exp(1i*pi*f_curr/(fc+W));
            W_czt1 = exp(1i*pi*f_curr/((fc+W)*B));
            coeff1_1 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list1/B)).';
            coeff1_2 = exp(1i*pi*f_curr*(sqrt(M)/2-1/2)/(fc+W));
            temp_var2 = czt(temp_var,2*B+1,W_czt1,A_czt1);
            X_transform_subband(:,:,nn+1) = coeff1_2*(temp_var2.*coeff1_1);
        end

        % take ifft back across all beams
        Y_time_beamspace = ifft(X_transform_subband,[],3)/M;
        y_nyq_subband = squeeze(Y_time_beamspace(k_idx,j_idx,:));

        SNR_subband_far_field(ii,jj) = norm(s_nyq)/norm(s_nyq-y_nyq_subband);

        %% subband processing near field (low rank correction)

        X_transform_subband_near_field = zeros(2*B+1,B+1,N);

        for rr = 1:r_rank

            % X_transform_subband = zeros(2*B+1,B+1,N);
            beam_list2 = linspace(0,B,B+1);
            beam_list1 = linspace(0,2*B,2*B+1);
            Y_nb = zeros(N,1);
            f_set = zeros(N,1);
            % beams for each frequency bin sequentially
            for nn=0:N-1

                vr = reshape(V_corr(nn+1,:,rr),[M,1]);
                ur = reshape(U_corr(nn+1,:,rr),[num_beams,1]);
                sr = S_corr(nn+1,rr,1);

                yr = vr.*Y_f(:,nn+1);
                Y_f_3d = reshape(yr, [sqrt(M),sqrt(M)]);

                y_array_space = Y_f_3d.';
                if nn<N/2
                    f_curr = fc + nn*freq_resolution;
                elseif nn>=N/2
                    f_curr = fc + (nn)*freq_resolution - N*freq_resolution;
                end
                f_set(nn+1) = f_curr;
                % take czt for each column of y_array space first
                phase_fac = ((m*lambda/2).^2/(2*R*c)).';
                phase_vec = exp(1i*2*pi*(f_curr)*phase_fac);
                A_czt2 = 1;%exp(1i*pi*f_curr/(fc+W));
                W_czt2 = exp(1i*pi*f_curr/((fc+W)*B));
                coeff2_1 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list2/B)).';
                temp_var = czt(y_array_space.*phase_vec,B+1,W_czt2,A_czt2);
                temp_var = (temp_var.*coeff2_1).';
    
                % take czt for  each column of temp_var second
                A_czt1 = exp(1i*pi*f_curr/(fc+W));
                W_czt1 = exp(1i*pi*f_curr/((fc+W)*B));
                coeff1_1 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list1/B)).';
                coeff1_2 = exp(1i*pi*f_curr*(sqrt(M)/2-1/2)/(fc+W));
                temp_var2 = czt(temp_var.*phase_vec,2*B+1,W_czt1,A_czt1);
                X_transform_subband = coeff1_2*(temp_var2.*coeff1_1); % (2B+1) \times (B+1) 
                X_transform_subband = X_transform_subband(:);

                X_transform_subband_near_field(:,:,nn+1) = X_transform_subband_near_field(:,:,nn+1) + reshape(sr*(ur.*X_transform_subband),[2*B+1,B+1]);
            end
        end
        % take ifft back across all beams
        Y_time_beamspace_near_field = ifft(X_transform_subband_near_field,[],3)/M;
        y_nyq_subband_near_field = squeeze(Y_time_beamspace_near_field(k_idx,j_idx,:));

        SNR_subband_near_field(ii,jj) = norm(s_nyq)/norm(s_nyq-y_nyq_subband_near_field);
         

    end
end

figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_subband_far_field)),'-*','LineWidth',1)
hold on
plot(SNRs,db(mean(SNR_subband_near_field)),'-*','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',12)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',12)
legend({'Ideal','Sub band processing (far field)','Sub band processing (near field)'},'Location','northwest','Interpreter','latex','FontSize',12)
% exportgraphics(gcf, 'ula_snr.pdf', 'ContentType', 'vector');


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end