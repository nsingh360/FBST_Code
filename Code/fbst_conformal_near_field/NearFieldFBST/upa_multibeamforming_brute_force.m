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

m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);

array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;
a_0 = 10;
R = a_0*array_aperture; % radius of wrapping sphere

n = [0:N-1]/fs; % temporal sample vectors

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
num_basis = 2*L+1;
delta = 1e-5;

[X_mesh, Y_mesh] = meshgrid(m,m);
x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions

[X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
x_pos_n = X_pos(:);
y_pos_n = Y_pos(:);
s_vec_norm = x_pos_n.^2 + y_pos_n.^2;

Theta_sweep = linspace(0,pi/2,sqrt(M));
Phi_sweep = linspace(-pi,pi,sqrt(M));
F_planar_multibeams = zeros(MN,num_basis*M);
F_fresnel_multibeams = zeros(MN,num_basis*M);
F_fresnel_approx_multibeams = zeros(MN,num_basis*M);
L1_approx = zeros(M,num_basis*M);
L2_approx = zeros(M,num_basis*M);
L3_approx = zeros(M,num_basis*M);
L1_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)));
L2_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)));
L3_rank = ceil(sqrt(M)/(a_0*2*sqrt(2)))+1;

cnt = 0;
beam_theta = sqrt(M);
beam_phi = 1;
for i=1:length(Theta_sweep)
    for j=1:length(Phi_sweep)
        theta = Theta_sweep(i);
        phi = Phi_sweep(j);
        u_s = sin(theta)*[cos(phi);sin(phi)]; % normal vector for determining delays
        tau = x_pos*u_s/c; % relative delays to phase centermi
        t_planar = n - tau;
        t_planar = t_planar(:);
        demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);
        F_planar_multibeams(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*t_planar*freq_samples).*demod_phase_planar; % far field planar beam

        tau_fresnel_approx = s_vec_norm/(2*R*c) -((x_pos*u_s).^2)/(2*R*c);
        tau_near_field = tau + tau_fresnel_approx;
        t_near_field = n - tau_near_field;
        t_near_field = t_near_field(:);
        demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);
        F_fresnel_multibeams(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*t_near_field*freq_samples).*demod_phase_fresnel;

        %% build low rank approximation matrices
        tau_near_field_approx = tau + s_vec_norm/(2*R*c);
        t_near_field_approx = n - tau_near_field_approx;
        t_near_field_approx = t_near_field_approx(:);
        demod_phase_fresnel_approx = repmat(exp(-1i*2*pi*fc*tau_near_field_approx),N,1);
        F_fresnel_approx_multibeams(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*t_near_field_approx*freq_samples).*demod_phase_fresnel_approx;

        L1_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*(x_pos_n.^2)*(sin(theta)^2)*(cos(phi)^2)*(fc+freq_samples)/(2*R*c));
        L2_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*(y_pos_n.^2)*(sin(theta)^2)*(sin(phi)^2)*(fc+freq_samples)/(2*R*c));
        L3_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*4*pi*(y_pos_n.*x_pos_n)*(sin(theta)^2)*(sin(phi)*cos(phi))*(fc+freq_samples)/(2*R*c));

        if i==beam_theta && j==beam_phi
            beam_idx = cnt;
        end

        cnt = cnt+1;

    end
end

%% select one direction to create beamspace
theta_ = Theta_sweep(beam_theta);
phi_ = Phi_sweep(beam_phi);
u_s = sin(theta_)*[cos(phi_);sin(phi_)]; % normal vector for determining delays
tau = x_pos*u_s/c; 
tau_fresnel = tau + s_vec_norm/(2*R*c) -((x_pos*u_s).^2)/(2*R*c);
t_near_field = n - tau_fresnel;
t_near_field = t_near_field(:);
demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_fresnel),N,1);
F_basis_fresnel = exp(1i*2*pi*t_near_field*freq_samples).*demod_phase_fresnel;
toeplitz_fresnel = (F_basis_fresnel'*F_basis_fresnel + 1e-5*eye(num_basis))^(-1);

n_sinusoids = 100;


%% equispaced sampled basis matrix
t_nyq = [0:N-1]/fs; % nyquist samples for testing
psi = exp(1i*2*pi*t_nyq'*freq_samples);

L1_rank_iters = linspace(L1_rank,L1_rank+2,3);
L2_rank_iters = linspace(L2_rank,L2_rank+2,3);
L3_rank_iters = linspace(L3_rank,L3_rank+3,4);

low_rank_fresnel_error = zeros(length(L1_rank_iters)*length(L2_rank_iters)*length(L3_rank_iters),1);
best_rank_trio = zeros(3,1);

trials = 2;
SNRs = -30:6:30;
SNR_fresnel_true = zeros(trials,length(SNRs));
SNR_fresnel_approx = zeros(trials, length(SNRs));
SNR_planar = zeros(trials, length(SNRs));
tol = 2e-3; % tolerance level to truncate the svd of correction matrix

for ii=1:trials
    for jj=1:length(SNRs)

        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_near_field);
        sigma = (norm(s)/sqrt(MN))*10^(-SNRs(jj)/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        fprintf('Set SNR: %.2f, Measured SNR: %.2f\n',SNRs(jj),SNR_check)
        s_demod = s.*demod_phase_fresnel;
        y = s_demod + noise;

        s_nyq = sig_gen(a,f,n_sinusoids,t_nyq');

        w_fresnel_true = F_fresnel_multibeams'*y; % true fresnel beamspace
        w_beam_fresnel = w_fresnel_true(beam_idx*num_basis+1:(beam_idx+1)*num_basis);
        w_planar = F_planar_multibeams'*y; % far field planar beamspace
        w_beam_planar = w_planar(beam_idx*num_basis+1:(beam_idx+1)*num_basis);
        error_planar = norm(w_planar - w_fresnel_true)/norm(w_fresnel_true);

        beta_fresnel = toeplitz_fresnel*w_beam_fresnel;
        beta_planar = toeplitz_fresnel*w_beam_planar;

        SNR_fresnel_true(ii,jj) = norm(s_nyq)/norm(s_nyq - psi*beta_fresnel);
        SNR_planar(ii,jj) = norm(s_nyq)/norm(s_nyq - psi*beta_planar);

        %% Low rank correction for approximate fresnel
        cnt = 1;
        R_min = MN*num_basis;
        for i=1:length(L1_rank_iters)
            for j =1:length(L2_rank_iters)
                for k=1:length(L3_rank_iters)
                    R1 = L1_rank_iters(i);
                    R2 = L2_rank_iters(j);
                    R3 = L3_rank_iters(k);

                    fprintf("Rank: %d ",R1*R2*R3);

                    [U1,S1,V1] = svds(L1_approx,R1);
                    [U2,S2,V2] = svds(L2_approx,R1);
                    [U3,S3,V3] = svds(L3_approx,R1);

                    L1 = repmat(U1*S1*V1',N,1);
                    L2 = repmat(U2*S2*V2',N,1);
                    L3 = repmat(U3*S3*V3',N,1);
                    [Uc,Sc,Vc] = svds(L1_approx.*L2_approx.*L3_approx,R1*R2*R3);
                    Uc = repmat(Uc,N,1);
                    L_correction = Uc*Sc*Vc';

                    F_fresnel_approx_multibeams_low_rank = F_fresnel_approx_multibeams.*L_correction;
                    w_fresnel_approx = F_fresnel_approx_multibeams_low_rank'*y;
                    w_beam_fresnel_approx = w_fresnel_approx(beam_idx*num_basis+1:(beam_idx+1)*num_basis);

                    err = norm(w_fresnel_true - w_fresnel_approx)/norm(w_fresnel_true);
                    low_rank_fresnel_error(cnt) = err;
                    fprintf("Low rank error: %.4f\n",err);

                    if err<=tol && R1*R2*R3<=R_min
                        w_beam_fresnel_approx = w_fresnel_approx(beam_idx*num_basis+1:(beam_idx+1)*num_basis);
                        R_min = R1*R2*R3;
                        best_rank_trio = [R1,R2,R3];
                        fprintf("Rank changed to: %d\n",err,R_min);
                    end

                    cnt = cnt + 1;
                end
            end
        end

        beta_fresnel_approx = toeplitz_fresnel*w_beam_fresnel_approx;

        SNR_fresnel_approx(ii,jj) = norm(s_nyq)/norm(s_nyq - psi*beta_fresnel_approx);
       
    end
end

figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_fresnel_true)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_planar)),'-^','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_fresnel_approx)),'-^','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',12)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',12)
legend({'Ideal','Fresnel True', 'Far Field (Planar)', sprintf("Fresnel Approx (Rank = %d), [%d,%d,%d]",R_min,best_rank_trio(1),best_rank_trio(2),best_rank_trio(3))},'Location','northwest','Interpreter','latex','FontSize',12)
title(sprintf("Distance from array: %.2f m, Aperture: %.2f",R,array_aperture))
% exportgraphics(gcf, sprintf("ula_ag_vs_snr%dD.pdf",a_0), 'ContentType', 'vector');


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end