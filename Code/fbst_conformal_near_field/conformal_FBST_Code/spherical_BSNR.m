%% Combined BSNR: Spherical Array - FBST vs Sub-Band
% Plots: Ideal, Spherical FBST, Estimate FBST, UPA FBST,
% Low-rank FBST at R, R-1, R-2, R-3,
% Sub-Band, Low-rank Sub-Band at r_rank, r_rank-1, r_rank-2, r_rank-3

clear
close all

%% Random seed
seed = randi([1,10000]);
rng(seed)

%% Array and signal parameters
M = 2^10; % array size (square: sqrt(M) x sqrt(M))
N = 2^9; % temporal samples
MN = M*N;
fc = 20e9; % center frequency (Hz)
c = physconst('LightSpeed');
W = 5e9; % bandwidth (Hz)
gamma = 2.5;
fs = gamma*W; % sampling frequency
T = 1/fs;
lambda = c/fc; % wavelength at fc

%% FE and sub-band basis parameters
beta = 2;
L_fe = ceil(beta/2 * N);
K_fe = 2*L_fe + 1;
exp_fac = 1;
freq_samples = exp_fac/(2*T*L_fe) * linspace(-L_fe, L_fe, K_fe);

delta = 1e-5;

%% Sub-band beamspace parameters
B = 25;
freq_resolution = fs/N;
K_sb = linspace(-B, B, 2*B+1); % K-dimension beam indices
J_sb = linspace(0,  B, B+1); % J-dimension beam indices
k_idx = 39;
j_idx = 20;

%% Steering direction (from sub-band beam indices)
theta = asin(sqrt(J_sb(j_idx)^2 + K_sb(k_idx)^2) / B);
phi = asin(K_sb(k_idx) / sqrt(J_sb(j_idx)^2 + K_sb(k_idx)^2));
v_s = [sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)];

%% Spherical cap geometry (shared by FBST and sub-band)
D_p = sqrt(M/2) * lambda;
a_0 = 10;
S = a_0 * D_p;

m = (-sqrt(M)/2 + 1/2) : (sqrt(M)/2 - 1/2);
n = (0:N-1) / fs;

[Xg, Yg] = meshgrid(m, m);
x_pos = [Xg(:), Yg(:), zeros(M,1)] * lambda/2;

% True spherical: Z = sqrt(S^2 - x^2 - y^2) - S
Z = sqrt(S^2 - (x_pos(:,1).^2 + x_pos(:,2).^2)) - S;
xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

%% Delays
tau_p = x_pos * v_s / c;
tau_s = xyz_pos * v_s / c;

%% Time matrices (vectorised over array and time)
tp_array = n - tau_p; 
ts_array = n - tau_s;
t_p = tp_array(:);
t_s = ts_array(:);

%% FBST bases (NO demod)
A_p = exp( 1j*2*pi * t_p * freq_samples);
A_s = exp( 1j*2*pi * t_s * freq_samples);

%% Sub-band bases (WITH demod)
demod_phase_p = repmat(exp(-1j*2*pi*fc*tau_p), N, 1);
demod_phase_s = repmat(exp(-1j*2*pi*fc*tau_s), N, 1);

A_p_d = exp( 1j*2*pi * t_p * freq_samples) .* demod_phase_p;
A_s_d = exp( 1j*2*pi * t_s * freq_samples) .* demod_phase_s;

%% Low-rank decomposition of dL = A_s / A_p  (FBST, no demod)
dL = A_s ./ A_p;
dL_svd = svd(dL);
R = sum(dL_svd / dL_svd(1) > 1e-6);

R_est = round(sqrt(M) / (4*sqrt(2)*a_0) + 3);
Rr = max(R_est, R);

[U_r, S_r, V_r] = svds(dL, Rr);

% Accumulate low-rank FBST approximations; save snapshots
A_ps_acc = zeros(size(A_p));
A_psR = [];   
A_psE = [];
A_ps1 = [];   
A_ps2 = [];   
%A_ps3 = [];

for r = 1:Rr
    A_ps_acc = A_ps_acc + S_r(r,r) * (U_r(:,r) * V_r(:,r)');
    if r == R       
        A_psR = A_ps_acc;
    end
    if r == R_est  
        A_psE = A_ps_acc; 
    end
    if r == R-1
        A_ps1 = A_ps_acc; 
    end
    if r == R-2  
        A_ps2 = A_ps_acc;
    end
    %if r == R-3  
    % A_ps3 = A_ps_acc; 
    % end
end

% Element-wise multiply back by A_p  (FBST, no demod)
A_psR = A_p .* A_psR;
A_psE = A_p .* A_psE;
A_ps1 = A_p .* A_ps1;
A_ps2 = A_p .* A_ps2;
% A_ps3 = A_p .* A_ps3;

%% Low-rank decomposition of dL_d = A_s_d / A_p_d  (sub-band, with demod)
dL_d = A_s_d ./ A_p_d;
dL_d_svd = svd(dL_d);
R_d = sum(dL_d_svd / dL_d_svd(1) > 1e-6);

R_est_d = round(sqrt(M) / (4*sqrt(2)*a_0) + 3);
Rr_d = max(R_est_d, R_d);

[U_rd, S_rd, V_rd] = svds(dL_d, Rr_d);

A_ps_d_acc = zeros(size(A_p_d));
A_psE_d = [];

for r = 1:Rr_d
    A_ps_d_acc = A_ps_d_acc + S_rd(r,r) * (U_rd(:,r) * V_rd(:,r)');
    if r == R_est_d
        A_psE_d = A_ps_d_acc; 
    end
end
A_psE_d = A_p_d .* A_psE_d;

%% Sub-band low-rank correction precompute (per frequency bin)
r_rank = R_est_d;
num_beams = length(K_sb) * length(J_sb);

x_pos_n = x_pos(:,1);
y_pos_n = x_pos(:,2);

U_corr = zeros(N, num_beams, r_rank);
V_corr = zeros(N, M, r_rank);
S_corr = zeros(N, r_rank);

for nn = 0:N-1
    if nn < N/2
        f_curr = fc + nn*freq_resolution;
    else
        f_curr = fc + nn*freq_resolution - N*freq_resolution;
    end

    L1_approx = zeros(M, num_beams);
    L2_approx = zeros(M, num_beams);
    L3_approx = zeros(M, num_beams);
    cnt = 1;
    for j = 1:length(J_sb)
        for k = 1:length(K_sb)
            sinsin = K_sb(k)/B;
            sincos = J_sb(j)/B;
            costheta = sqrt(1 - sinsin^2 - sincos^2);

                L1_approx(:,cnt) = exp(1i*2*pi*(x_pos_n.^2)*(sincos^2)*(f_curr)/(2*S*c));
                L2_approx(:,cnt) = exp(1i*2*pi*(y_pos_n.^2)*(sinsin^2)*(f_curr)/(2*S*c));
                L3_approx(:,cnt) = exp(1i*4*pi*(y_pos_n.*x_pos_n)*(sinsin*sincos)*(f_curr)/(2*S*c));

            cnt = cnt + 1;
        end
    end
    L_correction = L1_approx .* L2_approx .* L3_approx; 

    [Uu, Ss, Vv] = svds(L_correction', r_rank);
    U_corr(nn+1, :, :) = Uu;
    S_corr(nn+1, :) = diag(Ss(1:r_rank, 1:r_rank));
    V_corr(nn+1, :, :) = conj(Vv); 
end

%% Nyquist evaluation basis
psi_nyq = exp(1j*2*pi * (n(:) * freq_samples));

%% SNR sweep
trials = 20;
n_sinusoids = 100;
SNRs = -20:5:70;
nSNR = length(SNRs);

% FBST results
SNRrec_s = zeros(trials, nSNR); % spherical
SNRrec_sE = zeros(trials, nSNR); % estimate FBST
SNRrec_s0 = zeros(trials, nSNR); % planar UPA
SNRrec_sR = zeros(trials, nSNR); % true rank R
SNRrec_s1 = zeros(trials, nSNR); % R-1
SNRrec_s2 = zeros(trials, nSNR); % R-2
% SNRrec_s3  = zeros(trials, nSNR); % R-3

% Sub-band results
SNRrec_sSB = zeros(trials, nSNR); % sub-band (no correction)
SNRrec_sSBLR = zeros(trials, nSNR); % sub-band low-rank R_est
SNRrec_sSBLR1 = zeros(trials, nSNR); % sub-band low-rank R_est-1
SNRrec_sSBLR2 = zeros(trials, nSNR); % sub-band low-rank R_est-2
% SNRrec_sSBLR3 = zeros(trials, nSNR); % sub-band low-rank R_est-3

beam_list1 = linspace(0, 2*B, 2*B+1);
beam_list2 = linspace(0, B, B+1);

for ii = 1:trials
    fprintf('Trial %d / %d\n', ii, trials);
    for jj = 1:nSNR
        SNR_dB = SNRs(jj);

        %% Generate signal and noise
        a = (randn(n_sinusoids,1) + 1j*randn(n_sinusoids,1)) / sqrt(2);
        f = W * (2*rand(n_sinusoids,1) - 1);

        % Signal at spherical array time samples (no demod)
        s_raw = sig_gen(a, f, n_sinusoids, t_s);

        sigma = (norm(s_raw)/sqrt(MN)) * 10^(-SNR_dB/20);
        noise = sigma * (randn(MN,1) + 1j*randn(MN,1)) / sqrt(2);

        % Two observations: one for FBST (no demod), one for sub-band (with demod)
        y_raw = s_raw + noise;
        y_dem = s_raw .* demod_phase_s(:) + noise;

        %% FBST recoveries (no demod)
        % Spherical
        w_s = A_s' * y_raw;
        beta_s = (A_s'*A_s + delta*eye(K_fe)) \ w_s;
        s_s = psi_nyq * beta_s;

        % Planar UPA
        w_p0 = A_p'  * y_raw;
        beta_p0 = (A_p'*A_p + delta*eye(K_fe)) \ w_p0;
        s_p0 = psi_nyq * beta_p0;

        % Low-rank FBST: estimate R_est
        w_pE = A_psE' * y_raw;
        beta_pE = (A_psE'*A_psE + delta*eye(K_fe)) \ w_pE;
        s_pE = psi_nyq * beta_pE;

        % Low-rank FBST: true R
        w_pR = A_psR' * y_raw;
        beta_pR = (A_psR'*A_psR + delta*eye(K_fe)) \ w_pR;
        s_pR = psi_nyq * beta_pR;

        % Low-rank FBST: R-1
        w_p1 = A_ps1' * y_raw;
        beta_p1 = (A_ps1'*A_ps1 + delta*eye(K_fe)) \ w_p1;
        s_p1 = psi_nyq * beta_p1;

        % Low-rank FBST: R-2
        w_p2 = A_ps2' * y_raw;
        beta_p2 = (A_ps2'*A_ps2 + delta*eye(K_fe)) \ w_p2;
        s_p2 = psi_nyq * beta_p2;

        % Low-rank FBST: R-3
        % w_p3 = A_ps3' * y_raw;
        % beta_p3 = (A_ps3'*A_ps3 + delta*eye(K_fe)) \ w_p3;
        % s_p3 = psi_nyq * beta_p3;

        %% Sub-band recoveries (with demod)
        y_2d = reshape(y_dem, [M, N]);
        Y_f = fft(y_2d.').';
        Y_f_3d = reshape(Y_f, [sqrt(M), sqrt(M), N]);

        % Plain sub-band (no correction)
        X_transform_subband = zeros(2*B+1, B+1, N);
        for nn = 0:N-1
            if nn < N/2
                f_curr = fc + nn*freq_resolution;
            else
                f_curr = fc + nn*freq_resolution - N*freq_resolution;
            end
            y_array_space = Y_f_3d(:,:,nn+1).';
            A2 = 1;
            W2 = exp( 1j*pi*f_curr/((fc+W)*B));
            coeff2 = exp(-1j*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list2/B)).';
            A1 = exp( 1j*pi*f_curr/(fc+W));
            W1 = exp( 1j*pi*f_curr/((fc+W)*B));
            coeff1 = exp(-1j*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list1/B)).';
            coeff22= exp( 1j*pi*f_curr*(sqrt(M)/2-1/2)/(fc+W));
            temp1 = czt(y_array_space, B+1, W2, A2);
            temp1 = (temp1 .* coeff2).';
            temp2 = czt(temp1, 2*B+1, W1, A1);
            X_transform_subband(:,:,nn+1) = coeff22 * (temp2 .* coeff1);
        end
        Y_tb = ifft(X_transform_subband, [], 3) / M;
        y_sub = squeeze(Y_tb(k_idx, j_idx, :));

        % Sub-band low-rank: accumulate snapshots at r_rank, r_rank-1, r_rank-2, r_rank-3
        X_acc = zeros(2*B+1, B+1, N);
        X_acc_r1 = zeros(2*B+1, B+1, N);
        X_acc_r2 = zeros(2*B+1, B+1, N);
        % X_acc_r3 = zeros(2*B+1, B+1, N);

        for rr = 1:r_rank
            X_rr = zeros(2*B+1, B+1, N); % contribution of rank rr across all bins

            for nn = 0:N-1
                if nn < N/2
                    f_curr = fc + nn*freq_resolution;
                else
                    f_curr = fc + nn*freq_resolution - N*freq_resolution;
                end

                A2 = 1;
                W2 = exp( 1j*pi*f_curr/((fc+W)*B));
                coeff2 = exp(-1j*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list2/B)).';
                A1 = exp( 1j*pi*f_curr/(fc+W));
                W1 = exp( 1j*pi*f_curr/((fc+W)*B));
                coeff1 = exp(-1j*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list1/B)).';
                coeff22= exp( 1j*pi*f_curr*(sqrt(M)/2-1/2)/(fc+W));

                vr = V_corr(nn+1, :, rr).';
                ur = reshape(U_corr(nn+1, :, rr), [2*B+1, B+1]);
                sr = S_corr(nn+1, rr);

                yr = vr .* Y_f(:, nn+1);
                Y2 = reshape(yr, [sqrt(M), sqrt(M)]).';

                temp1 = czt(Y2, B+1, W2, A2);
                temp1 = (temp1 .* coeff2).';
                temp2 = czt(temp1, 2*B+1, W1, A1);
                X_ff  = coeff22 * (temp2 .* coeff1);

                X_rr(:,:,nn+1) = sr * (ur .* X_ff);
            end

            X_acc = X_acc + X_rr;

            % Save snapshots before reaching r_rank
            % if rr == r_rank - 3
            % X_acc_r3 = X_acc; 
            % end
            if rr == r_rank - 2
                X_acc_r2 = X_acc;
            end
            if rr == r_rank - 1
                X_acc_r1 = X_acc; 
            end
        end

        % Recover time-domain beam outputs from each snapshot
        y_sub_lr = squeeze(ifft(X_acc, [], 3) / M); 
        y_sub_lr = squeeze(y_sub_lr(k_idx, j_idx, :));
        y_sub_lr1 = squeeze(ifft(X_acc_r1, [], 3) / M); 
        y_sub_lr1 = squeeze(y_sub_lr1(k_idx, j_idx, :));
        y_sub_lr2 = squeeze(ifft(X_acc_r2, [], 3) / M);
        y_sub_lr2 = squeeze(y_sub_lr2(k_idx, j_idx, :));
        % y_sub_lr3 = squeeze(ifft(X_acc_r3, [], 3) / M); 
        % y_sub_lr3 = squeeze(y_sub_lr3(k_idx, j_idx, :));

        %% True Nyquist signal at phase centre
        s_nyq = sig_gen(a, f, n_sinusoids, n');

        %% SNR calculations
        SNRrec_s(ii,jj) = norm(s_nyq) / norm(s_nyq - s_s);
        SNRrec_sE(ii,jj) = norm(s_nyq) / norm(s_nyq - s_pE);
        SNRrec_s0(ii,jj) = norm(s_nyq) / norm(s_nyq - s_p0);
        SNRrec_sR(ii,jj) = norm(s_nyq) / norm(s_nyq - s_pR);
        SNRrec_s1(ii,jj) = norm(s_nyq) / norm(s_nyq - s_p1);
        SNRrec_s2(ii,jj) = norm(s_nyq) / norm(s_nyq - s_p2);
        % SNRrec_s3(ii,jj) = norm(s_nyq) / norm(s_nyq - s_p3);

        SNRrec_sSB(ii,jj) = norm(s_nyq) / norm(s_nyq - y_sub);
        SNRrec_sSBLR(ii,jj) = norm(s_nyq) / norm(s_nyq - y_sub_lr);
        SNRrec_sSBLR1(ii,jj)= norm(s_nyq) / norm(s_nyq - y_sub_lr1);
        SNRrec_sSBLR2(ii,jj)= norm(s_nyq) / norm(s_nyq - y_sub_lr2);
        % SNRrec_sSBLR3(ii,jj) = norm(s_nyq) / norm(s_nyq - y_sub_lr3);
    end
end

%% Figure
set(groot, 'defaultFigurePosition', get(groot, 'factoryFigurePosition'));

lrSph = 'FBST (Spherical)';
lrE = ['FBST (Estimate R=', num2str(R_est), ')'];
lrR = ['FBST (True R=', num2str(R), ')'];
lrR1 = ['FBST (R=', num2str(R-1), ')'];
lrR2 = ['FBST (R=', num2str(R-2), ')'];
% lrR3 = ['FBST (R=', num2str(R-3), ')'];
lrUPA = 'UPA FBST';
lrSB = 'Sub-Band';
lrSBLR = ['Sub-Band (R=', num2str(r_rank), ')'];
lrSBL1 = ['Sub-Band (R=', num2str(r_rank-1), ')'];
lrSBL2 = ['Sub-Band (R=', num2str(r_rank-2), ')'];
% lrSBL3 = ['Sub-Band (R=', num2str(r_rank-3), ')'];

figure;
hold on; grid on;

plot(SNRs, SNRs + db(M)/2, '-',  'LineWidth', 1.5,  'DisplayName', 'Ideal')
plot(SNRs, db(mean(SNRrec_s)), '-*', 'LineWidth', 1.5,  'DisplayName', lrSph)

% FBST curves
plot(SNRs, db(mean(SNRrec_sR)), '-^', 'LineWidth', 1, 'DisplayName', lrR)
plot(SNRs, db(mean(SNRrec_sE)), '-^', 'LineWidth', 1, 'DisplayName', lrE)
plot(SNRs, db(mean(SNRrec_s1)), '-^', 'LineWidth', 1, 'DisplayName', lrR1)
plot(SNRs, db(mean(SNRrec_s2)), '-^', 'LineWidth', 1, 'DisplayName', lrR2)
% plot(SNRs, db(mean(SNRrec_s3)), '-^', 'LineWidth', 1, 'DisplayName', lrR3)
plot(SNRs, db(mean(SNRrec_s0)), '-^', 'LineWidth', 1, 'DisplayName', lrUPA)

% Sub-band curves
plot(SNRs, db(mean(SNRrec_sSB)), '-v', 'LineWidth', 1, 'DisplayName', lrSB)
plot(SNRs, db(mean(SNRrec_sSBLR)), '-v', 'LineWidth', 1, 'DisplayName', lrSBLR)
plot(SNRs, db(mean(SNRrec_sSBLR1)), '-v', 'LineWidth', 1, 'DisplayName', lrSBL1)
plot(SNRs, db(mean(SNRrec_sSBLR2)), '-v', 'LineWidth', 1, 'DisplayName', lrSBL2)
% plot(SNRs, db(mean(SNRrec_sSBLR3)), '-v', 'LineWidth', 1, 'DisplayName', lrSBL3)

xlabel('Nominal SNR (dB)', 'Interpreter', 'latex')
ylabel('Beamformed SNR (dB)', 'Interpreter', 'latex')
lgd = legend('Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 10);
% lgd.Position(3) = lgd.Position(3) * 1.15;

fprintf('\nR (numerical rank of dL): %d\n', R);
fprintf('R_est: %d\n', R_est);
fprintf('r_rank (sub-band): %d\n', r_rank);

%% Supporting function
function X = sig_gen(a, f, n_sinusoids, t)
X = zeros(size(t));
for ii = 1:n_sinusoids
    X = X + a(ii) * exp(1j*2*pi*f(ii)*t);
end
end