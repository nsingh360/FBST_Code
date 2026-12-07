%% Compare FBST planar vs Fourier vs SubBand - Sphere
% show the BSNR of different algorithms on the spherical array
clc
clear all
close all
%% Parameters
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.05;

M = 2^10; 
N = 2^6;
L = ceil(N);
MN = M*N;
fc = 20e9;
c = physconst('LightSpeed');
Ws = 5e9;
fc_tilde = (fc+Ws);
fc_norm = fc/fc_tilde;
lambda = c/(fc_tilde);
W = 5e9;
fs = 2*W;
T = 1/fs;

m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
n = [0:N-1]/fs;

%% Steering direction
B = 25;
num_basis = 2*L+1;
K = linspace(-B,B,2*B+1);
J = linspace(0,B,B+1);
k_idx = 39;
j_idx = 20;

theta = asin(sqrt(J(j_idx)^2 + K(k_idx)^2)/(B));
phi = asin(K(k_idx)/(sqrt(J(j_idx)^2 + K(k_idx)^2)));

%% signal specs that do not need to be redifined in loop
L = ceil(N);
delta = 1e-5;
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
freq_resolution = fs/N;
v_s = [sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)]; % normal vector for determining delays - spherical 

% conversion parameters
D_p = sqrt(M/2)*lambda; % planar aperature
a_0 = 10; % radius factor
S = a_0*D_p;

%% Planar array
[X, Y] = meshgrid(m*lambda/2,m*lambda/2);
x_pos = [X(:), Y(:), zeros(M,1)]; % sensor positions
x_pos_n = X(:);
y_pos_n = Y(:);

tau_p = x_pos*v_s/c; % relative delays to phase center
tp_array = n-tau_p; % delays across array and time
t_p = tp_array(:); 

% FE basis
demod_phase_planar = repmat(exp(-1j*2*pi*(fc)*tau_p),N,1);
A_p = exp(1i*2*pi*t_p*freq_samples).*demod_phase_planar;

%% Spherical array
% vertical projection
Z = sqrt(S^2 - (x_pos(:,2).^2)) - S;
xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

tau_s = xyz_pos*v_s/c; % relative delays to phase center
ts_array = n-tau_s; % delays across array and time
t_s = ts_array(:); 

% FE basis
demod_phase = repmat(exp(-1j*2*pi*(fc)*tau_s),N,1);
A_s = exp(1j*2*pi*t_s*freq_samples).*demod_phase;

%% low-rank update
dL = A_s ./ A_p;
dL_svd = svd(dL);
R = sum(dL_svd/dL_svd(1) > 1e-6); % rank of L

A_ps = zeros(size(A_p));
% for r = 1:R
%     Du = diag(U_r(:, r));
%     Dv = diag(V_r(:, r)');
% 
%     A_pd = A_pd + Du * A_p * Dv;
% end
R_est = round(sqrt(M)./(16*sqrt(2)*a_0) + 3);
Rr = max(R_est,R);
[U_r, S_r, V_r] = svds(dL, Rr);
for r = 1:Rr
    A_ps = A_ps + S_r(r,r) * (U_r(:, r) * (V_r(:, r)'));  % u_r v_r^H outer product
    % save lower rank updates - show failure 
    if r == R
       A_psR = A_ps;
    end
    if r == R_est
        A_psE = A_ps;
    end     
    if r == R-1
        A_p1 = A_ps;
    end
    if r == R-2
        A_p2 = A_ps;
    end
end
A_psE = A_p .* A_psE; % estimate
A_psR = A_p .* A_psR; % true
A_p1 = A_p .* A_p1;
A_p2 = A_p .* A_p2;

%% low rank subband processing precompute
num_beams = length(K)*length(J);
r_rank = 5;%Rr;
cyl = 0;

U_corr = zeros(N, num_beams, r_rank);
V_corr = zeros(N, M, r_rank);
S_corr = zeros(N, r_rank);

for nn = 0:N-1
    if nn < N/2
        f_curr = fc + nn*freq_resolution;
    else
        f_curr = fc + nn*freq_resolution - N*freq_resolution;
    end

    L_correction = zeros(M, num_beams);
    cnt = 1;
    for j = 1:length(J)
        for k = 1:length(K)
            sinsin = K(k)/B;
            L_correction(:,cnt) = exp(1i*2*pi*(y_pos_n.^2)*(sinsin^2)*f_curr/(2*S*c));

            cnt = cnt + 1;
        end
    end

    [Uu, Ss, Vv] = svds(L_correction', r_rank);
    U_corr(nn+1, :, :) = Uu;
    S_corr(nn+1, :) = diag(Ss(1:r_rank, 1:r_rank));
    V_corr(nn+1, :, :) = conj(Vv); 
end

%% BSNR trials
trials = 20;
n_sinusoids = 100;
psi_nyq = exp(1j*2*pi*(n(:)*freq_samples));

SNRs = -30:6:30;
SNRrec_s = zeros(trials,length(SNRs)); % sphere

SNRrec_sE = zeros(trials,length(SNRs)); % estimate
SNRrec_s0 = zeros(trials,length(SNRs)); % planar

SNRrec_s1 = zeros(trials,length(SNRs)); % estimate
SNRrec_s2 = zeros(trials,length(SNRs)); % planar

SNRrec_sSB = zeros(trials,length(SNRs)); % subband
SNRrec_sSBLR = zeros(trials,length(SNRs)); % subband low rank
K_fe = 2*L+1;
for ii = 1:trials
    fprintf(['Trial', num2str(ii), ' / ', num2str(trials)]);
    fprintf("\n");
    for jj = 1:length(SNRs)
        SNR_dB = SNRs(jj); % signal to noise ratio
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_s);

        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        
        y = (s.*demod_phase) + noise;

        %%%% fourier based %%%%
        w_pE = A_psE'*y; % estimate
        w_p0 = A_p'*y; % planar
        w_s = A_s'*y; % sphere

        beta_pE = (A_psE'*A_psE + (delta)*eye(2*L+1))\(w_pE); % estimate
        beta_p0 = (A_p'*A_p + (delta)*eye(2*L+1))\(w_p0); % planar
        beta_s = (A_s'*A_s + (delta)*eye(2*L+1))\(w_s); % sphere

        s_pE = psi_nyq*beta_pE; % estimate
        s_p0 = psi_nyq*beta_p0; % planar
        s_s = psi_nyq*beta_s; % sphere
        
        % Low-rank FBST: R-1
        w_p1 = A_p1' * y;
        beta_p1 = (A_p1'*A_p1 + delta*eye(K_fe)) \ w_p1;
        s_p1 = psi_nyq * beta_p1;

        % Low-rank FBST: R-2
        w_p2 = A_p2' * y;
        beta_p2 = (A_p2'*A_p2 + delta*eye(K_fe)) \ w_p2;
        s_p2 = psi_nyq * beta_p2;

        %%%% subband %%%% 
        % y_2d = reshape(y, [M, N]);
        % Y_f = fft(y_2d.').';  
        % Y_f_3d = reshape(Y_f, [sqrt(M), sqrt(M), N]);
        % 
        % % normal subband processing
        % X_transform_subband = zeros(2*B+1, B+1, N);
        % beam_list2 = linspace(0, B, B+1);
        % beam_list1 = linspace(0, 2*B, 2*B+1);
        % 
        % for nn = 0:N-1
        %     y_array_space = Y_f_3d(:,:,nn+1).';
        % 
        %     if nn < N/2
        %         f_curr = fc + nn*freq_resolution;
        %     else
        %         f_curr = fc + nn*freq_resolution - N*freq_resolution;
        %     end
        % 
        %     % CZT along columns (J-dimension)
        %     A2 = 1;
        %     W2 = exp( 1i*pi*f_curr/((fc+W)*B));
        %     coeff2 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list2/B)).';
        %     temp1 = czt(y_array_space, B+1, W2, A2);
        %     temp1 = (temp1 .* coeff2).';
        % 
        %     % CZT along rows (K-dimension)
        %     A1 = exp(1i*pi*f_curr/(fc+W));
        %     W1 = exp(1i*pi*f_curr/((fc+W)*B));
        %     coeff1 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list1/B)).';
        %     coeff22 = exp(1i*pi*f_curr*(sqrt(M)/2-1/2)/(fc+W));
        %     temp2 = czt(temp1, 2*B+1, W1, A1);
        % 
        %     X_transform_subband(:,:,nn+1) = coeff22*(temp2 .* coeff1);
        % end
        % 
        % % Time-domain beam output (far-field)
        % Y_time_beamspace = ifft(X_transform_subband, [], 3)/M;
        % y_sub = squeeze(Y_time_beamspace(k_idx, j_idx, :));
        % 
        % %%%% subband low rank %%%%
        % X_transform_subband_lowrank = zeros(2*B+1, B+1, N);
        % 
        % for nn = 0:N-1
        %     if nn < N/2
        %         f_curr = fc + nn*freq_resolution;
        %     else
        %         f_curr = fc + nn*freq_resolution - N*freq_resolution;
        %     end
        % 
        %     % Precompute CZT parameters once per frequency bin
        %     A2 = 1;
        %     W2 = exp(1i*pi*f_curr/((fc+W)*B));
        %     coeff2 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list2/B)).';
        %     A1 = exp(1i*pi*f_curr/(fc+W));
        %     W1 = exp(1i*pi*f_curr/((fc+W)*B));
        %     coeff1 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list1/B)).';
        %     coeff22 = exp(1i*pi*f_curr*(sqrt(M)/2-1/2)/(fc+W));
        % 
        %     X_rank = zeros(2*B+1, B+1);
        %     for rr = 1:r_rank
        %         % Extract rank-r factors
        %         vr = V_corr(nn+1, :, rr).';
        %         ur = reshape(U_corr(nn+1, :, rr), [2*B+1, B+1]); 
        %         sr = S_corr(nn+1, rr);
        % 
        %         yr = vr .* Y_f(:, nn+1); 
        %         Y2 = reshape(yr, [sqrt(M), sqrt(M)]).';
        % 
        %         temp1 = czt(Y2, B+1, W2, A2);
        %         temp1 = (temp1 .* coeff2).';
        %         temp2 = czt(temp1, 2*B+1, W1, A1);
        %         X_ff = coeff22 * (temp2 .* coeff1);
        % 
        %         X_rank = X_rank + sr * (ur .* X_ff);
        %     end
        % 
        %     X_transform_subband_lowrank(:,:,nn+1) = X_rank;
        % end
        % 
        % % Time-domain beam output (low-rank corrected)
        % Y_time_beamspace = ifft(X_transform_subband_lowrank, [], 3)/M;
        % y_sub_lowrank = squeeze(Y_time_beamspace(k_idx, j_idx, :));

        % true nyquist
        s_nyq = sig_gen(a,f,n_sinusoids,n');

        SNR_pE = (norm(s_nyq)/norm(s_nyq-s_pE)); % estimate
        SNR_p0 = (norm(s_nyq)/norm(s_nyq-s_p0)); % planar
        SNR_s = (norm(s_nyq)/norm(s_nyq - s_s)); % sphere

        SNR_s1 = (norm(s_nyq)/norm(s_nyq - s_p1)); % R-1
        SNR_s2 = (norm(s_nyq)/norm(s_nyq - s_p2)); % R-2

        % SNR_sb = (norm(s_nyq)/norm(s_nyq - y_sub)); % subband
        % SNR_sblr = (norm(s_nyq)/norm(s_nyq - y_sub_lowrank)); % subband low rank

        SNRrec_sE(ii,jj) = SNR_pE; % estimate
        SNRrec_s0(ii,jj) = SNR_p0; % planar
        SNRrec_s(ii,jj) = SNR_s; % sphere

        SNRrec_s1(ii,jj) = SNR_s1; % low rank R-1
        SNRrec_s2(ii,jj) = SNR_s2; % low rank R-2

        % SNRrec_sSB(ii,jj) = SNR_sb; % subband processing
        % SNRrec_sSBLR(ii,jj) = SNR_sblr; % subband low rank processing
    end
end

%% Figures
set(groot, 'defaultFigurePosition', get(groot, 'factoryFigurePosition'));

% legend
lrE = ['FBST (Estimate R=',num2str(R_est),')']; % estimate
lrR1 = ['FBST (Low Rank R=', num2str(R_est-1), ')'];
lrR2 = ['FBST (Low Rank R=', num2str(R_est-2), ')'];
lrR0 = ['FBST (UPA)']; % planar
lrSB = ['Sub-Band']; % subband
lrSBLR = ['Sub-Band (Low Rank R=', num2str(r_rank), ')']; % subband low rank

figure;
hold on
grid on
plot(SNRs,SNRs + db(M)/2,'-', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_s)),'LineStyle','-', 'Marker', '*', 'LineWidth',1) % sphere

plot(SNRs,db(mean(SNRrec_sE)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % estimate

plot(SNRs,db(mean(SNRrec_s1)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % R-1
plot(SNRs,db(mean(SNRrec_s2)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % R-2

plot(SNRs,db(mean(SNRrec_s0)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % planar

plot(SNRs,db(mean(SNRrec_sSB)), 'LineStyle','-', 'Marker', 'v', 'LineWidth',1) % subband
plot(SNRs,db(mean(SNRrec_sSBLR)), 'LineStyle','-', 'Marker', 'v', 'LineWidth',1) % subband low rank

xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
lgd = legend({'Ideal','FBST (Cylindrical)', lrE, lrR1, lrR2, lrR0, lrSB, lrSBLR},'Location','northwest','Interpreter', 'latex', 'FontSize', 10);
lgd.Position(3) = lgd.Position(3) * 1.1;

%% Supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*f(ii)*(t)));
    X = X + sig;
end
end

%% TODO
% add these results to paper
% change FLOPS code for spherical case
