%% BSNR Planar vs Cylindrical Antennas
% Determining how well the low rank update on the planar array works
clear
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

%% array spatial and temporal specificiations
M = 2^6; % array size
N = 2^6; % temporal samples
MN = M*N;
fc = 20e9;  % center frequency
c = physconst('LightSpeed');
lambda = c/fc; % wavelngth
k = 2*pi/lambda;
W = 5e9; % bandwidth
gamma = 2.5; % oversampling for nyquist
fs = gamma*W; % sampling frequency
T = 1/fs;
B = 64; % 8 phi // 8 theta - number of beams
phi = pi/4; % azimuth
theta = pi/4; % elevation

%% signal specs that do not need to be redifined in loop
n = [0:N-1]/fs; % temporal sample vectors
beta = 2; % oversampling for FE
L = ceil(beta/2 * N);
K = 2*L+1; % samples
delta = 1e-5;
exp_fac = 1;
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,K);
v_c = [sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)]; % normal vector for determining delays - cylindrical 

% conversion parameters
D_p = sqrt(M/2)*lambda; % planar aperature
a_0 = 10; % radius factor
S = a_0*D_p;

%% Planar array
m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
[X, Y] = meshgrid(m,m);
x_pos = [X(:), Y(:), zeros(M,1)]*lambda/2; % sensor positions

tau_p = x_pos*v_c/c; % relative delays to phase center
tp_array = n-tau_p; % delays across array and time
t_p = tp_array(:); 

% FE basis
%demod_phase = repmat(exp(-1j*2*pi*(fc)*tau_p),N,1);
A_p = exp(1i*2*pi*t_p*freq_samples); %.*demod_phase;

%% Cylindrical array
% vertical projection
Z = sqrt(S^2 - (x_pos(:,2).^2)) - S;
xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

tau_c = xyz_pos*v_c/c; % relative delays to phase center
tc_array = n-tau_c; % delays across array and time
t_c = tc_array(:); 

% FE basis
%demod_phase = repmat(exp(-1i*2*pi*(fc)*tau_s),N,1);
A_c = exp(1j*2*pi*t_c*freq_samples); %.*demod_phase;

%% low-rank update - planar -> sphere
dL = A_c ./ A_p;
dL_svd = svd(dL);
R = sum(dL_svd/dL_svd(1) > 1e-6); % rank of L

A_pc = zeros(size(A_p));
% for r = 1:R
%     Du = diag(U_r(:, r));
%     Dv = diag(V_r(:, r)');
% 
%     A_pd = A_pd + Du * A_p * Dv;
% end
R_est = round(sqrt(M)./(8*sqrt(2)*a_0) + 3);
Rr = max(R_est,R);
[U_r, S_r, V_r] = svds(dL, Rr);
for r = 1:Rr
    A_pc = A_pc + S_r(r,r) * (U_r(:, r) * (V_r(:, r)'));  % u_r v_r^H outer product
    % save lower rank updates - show failure 
    if r == Rr-1
        A_pc1 = A_pc;
    elseif r == Rr-2
        A_pc2 = A_pc;
    end
    if r == R % true
       A_pcR = A_pc;
    end
    if r == R_est % estimate
        A_pcE = A_pc;
    end     
end
A_pcE = A_p .* A_pcE; % nominal
A_pcR = A_p .* A_pcR; % true
A_pc1 = A_p .* A_pc1;
A_pc2 = A_p .* A_pc2;

%% SNR TRIALS - cylindrical array
trials = 20;
n_sinusoids = 100;
psi_nyq = exp(1j*2*pi*(n(:)*freq_samples(:).'));

SNRs = -20:10:50;
SNRrec_cE = zeros(trials,length(SNRs));
SNRrec_cR = zeros(trials,length(SNRs));
SNRrec_c1 = zeros(trials,length(SNRs));
SNRrec_c2 = zeros(trials,length(SNRs));
SNRrec_c0 = zeros(trials,length(SNRs));

SNRrec_c = zeros(trials,length(SNRs));
for ii = 1:trials
    for jj = 1:length(SNRs)
        SNR_dB = SNRs(jj); % signal to noise ratio
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_c);

        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));

        y = s + noise;

        w_pE = A_pcE'*y; % estimate
        w_pR = A_pcR'*y; % true
        w_p1 = A_pc1'*y;
        w_p2 = A_pc2'*y;
        w_p0 = A_p'*y; % planar

        w_c = A_c'*y; % cylinder

        beta_pE = (A_pcE'*A_pcE + (delta)*eye(K))\(w_pE); % estimate
        beta_pR = (A_pcR'*A_pcR + (delta)*eye(K))\(w_pR); % true
        beta_p1 = (A_pc1'*A_pc1 + (delta)*eye(K))\(w_p1);
        beta_p2 = (A_pc2'*A_pc2 + (delta)*eye(K))\(w_p2);
        beta_p0 = (A_p'*A_p + (delta)*eye(K))\(w_p0); % planar

        beta_c = (A_c'*A_c + (delta)*eye(K))\(w_c); % cylinder

        % approximations
        s_pE = psi_nyq*beta_pE; % estimate
        s_pR = psi_nyq*beta_pR; % true
        s_p1 = psi_nyq*beta_p1;
        s_p2 = psi_nyq*beta_p2;
        s_p0 = psi_nyq*beta_p0; % planar

        s_c = psi_nyq*beta_c; % cylinder

        s_nyq = sig_gen(a,f,n_sinusoids,n.');

        SNR_pE = (norm(s_nyq)/norm(s_pE-s_nyq)); % estimate
        SNR_pR = (norm(s_nyq)/norm(s_pR-s_nyq)); % true
        SNR_p1 = (norm(s_nyq)/norm(s_p1-s_nyq));
        SNR_p2 = (norm(s_nyq)/norm(s_p2-s_nyq));
        SNR_p0 = (norm(s_nyq)/norm(s_p0-s_nyq));

        SNR_c = (norm(s_nyq)/norm(s_c-s_nyq)); % cylinder

        SNRrec_cE(ii,jj) = SNR_pE; % estimate
        SNRrec_cR(ii,jj) = SNR_pR; % true
        SNRrec_c1(ii,jj) = SNR_p1;
        SNRrec_c2(ii,jj) = SNR_p2;
        SNRrec_c0(ii,jj) = SNR_p0; % planar

        SNRrec_c(ii,jj) = SNR_c; % cylinder
    end
end

%%
lrR_est = ['Estimate R=',num2str(R_est), ' FBST']; % estimate
lrR = ['True R=',num2str(R), ' FBST']; % true
% lrR1 = ['Low Rank R=',num2str(R-1), ' FBST'];
lrR2 = ['Low Rank R=',num2str(R-2), ' FBST'];
lrR3 = ['Low Rank R=',num2str(R-3), ' FBST'];
lrR0 = ['UPA FBST']; % planar

figure;
hold on
grid on
plot(SNRs,SNRs + db(M)/2,'-', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_c)),'LineStyle','-', 'Marker', '*', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_cR)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % true

plot(SNRs,db(mean(SNRrec_cE)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % estimate
plot(SNRs,db(mean(SNRrec_c2)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % two less
plot(SNRs,db(mean(SNRrec_c1)), 'LineStyle','-', 'Marker', '^','LineWidth',1) % three less
plot(SNRs,db(mean(SNRrec_c0)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % planar - no update

xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
lgd = legend({'Ideal','Cylindrical FBST', lrR, lrR_est, lrR2, lrR3, lrR0},'Location','northwest','Interpreter','latex', 'FontSize',11);
lgd.Position(3) = lgd.Position(3) * 1.14;

% % zoom
% x_zoom = [60 100];       % <-- change to the SNR region you want to zoom
% y_zoom = [90 140];     % <-- change to the SNR region of interest
% 
% inset = axes('Position',[0.63 0.3 0.25 0.25]); 
% 
% box on
% hold on
% grid on
% % Re-plot only the curves you need in the zoom inset
% plot(SNRs,SNRs + db(M)/2,'-', 'LineWidth',1)
% plot(SNRs,db(mean(SNRrec_c)),'LineStyle','-', 'Marker', '*', 'LineWidth',1)
% plot(SNRs,db(mean(SNRrec_cE)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % estimate
% %plot(SNRs,db(mean(SNRrec_cR)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % true
% plot(SNRs,db(mean(SNRrec_c1)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % two less
% plot(SNRs,db(mean(SNRrec_c2)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % two less
% 
% % Set zoom limits
% xlim(x_zoom);
% ylim(y_zoom);

err = norm(mean(SNRrec_cE - SNRrec_c)) / norm(mean(SNRrec_c)); % nominal
errR = norm(mean(SNRrec_cR - SNRrec_c)) / norm(mean(SNRrec_c)); % true
err2 = norm(mean(SNRrec_c2 - SNRrec_c)) / norm(mean(SNRrec_c));

fprintf('Error between Nominal Low Rank Update UPA and Cylindrical Array: %d\n', err);
fprintf('Error between True Low Rank Update UPA and Cylindrical Array: %d\n', errR);
fprintf('Error between Low Rank Update UPA and Cylindrical Array: %d\n', err2);


%% Supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*f(ii)*(t)));
    X = X + sig;
end
end