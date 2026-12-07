%% BSNR Planar vs Spherical Antennas with Non-Isotropic Sensors
% F = A_p .* Lc .* Ln
%   Lc : delay correction      (A_s ./ A_p)
%   Ln : radiation correction  ((v_s' n_hat)^(n/2))
%
% Orange = low-rank Lc at PREDICTED rank R_c_pred (the "estimate")
% Yellow = low-rank Lc at R_c_pred - 1            (under-truncated)
% Ground truth manifold F uses the TRUE Lc = A_s ./ A_p.
clear
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

%% ARRAY SPATIAL AND TEMPORAL SPECIFICATIONS
M = 2^10;
N = 2^7;
MN = M*N;
fc = 20e9;
c = physconst('LightSpeed');
lambda = c/fc;
k = 2*pi/lambda;
W = 10e9;
gamma = 2.5;
fs = gamma*W;
T = 1/fs;
B = 64;
phi = pi/4;
theta = pi/4;
n_dir = 8;                          % directivity exponent (even)
q = n_dir/2;

%% signal specs
n = (0:N-1)/fs;
beta = 2;
L = ceil(beta/2 * N);
K = 2*L+1;
delta = 1e-9;
exp_fac = 1;
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,K);
v_s = [sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)];

% conversion parameters
D_p = sqrt(M/2)*lambda;
a_0 = 2;
S = a_0*D_p;

%% Planar array
m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
[X, Y] = meshgrid(m,m);
x_pos = [X(:), Y(:), zeros(M,1)]*lambda/2;

tau_p = x_pos*v_s/c;
tp_array = n-tau_p;
t_p = tp_array(:);
A_p = exp(1i*2*pi*t_p*freq_samples);

%% Spherical array (positions and normals)
Z = sqrt(S^2 - (x_pos(:,1).^2 + x_pos(:,2).^2)) - S;
xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

% Surface normals: sphere center is at (0,0,-S) since z = sqrt(S^2 - r^2) - S
% puts the apex at the origin. Outward normal = (p - center)/S.
sphere_center = [0, 0, -S];
nhat = (xyz_pos - sphere_center) / S;          % M x 3, unit normals

tau_s = xyz_pos*v_s/c;
ts_array = n-tau_s;
t_s = ts_array(:);
A_s = exp(1j*2*pi*t_s*freq_samples);

%% Lc — TRUE delay correction (planar -> spherical)
Lc_true = A_s ./ A_p;
sLc = svd(Lc_true);
R_c = sum(sLc/sLc(1) > 1e-6);                  % numeric (true) rank
R_c_pred = round(sqrt(M)/(4*sqrt(2)*a_0) + 3); % predicted rank (the "estimate")

%% Low-rank approximations of TRUE Lc, built by accumulation
Rmax = max(R_c, R_c_pred);
[U_r, S_r, V_r] = svds(Lc_true, Rmax);
Lc_accum = zeros(size(Lc_true));
Lc_est = []; Lc1 = []; Lc2 = []; Lc3 = []; Lc_r = [];
for r = 1:Rmax
    Lc_accum = Lc_accum + S_r(r,r) * (U_r(:,r) * V_r(:,r)');
    if r == R_c_pred,     Lc_est = Lc_accum; end   % orange: at predicted rank
    if r == R_c_pred - 1, Lc1    = Lc_accum; end   % yellow: one below predicted
    if r == R_c_pred - 2, Lc2    = Lc_accum; end
    if r == R_c_pred - 3, Lc3    = Lc_accum; end
    if r == R_c,          Lc_r   = Lc_accum; end   % true numeric rank
end
% Fallbacks if R_c_pred - k <= 0
if isempty(Lc1), Lc1 = zeros(size(Lc_true)); end
if isempty(Lc2), Lc2 = zeros(size(Lc_true)); end
if isempty(Lc3), Lc3 = zeros(size(Lc_true)); end

%% Ln — radiation correction at the look direction
% [L_n^M(Theta_b)]_{k,b;m} is the multinomial expansion of (n_hat_m . v)^q.
% At the look direction v_s, this collapses to (n_hat_m . v_s)^q.
g_m   = max(nhat * v_s, 0).^q;                 % M x 1, per-sensor gain
% t_s = ts_array(:) is column-major over (sensor, time):
% [sensors @ t1; sensors @ t2; ...]
gain_MN = repmat(g_m, N, 1);                   % MN x 1
Ln    = repmat(gain_MN, 1, K);                 % MN x K

%% Multinomial factorization of g_m (rank-R_n, analytically exact)
% (n_hat_m . v_s)^q = sum_{k1+k2+k3=q} (q!/(k1!k2!k3!))
%                    * v_s_x^k1 * v_s_y^k2 * v_s_z^k3
%                    * n_hat_x_m^k1 * n_hat_y_m^k2 * n_hat_z_m^k3
terms = [];
for k1 = 0:q
    for k2 = 0:q-k1
        k3 = q - k1 - k2;
        terms(end+1, :) = [k1, k2, k3]; %#ok<SAGROW>
    end
end
R_n_enum = size(terms,1);
mcoef = zeros(R_n_enum,1);
for r = 1:R_n_enum
    mcoef(r) = factorial(q) / ...
        (factorial(terms(r,1))*factorial(terms(r,2))*factorial(terms(r,3)));
end
% u_r(v_s)
u_vs = zeros(R_n_enum,1);
for r = 1:R_n_enum
    u_vs(r) = mcoef(r) * v_s(1)^terms(r,1) * v_s(2)^terms(r,2) * v_s(3)^terms(r,3);
end
% n_tilde_r(m)
n_tilde = zeros(R_n_enum, M);
for r = 1:R_n_enum
    n_tilde(r,:) = (nhat(:,1).^terms(r,1) .* ...
                    nhat(:,2).^terms(r,2) .* ...
                    nhat(:,3).^terms(r,3)).';
end
R_n = R_n_enum;

% Exact rank-R_n reconstruction of g_m
g_m_r = (u_vs.' * n_tilde).';                  % M x 1, equals g_m to machine precision
gain_MN_r = repmat(g_m_r, N, 1);
Ln_r = repmat(gain_MN_r, 1, K);                % MN x K

%% Under-truncated Ln (drop weakest multinomial terms at v_s)
term_energy = (u_vs.^2) .* sum(n_tilde.^2, 2);
[~, drop_order] = sort(term_energy, 'ascend');
keep1 = drop_order(2:end);                             % drop weakest 1
keep2 = drop_order(3:end);                             % drop weakest 2
g_m_rL1 = (u_vs(keep1).' * n_tilde(keep1, :)).';       % rank R_n-1
g_m_rL2 = (u_vs(keep2).' * n_tilde(keep2, :)).';       % rank R_n-2
Ln_rL1 = repmat(repmat(g_m_rL1, N, 1), 1, K);
Ln_rL2 = repmat(repmat(g_m_rL2, N, 1), 1, K);

%% Rank summary
R_n_pred = (n_dir+2)*(n_dir+4)/8;
fprintf('\n====================  RANK SUMMARY  ====================\n');
fprintf('  Lc  (delay)          : R_c = %3d   predicted R_c_pred = %3d\n', R_c, R_c_pred);
fprintf('  Ln  (non-iso, q=%d)   : R_n = %3d   predicted = %3d\n', q, R_n, R_n_pred);
fprintf('=========================================================\n\n');

%% Ground-truth and approximate manifolds
% Ground truth: true spherical delays + true non-isotropic gain
F = A_s .* Ln;                                 % == A_p .* Lc_true .* Ln

% Orange: low-rank Lc at PREDICTED rank, exact Ln
A_psE = A_p .* Lc_est .* Ln_r;

% Under-truncated Lc versions (yellow etc.)
A_ps1 = A_p .* Lc1 .* Ln_r;                    % Lc at R_c_pred - 1
A_ps2 = A_p .* Lc2 .* Ln_r;                    % Lc at R_c_pred - 2
A_ps3 = A_p .* Lc3 .* Ln_r;                    % Lc at R_c_pred - 3

% Under-truncated Ln versions
A_psLn1  = A_p .* Lc_est .* Ln_rL1;            % Ln dropped by 1
A_psLn2  = A_p .* Lc_est .* Ln_rL2;            % Ln dropped by 2

% Ablations
A_psLcOnly = A_p .* Lc_est;                    % Lc only, NO Ln
A_psLnOnly = A_p .* Ln_r;                      % Ln only, NO Lc

%% Manifold-level sanity check
err_Ln    = norm(g_m  - g_m_r)  / norm(g_m);
err_Lc_E  = norm(Lc_true - Lc_est, 'fro') / norm(Lc_true, 'fro');
err_Lc_R  = norm(Lc_true - Lc_r,   'fro') / norm(Lc_true, 'fro');
err_M_E   = norm(F - A_psE,     'fro') / norm(F, 'fro');
err_M1    = norm(F - A_ps1,     'fro') / norm(F, 'fro');
err_M2    = norm(F - A_ps2,     'fro') / norm(F, 'fro');
err_M3    = norm(F - A_ps3,     'fro') / norm(F, 'fro');
err_MLn1  = norm(F - A_psLn1,   'fro') / norm(F, 'fro');
err_MLn2  = norm(F - A_psLn2,   'fro') / norm(F, 'fro');
err_MLcO  = norm(F - A_psLcOnly,'fro') / norm(F, 'fro');
err_MLnO  = norm(F - A_psLnOnly,'fro') / norm(F, 'fro');
fprintf('Manifold sanity checks:\n');
fprintf('  ||g_m - g_m_r||/||g_m||                    = %e\n', err_Ln);
fprintf('  ||Lc_true - Lc_est ||/||Lc_true|| (R_pred) = %e\n', err_Lc_E);
fprintf('  ||Lc_true - Lc_r   ||/||Lc_true|| (R_c)    = %e\n', err_Lc_R);
fprintf('  ||F - A_psE       ||/||F|| (orange)        = %e\n', err_M_E);
fprintf('  ||F - A_ps1       ||/||F|| (R_pred - 1)    = %e\n', err_M1);
fprintf('  ||F - A_ps2       ||/||F|| (R_pred - 2)    = %e\n', err_M2);
fprintf('  ||F - A_ps3       ||/||F|| (R_pred - 3)    = %e\n', err_M3);
fprintf('  ||F - A_psLn1     ||/||F|| (R_n - 1)       = %e\n', err_MLn1);
fprintf('  ||F - A_psLn2     ||/||F|| (R_n - 2)       = %e\n', err_MLn2);
fprintf('  ||F - A_psLcOnly  ||/||F|| (no Ln)         = %e\n', err_MLcO);
fprintf('  ||F - A_psLnOnly  ||/||F|| (no Lc)         = %e\n\n', err_MLnO);

%% SNR TRIALS — spherical+nonisotropic ground truth (F)
trials = 20;
n_sinusoids = 100;
psi_nyq = exp(1j*2*pi*(n(:)*freq_samples(:).'));

SNRs = -10:5:100;
SNRrec_sE    = zeros(trials,length(SNRs));     % orange: Lc at R_c_pred
SNRrec_s1    = zeros(trials,length(SNRs));     % yellow: Lc at R_c_pred - 1
SNRrec_s2    = zeros(trials,length(SNRs));
SNRrec_s3    = zeros(trials,length(SNRs));
SNRrec_sLn1  = zeros(trials,length(SNRs));
SNRrec_sLn2  = zeros(trials,length(SNRs));
SNRrec_sLcO  = zeros(trials,length(SNRs));
SNRrec_sLnO  = zeros(trials,length(SNRs));
SNRrec_s0    = zeros(trials,length(SNRs));     % UPA
SNRrec_s     = zeros(trials,length(SNRs));     % ground truth F

for ii = 1:trials
    for jj = 1:length(SNRs)
        SNR_dB = SNRs(jj);
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2);
        f = W*(2*rand(n_sinusoids,1)-1);
        % Source: sinusoids at true spherical delays, gain-shaded by g_m
        s = gain_MN .* sig_gen(a,f,n_sinusoids,t_s);

        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        y = s + noise;

        w_pE    = A_psE'*y;
        w_p1    = A_ps1'*y;
        w_p2    = A_ps2'*y;
        w_p3    = A_ps3'*y;
        w_pLn1  = A_psLn1'*y;
        w_pLn2  = A_psLn2'*y;
        w_pLcO  = A_psLcOnly'*y;
        w_pLnO  = A_psLnOnly'*y;
        w_p0    = A_p'*y;
        w_s     = F'*y;

        beta_pE    = (A_psE'    *A_psE     + delta*eye(K))\w_pE;
        beta_p1    = (A_ps1'    *A_ps1     + delta*eye(K))\w_p1;
        beta_p2    = (A_ps2'    *A_ps2     + delta*eye(K))\w_p2;
        beta_p3    = (A_ps3'    *A_ps3     + delta*eye(K))\w_p3;
        beta_pLn1  = (A_psLn1'  *A_psLn1   + delta*eye(K))\w_pLn1;
        beta_pLn2  = (A_psLn2'  *A_psLn2   + delta*eye(K))\w_pLn2;
        beta_pLcO  = (A_psLcOnly'*A_psLcOnly + delta*eye(K))\w_pLcO;
        beta_pLnO  = (A_psLnOnly'*A_psLnOnly + delta*eye(K))\w_pLnO;
        beta_p0    = (A_p'      *A_p       + delta*eye(K))\w_p0;
        beta_s     = (F'        *F         + delta*eye(K))\w_s;

        s_pE    = psi_nyq*beta_pE;
        s_p1    = psi_nyq*beta_p1;
        s_p2    = psi_nyq*beta_p2;
        s_p3    = psi_nyq*beta_p3;
        s_pLn1  = psi_nyq*beta_pLn1;
        s_pLn2  = psi_nyq*beta_pLn2;
        s_pLcO  = psi_nyq*beta_pLcO;
        s_pLnO  = psi_nyq*beta_pLnO;
        s_p0    = psi_nyq*beta_p0;
        s_s     = psi_nyq*beta_s;

        s_nyq = sig_gen(a,f,n_sinusoids,n.');

        SNRrec_sE(ii,jj)   = norm(s_nyq)/norm(s_pE   - s_nyq);
        SNRrec_s1(ii,jj)   = norm(s_nyq)/norm(s_p1   - s_nyq);
        SNRrec_s2(ii,jj)   = norm(s_nyq)/norm(s_p2   - s_nyq);
        SNRrec_s3(ii,jj)   = norm(s_nyq)/norm(s_p3   - s_nyq);
        SNRrec_sLn1(ii,jj) = norm(s_nyq)/norm(s_pLn1 - s_nyq);
        SNRrec_sLn2(ii,jj) = norm(s_nyq)/norm(s_pLn2 - s_nyq);
        SNRrec_sLcO(ii,jj) = norm(s_nyq)/norm(s_pLcO - s_nyq);
        SNRrec_sLnO(ii,jj) = norm(s_nyq)/norm(s_pLnO - s_nyq);
        SNRrec_s0(ii,jj)   = norm(s_nyq)/norm(s_p0   - s_nyq);
        SNRrec_s (ii,jj)   = norm(s_nyq)/norm(s_s    - s_nyq);
    end
end

%% Plot
lrR_est = ['R_c=',num2str(R_c_pred),', R_n=',num2str(R_n),' FBST'];
lrR1    = ['Low Rank R_c=',num2str(max(R_c_pred-1,1)),' FBST'];
%lrR2   = ['Low Rank R_c=',num2str(max(R_c_pred-2,1)),' FBST'];
lrRLn1  = ['Low Rank R_n=',num2str(R_n-1),' FBST'];
%lrRLn2 = ['Low Rank R_n=',num2str(R_n-2),' FBST'];
lrLcO   = 'Lc only (no Ln) FBST';
lrLnO   = 'Ln only (no Lc) FBST';
lrR0    = 'UPA FBST';

figure;
hold on
grid on
plot(SNRs,SNRs + db(M)/2,'-k', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_s )),   'LineStyle','-', 'Marker','*', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_sE)),   'LineStyle','-', 'Marker','x', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_s1)),   'LineStyle','-', 'Marker','^', 'LineWidth',1)
%plot(SNRs,db(mean(SNRrec_s2)),  'LineStyle','-', 'Marker','^', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_sLcO)), 'LineStyle','-', 'Marker','^', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_sLn1)), 'LineStyle','-', 'Marker','v', 'LineWidth',1)
%plot(SNRs,db(mean(SNRrec_sLn2)),'LineStyle','-', 'Marker','v', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_sLnO)), 'LineStyle','-', 'Marker','v', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_s0)),   'LineStyle','-', 'Marker','x', 'LineWidth',1)

xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
lgd = legend({'Ideal','Spherical+NonIso FBST', lrR_est, lrR1, lrLcO, ...
              lrRLn1, lrLnO, lrR0}, ...
             'Location','northwest','Interpreter','latex', 'FontSize',11);
lgd.Position(3) = lgd.Position(3) * 1.14;

errE    = norm(mean(SNRrec_sE   - SNRrec_s)) / norm(mean(SNRrec_s));
err1    = norm(mean(SNRrec_s1   - SNRrec_s)) / norm(mean(SNRrec_s));
err2    = norm(mean(SNRrec_s2   - SNRrec_s)) / norm(mean(SNRrec_s));
err3    = norm(mean(SNRrec_s3   - SNRrec_s)) / norm(mean(SNRrec_s));
errLn1  = norm(mean(SNRrec_sLn1 - SNRrec_s)) / norm(mean(SNRrec_s));
errLn2  = norm(mean(SNRrec_sLn2 - SNRrec_s)) / norm(mean(SNRrec_s));
errLcO  = norm(mean(SNRrec_sLcO - SNRrec_s)) / norm(mean(SNRrec_s));
errLnO  = norm(mean(SNRrec_sLnO - SNRrec_s)) / norm(mean(SNRrec_s));
fprintf('Recovery error vs Spherical+NonIso (full F):\n');
fprintf('  R_c_pred,R_n : %e\n', errE);
fprintf('  R_c_pred - 1 : %e\n', err1);
fprintf('  R_c_pred - 2 : %e\n', err2);
fprintf('  R_c_pred - 3 : %e\n', err3);
fprintf('  R_n - 1      : %e\n', errLn1);
fprintf('  R_n - 2      : %e\n', errLn2);
fprintf('  Lc only      : %e\n', errLcO);
fprintf('  Ln only      : %e\n', errLnO);

%% Supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids
    sig = (a(ii)*exp(1i*2*pi*f(ii)*(t)));
    X = X + sig;
end
end