%% Adaptive beamforming on a sparse linear array, working directly from
%  sampled r values -- no stored NxN R_hat, model-based covariance.
%
%  Two beamformers shown:
%    (1) Model-based MVDR using R(alpha) = sum_k alpha_k * Phi_k
%        applied implicitly via mat-vec products (no stored R).
%    (2) Co-array MVDR on the virtual ULA built from r_hat(delta).
%
%  Compared against:
%    - Conventional MVDR on the raw sample covariance R_hat
%    - Delay-and-sum (non-adaptive) baseline

clear; clc; rng(0);

%% 1. Sparse array (nested array: gives a hole-free co-array)
N1 = 4; N2 = 4;
sensors = [1:N1, (1:N2)*(N1+1)] - 1;       % nested array positions
N = numel(sensors);
fprintf('Nested array: %d sensors at %s\n', N, mat2str(sensors));

%% 2. Angle grid + steering vectors at sparse sensors
K = 361;
theta_grid = linspace(-pi/2, pi/2, K);
A_grid = exp(-1j*pi * sensors(:) * sin(theta_grid));   % N x K

%% 3. Build B
[Lr, Mr] = ndgrid(1:N, 1:N);
lag_pair = sensors(Lr(:)) - sensors(Mr(:));
B = exp(-1j*pi * lag_pair(:) * sin(theta_grid));        % N^2 x K

lambda = 1e-2 * trace(B'*B)/K;
BtB_reg = B'*B + lambda*eye(K);
solve_alpha = @(zb) real(BtB_reg \ (B'*zb));

%% 4. Simulate
true_angles = [-25, 5, 30] * pi/180;
true_powers = [1.0, 0.6, 1.2];
sigma2_n    = 0.1;
T           = 200;

A_true = exp(-1j*pi*sensors(:)*sin(true_angles));
Y = zeros(N,T);
for t = 1:T
    s = sqrt(true_powers(:)/2).*(randn(numel(true_angles),1) + 1j*randn(numel(true_angles),1));
    n = sqrt(sigma2_n/2)*(randn(N,1)+1j*randn(N,1));
    Y(:,t) = A_true*s + n;
end

%% 5. Sample r values: accumulate z_bar, never form NxN
z_bar = zeros(N*N,1);
for t = 1:T
    z_bar = z_bar + kron(conj(Y(:,t)), Y(:,t));
end
z_bar = z_bar / T;

%% 6. Fit alpha (model-based covariance)
alpha_hat = lsqnonneg([real(B); imag(B)], [real(z_bar); imag(z_bar)]);
% noise-floor estimate (pulls out diagonal contribution)
sigma2_hat = max( real(mean(z_bar(1:N+1:end))) - sum(alpha_hat), 0.01*mean(true_powers) );

%% 7a. MODEL-BASED MVDR (no stored R)
%  R = A_grid * diag(alpha) * A_grid' + sigma2 * I
%  We never form R; we just need R*x and R\x.
%  R*x  = A_grid * (alpha .* (A_grid'*x)) + sigma2*x
%  R\x  = solved by conjugate gradient using the matvec above.
Rmul = @(x) A_grid * (alpha_hat .* (A_grid'*x)) + sigma2_hat*x;

P_model = zeros(K,1);
for k = 1:K
    a = A_grid(:,k);
    Rinv_a = pcg_silent(Rmul, a, 1e-8, 200);     % iterative solve of R*x = a
    P_model(k) = 1 / real(a' * Rinv_a);
end

%% 7b. CO-ARRAY MVDR via virtual ULA
%  Build r_hat(delta) for each unique lag, then form Toeplitz virtual R.
all_lags = lag_pair(:);
unique_lags = unique(all_lags);
r_hat = zeros(numel(unique_lags),1);
for i = 1:numel(unique_lags)
    r_hat(i) = mean(z_bar(all_lags == unique_lags(i)));
end
% Largest contiguous segment around 0
max_lag = max(unique_lags);
co_lags = -max_lag:max_lag;
r_co = zeros(size(co_lags));
for i = 1:numel(co_lags)
    idx = find(unique_lags == co_lags(i), 1);
    if ~isempty(idx), r_co(i) = r_hat(idx); end
end
L = max_lag + 1;
R_virtual = toeplitz(r_co(L:end), conj(r_co(L:-1:1)));   % L x L Toeplitz
% Spatial smoothing to restore rank
Lss = ceil(L/2);
R_ss = zeros(Lss);
for i = 1:(L - Lss + 1)
    R_ss = R_ss + R_virtual(i:i+Lss-1, i:i+Lss-1);
end
R_ss = R_ss / (L - Lss + 1);
R_ss = R_ss + 1e-3*trace(R_ss)/Lss * eye(Lss);
A_virt = exp(-1j*pi*(0:Lss-1)' * sin(theta_grid));
P_coarray = zeros(K,1);
for k = 1:K
    a = A_virt(:,k);
    P_coarray(k) = 1 / real(a' * (R_ss \ a));
end

%% 7c. Conventional MVDR on raw R_hat (baseline that DOES form R)
R_raw = (Y*Y')/T + 1e-3*trace(Y*Y'/T)/N * eye(N);
P_raw = zeros(K,1);
for k = 1:K
    a = A_grid(:,k);
    P_raw(k) = 1 / real(a' * (R_raw \ a));
end

%% 7d. Delay-and-sum baseline
P_das = zeros(K,1);
for k = 1:K
    a = A_grid(:,k);
    P_das(k) = real(a' * R_raw * a) / N^2;
end

%% 8. Plot
figure('Position',[100 100 900 500]);
plot(theta_grid*180/pi, 10*log10(P_das/max(P_das)), ':', 'LineWidth',1); hold on;
plot(theta_grid*180/pi, 10*log10(P_raw/max(P_raw)), 'LineWidth',1.2);
plot(theta_grid*180/pi, 10*log10(P_model/max(P_model)),  'LineWidth',1.6);
plot(theta_grid*180/pi, 10*log10(P_coarray/max(P_coarray)), '--','LineWidth',1.6);
xline(true_angles*180/pi, ':r');
xlabel('angle (deg)'); ylabel('normalized power (dB)');
ylim([-40 2]); grid on;
legend('DAS (baseline)', 'MVDR on raw R\_hat', ...
       'Model-based MVDR (no stored R)', 'Co-array MVDR (virtual ULA)', ...
       'true angles', 'Location','SouthEast');
title(sprintf('Adaptive beamforming, N=%d sensors, T=%d snapshots', N, T));

%% --- Helper: silent preconditioned CG (no preconditioner, just CG) ---
function x = pcg_silent(Afun, b, tol, maxit)
    x = zeros(size(b));
    r = b;
    p = r;
    rs_old = real(r'*r);
    for it = 1:maxit
        Ap = Afun(p);
        alpha_cg = rs_old / real(p'*Ap);
        x = x + alpha_cg*p;
        r = r - alpha_cg*Ap;
        rs_new = real(r'*r);
        if sqrt(rs_new) < tol*sqrt(real(b'*b)), return; end
        p = r + (rs_new/rs_old)*p;
        rs_old = rs_new;
    end
end