%% Regularized LS estimation of covariance-model coefficients on a sparse linear array
clear; clc; close; rng(0);

%% 1. Array geometry: coprime SLA
M = 3;  N_co = 5;
sensors = unique([ (0:N_co-1)*M, (0:2*M-1)*N_co ]);
N = numel(sensors);
fprintf('Sparse array has %d sensors at positions: %s\n', N, mat2str(sensors));

%% 2. Basis: fine angular grid (intentionally overcomplete -> B''B singular)
K = 361;                                 % fine grid -> ill-conditioned
theta_grid = linspace(-pi/2, pi/2, K);
sin_grid   = sin(theta_grid);

%% 3. Build B (N^2 x K)
[L, Mn] = ndgrid(1:N, 1:N);
lag_vec = sensors(L(:)) - sensors(Mn(:));
B = exp(-1j*pi * lag_vec(:) * sin_grid);

fprintf('B is %d x %d. cond(B''B) = %.2e\n', size(B,1), size(B,2), cond(B'*B));

%% 4. Simulate snapshots
true_angles = [-30, 10, 40] * pi/180;
true_powers = [1.0, 0.7, 1.2];
sigma2_n    = 0.1;
T           = 500;

A_true = exp(-1j*pi * sensors(:) * sin(true_angles));
Y = zeros(N, T);
for t = 1:T
    s = sqrt(true_powers(:)/2) .* (randn(numel(true_angles),1) + 1j*randn(numel(true_angles),1));
    n = sqrt(sigma2_n/2)       * (randn(N,1)                  + 1j*randn(N,1));
    Y(:,t) = A_true * s + n;
end

%% 5. Accumulate z_bar
z_bar = zeros(N*N, 1);
for t = 1:T
    yt = Y(:,t);
    z_bar = z_bar + kron(conj(yt), yt);
end
z_bar = z_bar / T;

%% 6. Stack to real-valued problem (so all solvers handle it uniformly)
B_r = [real(B); imag(B)];
z_r = [real(z_bar); imag(z_bar)];

%% 7a. Unconstrained LS (will fail or be garbage when K > N^2)
alpha_ls = real(pinv(B) * z_bar);

%% 7b. Ridge / Tikhonov regression
lambda_ridge = 1e-2 * trace(B'*B) / K;   % scale-aware default
alpha_ridge  = real( (B'*B + lambda_ridge*eye(K)) \ (B'*z_bar) );

%% 7c. Non-negative LS (no regularization, just constraint)
alpha_nnls = lsqnonneg(B_r, z_r);

%% 8. Plot
figure('Position',[100 100 800 700]);
hold on
grid on
plot(theta_grid*180/pi, alpha_ls)
    title('Unconstrained LS (pinv)');
plot(theta_grid*180/pi, alpha_ridge)
    title(sprintf('Ridge (L2), \\lambda = %.2e', lambda_ridge));
plot(theta_grid*180/pi, alpha_nnls)
    title('NNLS');
legend('LS', 'Tikhonov', 'NNLS')
fprintf('\nTrue angles (deg): %s\n', mat2str(true_angles*180/pi));
