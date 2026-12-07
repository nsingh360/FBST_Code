%% Sparse array lag sampling and reconstruction
clear; close all
rng(randi([1,10000]))

%% Parameters
N     = 2^12;                       % snapshots (more helps sparse case)
k0    = pi;                         % positions in units of lambda/2
theta = pi/4;
u_s   = sin(theta);
P_k   = 1;
N0    = 0.1;

%% Sparse (nested) array geometry
N1 = 4;  N2 = 4;
pos_sparse = [(1:N1).'; ((1:N2)*(N1+1)).'] - 1; 
M_sparse = numel(pos_sparse); 
M = N2*(N1+1); 
pos_ula = (0:M-1).';

fprintf('Physical sparse sensors: %d | Virtual ULA size: %d\n', M_sparse, M);
figure; 
hold on
plot(pos_sparse, zeros(size(pos_sparse)), 'x', 'MarkerSize',10);
plot(pos_ula, zeros(size(pos_ula)), 'o');
legend('sparse (physical)','virtual ULA');
xlabel('position (\lambda/2)'); 
ylim([-0.2 0.4])
title('Array geometry')

%% Snapshots from the SPARSE array
a_sparse = exp(-1j*k0*pos_sparse*u_s);
s  = sqrt(P_k)/sqrt(2) * (randn(1,N) + 1j*randn(1,N));
Nz = sqrt(N0/2) * (randn(M_sparse,N) + 1j*randn(M_sparse,N));
X  = a_sparse*s + Nz; 

%% Empirical covariance of the physical array (M_sparse x M_sparse)
R_hat_sparse = (X*X')/N;

%% Sample r(m) by pair-based redundancy averaging (no R_hat needed)
r_hat = zeros(M,1);
for mm = 0:M-1
    [I,J] = find(pos_sparse - pos_sparse.' == mm);

    r_hat(mm+1) = mean( sum(X(I,:) .* conj(X(J,:)), 2) ) / N;
end

%% Matrices to compare
R_samp = toeplitz(r_hat, conj(r_hat)); 

a_ula  = exp(-1j*k0*pos_ula*u_s);
R_true = P_k*(a_ula*a_ula') + N0*eye(M); 

%% Covariance visualizations
figure;
subplot(1,3,1); imagesc(abs(R_true)); 
axis square; 
colorbar
title(sprintf('|R_{true}| full ULA (%dx%d)', M, M))
subplot(1,3,2); imagesc(abs(R_samp)); 
axis square; 
colorbar
title('|R_{samp}| reconstructed from sparse lags')
subplot(1,3,3); imagesc(abs(R_hat_sparse)); 
axis square; 
colorbar
title(sprintf('|R_{hat}| sparse physical (%dx%d)', M_sparse, M_sparse))

%% Eigenvalues
ev_true = sort(real(eig(R_true)), 'descend');
ev_samp = sort(real(eig(R_samp)), 'descend');
ev_hat  = sort(real(eig(R_hat_sparse)), 'descend');

figure; 
hold on
grid on
semilogy(1:M, ev_true, 'x-');
semilogy(1:M, ev_samp, 'o-');
semilogy(1:M_sparse, ev_hat,  '+-');
yline(N0,'--','N_0');
set(gca,'YScale','log')
xlabel('index'); ylabel('eigenvalue');
legend('R_{true} (full ULA)','R_{samp} (reconstructed)','R_{hat} (sparse physical)')
title('Eigenvalues')

%% Error 
err_tr = norm(R_true - R_samp, 'fro') / norm(R_true, 'fro');
fprintf('Relative error, R_samp vs R_true (both %dx%d): %.4e\n', M, M, err_tr);