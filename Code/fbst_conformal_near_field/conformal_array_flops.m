clear
clc
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

M_lst = 2.^(2:2:20);
exp_fac = 1.005;
trials = 1;

Runtime_fbst_superfast_conformal = zeros(trials, length(M_lst));
Runtime_fbst_precompute_conformal = zeros(trials,length(M_lst));

Runtime_fbst_superfast = zeros(trials, length(M_lst));
Runtime_fbst_precompute = zeros(trials, length(M_lst));
Runtime_ds_16_tap = zeros(trials, length(M_lst));
Runtime_ds_32_tap = zeros(trials, length(M_lst));
Runtime_fast_ds_16_tap = zeros(trials, length(M_lst));
Runtime_fast_ds_32_tap = zeros(trials, length(M_lst));

Runtime_DFT_beamformer = zeros(trials, length(M_lst));

Runtime_chirp_z = zeros(trials, length(M_lst));

for mm1 = 1:length(M_lst)
    M = M_lst(mm1); % sqrt(M) x sqrt(M) planar array
    B = ceil((-3 + sqrt(9 + 8*(M-1)))/4); % approximately M beams are formed for FBST
    R = 2^(log2(sqrt(M))); % beams for ds and fast-ds are R^2

    rank_conformal = ceil(sqrt(M)/(4*sqrt(2)*5)) + 2; % assuming array wrapped onto a sphere radius five times
    % 2*ceil(sqrt(M)/(10*8*sqrt(2))+1) + ceil(sqrt(M)/(10*2*sqrt(2))+1);
    % replace rank with above expression for rank in case of UPA near
    % field.

    fc = 20e9;  % center frequency
    Ws = 5e9; % to prevent spacial aliasing
    fc_tilde = (fc+Ws); % adjustment for spatial aliasing
 
    fc_norm = fc/fc_tilde;
    c = physconst('LightSpeed');
    lambda = c/(fc+Ws); % wavelngth
    W = 5e9; % bandwidth
    fs = 2*W; % sampling frequency
    T = 1/fs;

    T_aperture_max = (M-1)*lambda/(2*c);
    N = max(32,ceil(2/(2/exp_fac-1)*(sqrt(2)*(sqrt(M)-1)*W/(fc+W)-1)));
    L = ceil(N); % no. of samples in frequency is 2*L+1
    MN = M*N;

    %% parameters for fast delay and sum
    S = log2(M);
    R_fac = 2; % 2-radix fast delay and sum
    L_fac = 2; % downsampling factor in spatial dimension
    eta = lambda/(2*c);

    freq_resolution = fs/N; % frequency grid for sub-band beamformig

    edge_lim = ceil(fs*T_aperture_max/2);
    N_eff = length(edge_lim+1:(N-(edge_lim+1)));
    fprintf("Array size: %d, Beams: %d, DFT effective snapshots: %d, Conformal rank: %d\n",M,2*B+1,N_eff,rank_conformal);

    t_beams = (2*B+1)*(B+1);
    t_basis = 2*L+1;

    %% FLOPS for FBST (Chirp-z) step
    chirpz_time_domain = M*chirpz_flops(N,t_basis);
    chirpz_beam_domain1 = t_basis*sqrt(M)*chirpz_flops(sqrt(M),B+1);
    chirpz_beam_domain2 = t_basis*(B+1)*chirpz_flops(sqrt(M),2*B+1);

    %% FLOPS for FBST (TOEPLITZ step)
    precompute_flops = t_beams*matvec_flops(t_basis,t_basis); % flops when applying the inverse directly
    canonical_vec_flops = t_beams*(2*fft_flops(2*t_basis,4*t_basis));

    %% FLOPS for FBST (reconstruction)
    reconstruc_flops = (t_beams)*chirpz_flops(t_basis,N);

    Runtime_fbst_precompute(mm1) = (chirpz_time_domain + chirpz_beam_domain1 + chirpz_beam_domain2 + precompute_flops + reconstruc_flops)/N;
    Runtime_fbst_superfast(mm1) = (chirpz_time_domain + chirpz_beam_domain1 + chirpz_beam_domain2 + canonical_vec_flops + reconstruc_flops)/N;

    %% FLOPS for FBST conformal (Chirp-z) step
    correction_flops = M*N + t_beams*t_basis;
    Runtime_fbst_precompute_conformal(mm1) = (rank_conformal*(chirpz_time_domain + chirpz_beam_domain1 + chirpz_beam_domain2 + correction_flops) + precompute_flops + reconstruc_flops)/N;
    Runtime_fbst_superfast_conformal(mm1) = (rank_conformal*(chirpz_time_domain + chirpz_beam_domain1 + chirpz_beam_domain2 + correction_flops) + canonical_vec_flops + reconstruc_flops)/N;

    Nf = N + 2*16+1;
    Nf2 = N + 2*32+1;

    %% FLOPS for brute-force delay and sum
    Runtime_ds_16_tap(mm1) = t_beams*M*(30*Nf*log2(Nf)+12*Nf+8*N)/N;
    Runtime_ds_32_tap(mm1) = t_beams*M*(30*Nf2*log2(Nf2)+12*Nf2+8*N)/N;
    % %% FLOPS fast delay and sum
    % Nf = N + 2*16+1;
    % Runtime_fast_ds_16_tap(mm1) = M*log2(M)*(30*Nf*log2(Nf)+12*Nf+8*N)/N;
    % 
    % Nf = N + 2*32+1;
    % Runtime_fast_ds_32_tap(mm1) = M*log2(M)*(30*Nf*log2(Nf)+12*Nf+8*N)/N;

    
end

figure(1)
semilogy(M_lst,Runtime_fbst_superfast_conformal,'-*','LineWidth',1)
hold on
grid on
semilogy(M_lst,Runtime_fbst_precompute_conformal,'-*','LineWidth',1)
hold on
grid on
semilogy(M_lst,Runtime_fbst_superfast,'-*','LineWidth',1)
hold on
grid on
% plot(B_lst, mean(Runtime_fbst2), 'LineWidth',1)
% hold on 
% grid on
% plot(B_lst, mean(Runtime_fbst_deconv),'-*','LineWidth',1)
% hold on
% grid on
semilogy(M_lst, Runtime_fbst_precompute,'-*','LineWidth',1);
hold on
grid on
% plot(B_lst, mean(Runtime_fbst_slepian_inv),'LineWidth',1)
% hold on
% grid on
semilogy(M_lst,Runtime_ds_16_tap,'-^','LineWidth',1)
hold on
grid on
semilogy(M_lst, Runtime_ds_32_tap,'-^','LineWidth',1)
xlim([M_lst(1) M_lst(end)])
set(gca, 'XScale', 'log'); % Set x-axis to logarithmic scale
xticks(M_lst); % Set specific log2 tick marks
xticklabels({'2^2','2^4','2^6','2^8','2^{10}', '2^{12}','2^{14}', '2^{16}','2^{18}','2^{20}'}); % Label as powers of 2
xlabel('Array size (M)','Interpreter','latex')
ylabel('Floating Point Operations (FLOPS)','Interpreter','latex')
legend({'FBST Superfast (Conformal)','FBST Precompute (Conformal)','FBST Superfast (Planar)','FBST Precompute (Planar)','Delay and Sum (R=16)', 'Delay and Sum (R=32)'},'Location','northwest','Interpreter','latex','FontSize',11)


%% supporting functions
function y = chirpz_flops(M,N)
% N : output length 
% M : input length 
L = N + M - 1;
y = 10*L*log2(L) + 6*(L+M+N);
end

function y = fft_flops(M,N)
% N : output length
% M : input length
y = 5*N*log2(N) + 3*N;
end



function y = matvec_flops(M,N)
% flops for multiplying MxN complex matrix with Nx1 complex vector
y = 8*M*N - 2*M;
end