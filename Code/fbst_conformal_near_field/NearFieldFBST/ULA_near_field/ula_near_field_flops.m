clear
clc
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

M_lst = 2.^(1:16);
exp_fac = 1.005;
trials = 1;
Q = 20; % number of range space points

Runtime_fbst_superfast = zeros(trials, length(M_lst));
Runtime_fbst_superfast_nearfield = zeros(trials,length(M_lst));
Runtime_ds_32_tap = zeros(trials, length(M_lst));
Runtime_spherical = zeros(trials, length(M_lst));

Runtime_DFT_far_field_beamformer = zeros(trials,length(M_lst));
Runtime_DFT_near_field_beamformer = zeros(trials, length(M_lst));

Runtime_chirp_z = zeros(trials, length(M_lst));

Rank_ula_nearfield = zeros(trials,length(M_lst));

for mm1 = 1:length(M_lst)
    M = M_lst(mm1);
    % N = 2^6;
    B = 2^(log2(M)-1); % create a total of M+1 fbst beams
    R = 2^(log2(M)); % beams for ds and fast-ds

    fc = 20e9;  % center frequency
    Ws = 5e9; % to prevent spacial aliasing
    c = physconst('LightSpeed');
    fc_tilde = (fc+Ws); % adjustment for spatial aliasing
    fc_norm = fc/fc_tilde;
    lambda = c/(fc+Ws); % wavelngth

    array_aperture = (M-1)*lambda/2;


    gamma = 2.5;   % >1 gives more density near the lower limit of the interval
    unif_samples = linspace(0,1,Q);
    r_min = 5*array_aperture;
    r_max = 8*array_aperture*array_aperture/lambda;
    range_pts = r_min + (r_max-r_min)*(unif_samples.^gamma);
    eps2 = 1e-2;

    for q=1:Q

        r_curr = range_pts(q);
        a_0 = r_curr/array_aperture;

        %% rank for near field
        rank_m = (M-1)/(16*a_0);
        rank_near_field = ceil(rank_m + 3);%
        Rank_ula_nearfield(mm1) = Rank_ula_nearfield(mm1) + rank_near_field;
     
        fc_norm = fc/fc_tilde;
        c = physconst('LightSpeed');
        lambda = c/(fc+Ws); % wavelngth
        W = 5e9; % bandwidth
        fs = 2*W; % sampling frequency
        T = 1/fs;
    
        T_aperture_max = (M-1)*lambda/(2*c);
        N = max(32,ceil(1.1*T_aperture_max*fs));
        MN = M*N;
        L = ceil(N); % no. of samples in frequency is 2*L
    
        %% parameters for fast delay and sum
        S = log2(M);
        R_fac = 2; % 2-radix fast delay and sum
        L_fac = 2; % downsampling factor in spatial dimension
        eta = lambda/(2*c);
    
        freq_resolution = fs/N; % frequency grid for sub-band beamformig
    
        edge_lim = ceil(fs*T_aperture_max/2);
        N_eff = length(edge_lim+1:(N-(edge_lim+1)));
        fprintf("Current distance : %.2f m, Array aperture: %.2f m,Array size: %d, Beams: %d, DFT effective snapshots: %d Conformal rank: %d\n",r_curr,array_aperture,M,2*B+1,N_eff,rank_near_field);
    
        t_beams = 2*B+1;
        t_basis = 2*L+1;
    
        %% FLOPS for FBST (Chirp-z) step
        chirpz_time_domain = M*chirpz_flops(N,t_basis);
        chirpz_beam_domain = t_basis*chirpz_flops(M,t_beams);
    
        %% FLOPS for FBST (TOEPLITZ step)
        precompute_flops = t_beams*matvec_flops(t_basis,t_basis); % flops when applying the inverse directly
        canonical_vec_flops = t_beams*(2*fft_flops(t_basis,2*t_basis));
    
        %% FLOPS for FBST (reconstruction)
        reconstruc_flops = (t_beams)*chirpz_flops(t_basis,N);
    
        Runtime_fbst_superfast(mm1) = Runtime_fbst_superfast(mm1) + (chirpz_time_domain + chirpz_beam_domain + canonical_vec_flops + reconstruc_flops)/N;
    
        Runtime_fbst_superfast_nearfield(mm1) = Runtime_fbst_superfast_nearfield(mm1) + (rank_near_field*(chirpz_time_domain + chirpz_beam_domain + M*N + t_beams*t_basis) + canonical_vec_flops + reconstruc_flops)/N;
    
        %% FLOPS for brute-force Spherical wavefront model
        Runtime_spherical(mm1) = Runtime_spherical(mm1) + (t_basis*t_beams*M*N + canonical_vec_flops + reconstruc_flops)/N;
        %% FLOPS for sub-band processing (no zero padding)
        freq_fft_flops = M*fft_flops(N,N);
        chirpz_freq_beams_flops = N*chirpz_flops(M,t_beams);
        time_fft_flops = t_beams*fft_flops(N,N);
    
        Runtime_DFT_near_field_beamformer(mm1) = Runtime_DFT_near_field_beamformer(mm1) + (freq_fft_flops + rank_near_field*(chirpz_freq_beams_flops+M*N + t_beams*N) + time_fft_flops)/N;
        Runtime_DFT_far_field_beamformer(mm1) = Runtime_DFT_far_field_beamformer(mm1) + (freq_fft_flops + chirpz_freq_beams_flops + time_fft_flops)/N;

    end

    %% FLOPS delay and sum
    Nf = N + 2*16+1;

    Nf2 = N + 2*32+1;
    Runtime_ds_32_tap(mm1) = t_beams*M*(30*Nf2*log2(Nf2)+12*Nf2+8*N)/N;
    
end

figure(1)
semilogy(nan,nan,'HandleVisibility','off');
hold on
grid on
semilogy(M_lst,Runtime_spherical/Q,'-*','LineWidth',1)
semilogy(M_lst,Runtime_fbst_superfast_nearfield/Q,'-*','LineWidth',1)
semilogy(M_lst,Runtime_fbst_superfast/Q,'-*','LineWidth',1)
semilogy(M_lst,Runtime_DFT_near_field_beamformer/Q,'-^','LineWidth',1)
semilogy(M_lst,Runtime_DFT_far_field_beamformer/Q,'-^','LineWidth',1)

xlim([M_lst(1) M_lst(end)])

set(gca,'XScale','log')
xticks(M_lst)
xticklabels({'2^1','2^2','2^3','2^4','2^5', '2^6','2^7', '2^8','2^9','2^{10}','2^{11}','2^{12}','2^{13}','2^{14}','2^{15}','2^{16}'}); 

xlabel('Array size (M)','Interpreter','latex','FontSize',14)
ylabel('Floating point operations','Interpreter','latex','FontSize',14)

% axes 1
legend(["FBST (Spherical)", "FBST (Fresnel - Low rank)", "FBST (Far field)", "Sub-Band (Fresnel - Low rank)", "Sub-Band (Far field)"], "FontSize", 12, "Interpreter", "latex", "Location", "none", "Position", [0.1300 0.7213 0.4244, 0.2040])

%% --------- INSET FIGURE (Rank vs M) ---------

Rank_vals = ceil(Rank_ula_nearfield/Q); 

ax2 = axes('Position',[0.20 0.43 0.28 0.28]); % inset location
box on
grid on
hold on

semilogy(M_lst(1:end),Rank_vals(1:end),'-*','LineWidth',1,'Color',[0.9590 0.6940 0.1250])
plot(M_lst(11),Rank_vals(11),'ro','MarkerSize',8,'LineWidth',2)
text(M_lst(11)*0.5,Rank_vals(11),'Rank = 7','Interpreter','latex','HorizontalAlignment','right')

set(ax2,'XScale','log')
xticks(M_lst)
xticklabels({'2^1','2^2','2^3','2^4','2^5', '2^6','2^7', '2^8','2^9','2^{10}','2^{11}','2^{12}','2^{13}','2^{14}','2^{15}','2^{16}'}); 

xlabel('$M$','Interpreter','latex')
ylabel('Rank','Interpreter','latex')

set(ax2,'FontSize',9.5)
% exportgraphics(gcf, 'ula_flops_vs_M_near_field.pdf', 'ContentType', 'vector');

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
y = 5*N*log2(N);
end



function y = matvec_flops(M,N)
% flops for multiplying MxN complex matrix with Nx1 complex vector
y = 8*M*N;
end