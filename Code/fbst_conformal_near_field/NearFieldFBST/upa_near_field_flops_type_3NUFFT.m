clear
clc
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

M_lst = 2.^(2:2:16);
exp_fac = 1.005;
trials = 1;
Q = 20; % number of range space points
gamma = 2.5; % sampling density in range
fc = 20e9;  % center frequency
c = physconst('LightSpeed');
Ws = 5e9; % to prevent spatial aliasing
fc_tilde = (fc+Ws); % adjustment for spatial aliasing
fc_norm = fc/fc_tilde;
lambda = c/(fc_tilde); % wavelngth
W = 5e9; % bandwidth
fs = 2*W; % sampling frequency

Runtime_fbst_superfast_nearField = zeros(trials, length(M_lst));
Runtime_fbst_precompute_conformal = zeros(trials,length(M_lst));

Runtime_fbst_superfast = zeros(trials, length(M_lst));
Runtime_fbst_precompute = zeros(trials, length(M_lst));
Runtime_spherical = zeros(trials, length(M_lst));

Runtime_DFT_near_field_beamformer = zeros(trials, length(M_lst));
Runtime_DFT_far_field_beamformer = zeros(trials, length(M_lst));

Runtime_chirp_z = zeros(trials, length(M_lst));

Runtime_ds_16_tap = zeros(trials,length(M_lst));
Runtime_ds_32_tap = zeros(trials,length(M_lst));

Rank_upa_nearField = zeros(trials,length(M_lst));

%% type-3 NUFFT alternative for the beam step (added)
Runtime_nufft_nearField = zeros(trials, length(M_lst));
eps_nufft   = 1e-3;  % NUFFT tolerance: match the accuracy behind the low-rank ranks
sigma_nufft = 1.25;  % NUFFT upsampling factor (the cheaper of FINUFFT's two standard settings)

for mm1 = 1:length(M_lst)
    M = M_lst(mm1); % sqrt(M) x sqrt(M) planar array
    B = ceil((-3 + sqrt(9 + 8*(M-1)))/4); % approximately M beams are formed for FBST
    R = 2^(log2(sqrt(M))); % beams for ds and fast-ds are R^2

    array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;
    unif_samples = linspace(0,1,Q);
    r_min = 5*array_aperture;
    r_max = 8*array_aperture*array_aperture/lambda;
    range_pts = r_min + (r_max-r_min)*(unif_samples.^gamma);

    for q=1:Q

        r_curr = range_pts(q);
        a_0 = r_curr/array_aperture;

        term_1  = ceil(sqrt(M)/(a_0*16*sqrt(2)));
        term_2 = ceil(sqrt(M)/(a_0*4*sqrt(2)));

        if term_1<0.2
            rank_l1 = term_1;
        else
            rank_l1 = ceil(term_1+1);
        end

        if term_2<0.2
            rank_l2 = term_2;
        else
            rank_l2 = ceil(term_2+1);%
        end

        dim_12 = ceil(term_1+1);% 
        term3 = sqrt(M)/(a_0*4*sqrt(2));
        dim3 = ceil(term_2+2);% 

     
        L1_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)) + 1);
        L2_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)) + 1);
        L3_rank = ceil(sqrt(M)/(a_0*4*sqrt(2)) + 2);

        eps1 = 1e-4;
        dim_12 = ceil(L1_rank + 2*log(50*L1_rank + 25)*log(5/(eps1*(1-eps1)))/(pi*pi)) + 7;
        dim3 = ceil(L2_rank + 2*log(50*L2_rank + 25)*log(5/(eps1*(1-eps1)))/(pi*pi)) + 7;

        rank_estimated_1e3 = L1_rank*L2_rank*L3_rank;

        rank_upa_nearField = rank_estimated_1e3; %
        Rank_upa_nearField(mm1) = Rank_upa_nearField(mm1) + rank_upa_nearField;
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

        N = max(32,ceil(2/(2/exp_fac-1)*(sqrt(2)*(sqrt(M)-1)*W/(fc+W)-1)));
        L = ceil(N); % no. of samples in frequency is 2*L+1
        MN = M*N;

        %% parameters for fast delay and sum
        S = log2(M);
        R_fac = 2; % 2-radix fast delay and sum
        L_fac = 2; % downsampling factor in spatial dimension
        eta = lambda/(2*c);

        freq_resolution = fs/N; % frequency grid for sub-band beamformig

        fprintf("Current distance: %.2f m, Array aperture: %.2f m, Array size: %d, Beams: %d, Conformal rank: %d\n",r_curr,array_aperture,M,(2*B+1)*(B+1),rank_upa_nearField);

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

        Runtime_fbst_superfast(mm1) = Runtime_fbst_superfast(mm1) + (chirpz_time_domain + chirpz_beam_domain1 + chirpz_beam_domain2 + canonical_vec_flops + reconstruc_flops)/N;

        %% FLOPS for FBST conformal (Chirp-z) step
        correction_flops = M*N + t_beams*t_basis;
        Runtime_fbst_superfast_nearField(mm1) = Runtime_fbst_superfast_nearField(mm1) + (rank_upa_nearField*(chirpz_time_domain + chirpz_beam_domain1 + chirpz_beam_domain2 + correction_flops) + canonical_vec_flops + reconstruc_flops)/N;

        Nf = N + 2*16+1;
        Nf2 = N + 2*32+1;

        %% FLOPS for brute-force Spherical wavefront model
        Runtime_spherical(mm1) = Runtime_spherical(mm1) + (t_basis*t_beams*M*N + canonical_vec_flops + reconstruc_flops)/N;

        %% FLOPS for FBST with a type-3 NUFFT beam step (Fresnel model, Sec. V) (added)
        % For a planar array (z_m = 0) the beam-dependent part of the Fresnel phase at
        % frequency f is
        %   2*pi*f*[ -(x*ux + y*uy)/c - (x^2*ux^2 + 2*x*y*ux*uy + y^2*uy^2)/(2*r*c) ],
        % which is linear in the five sensor features (x, y, x^2, y^2, x*y). Evaluating it
        % directly is therefore a type-3 NUFFT in d = 5, from the M sensors to the t_beams
        % look directions, one transform per basis frequency f_c + f_k. The beam-independent
        % ||x||^2/(2rc) phase folds into the NUFFT pre-phase at no extra cost. The temporal
        % chirp-z, Toeplitz and reconstruction steps are the same as for the FBST.
        % Target half-widths assume visible look directions (ux^2 + uy^2 <= 1); with
        % Ntgt = t_beams (which also counts invalid beams) the count is an upper bound
        % on the visible-beam work.
        Xh = (sqrt(M)-1)*(lambda/2)/2;                   % half side length of the array
        X_nu = [Xh, Xh, Xh^2/2, Xh^2/2, Xh^2];           % half-widths of x, y, x^2, y^2, x*y
        f_nu = fc + exp_fac*W*(-L:L)/L;                  % basis frequencies f_c + f_k
        nufft_flops = 0;
        for kk = 1:t_basis
            f = f_nu(kk);
            S_nu = [2*pi*f/c, 2*pi*f/c, pi*f/(2*r_curr*c), pi*f/(2*r_curr*c), pi*f/(r_curr*c)]; % target half-widths
            nufft_flops = nufft_flops + nufft3_flops(X_nu, S_nu, M, t_beams, eps_nufft, sigma_nufft);
        end
        Runtime_nufft_nearField(mm1) = Runtime_nufft_nearField(mm1) + (chirpz_time_domain + nufft_flops + canonical_vec_flops + reconstruc_flops)/N;

        % %% FLOPS fast delay and sum
        % Nf = N + 2*16+1;
        % Runtime_fast_ds_16_tap(mm1) = M*log2(M)*(30*Nf*log2(Nf)+12*Nf+8*N)/N;
        %
        % Nf = N + 2*32+1;
        % Runtime_fast_ds_32_tap(mm1) = M*log2(M)*(30*Nf*log2(Nf)+12*Nf+8*N)/N;

        %% FLOPS for sub-band processing (no zero padding)
        freq_fft_flops = M*fft_flops(N,N);
        chirpz_freq_beams_flops1 = N*sqrt(M)*chirpz_flops(sqrt(M),B+1);
        chirpz_freq_beams_flops2 = N*(B+1)*chirpz_flops(sqrt(M),2*B+1);
        time_fft_flops = t_beams*fft_flops(N,N);

        Runtime_DFT_near_field_beamformer(mm1) = Runtime_DFT_near_field_beamformer(mm1) + (freq_fft_flops + rank_upa_nearField*(chirpz_freq_beams_flops1 + chirpz_freq_beams_flops2) + time_fft_flops)/N;
        Runtime_DFT_far_field_beamformer(mm1) = Runtime_DFT_far_field_beamformer(mm1) + (freq_fft_flops + (chirpz_freq_beams_flops1 + chirpz_freq_beams_flops2) + time_fft_flops)/N;
    end

    %% FLOPS for brute-force delay and sum
    Runtime_ds_16_tap(mm1) = t_beams*M*(32)/N;
    Runtime_ds_32_tap(mm1) = t_beams*M*N*64/N;


end

figure(1)
set(gcf,'Renderer','painters')
% set(gcf,'Position',[460 428 550 520])
semilogy(nan,nan,'HandleVisibility','off');
hold on
grid on
semilogy(M_lst,Runtime_spherical/Q,'-*','LineWidth',1)
semilogy(M_lst,Runtime_fbst_superfast_nearField/Q,'-*','LineWidth',1)
semilogy(M_lst,Runtime_fbst_superfast/Q,'-*','LineWidth',1)
semilogy(M_lst,Runtime_DFT_near_field_beamformer/Q,'-^','LineWidth',1)
semilogy(M_lst,Runtime_DFT_far_field_beamformer/Q,'-^','LineWidth',1)
semilogy(M_lst,Runtime_nufft_nearField/Q,'-s','LineWidth',1)  % (added)

xlim([M_lst(1) M_lst(end)])

set(gca,'XScale','log')
xticks(M_lst)
xticklabels({'2^2','2^4','2^6','2^8','2^{10}','2^{12}','2^{14}','2^{16}'})

xlabel('Array size (M)','Interpreter','latex')
ylabel('Floating Point Operations (FLOPS)','Interpreter','latex')

legend({'FBST (Spherical)','FBST (Fresnel - Low rank)','FBST (Far field)', ...
        'Sub-Band (Fresnel - Low rank)','Sub-Band (Far field)', ...
        'FBST (Fresnel - type-3 5D-NUFFT)'}, ...
        'Location','southeast','Interpreter','latex','FontSize',10,'Position',[0.60 0.13 0.18 0.18])

%% --------- INSET FIGURE (Rank vs M) ---------

Rank_vals = ceil(Rank_upa_nearField/Q); % <-- replace with your actual rank values

ax2 = axes('Position',[0.22 0.62 0.28 0.28]); % inset location
box on
grid on
hold on

semilogy(M_lst(1:end),Rank_vals(1:end),'-*','LineWidth',1,'Color',[0.9290 0.6940 0.1250])
plot(M_lst(6),Rank_vals(6),'ro','MarkerSize',8,'LineWidth',2)
text(M_lst(6)*0.6,Rank_vals(6),'Rank = 14','Interpreter','latex','HorizontalAlignment','right')

set(ax2,'XScale','log')
xticks(M_lst)
xticklabels({'2^2','2^4','2^6','2^8','2^{10}','2^{12}','2^{14}','2^{16}'})

xlabel('$M$','Interpreter','latex')
ylabel('Rank','Interpreter','latex')

set(ax2,'FontSize',9)
% exportgraphics(gcf,'upa_flops_vs_M_near_field.pdf','ContentType','vector');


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

function y = nufft3_flops(X, S, Msrc, Ntgt, tol, sigma)
% FLOPs of one type-3 NUFFT with the gridding algorithm used by FINUFFT 2.5.1, in
% d = numel(X) dimensions (FINUFFT itself supports d <= 3; for d > 3 this is a model).
% X(i), S(i): half-widths of the source coordinates and target frequencies in dimension i.
% Msrc sources, Ntgt targets, tolerance tol, upsampling factor sigma.
% Precomputation (plan, point sorting, kernel Fourier transforms, phase tables) is not counted.
d  = numel(X);
w  = nufft_kernel_width(tol, sigma, d);
nf = zeros(1, d);
Ng = zeros(1, d);
for i = 1:d
    XS = max(X(i)*S(i), 1);                                       % FINUFFT's safeguard
    nf(i) = next235even(max(floor(2*sigma*XS/pi + w + 1), 2*w));  % grid of the type-3 spreading step
    Ng(i) = next235even(max(ceil(sigma*nf(i)), 2*w));             % FFT grid of the inner type-2 step
end
NG = prod(Ng);
y = 6*(Msrc + Ntgt) ...                     % pre-phase of the sources, phase/deconvolution at the targets
  + (4*w^d + w^(d-1))*(Msrc + Ntgt) ...     % spreading and interpolation over w^d grid points each
  + 2*d*w*(w + 3)*(Msrc + Ntgt) ...         % 1D kernel values (Horner, ~w+3 coefficients)
  + 2*prod(nf) ...                          % deconvolution of the inner type-2 modes
  + 5*NG*log2(NG);                          % d-dimensional FFT
end

function w = nufft_kernel_width(tol, sigma, d)
% FINUFFT 2.5.1 default kernel width for a type-3 transform in d dimensions
% (equals FINUFFT's own choice for d = 1, 2, 3 at sigma = 1.25; extrapolated for d > 3).
tolfac = 0.18 * 1.4^(d-1) * 1.4;
w = ceil(log(tolfac/tol) / (pi*sqrt(1 - 1/sigma)) + 1);
w = min(max(w, 2), 16);
end

function n = next235even(n)
% smallest even integer >= n whose only prime factors are 2, 3 and 5
if n <= 2
    n = 2;
    return
end
if mod(n, 2)
    n = n + 1;
end
while true
    m = n;
    while mod(m, 2) == 0, m = m/2; end
    while mod(m, 3) == 0, m = m/3; end
    while mod(m, 5) == 0, m = m/5; end
    if m == 1, return; end
    n = n + 2;
end
end