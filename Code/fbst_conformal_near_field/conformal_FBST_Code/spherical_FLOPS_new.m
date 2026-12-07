clear
clc
close all

M_lst = 2.^(2:2:18);
exp_fac = 1.005;
trials = 1;

fc = 20e9; 
W = 5e9;

n_dir = 4;
q = n_dir/2;
R_n = (n_dir + 2)*(n_dir + 4)/8;

Runtime_cyl_true = zeros(1, length(M_lst));
Runtime_fbst = zeros(1,length(M_lst));
Runtime_lowrank_update = zeros(1, length(M_lst));
Runtime_lowrank_LcLn = zeros(1, length(M_lst));
Runtime_subband = zeros(1, length(M_lst));
Runtime_subband_lowrank= zeros(1, length(M_lst));
R_c_lst = zeros(1, length(M_lst));

a_0 = 10;
eps2 = 1e-3;

for mm1 = 1:length(M_lst)
    M = M_lst(mm1);
    B = ceil((-3 + sqrt(9 + 8*(M-1)))/4);
    c = physconst('LightSpeed');
    lambda = c/(fc + W);
    N = max(32, ceil(2/(2/exp_fac-1)*(sqrt(2)*(sqrt(M)-1)*W/(fc+W)-1)));
    L = ceil(N);
    t_basis = 2*L + 1;
    MN = M*N;
    t_beams = (2*B + 1) * (B + 1);

    array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;

    term_rank = sqrt(M)/(8*sqrt(2)*a_0);
    R_c = term_rank;%ceil(term_rank + 2 + log(ceil(term_rank)) + log(ceil(4*pi*term_rank))*log((1-eps2)/eps2)/(pi*pi));
    R_c = ceil(term_rank + 3);%


    R_c_lst(mm1) = R_c;

    fprintf("Current distance: %.2f m, Array aperture: %.2f m, Array size: %d, Beams: %d, Conformal rank: %d\n",a_0*array_aperture,array_aperture,M,(2*B+1)*(B+1),R_c);


    chirpz_time_domain = M * chirpz_flops(N, t_basis);
    chirpz_beam_domain1 = t_basis*sqrt(M) * chirpz_flops(sqrt(M), B+1);
    chirpz_beam_domain2 = t_basis*(B+1) * chirpz_flops(sqrt(M), 2*B+1);

    C_FBST_all_beams = chirpz_time_domain + chirpz_beam_domain1 + chirpz_beam_domain2;
    C_FBST_per_beam = C_FBST_all_beams / t_beams;

    canonical_vec_flops = t_beams * (2*fft_flops(2*t_basis, 4*t_basis));
    reconstruc_flops = t_beams * chirpz_flops(t_basis, N);

    % Spherical FBST — O(BMN)
    FWD_cyl_true = t_basis*t_beams*M*N ;%t_beams * matvec_flops(t_basis, MN);
    Runtime_cyl_true(mm1) = (FWD_cyl_true + canonical_vec_flops + reconstruc_flops) / N;

    % the original FBST (without rank correction)
    FWD_fbst = (t_beams * (C_FBST_per_beam));
    Runtime_fbst(mm1) = (FWD_fbst + canonical_vec_flops + reconstruc_flops) / N;
    % Low-rank Update (Lc)
    FWD_lowrank = R_c * (MN + t_beams * (C_FBST_per_beam + t_basis));
    Runtime_lowrank_update(mm1) = (FWD_lowrank + canonical_vec_flops + reconstruc_flops) / N;

    % Non-isotropic Update (Lc+Ln)
    Ln_gain_build = matvec_flops(R_n, M);
    Ln_apply = 6*MN;
    per_beam_Ln_cost = Ln_gain_build + Ln_apply;
    FWD_lowrank_LcLn = t_beams * per_beam_Ln_cost + R_c * (MN + t_beams * (C_FBST_per_beam + t_basis));
    Runtime_lowrank_LcLn(mm1) = (FWD_lowrank_LcLn + canonical_vec_flops + reconstruc_flops) / N;

    % Subband Processing
    FFT_time_cost = M * fft_flops(N, N);
    CZT_per_bin = sqrt(M)*chirpz_flops(sqrt(M), B+1) + (B+1)*chirpz_flops(sqrt(M), 2*B+1);
    elemwise_per_bin = 6*sqrt(M)*(B+1) + 12*t_beams;
    Freq_BF_cost = N * (CZT_per_bin + elemwise_per_bin);
    IFFT_beam_cost = t_beams * fft_flops(N, N);
    Runtime_subband(mm1) = (FFT_time_cost + Freq_BF_cost + IFFT_beam_cost) / N;

    % Subband Low-Rank
    per_rank_per_bin = 6*M + CZT_per_bin + 6*sqrt(M)*(B+1) + 26*t_beams;
    LowRank_BF_cost = N * R_c * per_rank_per_bin;
    Runtime_subband_lowrank(mm1) = (FFT_time_cost + LowRank_BF_cost + IFFT_beam_cost) / N;
end

figure(1)
set(gcf,'Renderer','painters')
% set(gcf,'Position',[460 428 550 520])
semilogy(nan,nan,'HandleVisibility','off');
hold on
grid on
semilogy(M_lst,Runtime_cyl_true,'-*','LineWidth',1)
semilogy(M_lst,Runtime_lowrank_update,'-*','LineWidth',1)
semilogy(M_lst,Runtime_fbst,"-*","LineWidth",1)
semilogy(M_lst,Runtime_subband_lowrank,'-^','LineWidth',1)
semilogy(M_lst,Runtime_subband,'-^','LineWidth',1)

xlim([M_lst(1) M_lst(end)])

set(gca,'XScale','log')
xticks(M_lst)
xticklabels({'2^2','2^4','2^6','2^8','2^{10}','2^{12}','2^{14}','2^{16}','2^{18}'})

xlabel('Array size (M)','Interpreter','latex','FontSize',14)
ylabel('Floating point operations','Interpreter','latex','FontSize',14)

% legend({'FBST (Spherical)','FBST (Spherical - Low rank)','FBST (Planar)', ...
%         'Sub-Band (Spherical - Low rank)','Sub-Band (Planar)'}, ...
%         'Location','southeast','Interpreter','latex','FontSize',13,'Position',[0.60 0.13 0.18 0.18])
% % axes 1
legend(["FBST (Spherical)", "FBST (Spherical - Low rank)", "FBST (Planar)", "Sub-Band (Spherical - Low rank)", "Sub-Band (Planar)"], "FontSize", 13, "Interpreter", "latex", "Location", "none", "Position", [0.4361 0.1052 0.4774, 0.2199])
%% --------- INSET FIGURE (Rank vs M) ---------

Rank_vals = ceil(R_c_lst); % <-- replace with your actual rank values

ax2 = axes('Position',[0.22 0.62 0.28 0.28]); % inset location
box on
grid on
hold on

semilogy(M_lst(1:end),Rank_vals(1:end),'-*','LineWidth',1,'Color',[0.9290 0.6940 0.1250])
plot(M_lst(8),Rank_vals(8),'ro','MarkerSize',8,'LineWidth',2)
text(M_lst(8)*0.6,Rank_vals(8),'Rank = 6','Interpreter','latex','HorizontalAlignment','right')

set(ax2,'XScale','log')
% yticks(4:1:6)
xticks(M_lst)
xticklabels({'2^2','2^4','2^6','2^8','2^{10}','2^{12}','2^{14}','2^{16}','2^{18}'})

xlabel('$M$','Interpreter','latex')
ylabel('Rank','Interpreter','latex')

set(ax2,'FontSize',12)
exportgraphics(gcf,'S_FLOPS_rank.pdf','ContentType','vector');

%% Supporting functions
function y = chirpz_flops(M,N)
L = N + M - 1;
y = 10*L*log2(L) + 6*(L+M+N);
end

function y = fft_flops(M,N)
y = 5*N*log2(N) + 3*N;
end

function y = matvec_flops(M,N)
y = 8*M*N - 2*M;
end