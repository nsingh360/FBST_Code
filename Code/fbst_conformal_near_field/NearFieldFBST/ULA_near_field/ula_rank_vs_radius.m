clear
clc
close all

%% set random number generator seed
seed = 7;%randi([1,10000]);
rng(seed)

B = 2^8; % no. of beams
M_list = 2^7;
N = 2^5; % no. of samples
L = ceil(N); % no. of samples in frequency is 2*L
num_basis = 2*L+1;
exp_fac = 1.005; % factor to include freqs slightly out of band;

Q = 20; % no. of range points for near field

Theta = zeros(2*B+1,1);
idx = 100;%2*B;%randi(B,1);
for i=1:2*B+1
    Theta(i) = acos((i-1-B)/B);
end

fc = 20e9;  % center frequency
Ws = 5e9; % to prevent spacial aliasing
c = physconst('LightSpeed');
fc_tilde = (fc+Ws); % adjustment for spatial aliasing
fc_norm = fc/fc_tilde;
lambda = c/(fc+Ws); % wavelngth
eta = lambda/(2*c);
W = 5e9; % bandwidth
fs = 2*W; % sampling frequency
T = 1/fs;

freq_resolution = fs/N; % frequency grid for sub-band beamformign
n_sinusoids = 100; % number of sinusoids in signal

n = [0:N-1]/fs; % temporal sample vectors
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;

eps1 = 1e-6;
eps2 = 1e-12;

num_beams = 2*B+1;
rank_theoretic_1e3 = zeros(length(M_list),Q);
rank_theoretic_1e6 = zeros(length(M_list),Q);
rank_actual_1e3 = zeros(length(M_list),Q);
rank_actual_1e6 = zeros(length(M_list),Q);

for mm=1:length(M_list)

    M = M_list(mm);
    MN = M*N;

    m = [(-M/2+1/2):(M/2-1/2)]';
    x_pos = m*lambda/2; % sensor positions

    array_aperture = (M-1)*lambda/2;
    gamma = 2.5;   % >1 gives more density near a
    unif_samples = linspace(0,1,Q);
    r_min = 5*array_aperture;
    r_max = 8*array_aperture*array_aperture/lambda;
    range_pts = linspace(r_min,r_max,Q);%r_min + (r_max-r_min)*(unif_samples.^gamma);
    r_idx = 17;

    for q=1:Q
        cnt = 0;
        R_curr = range_pts(q);
        fprintf("Array size : %d, Source distance from array: %.2f m\n",M,range_pts(q));
        a_0_curr = R_curr./array_aperture;
        term_m = (M-1)/(16*a_0_curr);
        rank_theoretic_1e3(mm,q) = ceil(term_m + 2);% + log(ceil(term_m)) + log(ceil(4*pi*term_m))*log((1-eps1)/eps1)/(pi*pi));
        rank_theoretic_1e6(mm,q) = ceil(term_m + 4);% + log(ceil(term_m)) + log(ceil(4*pi*term_m))*log((1-eps2)/eps2)/(pi*pi));
        L1_approx = zeros(M,num_basis*num_beams);
        for j =1:length(Theta)

            cos_theta = cos(Theta(j));

            L1_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*(x_pos.^2)*(cos_theta^2)*(fc+freq_samples)/(2*R_curr*c));

            cnt = cnt+1;
        end
        L_correction = L1_approx';
        [~,Ss,~] = svds(L_correction,100);
        s_val = diag(Ss);
        s_val = s_val./max(s_val);
        rank_actual_1e3(mm,q) = sum(s_val>1e-3);
        rank_actual_1e6(mm,q) = sum(s_val>1e-6);
    end
end

co = colororder(gca);
plot(range_pts,rank_actual_1e3,"LineWidth",1,"Color",co(1,:));
hold on;
grid on;
plot(range_pts,rank_actual_1e6,"LineWidth",1,"Color",co(2,:));
hold on;
grid on;
plot(range_pts,rank_theoretic_1e3,"LineWidth",1,"LineStyle","--","Color",co(1,:),"Marker","*");
hold on;
grid on;
plot(range_pts,rank_theoretic_1e6,"LineWidth",1,"LineStyle","--","Color",co(2,:),"Marker","*");
hold on;
xline(23.9664,"--","Color","r","LineWidth",1);
hold on;
plot(23.9664, 3, 'o', ...
    'MarkerSize', 5, ...
    'MarkerFaceColor', 'r', ...
    'MarkerEdgeColor', 'r')
hold on;
xline(265.874,"--","Color","r","LineWidth",1);
hold on;
plot(265.874, 3, 'o', ...
    'MarkerSize', 5, ...
    'MarkerFaceColor', 'r', ...
    'MarkerEdgeColor', 'r')
ylabel("Rank","Interpreter","latex","FontSize",16);
xlabel("Source distance from array center (m)","Interpreter","latex",'FontSize',16);
set(gca, 'FontSize', 14)

legend(["Rank SVD estimated ($\epsilon = 10^{-3}$)", "Rank SVD estimated ($\epsilon = 10^{-6}$)", "Rank theoretical predicted ($\epsilon = 10^{-3}$)", "Rank theoretical predicted ($\epsilon = 10^{-6}$)"], "FontSize", 13, "Interpreter", "latex");
exportgraphics(gcf,'ula_nf_rank_vs_radius.pdf','ContentType','vector');

