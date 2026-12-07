clear
clc
close all

%% set random number generator seed
seed = 7;%randi([1,10000]);
rng(seed)

B = 2^4; % no. of beams
M_list = 2.^[1:1:13];
N = 2^3; % no. of samples
L = ceil(N); % no. of samples in frequency is 2*L
num_basis = 2*L+1;
exp_fac = 1.005; % factor to include freqs slightly out of band;

Q = 10; % no. of range points for near field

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


num_beams = 2*B+1;
rank_theoretic = zeros(length(M_list),Q);
rank_actual = zeros(length(M_list),Q);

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
    range_pts = r_min + (r_max-r_min)*(unif_samples.^gamma);
    r_idx = 17;

    for q=1:Q
        cnt = 0;
        R_curr = range_pts(q);
        fprintf("Array size : %d, Source distance from array: %.2f m\n",M,range_pts(q));
        a_0_curr = R_curr./array_aperture;
        rank_theoretic(mm,q) = ceil((M-1)/(16*a_0_curr)) + 2;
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
        rank_actual(mm,q) = sum(s_val>1e-3);
    end
end

loglog(M_list,sum(rank_theoretic,2)/Q,'-*');
hold on
grid on
loglog(M_list, sum(rank_actual,2)/Q,'-*');