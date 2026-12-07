%% Planar vs Spherical Antenna
% Rank comparisons for diffferent amount of curvature
clear
clc
close all


%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

%% array spatial and temporal specificiations
M = 2^10; % array size
N = 2^5; % temporal samples
MN = M*N;
fc = 20e9;  % center frequency
c = physconst('LightSpeed');
lambda = c/fc; % wavelngth
W = 5e9; % bandwidth
fs = 2*W; % sampling frequency
T = 1/fs;
phi = pi/4; % azimuth
theta = pi/4; % elevation

%% signal specs that do not need to be redifined in loop
n_sinusoids = 100; % number of sinusoids in signal
n = [0:N-1]/fs; % temporal sample vectors
L = ceil(N);
delta = 1e-5;
exp_fac = 1;
v_s = [sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)]; % normal vector for determining delays - spherical 


%% Planar array
m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
[X, Y] = meshgrid(m,m);
x_pos = [X(:), Y(:), zeros(M,1)]*lambda/2; % sensor positions

tau_p = x_pos*v_s/c; % relative delays to phase center
tp_array = n-tau_p; % delays across array and time
t_p = tp_array(:); 

% FE basis
demod_phase = repmat(exp(-1i*2*pi*(fc)*tau_p),N,1);
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
A_p = exp(1i*2*pi*t_p*freq_samples).*demod_phase;
%A_p = F_basis.*exp(-1j*2*pi*fc*t_p);

%% Testing different spherical radii
D_p = sqrt(M/2)*lambda; % planar aperature
a_0 = [1:10];
S_sizes = a_0*D_p;

RL = zeros(size(S_sizes));

for R_count = 1:length(S_sizes)
    % Spherical array
    % vertical projection
    S = S_sizes(R_count); 
    Z = sqrt(S^2 - (x_pos(:,1).^2 + x_pos(:,2).^2)) - S;
    xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

    tau_s = xyz_pos*v_s/c; % relative delays to phase center
    ts_array = n-tau_s; % delays across array and time
    t_s = ts_array(:); 
    
    % FE basis
    demod_phase = repmat(exp(-1i*2*pi*(fc)*tau_s),N,1);
    freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
    A_s = exp(1i*2*pi*t_s*freq_samples).*demod_phase;
    %A_s = F_basis.*exp(-1j*2*pi*fc*t_s);

    %% Rank comparison
    dL = A_s ./ A_p;
    dL_s = svd(dL);
    RL(R_count) = sum(dL_s / dL_s(1) > 1e-6); % rank of L

    fprintf('Planar Aperature: %.2fm Spherical R = %.2fm:\n',D_p,S)
    fprintf('Rank(dL) = %i\n',RL(R_count));

end

%% figure: estimated rank
R_est = sqrt(M)./(4*sqrt(2)*a_0) + 3; % mathematical estimate of rank

figure;
hold on
grid on
plot(S_sizes,R_est, '--', 'LineWidth', 1.5);
plot(S_sizes,RL, 'LineWidth', 1.5);
title(['Rank of Update for Conformal Spherical Array'], 'Interpreter','latex');
xlabel('Radius (m)', 'Interpreter', 'latex');
ylabel('Rank of Update', 'Interpreter','latex');
legend('Estimate Rank', 'True Rank', 'Interpreter', 'latex', 'FontSize', 11)
%ylim([2.9,5])