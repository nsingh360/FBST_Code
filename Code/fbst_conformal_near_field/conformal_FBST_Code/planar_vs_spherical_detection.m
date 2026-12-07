%% Tracking/Detecting Planar vs Spherical Antennas
% theta-phi tracking
clear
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
gamma = 2.5; % oversampling for nyquist
fs = gamma*W; % sampling frequency
T = 1/fs;
B = 64; % 8 phi // 8 theta - number of beams

%% signal specs that do not need to be redifined in loop
n = [0:N-1]/fs; % temporal sample vectors
beta = 2; % oversampling for FE
L = ceil(beta/2 * N);
K = 2*L+1; % samples
delta = 1e-5;
exp_fac = 1;
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,K);

%% Planar array specifications that do not need to be redefined in loop
m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
[X, Y] = meshgrid(m,m);
x_pos = [X(:), Y(:), zeros(M,1)]*lambda/2; % sensor positions

%% Spherical array specifications that do not need to be redefined in loop
% vertical projection
D_p = sqrt(M/2)*lambda; % planar aperature
a_0 = 5; % radius factor
S = a_0*D_p;
Z = sqrt(S^2 - (x_pos(:,1).^2 + x_pos(:,2).^2)) - S;
xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

%% generate targets
n_targets = 5;
n_sinusoids = 100;

% target locations
thetas = sign(randn(1,n_targets)).*((pi/12) + (pi/3)*rand(1, n_targets)); % avoid 0 area
phis = (-pi/3) + (2*pi/3)*rand(1, n_targets);

SIR_dB = (randi(21,[n_targets,1])); %zeros(n_targets-1,1);
s_demod = zeros(MN,1);
for i=1:n_targets
    ph = phis(i);
    th = thetas(i);
    v = [sin(th)*cos(ph); sin(th)*sin(ph); cos(th)];
    tau = xyz_pos*v/c; % relative delays to phase center
    t_array = n-tau; % delays across array and time
    t = t_array(:);
    demod_phase = repmat(exp(-1i*2*pi*(fc)*tau),N,1);

    a = (randn(n_sinusoids,K) + 1i*randn(n_sinusoids,K))/sqrt(2); % sinusoid amplitudes
    f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
    s = sig_gen(a,f,n_sinusoids,t);
    %if i==1 % source track
     %   s = s/rms(s);
    %else 
    s = s/rms(s)*10^(-SIR_dB(i)/20);
    %end

    s_demod = s_demod + s.*demod_phase;
end
% add noise to final signal
noise_SNR = 30;
sigma = (norm(s_demod)/sqrt(MN)) * 10^(-noise_SNR/20);
noise = sigma*(randn(MN,1) + 1i*randn(MN,1))/sqrt(2);
y = s_demod + noise;

%% testing arrays
% phi and theta grid
n_count = 64;
Theta = linspace(-pi/2, pi/2, n_count);
Phi = linspace(-pi/2, pi/2, n_count);

w_p = zeros(n_count, n_count);
w_s = zeros(n_count, n_count);
for it = 1:length(Theta)
    for ip = 1:length(Phi)
        ph = Phi(ip);
        th = Theta(it);
        % Direction unit vector for this grid angle
        v = [sin(th)*cos(ph); sin(th)*sin(ph); cos(th)];
        
        %% Spherical array
        tau_s = xyz_pos*v/c; % relative delays to phase center
        ts_array = n-tau_s; % delays across array and time
        t_s = ts_array(:); 
        
        % FE basis
        demod_phase = repmat(exp(-1i*2*pi*(fc)*tau_s),N,1);
        A_s = exp(1j*2*pi*t_s*freq_samples).*demod_phase;
    
        %% Planar array
        tau_p = x_pos*v/c; % relative delays to phase center
        tp_array = n-tau_p; % delays across array and time
        t_p = tp_array(:); 
    
        % FE basis
        demod_phase = repmat(exp(-1j*2*pi*(fc)*tau_p),N,1);
        A_p = exp(1i*2*pi*t_p*freq_samples).*demod_phase;
      
        % low-rank update
        dL = A_s ./ A_p;
        dL_svd = svd(dL);
        R = sum(dL_svd/dL_svd(1) > 1e-6); % rank of L
        [U_r, S_r, V_r] = svds(dL, R);
        
        A_pd = zeros(size(A_p));
        for r = 1:R
            A_pd = A_pd + S_r(r,r) * (U_r(:, r) * (V_r(:, r)'));  % u_r v_r^H outer product
        end
        A_pd = A_p .* A_pd; % low rank update UPA at desired angle
    
        % weights per location
        w_p(it,ip) = norm(A_pd' * y);
        w_s(it,ip) = norm(A_s' * y);
    end
end
%% find targets
% normalized magnitudes
wp_db = db(w_p ./ max(abs(w_p), [], 'all'));
ws_db = db(w_s ./ max(abs(w_s), [], 'all'));

% planar array
BW = imregionalmax(wp_db);

[it, ip] = find(BW);
vals = wp_db(sub2ind(size(w_p), it, ip));
[~, ord] = sort(vals, 'descend');
keep = ord(1:min(n_targets, numel(ord)));
it = it(keep);
ip = ip(keep);

theta_p = Theta(it);
phi_p = Phi(ip);

% spherical array
BW = imregionalmax(ws_db);

[it, ip] = find(BW);
vals = ws_db(sub2ind(size(w_s), it, ip));
[~, ord] = sort(vals, 'descend');
keep = ord(1:min(n_targets, numel(ord)));
it = it(keep);
ip = ip(keep);

theta_s = Theta(it);
phi_s = Phi(ip);

% figures
[map_phis, map_thetas] = meshgrid(Phi, Theta);
figure;
hold on
%scatter(map_phis(:)*180/pi, map_thetas(:)*180/pi, 1, 'filled');
scatter(phis*180/pi,thetas*180/pi, 12, 'ro', 'filled');
scatter(phi_s*180/pi, theta_s*180/pi, 'Marker', '+', 'MarkerEdgeColor', 'g', 'LineWidth', 1.5)
scatter(phi_p*180/pi, theta_p*180/pi, 'Marker', 'x', 'MarkerEdgeColor', 'm', 'LineWidth', 1.5);
xlabel('$\phi$ (degrees)', 'Interpreter','latex');
ylabel('$\theta$ (degrees)', 'Interpreter', 'latex');
xlim([-91,91]);
ylim([-91,91]);
legend('True target', 'Conformal Spherical Array', 'Low Rank Update UPA', 'Interpreter', 'latex', 'Box', 'off', 'Location','best')

figure;
hold on 
axis xy
imagesc(Phi*180/pi, Theta*180/pi, ws_db);
scatter(phis*180/pi, thetas*180/pi, 20, 'ro', 'filled');
scatter(phi_s*180/pi, theta_s*180/pi, 'Marker', '+', 'MarkerEdgeColor', 'g', 'LineWidth', 2);
scatter(phi_p*180/pi, theta_p*180/pi, 'Marker', 'x', 'MarkerEdgeColor', 'm', 'LineWidth', 2);
xlabel('$\phi$ (degrees)', 'Interpreter', 'latex');
ylabel('$\theta$ (degrees)', 'Interpreter', 'latex');
xlim([-91,91]);
ylim([-91,91]);
legend('True target', 'Conformal Spherical Array', 'Low Rank Update UPA', 'Interpreter', 'latex', 'FontSize',11, 'Location','best')

%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
    for ii = 1:n_sinusoids % For each antenna
        sig = (a(ii)*exp(1i*2*pi*f(ii)*(t)));
        X = X + sig;
    end
end