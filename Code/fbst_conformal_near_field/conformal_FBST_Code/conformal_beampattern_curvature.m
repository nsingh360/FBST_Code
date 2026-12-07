%% Beampattern and Curvature - spherical array

clear
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

%% array spatial and temporal specificiations
M = 2^10; % array size
N = 2^6; % temporal samples
MN = M*N;
fc = 20e9;  % center frequency
c = physconst('LightSpeed');
lambda = c/fc; % wavelngth
k = 2*pi/lambda;
W = 5e9; % bandwidth
gamma = 2.5; % oversampling for nyquist
fs = gamma*W; % sampling frequency
T = 1/fs;
B = 64; % 8 phi // 8 theta - number of beams
phi = 0; % azimuth
theta = 0; % elevation

%% signal specs that do not need to be redifined in loop
n = [0:N-1]/fs; % temporal sample vectors
beta = 2; % oversampling for FE
L = ceil(beta/2 * N);
K = 2*L+1; % samples
J = linspace(0,B,B+1);
delta = 1e-5;
exp_fac = 1;
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,K);
v = [sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)]; % normal vector for determining delays - spherical 

% conversion parameters
D_p = sqrt(M/2)*lambda; % planar aperature
a_0 = 10; % radius factor
S = a_0*D_p;

%% Planar array
m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
[X, Y] = meshgrid(m,m);
x_pos = [X(:), Y(:), zeros(M,1)]*lambda/2; % sensor positions

tau_p = x_pos*v/c; % relative delays to phase center
tp_array = n-tau_p; % delays across array and time
t_p = tp_array(:); 

% FE basis
%demod_phase = repmat(exp(-1j*2*pi*(fc)*tau_p),N,1);
A_p = exp(1i*2*pi*t_p*freq_samples); %.*demod_phase;

%% Spherical array
% vertical projection
Z = sqrt(S^2 - (x_pos(:,1).^2 + x_pos(:,2).^2)) - S;
s_pos = [x_pos(:,1), x_pos(:,2), Z];

tau_s = s_pos*v/c; % relative delays to phase center
ts_array = n-tau_s; % delays across array and time
t_s = ts_array(:); 

% FE basis
%demod_phase = repmat(exp(-1i*2*pi*(fc)*tau_s),N,1);
A_s = exp(1j*2*pi*t_s*freq_samples); %.*demod_phase;

%% Cylindrical array
Z = sqrt(S^2 - x_pos(:,2).^2) - S;
c_pos = [x_pos(:,1), x_pos(:,2), Z];

tau_c = c_pos*v/c; % relative delays to phase center
tc_array = n-tau_c; % delays across array and time
t_c = tc_array(:); 

% FE basis
A_c = exp(1j*2*pi*t_c*freq_samples);

%% low-rank update - planar -> sphere
dL = A_s ./ A_p;
dL_svd = svd(dL);
R = sum(dL_svd/dL_svd(1) > 1e-6); % rank of L

A_ps = zeros(size(A_p));
% for r = 1:R
%     Du = diag(U_r(:, r));
%     Dv = diag(V_r(:, r)');
% 
%     A_pd = A_pd + Du * A_p * Dv;
% end
R_est = round(sqrt(M)./(4*sqrt(2)*a_0) + 3);
[U_r, S_r, V_r] = svds(dL, R_est);
for r = 1:R_est
    A_ps = A_ps + S_r(r,r) * (U_r(:, r) * (V_r(:, r)'));  % u_r v_r^H outer product   
end
A_psE = A_p .* A_ps; % estimate

%% Curvature
% figure: only array elements
figure;
hold on;
scatter3(x_pos(:,1), x_pos(:,2), x_pos(:,3), 10, 'filled');
scatter3(s_pos(:,1), s_pos(:,2), s_pos(:,3), 10, 'filled');
view(60,30)
legend('Planar Array', 'Conformal Spherical Array', 'Interpreter', 'latex','Location','southeast', 'FontSize',11);

% planar
Xp = reshape(x_pos(:,1), sqrt(M), sqrt(M));
Yp = reshape(x_pos(:,2), sqrt(M), sqrt(M));
Zp = reshape(x_pos(:,3), sqrt(M), sqrt(M));
% spherical
Xs = reshape(s_pos(:,1), sqrt(M), sqrt(M));
Ys = reshape(s_pos(:,2), sqrt(M), sqrt(M));
Zs = reshape(s_pos(:,3), sqrt(M), sqrt(M));

% figure: array elements with overall array shape
figure;
hold on;
surf(Xp, Yp, Zp,'FaceColor', [0 0.447 0.741], 'EdgeColor', 'none', 'FaceAlpha', 0.75);
scatter3(x_pos(:,1), x_pos(:,2), x_pos(:,3), 10, 'filled');
surf(Xs, Ys, Zs, 'FaceColor', [0.85 0.325 0.098], 'EdgeColor', 'none', 'FaceAlpha', 0.75);
scatter3(s_pos(:,1), s_pos(:,2), s_pos(:,3), 10, 'filled');
view(60,30)
legend('','Planar Array','','Conformal Spherical Array','Interpreter','latex','Location','southeast', 'FontSize',11);

%% Curvature
% figure: only array elements
figure;
hold on;
scatter3(x_pos(:,1), x_pos(:,2), x_pos(:,3), 10, 'filled');
scatter3(c_pos(:,1), c_pos(:,2), c_pos(:,3), 10, 'filled');
view(60,30)
legend('Planar Array', 'Conformal Cylindrical Array', 'Interpreter', 'latex','Location','southeast','FontSize',11);

% planar
Xp = reshape(x_pos(:,1), sqrt(M), sqrt(M));
Yp = reshape(x_pos(:,2), sqrt(M), sqrt(M));
Zp = reshape(x_pos(:,3), sqrt(M), sqrt(M));
% spherical
Xc = reshape(c_pos(:,1), sqrt(M), sqrt(M));
Yc = reshape(c_pos(:,2), sqrt(M), sqrt(M));
Zc = reshape(c_pos(:,3), sqrt(M), sqrt(M));

% figure: array elements with overall array shape
figure;
hold on;
surf(Xp, Yp, Zp,'FaceColor', [0 0.447 0.741], 'EdgeColor', 'none', 'FaceAlpha', 0.75);
scatter3(x_pos(:,1), x_pos(:,2), x_pos(:,3), 10, 'filled');
surf(Xc, Yc, Zc, 'FaceColor', [0.85 0.325 0.098], 'EdgeColor', 'none', 'FaceAlpha', 0.75);
scatter3(c_pos(:,1), c_pos(:,2), c_pos(:,3), 10, 'filled');
view(60,30)
legend('','Planar Array','','Conformal Cylindrical Array','Interpreter','latex','Location','southeast', 'FontSize',11);
grid on

%% Beampattern
% phi and theta grid
steering_s = exp(-1j*2*pi*fc*(s_pos*v)/c);
steering_c = exp(-1j*2*pi*fc*(c_pos*v)/c);
ws_steering = steering_s/M;
wc_steering = steering_c/M;

Theta = linspace(-pi/2, pi/2, 181);
Phi = linspace(-pi/2, pi/2, 181);

%% Beampattern in u–v (direction cosines)

%% Beampattern in u–v (no mask)

%% Beampattern in u–v (no mask)

U = linspace(-1, 1, 181);
V = linspace(-1, 1, 181);

Bs = zeros(181,181);
Bc = zeros(181,181);

for iu = 1:length(U)
    for iv = 1:length(V)

        u = U(iu);
        v = V(iv);

        % Always compute w even if u^2+v^2>1
        w = sqrt(max(0, 1 - u^2 - v^2));

        % direction vector
        d = [u; v; w];

        % steering vectors
        as = exp(-1j*(2*pi/lambda)*(s_pos * d));
        ac = exp(-1j*(2*pi/lambda)*(c_pos * d));

        Bs(iu,iv) = abs(ws_steering' * as).^2;
        Bc(iu,iv) = abs(wc_steering' * ac).^2;
    end
end

% normalize and dB
Bs_db = 10*log10(Bs ./ max(Bs(:)));
Bc_db = 10*log10(Bc ./ max(Bc(:)));

%% Plot spherical array (u–v)
figure;
imagesc(U, V, Bs_db);
axis xy; axis image;
xlabel('$u$', 'Interpreter','latex');
ylabel('$v$', 'Interpreter','latex');
title('Beampattern Conformal Spherical Array', 'Interpreter','latex');
clim([-50,0]); colorbar;

%% Plot cylindrical array (u–v)
figure;
imagesc(U, V, Bc_db);
axis xy; axis image;
xlabel('$u$', 'Interpreter','latex');
ylabel('$v$', 'Interpreter','latex');
title('2D Beampattern Conformal Cylindrical Array', 'Interpreter','latex');
clim([-50,0]); colorbar;
