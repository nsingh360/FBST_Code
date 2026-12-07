clear
clc
close all

%% 1) Adjust for spatial aliasing (fc change) (Done)
%% 2) Adjust for negative indices (only for K) (-B to B) (Done)
%% 3) Adjust for negative elevation angle (TODO)

%% NOTE: K is associated with sin(phi) and J with cos(phi) 
%% therefore for sampling phi in [-pi/2,pi/2] J always need to be positive.

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.05;

M = 2^10; % \sqrt(M) x \sqrt(M) dimensional planar array
N = 2^0; % no. of samples
L = ceil(N); % no. of samples in frequency is 2*L+1
MN = M*N;
fc = 20e9;  % center frequency
c = physconst('LightSpeed');
Ws = 5e9; % to prevent spatial aliasing
fc_tilde = (fc+Ws); % adjustment for spatial aliasing
fc_norm = fc/fc_tilde;
lambda = c/(fc_tilde); % wavelngth
W = 5e9; % bandwidth
fs = 2*W; % sampling frequency
T = 1/fs;

m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);

array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;
R = 10*array_aperture; % radius of wrapping sphere

n = [0:N-1]/fs; % temporal sample vectors

%% look directions and matrices
theta_look = linspace(0,pi/2,8);
phi_look = linspace(-pi,pi,8);
[theta_mesh,phi_mesh] = meshgrid(theta_look,phi_look);
Thetas = theta_mesh(:);
Phis = phi_mesh(:);
% 
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
F_fourier_sphere = zeros(length(Thetas),length(freq_samples),MN);
F_fourier_planar = zeros(length(Thetas),length(freq_samples),MN);

non_isotropic_factor = zeros(length(Thetas),length(freq_samples),MN);
EP=1;

for i=1:length(Thetas)
    theta = Thetas(i);
    phi = Phis(i);

    %% sphere sensor position
    [X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
    x_pos_sphere = X_pos(:);
    y_pos_sphere = Y_pos(:);
    z_pos_sphere = sqrt(R^2 - (x_pos_sphere.^2 + y_pos_sphere.^2))-R;

    z_partial_x = -x_pos_sphere./sqrt(R^2 - (x_pos_sphere.^2 + y_pos_sphere.^2)); % partial derivartive wrt x
    z_partial_y = -y_pos_sphere./sqrt(R^2 - (x_pos_sphere.^2 + y_pos_sphere.^2));
    norm_fac = sqrt(z_partial_y.^2 + z_partial_x.^2 + 1);

    Z = reshape(z_pos_sphere, size(X_pos));
    Z_planar = zeros(size(Z));
    u_s_sphere = [sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
    xyz_pos_sphere = [x_pos_sphere,y_pos_sphere,z_pos_sphere];
    tau_sphere = xyz_pos_sphere*u_s_sphere/c;
    t_sphere = n - tau_sphere;
    t_sphere = t_sphere(:);
    demod_phase_sphere = repmat(exp(-1i*2*pi*fc*tau_sphere),N,1);
    F_fourier_sphere(i,:,:) = (exp(1i*2*pi*t_sphere*freq_samples).*demod_phase_sphere)';

    %% approximate delays (planar array approx)
    [X_mesh, Y_mesh] = meshgrid(m,m);
    x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
    u_s = sin(theta)*[cos(phi);sin(phi)]; % normal vector for determining delays
    tau = x_pos*u_s/c; % relative delays to phase centermi
    t_array = n-tau; % delays across array and time
    t = t_array(:); %
    demod_phase = repmat(exp(-1i*2*pi*fc*tau),N,1);
    F_fourier_planar(i,:,:) = (exp(1i*2*pi*t*freq_samples).*demod_phase)';

    %% non-isotropic element factor 
    non_isotropic_factor(i,:,:) = (repmat((z_partial_x*sin(theta)*cos(phi) + z_partial_y*sin(theta)*sin(phi)-cos(theta))./norm_fac,[1,length(freq_samples)]).').^(EP/2);
end

F_fourier_sphere = reshape(permute(F_fourier_sphere, [1 2 3]), length(Thetas)*length(freq_samples), MN);
F_fourier_planar = reshape(permute(F_fourier_planar, [1 2 3]), length(Thetas)*length(freq_samples), MN);

non_isotropic_factor = reshape(permute(non_isotropic_factor, [1 2 3]), length(Thetas)*length(freq_samples), MN);

F_diff = F_fourier_planar - F_fourier_sphere;
F_d = F_fourier_sphere./F_fourier_planar;

rank_s = 5;
[Ud,Sd,Vd] = svds(F_d,rank_s);

F_approx_sphere = zeros(length(Thetas)*length(freq_samples), MN);
for r=1:rank_s
    Ur = Ud(:,r);
    Vr = Vd(:,r);
    F_approx_sphere = F_approx_sphere + Sd(r,r)*diag(Ur)*F_fourier_planar*diag(Vr');
end


%% RESULT : Hadamard product (element wise product) has a low rank structure.

F_d_lowrank = zeros(M,2*L+1);
mean_z = mean(z_pos_sphere)/c;
for k=1:2*L+1
    F_d_lowrank(:,k) = exp(1i*2*pi*(freq_samples(k))*(z_pos_sphere/c-mean_z));
end

% rank K approx
K = 5;
F_d_lowrank_approx = ones(M,2*L+1);
k_lin = linspace(-L,L,2*L+1);
for r=1:K
    tau_z_r = (fs*z_pos_sphere*cos(phi)/c).^r;
    freq_z = (1i*exp_fac*pi*k_lin/L).^r;
    F_d_lowrank_approx = F_d_lowrank_approx + tau_z_r*freq_z/factorial(r);
end

figure(1)
h1 = surf(X_pos, Y_pos, Z,"Marker","o","FaceAlpha",0.1,"MarkerFaceColor","r","EdgeColor","none","FaceColor","r");
hold on;
h2 = surf(X_pos, Y_pos, Z_planar,"Marker","o","FaceAlpha",0.1,"MarkerFaceColor","b","EdgeColor","none","FaceColor","b");
xlabel("x (m)");
ylabel("y (m)");
zlabel("z (m)");
grid on; view([-66.59910 27.86991]); 
set(gca, 'FontSize', 14)
% Dummy point handles only for legend
h11 = plot3(nan, nan, nan, ...
    'r.', 'MarkerSize', 15, ...
    'DisplayName', 'Spherical conformal array');

h21 = plot3(nan, nan, nan, ...
    'b.', 'MarkerSize', 15, ...
    'DisplayName', 'Virtual planar array');


grid on;
view([-66.59910 27.86991]);

legend([h11,h21], ...
    {'Spherical conformal array', 'Virtual planar array'}, ...
    'FontSize', 14, ...
    'Position', [0.1831 0.2151 0.4006 0.0943]);
fig = gcf;
exportgraphics(fig, 'spherical_conformal_plot.jpg', 'Resolution', 1200);

%% Cylidrical plot
z_pos_cylinder = sqrt(R^2 - (y_pos_sphere.^2))-R;
Z_cylinder = reshape(z_pos_cylinder, size(X_pos));
figure(2);

h1 = surf(X_pos, Y_pos, Z_cylinder,"Marker","o","FaceAlpha",0.1,"MarkerFaceColor","r","EdgeColor","none","FaceColor","r");
hold on;
h2 = surf(X_pos, Y_pos, Z_planar,"Marker","o","FaceAlpha",0.1,"MarkerFaceColor","b","EdgeColor","none","FaceColor","b");
xlabel("x (m)");
ylabel("y (m)");
zlabel("z (m)");
grid on; view([-66.59910 27.86991]); 
set(gca, 'FontSize', 14)
% Dummy point handles only for legend
h11 = plot3(nan, nan, nan, ...
    'r.', 'MarkerSize', 15, ...
    'DisplayName', 'Cylindrical conformal array');

h21 = plot3(nan, nan, nan, ...
    'b.', 'MarkerSize', 15, ...
    'DisplayName', 'Virtual planar array');


grid on;
view([-66.59910 27.86991]);

legend([h11,h21], ...
    {'Cylindrical conformal array', 'Virtual planar array'}, ...
    'FontSize', 14, ...
    'Position', [0.1831 0.2151 0.4006 0.0943]);
fig = gcf;
exportgraphics(fig, 'cylindrical_conformal_plot.jpg', 'Resolution', 1200);
