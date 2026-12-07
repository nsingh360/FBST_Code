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
N = 2^1; % no. of samples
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




R_num = linspace(2*array_aperture,500*array_aperture,100);
error_fresnel_bound = zeros(length(R_num),1);
error_planar_bound = zeros(length(R_num),1);
error_fresnel_bound_intermediate = zeros(length(R_num),1);

error_fresnel = zeros(length(R_num),1);
error_planar = zeros(length(R_num),1);

error_fresnel_bound_claude = zeros(length(R_num),1);

for i=1:length(R_num)
    R = R_num(i); % radius of wrapping sphere
    fprintf("R: %.2f\n",R_num(i));
    % 
    n = [0:N-1]/fs; % temporal sample vectors
    theta = -pi/3;
    phi = pi/2;

    freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
    delta = 1e-5;

    %% planar approximation
    [X_mesh, Y_mesh] = meshgrid(m,m);
    x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
    u_s = sin(theta)*[cos(phi);sin(phi)]; % normal vector for determining delays
    tau = x_pos*u_s/c; % relative delays to phase centermi
    t_planar = n - tau;
    t_planar = t_planar(:);
    % demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);
    % F_basis_planar = exp(1i*2*pi*t_planar*freq_samples).*demod_phase_planar;
    % 
    %% near field delay configuration (assuming fresnel approximation)
    [X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
    x_pos_n = X_pos(:);
    y_pos_n = Y_pos(:);
    s_vec_norm = x_pos_n.^2 + y_pos_n.^2;
    tau_fresnel_approx = s_vec_norm/(2*R*c) -((x_pos*u_s).^2)/(2*R*c);
    tau_near_field = tau + tau_fresnel_approx;
    t_near_field = n - tau_near_field;
    t_near_field = t_near_field(:);
    demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);
    F_basis_fresnel = exp(1i*2*pi*t_near_field*freq_samples).*demod_phase_fresnel;

    %% true delay configuration (assuming perfect spherical wave)
    sensor_coord = [x_pos_n y_pos_n zeros(M,1)];
    source_coord = R*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
    tau_spherical = flip(vecnorm(sensor_coord-(source_coord.'),2,2)/c - R/c);
    t_spherical = n - tau_spherical;
    t_spherical = t_spherical(:);
    demod_phase_spherical = repmat(exp(-1i*2*pi*fc*tau_spherical),N,1);
    F_basis_spherical = exp(1i*2*pi*t_spherical*freq_samples).*demod_phase_spherical;
    
    %% error bounds for fresnel and planar wave
    tau_delta_s = tau_spherical - tau_near_field;
    tau_delta_p = tau_spherical - tau;
    F_delt_f = 4*(sin(pi*tau_delta_s*(freq_samples+fc)).^2);
    F_delt_p = 4*(sin(pi*tau_delta_p*(freq_samples+fc)).^2);
    error_fresnel_bound_intermediate(i) = max(F_delt_f,[],"all");
    x_m_max = array_aperture/2;
    delta_max_planar = x_m_max^2/(2*R*c) + (x_m_max^2 + 2*R*x_m_max)^2/(8*R*R*R*c);
    delta_max_fresnel = x_m_max^4/(8*(R^3)*c) + (x_m_max^3)/(2*R*R*c) + (x_m_max^2 + 2*R*x_m_max).^3/(16*(R^5)*c);% + (x_m_max^2 + R*x_m_max).^4/(128*(R^7)*c);
    delta_planar_bound =  max(s_vec_norm/(2*R*c) + (s_vec_norm - 2*R*x_pos*u_s).^2/(8*(R^3)*c),[],"all");
    error_planar_bound(i) = 4*(sin(pi*(fc+exp_fac*W)*delta_planar_bound))^2;
    error_fresnel_bound(i) = 4*(sin(pi*(fc+exp_fac*W)*delta_max_fresnel))^2;

    % error_planar(i) = (norm(F_basis_planar - F_basis_spherical,'fro')/norm(F_basis_planar,'fro'))^2;
    error_fresnel(i) = (norm(F_basis_fresnel - F_basis_spherical,'fro')/norm(F_basis_spherical,'fro'))^2; 

    ep_claude = array_aperture/(2*R);
    t_star = (ep_claude - sqrt(ep_claude^2 + 48))/12;
    G_ep = (1 - t_star*t_star)*(ep_claude - 4*t_star);
    delta_claude = G_ep*array_aperture^3/(16*R*R*c*(2-ep_claude)*(2-ep_claude));
    error_fresnel_bound_claude(i) = (pi*pi*(3*fc*fc + (exp_fac*W)^2)/(2520))*(array_aperture^6/(c^2*R^4));%16*pi*pi*(fc^2 + (exp_fac*exp_fac*W*W)/3)*(array_aperture^6)/(c*c*((4*R-array_aperture)^4));%4*(sin(pi*(fc+exp_fac*W)*delta_claude))^2;

end

a = 5*array_aperture;
b = 8*array_aperture*array_aperture/lambda;



figure;
semilogy(R_num,error_planar_bound);
hold on
grid on
semilogy(R_num,error_fresnel_bound);
hold on
grid on
semilogy(R_num,error_planar);
hold on
grid on 
semilogy(R_num,error_fresnel);
hold on 
grid on
semilogy(R_num,error_fresnel_bound_intermediate);
hold on
grid on
semilogy(R_num,error_fresnel_bound_claude);
xlabel("Distance from array (meters)");
ylabel("Bias")
yl = ylim;   % current y limits
hold on
grid on
patch([a b b a], [yl(1) yl(1) yl(2) yl(2)], ...
      [0.9 0.1 0.9], ...   % color
      'FaceAlpha', 0.4, ...
      'EdgeColor','none');
legend({'Planar Approximation (UB)','Fresnel Approximation (UB)','Planar approximation','Fresnel approximation','Fresnel Approximation (UB-I)','Fresnel Approximation (UB-Claude)'})


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end