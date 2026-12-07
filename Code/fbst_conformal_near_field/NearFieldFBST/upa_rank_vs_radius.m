clear
clc
close all

%% This code intergrates the low rank update method for mutlibeamforming with UPA in case of nearfield.

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.05;

M = 2^10; % \sqrt(M) x \sqrt(M) dimensional planar array
N = 2^4; % no. of samples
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
B = 11;
num_basis = 2*L+1;
K = linspace(-B,B,2*B+1);
J = linspace(0,B,B+1);

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;
n = [0:N-1]/fs; % temporal sample vectors

%% precompute low rank corrections
num_beams = length(K)*length(J);
L1_approx = zeros(M,num_basis*num_beams);
L2_approx = zeros(M,num_basis*num_beams);
L3_approx = zeros(M,num_basis*num_beams);

dist_points = 20;
distance = linspace(5*array_aperture,8*array_aperture*array_aperture/lambda,dist_points);

rank_true_1e3 = zeros(dist_points,1);
rank_true_1e6 = zeros(dist_points,1);
rank_estimated_1e3 = zeros(dist_points,1);
rank_estimated_1e6 = zeros(dist_points,1);

for rad=1:dist_points

    fprintf("Distance: %.2f\n",distance(rad));

    %% evaluate delays for distances
    a_0 = distance(rad)/array_aperture;
    R = distance(rad); % radius of wrapping sphere
    eps1 = 1e-6;
    eps2 = 1e-6;
    term12 = sqrt(M)/(a_0*16*sqrt(2));
    dim_12 = ceil(term12+1);% + log(ceil(4*pi*term12))*log((1-eps1)/eps1)/(pi*pi));
    term3 = sqrt(M)/(a_0*4*sqrt(2));
    dim3 = ceil(term3+1);% + log(ceil(4*pi*term3))*log((1-eps1)/eps1)/(pi*pi));

    L1_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)))+1;
    L2_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)))+1;
    L3_rank = ceil(sqrt(M)/(a_0*4*sqrt(2)))+1;

    % rank_estimated_1e3(rad) = dim_12*dim_12*dim3;
    if(a_0<100*array_aperture)
        rank_estimated_1e6(rad) = (L1_rank+1)*(L2_rank+1)*(L3_rank+2);
        dim3 = dim3+1;
    else
        rank_estimated_1e6(rad) = (L1_rank+1)*(L2_rank+1)*(L3_rank);
    end
    rank_estimated_1e3(rad) = dim_12*dim_12*dim3;
    
    %% planar approximation
    [X_mesh, Y_mesh] = meshgrid(m,m);
    x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
    
    %% near field delay configuration (assuming fresnel approximation)
    [X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
    x_pos_n = X_pos(:);
    y_pos_n = Y_pos(:);

    cnt = 0;
    for j =1:length(J)
        for k=1:length(K)
            sinsin = K(k)/B;
            sincos = J(j)/B;
    
            % u_s = [sincos;sinsin]; % normal vector for determining delays
            % tau = x_pos*u_s/c; % relative delays to phase centermi
            % t_planar = n - tau;
            % t_planar = t_planar(:);
            % demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);
            % F_beamspace_planar(cnt*num_basis+1:(cnt+1)*num_basis,:) = (exp(1i*2*pi*t_planar*freq_samples).*demod_phase_planar)'; % far field planar beam
    
    
            L1_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*(x_pos_n.^2)*(sincos^2)*(fc+freq_samples)/(2*R*c));
            L2_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*(y_pos_n.^2)*(sinsin^2)*(fc+freq_samples)/(2*R*c));
            L3_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*4*pi*(y_pos_n.*x_pos_n)*(sinsin*sincos)*(fc+freq_samples)/(2*R*c));
    
            cnt = cnt+1;
        end
    end
    L_correction = L1_approx.*L2_approx.*L3_approx;
    [~,S_corr,~] = svds(L_correction',120);
    s_corr = diag(S_corr);
    s_corr = s_corr./s_corr(1); % normalize

    rank_true_1e3(rad) = sum(s_corr >= 10^(-3));
    rank_true_1e6(rad) = sum(s_corr >= 1e-6);
end

co = colororder(gca);
plot(distance,rank_true_1e3,"LineWidth",1,"Color",co(1,:));
hold on;
grid on;
plot(distance,rank_true_1e6,"LineWidth",1,"Color",co(2,:));
hold on;
grid on;
plot(distance,rank_estimated_1e3,"LineWidth",1,"LineStyle","--","Color",co(1,:),"Marker","*");
hold on;
grid on;
plot(distance,rank_estimated_1e6,"LineWidth",1,"LineStyle","--","Color",co(2,:),"Marker","*");
hold on;
xline(3.67124,"--","Color","r","LineWidth",1);
hold on;
plot(3.67124, 12, 'o', ...
    'MarkerSize', 5, ...
    'MarkerFaceColor', 'r', ...
    'MarkerEdgeColor', 'r')
hold on;
xline(39.0253,"--","Color","r","LineWidth",1);
hold on;
plot(39.0253, 8, 'o', ...
    'MarkerSize', 5, ...
    'MarkerFaceColor', 'r', ...
    'MarkerEdgeColor', 'r')
ylabel("Rank","Interpreter","latex","FontSize",16);
xlabel("Source distance from array center (m)","Interpreter","latex",'FontSize',16);
set(gca, 'FontSize', 14)

legend(["Rank SVD estimated ($\epsilon = 10^{-3}$)", "Rank SVD estimated ($\epsilon = 10^{-6}$)", "Rank theoretical predicted ($\epsilon = 10^{-3}$)", "Rank theoretical predicted ($\epsilon = 10^{-6}$)"], "FontSize", 13, "Interpreter", "latex");
exportgraphics(gcf,'upa_nf_rank_vs_radius.pdf','ContentType','vector');