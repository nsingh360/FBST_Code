clear
clc
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.005;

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
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);

array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;
Q = 20;
a_0 = linspace(2,20,Q);

num_beams = 64;
Theta = linspace(0,pi/2,num_beams);
num_basis = 2*L+1;

rank_theoretic_1e3=  zeros(Q,1);
rank_theoretic_1e6=  zeros(Q,1);

rank_actual_1e3 = zeros(Q,1);
rank_actual_1e6 = zeros(Q,1);

for r=1:Q
    cnt = 0;

    R = a_0(r)*array_aperture; % radius of the wrapping cylinder
    fprintf("Radius of wrapping cylinder: %.2f\n",R);
    %% sphere sensor position
    [X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
    x_pos_sphere = X_pos(:);
    y_pos_sphere = Y_pos(:);
    z_pos_sphere = sqrt(R^2 - (y_pos_sphere.^2))-R;

    eps1 = 1e-3;
    eps2 = 1e-6;

    term_rank = (sqrt(M)-1)/(16*sqrt(2)*a_0(r));
    rank_theoretic_1e3(r) = ceil(term_rank + 2);% + log(ceil(term_rank))+ log(ceil(4*pi*term_rank))*log((1-eps1)/eps1)/(pi*pi));
    rank_theoretic_1e6(r) = ceil(term_rank + 4);% + log(ceil(term_rank)) + log(ceil(4*pi*term_rank))*log((1-eps2)/eps2)/(pi*pi));

    % rank_theoretic_1e3(r) = ceil(term_rank + 2*log(50*term_rank + 25)*log(5/(eps1*(1-eps1)))/(pi*pi)) + 7;%ceil(term_rank + 2 + log(ceil(term_rank))+ log(ceil(4*pi*term_rank))*log((1-eps1)/eps1)/(pi*pi));
    % rank_theoretic_1e6(r) = ceil(term_rank + 2*log(50*term_rank + 25)*log(5/(eps2*(1-eps2)))/(pi*pi)) + 7;%ceil(term_rank + 2 + log(ceil(term_rank)) + log(ceil(4*pi*term_rank))*log((1-eps2)/eps2)/(pi*pi));

    L_correction = zeros(M,num_basis*num_beams);
    for j =1:length(Theta)

        cos_theta = cos(Theta(j));

        L_correction(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*cos_theta*z_pos_sphere*(fc+freq_samples)/(2*R*c));
        cnt = cnt+1;
    end
    [Us,Ss,Vs] = svds(L_correction,100);
    s_val = diag(Ss);
    s_val = s_val./max(s_val);
    rank_actual_1e3(r,1) = sum(s_val>1e-3);
    rank_actual_1e6(r,1) = sum(s_val>1e-6);
    error_1e3 = norm(L_correction - Us(:,1:rank_actual_1e3(r))*Ss(1:rank_actual_1e3(r),1:rank_actual_1e3(r))*Vs(:,1:rank_actual_1e3(r))','fro')/norm(L_correction,'fro');
    fprintf("Error for 1e-3: %f\n",error_1e3);
end

co = colororder(gca);
plot(a_0*array_aperture,rank_actual_1e3,"LineWidth",1,"Color",co(1,:));
hold on;
grid on;
plot(a_0*array_aperture,rank_actual_1e6,"LineWidth",1,"Color",co(2,:));
hold on;
grid on;
plot(a_0*array_aperture,rank_theoretic_1e3,"LineWidth",1,"LineStyle","--","Color",co(1,:),"Marker","*");
hold on;
grid on;
plot(a_0*array_aperture,rank_theoretic_1e6,"LineWidth",1,"LineStyle","--","Color",co(2,:),"Marker","*");
yticks(2:1:6);
hold on;
xline(10*array_aperture,"--","Color","r","LineWidth",1);
hold on;
plot(10*array_aperture, 3, 'o', ...
    'MarkerSize', 5, ...
    'MarkerFaceColor', 'r', ...
    'MarkerEdgeColor', 'r')
ylabel("Rank","Interpreter","latex","FontSize",16);
xlabel("Radius of the wrapping cylinder (m)","Interpreter","latex",'FontSize',16);
set(gca, 'FontSize', 14)

legend(["Rank SVD estimated ($\epsilon = 10^{-3}$)", "Rank SVD estimated ($\epsilon = 10^{-6}$)", "Rank theoretical predicted ($\epsilon = 10^{-3}$)", "Rank theoretical predicted ($\epsilon = 10^{-6}$)"], "FontSize", 13, "Interpreter", "latex", "Position", [0.3817 0.7298 0.5234, 0.1960])
exportgraphics(gcf,'upa_conformal_cylinder_rank_vs_radius.pdf','ContentType','vector');