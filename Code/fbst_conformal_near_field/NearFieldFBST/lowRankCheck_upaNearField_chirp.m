clc;
clear;
close all;

M_lst = 2.^[2:2:16];

fc = 20e9;  % center frequency
exp_fac = 1.005;
c = physconst('LightSpeed');
Ws = 5e9; % to prevent spatial aliasing
fc_tilde = (fc+Ws); % adjustment for spatial aliasing
fc_norm = fc/fc_tilde;
lambda = c/(fc_tilde); % wavelngth
W = 5e9; % bandwidth
fs = 2*W; % sampling frequency
T = 1/fs;

rank_pred_old = zeros(length(M_lst),1);
rank_pred_chirp = zeros(length(M_lst),1);
rank_svd = zeros(length(M_lst),1);

rank_jacobi = zeros(length(M_lst),1);

for idx=1:length(M_lst)
    M = M_lst(idx);
    m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);

    N = 2^5;
    L = ceil(N);
    freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);

    array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;
    a_0 = 10;
    R = a_0*array_aperture;

    [X_mesh, Y_mesh] = meshgrid(m,m);
    x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
    x_m_term = (x_pos(:,1).^2)/(2*R*c);
    y_m_term = (x_pos(:,2).^2)/(2*R*c);
    xy_m_term = (x_pos(:,1).*x_pos(:,2))/(R*c);

    L_low_rank1 = (exp(-1i*2*pi*x_m_term*(freq_samples+fc))).*(exp(-1i*2*pi*y_m_term*(freq_samples+fc)))...
        .*(exp(-1i*2*pi*xy_m_term*(freq_samples+fc)));
    L_low_rank2 = (exp(1i*2*pi*x_m_term*(freq_samples+fc))).*(exp(1i*2*pi*y_m_term*(freq_samples+fc)))...
        .*(exp(1i*2*pi*xy_m_term*(freq_samples+fc)));
    L_low_rank3 = (exp(1i*2*pi*x_m_term*(freq_samples+fc)/2)).*(exp(1i*2*pi*y_m_term*(freq_samples+fc)/2))...
        .*(exp(1i*2*pi*xy_m_term*(freq_samples+fc)/2));
    L_low_rank4 = (exp(-1i*2*pi*x_m_term*(freq_samples+fc)/2)).*(exp(-1i*2*pi*y_m_term*(freq_samples+fc)/2))...
        .*(exp(-1i*2*pi*xy_m_term*(freq_samples+fc)/2));
    Lt = [L_low_rank1 L_low_rank2 L_low_rank3 L_low_rank4];

    [~,S,~] = svd(Lt,"econ");
    rank_svd(idx) = sum(diag(S)./max(diag(S)) > 1e-3);
    rank_pred_chirp(idx) = ceil(sqrt(2*M)/(4*a_0)+3);
    rank_pred_old(idx) = ceil(sqrt(M)/(16*sqrt(2)*a_0)+1)^2 * ceil(sqrt(M)/(2*sqrt(2)*a_0)+1);

    Nh = ceil((pi/(8*sqrt(2)))*sqrt(M)/(a_0)) + ceil((3/(2*sqrt(2)) * log(1/1e-6))^(2/3)*(((pi/(8*sqrt(2)))*sqrt(M)/(a_0))^(1/3)));
    R_j = ceil((1/(8*sqrt(2)))*sqrt(M)/(a_0)+2);
    rank_jacobi(idx) = R_j*Nh;
end