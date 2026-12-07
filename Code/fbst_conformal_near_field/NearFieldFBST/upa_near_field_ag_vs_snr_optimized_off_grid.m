clear
clc
close all

%% This code intergrates the low rank update method for mutlibeamforming with UPA in case of nearfield.

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.05;

M = 2^10; % \sqrt(M) x \sqrt(M) dimensional planar array
N = 2^5; % no. of samples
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
gamma = 2.5;   % >1 gives more density near a
Q = 20;
unif_samples = linspace(0,1,Q);
r_min = 5*array_aperture;
r_max = 8*array_aperture*array_aperture/lambda;
range_pts = r_min + (r_max-r_min)*(unif_samples.^gamma);
r_idx = 18;
% range_pts = linspace(10*array_aperture,100*array_aperture,Q);
a_0 = 10;
R = (range_pts(r_idx)+range_pts(r_idx+1))/2; % distance of near field source

n = [0:N-1]/fs; % temporal sample vectors


B = 25;
num_basis = 2*L+1;
K = linspace(-B,B,2*B+1);
J = linspace(0,B,B+1);
k_idx = 39;
j_idx = 20;
theta = asin(sqrt(J(j_idx)^2 + K(k_idx)^2)/(B));
phi = asin(K(k_idx)/(sqrt(J(j_idx)^2 + K(k_idx)^2)));

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;
% 
% %% Non-uniform (u,v) sampling for FBST
% %% FBST order for UPA: 1. First over freq_samples, then over J, then over K
% B = 64;
% J_beams = linspace(0,B,B+1); % sin(theta)cos(phi)
% K_beams = linspace(-B,B,2*B+1); % sin(theta)sin(phi)
% theta_beams = zeros(length(K_beams),zeros(J_beams));
% phi_beams = zeros(length(K_beams),zeros(J_beams));


%% planar approximation
[X_mesh, Y_mesh] = meshgrid(m,m);
x_pos = [X_mesh(:),Y_mesh(:)]*lambda/2; % sensor positions
u_s = sin(theta)*[cos(phi);sin(phi)]; % normal vector for determining delays
tau = x_pos*u_s/c; % relative delays to phase centermi
t_planar = n - tau;
t_planar = t_planar(:);
demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);
F_basis_planar = exp(1i*2*pi*t_planar*freq_samples).*demod_phase_planar;
Phi_planar = ((F_basis_planar'*F_basis_planar + delta*eye(2*L+1))^(-1))*F_basis_planar';

%% near field delay configuration (assuming fresnel approximation)
[X_pos, Y_pos] = meshgrid(m*lambda/2,m*lambda/2);
x_pos_n = X_pos(:);
y_pos_n = Y_pos(:);
s_vec_norm = x_pos_n.^2 + y_pos_n.^2;
tau_fresnel_approx = -((x_pos*u_s).^2)/(2*R*c) + s_vec_norm/(2*R*c) ;
tau_near_field = tau + tau_fresnel_approx;
t_near_field = n - tau_near_field;
t_near_field = t_near_field(:);
demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);
F_basis_fresnel = exp(1i*2*pi*t_near_field*freq_samples).*demod_phase_fresnel;
Phi_fresnel = ((F_basis_fresnel'*F_basis_fresnel + delta*eye(2*L+1))^(-1))*F_basis_fresnel';

%% true delay configuration (assuming perfect spherical wave)
sensor_coord = [x_pos_n y_pos_n zeros(M,1)];
source_coord = R*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
tau_spherical = flip(vecnorm(sensor_coord-(source_coord.'),2,2)/c - R/c);
t_spherical = n - tau_spherical;
t_spherical = t_spherical(:);
demod_phase_spherical = repmat(exp(-1i*2*pi*fc*tau_spherical),N,1);
F_basis_spherical = exp(1i*2*pi*t_spherical*freq_samples).*demod_phase_spherical;
Phi_spherical = ((F_basis_spherical'*F_basis_spherical + delta*eye(2*L+1))^(-1))*F_basis_spherical';

%% precompute low rank corrections
build_matrix = 0;
num_beams = length(K)*length(J);

% L1_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)));
% L2_rank = ceil(sqrt(M)/(a_0*16*sqrt(2)));
% L3_rank = ceil(sqrt(M)/(a_0*2*sqrt(2)))+2;

r_rank = 6;%L1_rank*L2_rank*L3_rank;

U_corr = zeros(num_beams*num_basis,r_rank,Q);
V_corr = zeros(MN,r_rank,Q);
S_corr = zeros(r_rank,Q);

if build_matrix
    for q=1:Q
        cnt = 0;
        R_curr = range_pts(q);
        fprintf("Building correction matrix for distance: %.2f\n",range_pts(q));
        L1_approx = zeros(M,num_basis*num_beams);
        L2_approx = zeros(M,num_basis*num_beams);
        L3_approx = zeros(M,num_basis*num_beams);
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
        
        
                L1_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*(x_pos_n.^2)*(sincos^2)*(fc+freq_samples)/(2*R_curr*c));
                L2_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*(y_pos_n.^2)*(sinsin^2)*(fc+freq_samples)/(2*R_curr*c));
                L3_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*4*pi*(y_pos_n.*x_pos_n)*(sinsin*sincos)*(fc+freq_samples)/(2*R_curr*c));
        
                cnt = cnt+1;
            end
        end
        L_correction = L1_approx.*L2_approx.*L3_approx;
        [Uu,Ss,Vv] = svds(L_correction',r_rank);
        V_corr(:,:,q) = conj(repmat(Vv,N,1));
        S_corr(:,q) = diag(Ss);
        U_corr(:,:,q) = Uu;
    end
else
    load("correction_matrix_upa_Q20.mat");
end



%% equispaced sampled basis matrix
t_nyq = [0:N-1]/fs; % nyquist samples for testing
psi = exp(1i*2*pi*t_nyq'*freq_samples);

n_sinusoids = 100;


%% chirp filter initialization
%------- first stage chirp-z
A_stage1 = exp(-1i*pi*exp_fac);
W_czt_stage1 = exp(-1i*pi*exp_fac/L);
m_stage1 = N; % input signal length
k1_1 = 2*L+1; % chirp-z length
n_len = sqrt(M);
nfft = 2^nextpow2(m_stage1+k1_1-1);
%------- Premultiply data.
kk = ((-m_stage1+1):max(k1_1-1,m_stage1-1)).';
kk2 = (kk .^ 2) ./ 2;
ww = W_czt_stage1 .^ (kk2);   % <----- Chirp filter is 1./ww
nn = (0:(m_stage1-1))';
aa = A_stage1 .^ ( -nn );
aa_stage1 = aa.*ww(m_stage1+nn);

fv_stage1 = fft( 1 ./ ww(1:(k1_1-1+m_stage1)), nfft );   % <----- Chirp filter.

%--------- second stage chirp-z 
m_stage2 = sqrt(M); % input signal length
k1_2 = B+1; % chirp-z length
n_len2 = sqrt(M);
nfft_2 = 2^nextpow2(m_stage2+k1_2-1);

A_stage2 = 1;
kk = ((-m_stage2+1):max(k1_2-1,m_stage2-1)).';
kk2 = (kk .^ 2) ./ 2;
nn = (0:(m_stage2-1))';

W_czt_stage2_coeffs = zeros(2*L+1,1);
aa_stage2 = zeros(m_stage2,2*L+1);
FV_stage2 = zeros(nfft_2,2*L+1);
ww_stage2 = zeros(length(kk2),2*L+1);
for ll=1:2*L+1
    l_dash = ll - 1;
    W_czt_stage2_coeffs(ll,1) = exp(1i*pi*(1/(B))*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L)));
    ww_stage2(:,ll) = W_czt_stage2_coeffs(ll,1) .^ (kk2);   % <----- Chirp filter is 1./ww
    aa = A_stage2 .^ ( -nn );
    aa_stage2(:,ll) = aa.*ww_stage2(m_stage2+nn,ll);
    FV_stage2(:,ll) = fft( 1 ./ ww_stage2(1:(k1_2-1+m_stage2),ll), nfft_2 );   % <----- Chirp filter.
end

%------------ third stage chirp-z 
m_stage3 = sqrt(M); % input signal length
k1_3 = 2*B+1;
n_len3 = B+1;
nfft_3 = 2^nextpow2(m_stage3+k1_3-1);
kk = ((-m_stage3+1):max(k1_3-1,m_stage3-1)).';
kk2 = (kk .^ 2) ./ 2;
nn = (0:(m_stage3-1))';

A_coeff_stage3 = zeros(2*L+1,1);
W_czt_stage3_coeffs = zeros(2*L+1,1);
aa_stage3 = zeros(m_stage3,2*L+1);
FV_stage3 = zeros(nfft_3,2*L+1);
ww_stage3 = zeros(length(kk2),2*L+1);
for ll=1:2*L+1
    l_dash = ll - 1;
    A_coeff_stage3(ll,1) = exp(1i*pi*(1/(B))*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*B);
    W_czt_stage3_coeffs(ll,1) = exp(1i*pi*(1/(B))*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L)));
    ww_stage3(:,ll) = W_czt_stage3_coeffs(ll,1) .^ (kk2);   % <----- Chirp filter is 1./ww
    aa = A_coeff_stage3(ll,1) .^ ( -nn );
    aa_stage3(:,ll) = aa.*ww_stage3(m_stage3+nn,ll);
    FV_stage3(:,ll) = fft( 1 ./ ww_stage3(1:(k1_3-1+m_stage3),ll), nfft_3 );   % <----- Chirp filter.
end


%% simulation specifications
trials = 20;
SNRs = -30:6:30;
SNR_fresnel_true = zeros(trials,length(SNRs));
SNR_fresnel_approx_fbst = zeros(trials,length(SNRs));
SNR_planar = zeros(trials,length(SNRs));

for ii=1:trials
    for jj=1:length(SNRs)

        SNR_dB = SNRs(jj); % signal to noise ratio
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_spherical);
        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        fprintf('Trial: %d, Set SNR: %.2f, Measured SNR: %.2f\n',ii,SNR_dB,SNR_check)

        s_demod = s.*demod_phase_spherical;
        y = s_demod + noise;

        s_nyq = sig_gen(a,f,n_sinusoids,t_nyq');

        %% base check
        beta_true = Phi_spherical*y;
        y_nyq_true = psi*beta_true;
        
        W_transform_vecs = zeros(length(K),length(J),2*L+1,Q);

        for q=1:Q
            R_curr = range_pts(q);
            Vr = squeeze(V_corr(:,:,q));
            Ur = squeeze(U_corr(:,:,q));
            for r=1:r_rank

                yr = Vr(:,r).*y;
    
                y_2d = reshape(yr,[M,N]);
                y_3d = reshape(y_2d, [sqrt(M),sqrt(M),N]);
        
                %% chirp-z FBST
                F_transform = zeros(sqrt(M),sqrt(M),2*L+1); % transform w.r.t. temporal frequency
                % A = -1;%exp(-1i*2*pi*T*W);
                % W_czt = exp(-1i*pi/L);
                for mm1=1:sqrt(M)
                    y_in = reshape(y_3d(mm1,:,:),n_len,N).';
                    y_in = y_in .* aa_stage1(:,ones(1,n_len));
                    fy = fft(  y_in, nfft );
                    fy = fy .* fv_stage1(:,ones(1, n_len));
                    g  = ifft( fy );
                    g = g( m_stage1:(m_stage1+k1_1-1), :, :) .* ww( m_stage1:(m_stage1+k1_1-1),ones(1, n_len) );
                    F_transform(mm1,:,:) = g.';
                end
        
                X2_transform = zeros(sqrt(M),B+1,2*L+1); % transform w.r.t. second spatial frequency (J)
                A= 1;
                B_list1 = reshape(linspace(0,2*B,2*B+1), [1,2*B+1]);
                B_list2 = reshape(linspace(0,B,B+1), [1,B+1]);
                phase_fac = ((m*lambda/2).^2/(2*R_curr*c)).';
                for ll=1:2*L+1
                        l_dash = ll-1;
                        phase_vec = exp(1i*2*pi*(fc + exp_fac*(l_dash-L)/(2*L*T))*phase_fac);
                        y_in = reshape(F_transform(:,:,ll),sqrt(M),sqrt(M)).';
                        y_in = (y_in.*phase_vec) .* reshape(aa_stage2(:,ll,ones(1,n_len2)),sqrt(M),n_len2);
                        fy = fft(  y_in, nfft_2 );
                        fy = fy .* reshape(FV_stage2(:,ll,ones(1, n_len2)),nfft_2,n_len2);
                        g  = ifft( fy );
                        g = g( m_stage2:(m_stage2+k1_2-1), :, :) .* reshape(ww_stage2( m_stage2:(m_stage2+k1_2-1),ll,ones(1, n_len2) ),k1_2,n_len2);
        
                        % A = exp(1i*pi*(1/(B))*(fc_norm + (1/(2*fc_tilde*T*L))*(l_dash-L))*B);%exp(-1i*pi*(1 + 2*(W/fc)*(l_dash-L/2)/L));
                        % W_czt = exp(1i*pi*(1/(B))*(fc_norm + (1/(2*fc_tilde*T*L))*(l_dash-L)));
                        coeff = exp(-1i*pi*(1/(B))*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*(sqrt(M)/2-1/2)*B_list2); % adjusting for array center
                        % coeff2 = exp(1i*pi*(1/B)*(fc_norm + (1/(2*fc_tilde*T*L))*(l_dash-L))*(sqrt(M)/2-1/2)*B); % adjusting for negative azimuthal
                        X2_transform(:,:,ll) = g.';
                        X2_transform(:,:,ll) = X2_transform(:,:,ll).*coeff;
                end
        
                X1_transform = zeros(2*B+1,B+1,2*L+1); % final transform matrix (after taking czt along the first spatial frequency) (K)
                for ll=1:2*L+1
                        l_dash = ll-1;
                        phase_vec = exp(1i*2*pi*(fc + exp_fac*(l_dash-L)/(2*L*T))*phase_fac);
                        y_in = reshape(X2_transform(:,:,ll),sqrt(M),B+1);
                        y_in = (y_in.*phase_vec) .* reshape(aa_stage3(:,ll,ones(1,n_len3)),sqrt(M),n_len3);
                        fy = fft(  y_in, nfft_3 );
                        fy = fy .* reshape(FV_stage3(:,ll,ones(1, n_len3)),nfft_3,n_len3);
                        g  = ifft( fy );
                        g = g( m_stage3:(m_stage3+k1_3-1), :, :) .* reshape(ww_stage3( m_stage3:(m_stage3+k1_3-1),ll,ones(1, n_len3) ),k1_3,n_len3);
        
                        % A = exp(1i*pi*(1/(B))*(fc_norm + (1/(2*fc_tilde*T*L))*(l_dash-L))*B); % check
                        % W_czt = exp(1i*pi*(1/(B))*(fc_norm + (1/(2*fc_tilde*T*L))*(l_dash-L)));
                        coeff = exp(-1i*pi*(1/(B))*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*(sqrt(M)/2-1/2)*B_list1); % adjusting for array center
                        coeff2 = exp(1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*(sqrt(M)/2-1/2)*B); % adjusting for negative azimuthal
                        X1_transform(:,:,ll) = g;
                        X1_transform(:,:,ll) = coeff2*X1_transform(:,:,ll).*coeff.';
                end
                X1_transform = permute(X1_transform,[3,1,2]); % NOTE: This permute is required because in notes stacking is done with basis index as first entry
                X1_vec = S_corr(r,q)*Ur(:,r).*X1_transform(:);
                W_transform_vecs(:,:,:,q) = W_transform_vecs(:,:,:,q) + permute(reshape(X1_vec,[2*L+1,length(K),length(J)]),[2,3,1]); % Permute back to code notation
    
            end
        end

        % W_beam_planar = F_beamspace_planar*y;
        % W_beam_planar = reshape(W_beam_planar,[2*L+1,length(K),length(J)]);
        % w_beam_planar = reshape(W_beam_planar(:,k_idx,j_idx),[num_basis,1]);
        W_transform_vecs_angle = squeeze(W_transform_vecs(k_idx,j_idx,:,:));
        w_beam_fbst_near_field_interp = interp1(range_pts(r_idx-2:r_idx+2),W_transform_vecs_angle(:,r_idx-2:r_idx+2).',R,'spline').';

        w_beam_true = F_basis_fresnel'*y;
        w_beam_planar = F_basis_planar'*y;
        % w_beam_fbst_near_field = reshape(W_transform_vecs(k_idx,j_idx,:),[num_basis,1]);
        fprintf("Beam error FBST near field : %.6e, Beam error FBST planar: %.6e\n",norm(w_beam_fbst_near_field_interp-w_beam_true)/norm(w_beam_true),norm(w_beam_planar-w_beam_true)/norm(w_beam_true));

        % calculate beamformed signals
        beta_fresnel_approx = ((F_basis_spherical'*F_basis_spherical + 1e-5*eye(num_basis))^(-1))*w_beam_fbst_near_field_interp;
        y_nyq_approx = psi*beta_fresnel_approx;

        beta_planar = Phi_planar*y;
        y_nyq_planar = psi*beta_planar;

        SNR_planar(ii,jj) = norm(s_nyq)/norm(s_nyq - y_nyq_planar);
        SNR_fresnel_true(ii,jj) = norm(s_nyq)/norm(s_nyq - y_nyq_true);
        SNR_fresnel_approx_fbst(ii,jj) = norm(s_nyq)/norm(s_nyq - y_nyq_approx);

    end
end

figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_fresnel_true)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_fresnel_approx_fbst)),'-^','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_planar)),'-^','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',12)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',12)
legend({'Ideal','Fresnel True', 'Fresnel Low rank (FBST)', 'FBST Planar'},'Location','northwest','Interpreter','latex','FontSize',12)
% exportgraphics(gcf, 'ula_snr.pdf', 'ContentType', 'vector');


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end