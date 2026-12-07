clear
clc
close all

%% set random number generator seed
seed = 7;%randi([1,10000]);
rng(seed)

B = 2^6; % no. of beams
M = 2^7; % array size
N = 2^5; % no. of samples
L = ceil(N); % no. of samples in frequency is 2*L
num_basis = 2*L+1;
exp_fac = 1.005; % factor to include freqs slightly out of band;
MN = M*N;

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
phi = pi/3; % ULA cannot resolve in phi just for source init
theta = Theta(idx);
m = [(-M/2+1/2):(M/2-1/2)]';
x_pos = m*lambda/2; % sensor positions
u_s = cos(theta); % normal vector for determining delays

freq_resolution = fs/N; % frequency grid for sub-band beamformign
n_sinusoids = 100; % number of sinusoids in signal

array_aperture = (M-1)*lambda/2;
gamma = 2.5;   % >1 gives more density near a
Q = 20;
unif_samples = linspace(0,1,Q);
r_min = 10*array_aperture;
r_max = 8*array_aperture*array_aperture/lambda;
range_pts = r_min + (r_max-r_min)*(unif_samples.^gamma);
r_idx = 17;
% range_pts = linspace(10*array_aperture,100*array_aperture,Q);
a_0 = 20;
R = (range_pts(r_idx)+range_pts(r_idx+1))/2; % radius of wrapping sphere

n = [0:N-1]/fs; % temporal sample vectors

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;


%% planar approximation
tau = x_pos*u_s/c; % relative delays to phase centermi
t_planar = n - tau;
t_planar = t_planar(:);
demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);
F_basis_planar = exp(1i*2*pi*t_planar*freq_samples).*demod_phase_planar;
Phi_planar = ((F_basis_planar'*F_basis_planar + delta*eye(2*L+1))^(-1))*F_basis_planar';

%% near field delay configuration (assuming fresnel approximation)
s_vec_norm = x_pos.^2;
tau_fresnel_approx = -((x_pos*u_s).^2)/(2*R*c) + s_vec_norm/(2*R*c) ;
tau_near_field = tau + tau_fresnel_approx;
t_near_field = n - tau_near_field;
t_near_field = t_near_field(:);
demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);
F_basis_fresnel = exp(1i*2*pi*t_near_field*freq_samples).*demod_phase_fresnel;
Phi_fresnel = ((F_basis_fresnel'*F_basis_fresnel + delta*eye(2*L+1))^(-1))*F_basis_fresnel';
% 
% %% near field nominal delay configuration
% tau_fresnel_approx_nominal = -((x_pos*u_s).^2)/(2*R_nominal*c) + s_vec_norm/(2*R_nominal*c) ;
% tau_near_field_nominal = tau + tau_fresnel_approx_nominal;
% t_near_field_nominal = n - tau_near_field_nominal;
% t_near_field_nominal = t_near_field_nominal(:);
% demod_phase_fresnel_nominal = repmat(exp(-1i*2*pi*fc*tau_near_field_nominal),N,1);

%% true delay configuration (assuming perfect spherical wave)
sensor_coord = [zeros(M,1) zeros(M,1) x_pos];
source_coord = R*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
tau_spherical = flip(vecnorm(sensor_coord-(source_coord.'),2,2)/c - R/c);
t_spherical = n - tau_spherical;
t_spherical = t_spherical(:);
demod_phase_spherical = repmat(exp(-1i*2*pi*fc*tau_spherical),N,1);
F_basis_spherical = exp(1i*2*pi*t_spherical*freq_samples).*demod_phase_spherical;
Phi_spherical = ((F_basis_spherical'*F_basis_spherical + delta*eye(2*L+1))^(-1))*F_basis_spherical';

%% precompute low rank corrections
r_rank = 3;%L1_rank*L2_rank*L3_rak;
num_beams = 2*B+1;

U_corr = zeros(num_beams*num_basis,r_rank,Q);
V_corr = zeros(MN,r_rank,Q);
S_corr = zeros(r_rank,Q);

for q=1:Q
    cnt = 0;
    R_curr = range_pts(q);
    L1_approx = zeros(M,num_basis*num_beams);
    for j =1:length(Theta)
    
        cos_theta = cos(Theta(j));
    
        L1_approx(:,cnt*num_basis+1:(cnt+1)*num_basis) = exp(1i*2*pi*(x_pos.^2)*(cos_theta^2)*(fc+freq_samples)/(2*R_curr*c));
    
        cnt = cnt+1;
    end
    L_correction = L1_approx';
    [Uu,Ss,Vv] = svds(L_correction,r_rank);
    U_corr(:,:,q) = Uu;
    S_corr(:,q) = diag(Ss);
    V_corr(:,:,q) = conj(repmat(Vv,N,1));
end

% 
% L_correction = L1_approx;
% [U_corr,S_corr,V_corr] = svds(L_correction',r_rank);
% V_corr = conj(repmat(V_corr,N,1)); % MNxr matrix


%% equispaced sampled basis matrix
t_nyq = [0:N-1]/fs; % nyquist samples for testing
psi = exp(1i*2*pi*t_nyq'*freq_samples);


%% simulation specifications
trials = 2;
SNRs = -30:6:30;
SNR_fbst_far_field = zeros(trials,length(SNRs));
SNR_fbst_near_field_fresnel = zeros(trials,length(SNRs));
SNR_fbst_spherical = zeros(trials,length(SNRs));

for ii = 1:trials
    for jj = 1:length(SNRs)

        SNR_dB = SNRs(jj); % signal to noise ratio
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_spherical);
        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        fprintf('Trial: %d, Set SNR: %.2f, Measured SNR: %.2f\n',ii,SNR_dB,SNR_check)

        s_demod = s.*demod_phase_spherical;

        y = s_demod+noise;
        y_2d = reshape(y, [M,N]);

        %% chirp-z transform (far field)
        F_transform = zeros(M,2*L+1);
        A = exp(-1i*pi*exp_fac);%exp(-1i*2*pi*T*W);
        W_czt = exp(-1i*pi*exp_fac/L);
        for mm=1:M
            F_transform(mm,:) = czt(y_2d(mm,:).',2*L+1,W_czt,A);
        end
        X_czt = zeros(2*L+1,2*B+1);
        A= 1;
        B_list = reshape(linspace(0,2*B,2*B+1), [1,2*B+1]);
        for ll=1:2*L+1
            l_dash = ll-1;
            A = exp(1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*B);
            W_czt = exp(1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L)));
            coeff1 = exp(-1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*(M/2-1/2)*B_list); % adjusting for array center
            coeff2 = exp(1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*(M/2-1/2)*B); % adjusting for negative angles
            X_czt(ll,:) = czt(F_transform(:,ll),2*B+1,W_czt,A);
            X_czt(ll,:) = coeff2*X_czt(ll,:).*coeff1;
        end
        w_l = X_czt(:,idx);

        %% chirp-z transform (near-field-using fresnel approximation)
        X_czt_nearfield = zeros(2*L+1,2*B+1,Q);

        for q=1:Q
            R_curr = range_pts(q);
            Vr = squeeze(V_corr(:,:,q));
            Ur = squeeze(U_corr(:,:,q));
            for r=1:r_rank

                yr = Vr(:,r).*y;
    
                y_2d = reshape(yr,[M,N]);
    
                F_transform = zeros(M,2*L+1);
                A = exp(-1i*pi*exp_fac);%exp(-1i*2*pi*T*W);
                W_czt = exp(-1i*pi*exp_fac/L);
                for mm=1:M
                    F_transform(mm,:) = czt(y_2d(mm,:).',2*L+1,W_czt,A);
                end
                X_czt = zeros(2*L+1,2*B+1);
                A= 1;
                B_list = reshape(linspace(0,2*B,2*B+1), [1,2*B+1]);
                phase_fac = ((m*lambda/2).^2/(2*R_curr*c)).';
                for ll=1:2*L+1
                    l_dash = ll-1;
                    phase_vec = exp(1i*2*pi*(fc + exp_fac*(l_dash-L)/(2*L*T))*phase_fac).';
                    A = exp(1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*B);
                    W_czt = exp(1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L)));
                    coeff1 = exp(-1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*(M/2-1/2)*B_list); % adjusting for array center
                    coeff2 = exp(1i*pi*(1/B)*(fc_norm + (exp_fac/(2*fc_tilde*T*L))*(l_dash-L))*(M/2-1/2)*B); % adjusting for negative angles
                    X_czt(ll,:) = czt(F_transform(:,ll).*phase_vec,2*B+1,W_czt,A);
                    X_czt(ll,:) = coeff2*X_czt(ll,:).*coeff1;
                end
                X1_vec = S_corr(r,q)*Ur(:,r).*X_czt(:);
                X_czt_nearfield(:,:,q) = X_czt_nearfield(:,:,q) + reshape(X1_vec,[num_basis,num_beams]);
            end
        end

        X_czt_nearfield_angle = squeeze(X_czt_nearfield(:,idx,:));
        w_l_nearfield_interp = interp1(range_pts(r_idx-2:r_idx+2),X_czt_nearfield_angle(:,r_idx-2:r_idx+2).',R,'spline').';
        
        w_l_true = F_basis_spherical'*y;

        beta_spherical = Phi_spherical*y;
        beta_far_field = inv(F_basis_planar'*F_basis_planar + delta*eye(num_basis))*w_l;
        beta_near_field = inv(F_basis_fresnel'*F_basis_fresnel + delta*eye(num_basis))*w_l_nearfield_interp;

        s_nyq = sig_gen(a,f,n_sinusoids,t_nyq');

        SNR_fbst_spherical(ii,jj) = norm(s_nyq)/norm(s_nyq - psi*beta_spherical);
        SNR_fbst_near_field_fresnel(ii,jj) = norm(s_nyq)/norm(s_nyq - psi*beta_near_field);
        SNR_fbst_far_field(ii,jj) = norm(s_nyq)/norm(s_nyq - psi*beta_far_field);


    end
end


figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_fbst_spherical)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_fbst_near_field_fresnel)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_fbst_far_field)),'-*','LineWidth',1)
xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',12)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',12)
legend({'Ideal','FBST Spherical','FBST near field fresnel','FBST far field'},'Location','northwest','Interpreter','latex','FontSize',11)


%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*(f(ii))*(t)));
    X = X + sig;
end
end