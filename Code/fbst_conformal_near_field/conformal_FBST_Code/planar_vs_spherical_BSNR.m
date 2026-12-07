%% BSNR Planar vs Spherical Antennas
% Determining how well the low rank update on the planar array works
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
phi = pi/4; % azimuth
theta = pi/4; % elevation

%% signal specs that do not need to be redifined in loop
n = [0:N-1]/fs; % temporal sample vectors
beta = 2; % oversampling for FE
L = ceil(beta/2 * N);
K = 2*L+1; % samples
delta = 1e-5;
exp_fac = 1;
freq_samples = exp_fac/(2*T*L)*linspace(-L,L,K);
v_s = [sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)]; % normal vector for determining delays - spherical 

% conversion parameters
D_p = sqrt(M/2)*lambda; % planar aperature
a_0 = 10; % radius factor
S = a_0*D_p;

%% Planar array
m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
[X, Y] = meshgrid(m,m);
x_pos = [X(:), Y(:), zeros(M,1)]*lambda/2; % sensor positions

tau_p = x_pos*v_s/c; % relative delays to phase center
tp_array = n-tau_p; % delays across array and time
t_p = tp_array(:); 

% FE basis
%demod_phase = repmat(exp(-1j*2*pi*(fc)*tau_p),N,1);
A_p = exp(1i*2*pi*t_p*freq_samples); %.*demod_phase;

%% Spherical array
% vertical projection
Z = sqrt(S^2 - (x_pos(:,1).^2 + x_pos(:,2).^2)) - S;
xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

tau_s = xyz_pos*v_s/c; % relative delays to phase center
ts_array = n-tau_s; % delays across array and time
t_s = ts_array(:); 

% FE basis
%demod_phase = repmat(exp(-1i*2*pi*(fc)*tau_s),N,1);
A_s = exp(1j*2*pi*t_s*freq_samples); %.*demod_phase;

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
Rr = max(R_est,R);
[U_r, S_r, V_r] = svds(dL, R);
for r = 1:Rr
    A_ps = A_ps + S_r(r,r) * (U_r(:, r) * (V_r(:, r)'));  % u_r v_r^H outer product
    % save lower rank updates - show failure 
    if r == Rr-1
        A_ps1 = A_ps;
    elseif r == Rr-2
        A_ps2 = A_ps;
    elseif r == Rr-3
        A_ps3 = A_ps;
    end
    if r == R
       A_psR = A_ps;
    end
    if r == R_est
        A_psE = A_ps;
    end     
end
A_psE = A_p .* A_psE; % estimate
A_psR = A_p .* A_psR; % true
A_ps1 = A_p .* A_ps1;
A_ps2 = A_p .* A_ps2;
A_ps3 = A_p .* A_ps3;

%% Array Factor
% hor = -80:0.5:80; % span of array factor theta_x direction
% ver = -80:0.5:80; % span of array factor theta_y direction
% x = 1;
% y = 1;
% a_0 = [1; 0; 0]; % steering location
% 
% E = zeros(1,N);
% Ea = zeros(length(hor),length(ver));
% 
% for theta_x = hor % degrees
%     th_x = theta_x*pi/180; % radians
%     for theta_y = ver % degrees
%         th_y = theta_y*pi/180; % radians
% 
%         % convert theta_x and theta_y to azimuth and zenith
%         ze = atan(sqrt(tan(th_x)^2 + tan(th_y)^2)); % theta
%         az = atan2(tan(th_y),tan(th_x)); % phi
% 
%         % convert azimuth and zenith to a_r
%         a_r = [sin(ze)*cos(az); sin(ze)*sin(az); cos(ze)]; % angular location
% 
%         % calculate Ea
%         for ind = 1:M
%             E(ind) = sum(1*exp(1i*k*(a_r-a_0).'*xyz_pos(ind,:).'));
%         end
%         Ea(x,y) = sum(E);
%         y = y+1;
%     end
%     x = x+1;
%     y = 1;
% end
% 
% % calculate array factor
% Ga = (abs(Ea).^2) / (max(abs(Ea),[],'all'))^2; % normalize array factor
% Ga = Ga.';
% 
% % figure: full array factor
% figure;
% pcolor(hor,ver,10*log10(Ga));
% title('Array Factor (dB)');
% xlabel('\theta_x (deg)');
% ylabel('\theta_y (deg)');
% clim([-50,0]);
% shading flat
% colorbar

%% SNR TRIALS - spherical array
trials = 50;
n_sinusoids = 100;
psi_nyq = exp(1j*2*pi*(n(:)*freq_samples(:).'));

SNRs = -20:10:100;
SNRrec_sE = zeros(trials,length(SNRs));
SNRrec_sR = zeros(trials,length(SNRs));
SNRrec_s1 = zeros(trials,length(SNRs));
SNRrec_s2 = zeros(trials,length(SNRs));
SNRrec_s3 = zeros(trials,length(SNRs));
SNRrec_s0 = zeros(trials,length(SNRs));

SNRrec_s = zeros(trials,length(SNRs));
for ii = 1:trials
    for jj = 1:length(SNRs)
        SNR_dB = SNRs(jj); % signal to noise ratio
        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2); % sinusoid amplitudes
        f = W*(2*rand(n_sinusoids,1)-1); % sinusoid frequencies
        s = sig_gen(a,f,n_sinusoids,t_s);

        sigma = (norm(s)/sqrt(MN))*10^(-SNR_dB/20);
        noise = sigma*(randn(MN,1)+1i*randn(MN,1))/sqrt(2);
        SNR_check = db(norm(s)/norm(noise));
        % fprintf('Trial: %d, Set SNR: %.2f, Measured SNR: %.2f\n',ii,SNR_dB,SNR_check)

        y = s + noise;

        w_pE = A_psE'*y; % estimate
        w_pR = A_psR'*y; % true
        w_p1 = A_ps1'*y;
        w_p2 = A_ps2'*y;
        w_p3 = A_ps3'*y;        
        w_p0 = A_p'*y; % planar

        w_s = A_s'*y; % sphere

        beta_pE = (A_psE'*A_psE + (delta)*eye(K))\(w_pE); % estimate
        beta_pR = (A_psR'*A_psR + (delta)*eye(K))\(w_pR); % true
        beta_p1 = (A_ps1'*A_ps1 + (delta)*eye(K))\(w_p1);
        beta_p2 = (A_ps2'*A_ps2 + (delta)*eye(K))\(w_p2);
        beta_p3 = (A_ps3'*A_ps3 + (delta)*eye(K))\(w_p3);        
        beta_p0 = (A_p'*A_p + (delta)*eye(K))\(w_p0); % planar

        beta_s = (A_s'*A_s + (delta)*eye(K))\(w_s); % sphere

        % approximations
        s_pE = psi_nyq*beta_pE; % estimate
        s_pR = psi_nyq*beta_pR; % true
        s_p1 = psi_nyq*beta_p1;
        s_p2 = psi_nyq*beta_p2;
        s_p3 = psi_nyq*beta_p3;
        s_p0 = psi_nyq*beta_p0; % planar

        s_s = psi_nyq*beta_s; % sphere

        s_nyq = sig_gen(a,f,n_sinusoids,n.');

        SNR_pE = (norm(s_nyq)/norm(s_pE-s_nyq)); % estimate
        SNR_pR = (norm(s_nyq)/norm(s_pR-s_nyq)); % true
        SNR_p1 = (norm(s_nyq)/norm(s_p1-s_nyq));
        SNR_p2 = (norm(s_nyq)/norm(s_p2-s_nyq));
        SNR_p3 = (norm(s_nyq)/norm(s_p3-s_nyq));
        SNR_p0 = (norm(s_nyq)/norm(s_p0-s_nyq)); % planar

        SNR_s = (norm(s_nyq)/norm(s_s-s_nyq)); % sphere

        SNRrec_sE(ii,jj) = SNR_pE; % estimate
        SNRrec_sR(ii,jj) = SNR_pR; % true
        SNRrec_s1(ii,jj) = SNR_p1;
        SNRrec_s2(ii,jj) = SNR_p2;
        SNRrec_s3(ii,jj) = SNR_p3;
        SNRrec_s0(ii,jj) = SNR_p0; % planar

        SNRrec_s(ii,jj) = SNR_s; % sphere

        % fprintf('Low-rank update:\n')
        % fprintf('Recovery SNR: %.2f, AG: %.2f, Lower bound AG: %.2f, Ideal AG: %.2f \n',db(SNR_p),db(SNR_p)-SNR_dB,db(MN/K)/2,db(M)/2)      
        % fprintf('Spherical:\n')
        % fprintf('Recovery SNR: %.2f, AG: %.2f, Lower bound AG: %.2f, Ideal AG: %.2f \n',db(SNR_s),db(SNR_s)-SNR_dB,db(MN/K)/2,db(M)/2)      
        % 
    end
end

%%
lrR_est = ['Estimate R=',num2str(R_est), ' FBST']; % estimate
lrR = ['True R=',num2str(R), ' FBST']; % true
lrR1 = ['Low Rank R=',num2str(R-1), ' FBST'];
lrR2 = ['Low Rank R=',num2str(R-2), ' FBST'];
lrR3 = ['Low Rank R=',num2str(R-3), ' FBST'];
lrR0 = ['UPA FBST']; % planar

figure;
hold on
grid on
plot(SNRs,SNRs + db(M)/2,'-', 'LineWidth',1)
plot(SNRs,db(mean(SNRrec_s)),'LineStyle','-', 'Marker', '*', 'LineWidth',1)

plot(SNRs,db(mean(SNRrec_sE)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % estimate
%plot(SNRs,db(mean(SNRrec_sR)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % true

plot(SNRs,db(mean(SNRrec_s1)), 'LineStyle','-', 'Marker', '^','LineWidth',1) % one less
plot(SNRs,db(mean(SNRrec_s2)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % two less
plot(SNRs,db(mean(SNRrec_s3)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % three less
plot(SNRs,db(mean(SNRrec_s0)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % no update

xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
lgd = legend({'Ideal','Spherical FBST', lrR_est, lrR1, lrR2, lrR3, lrR0},'Location','northwest','Interpreter','latex', 'FontSize',11);
lgd.Position(3) = lgd.Position(3) * 1.14;

% zoom
% x_zoom = [75 100];       % <-- change to the SNR region you want to zoom
% y_zoom = [100 140];     % <-- change to the SNR region of interest
% 
% inset = axes('Position',[0.63 0.27 0.25 0.25]); 
% 
% box on
% hold on
% grid on
% % Re-plot only the curves you need in the zoom inset
% plot(SNRs,SNRs + db(M)/2,'-', 'LineWidth',1)
% plot(SNRs,db(mean(SNRrec_s)),'LineStyle','-', 'Marker', '*', 'LineWidth',1)
% plot(SNRs,db(mean(SNRrec_sE)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % estimate
% plot(SNRs,db(mean(SNRrec_sR)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % true
% plot(SNRs,db(mean(SNRrec_s2)), 'LineStyle','-', 'Marker', '^', 'LineWidth',1) % two less
% xlim(x_zoom);
% ylim(y_zoom);
% 
% %title('Zoom','Interpreter','latex','FontSize',10);

err = norm(mean(SNRrec_sE - SNRrec_s)) / norm(mean(SNRrec_s)); % nominal
errR = norm(mean(SNRrec_sR - SNRrec_s)) / norm(mean(SNRrec_s)); % true
err2 = norm(mean(SNRrec_s2 - SNRrec_s)) / norm(mean(SNRrec_s));

fprintf('Error between Estimate Low Rank Update UPA and Spherical Array: %d\n', err);
fprintf('Error between True Low Rank Update UPA and Spherical Array: %d\n', errR);
fprintf('Error between Low Rank Update UPA and Spherical Array: %d\n', err2);


%% Supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*f(ii)*(t)));
    X = X + sig;
end
end