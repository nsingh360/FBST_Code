%% Subband Processing — CORRECTED
clear
clc
close all

%% Parameters
seed = randi([1,10000]);
rng(seed)
exp_fac = 1.005;

M = 2^10;
N = 2^10;
L = ceil(N);
MN = M*N;
fc = 20e9;
c = physconst('LightSpeed');
Ws = 5e9;
fc_tilde = (fc+Ws);
fc_norm = fc/fc_tilde;
lambda = c/(fc_tilde);
W = 5e9;
fs = 2*W;
T = 1/fs;

m = (-sqrt(M)/2+1/2):(sqrt(M)/2-1/2);
n = [0:N-1]/fs;

%% Steering direction
B = 25;
num_basis = 2*L+1;
K = linspace(-B,B,2*B+1);
J = linspace(0,B,B+1);
k_idx = 39;
j_idx = 20;

theta = asin(sqrt(J(j_idx)^2 + K(k_idx)^2)/(B));
phi = asin(K(k_idx)/(sqrt(J(j_idx)^2 + K(k_idx)^2)));

%% Far-field delays — planar array
[X_mesh, Y_mesh] = meshgrid(m*lambda/2, m*lambda/2);
x_pos_n = X_mesh(:);
y_pos_n = Y_mesh(:);
x_pos = [X_mesh(:), Y_mesh(:), zeros(M,1)];

u_s = [sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)];
tau   = x_pos*u_s/c;

t_far = n - tau;
t_far = t_far(:);

demod_phase_far = repmat(exp(-1i*2*pi*fc*tau), N, 1);

%% Spherical antenna
D_p = sqrt(M/2)*lambda;        % planar aperture
a_0 = 10;                      % radius factor
S = a_0*D_p;
Z = sqrt(S^2 - (x_pos(:,1).^2 + x_pos(:,2).^2)) - S;
xyz_pos = [x_pos(:,1), x_pos(:,2), Z];

tau_sphere = xyz_pos*u_s/c;
t_sphere_array = n - tau_sphere;
t_sphere = t_sphere_array(:);

demod_phase_sphere = repmat(exp(-1i*2*pi*fc*tau_sphere), N, 1);

%% Precompute low-rank corrections
freq_resolution = fs/N;
num_beams = length(K)*length(J);
r_rank = 6;
cyl = 0;

U_corr = zeros(N, num_beams, r_rank);
V_corr = zeros(N, M, r_rank);
S_corr = zeros(N, r_rank);

for nn = 0:N-1
    if nn < N/2
        f_curr = fc + nn*freq_resolution;
    else
        f_curr = fc + nn*freq_resolution - N*freq_resolution;
    end

    L1_approx = zeros(M, num_beams);
    L2_approx = zeros(M, num_beams);
    L3_approx = zeros(M, num_beams);
    cnt = 1;
    for j = 1:length(J)
        for k = 1:length(K)
            sinsin = K(k)/B;
            sincos = J(j)/B;
            costheta = sqrt(1 - sinsin^2 - sincos^2);

                L1_approx(:,cnt) = exp(1i*2*pi*(x_pos_n.^2)*(sincos^2)*(f_curr)/(2*S*c));
                L2_approx(:,cnt) = exp(1i*2*pi*(y_pos_n.^2)*(sinsin^2)*(f_curr)/(2*S*c));
                L3_approx(:,cnt) = exp(1i*4*pi*(y_pos_n.*x_pos_n)*(sinsin*sincos)*(f_curr)/(2*S*c));

            cnt = cnt + 1;
        end
    end
    L_correction = L1_approx .* L2_approx .* L3_approx; 

    [Uu, Ss, Vv] = svds(L_correction', r_rank);
    U_corr(nn+1, :, :) = Uu;
    S_corr(nn+1, :) = diag(Ss(1:r_rank, 1:r_rank));
    V_corr(nn+1, :, :) = conj(Vv); 
end

%% Nyquist test signal
t_nyq = [0:N-1]/fs;
freq_samples = exp_fac/(2*T*L)*linspace(-L, L, 2*L+1);
psi = exp(1i*2*pi*t_nyq'*freq_samples);

%% Trials
n_sinusoids = 100;
trials = 20;
SNRs = -30:6:30;

SNR_subband = zeros(trials, length(SNRs));
SNR_subband_lowrank = zeros(trials, length(SNRs));

%% MAIN LOOP
for ii = 1:trials
    for jj = 1:length(SNRs)

        SNR_dB = SNRs(jj);
        fprintf("Trial : %d\n",ii);

        a = (randn(n_sinusoids,1) + 1i*randn(n_sinusoids,1))/sqrt(2);
        f = W*(2*rand(n_sinusoids,1) - 1);

        % Generate spherical-array signal
        s      = sig_gen(a, f, n_sinusoids, t_sphere);
        sigma  = (norm(s)/sqrt(MN)) * 10^(-SNR_dB/20);
        noise  = sigma*(randn(MN,1) + 1i*randn(MN,1))/sqrt(2);

        s_demod = s .* demod_phase_sphere;
        y       = s_demod + noise;

        % Reference Nyquist signal at steering beam
        s_nyq = sig_gen(a, f, n_sinusoids, t_nyq');

      %%%% subband %%%% 
        y_2d  = reshape(y, [M, N]);
        Y_f   = fft(y_2d.').';              % M x N  (each column is one freq bin)
        Y_f_3d = reshape(Y_f, [sqrt(M), sqrt(M), N]);
        
        % normal subband processing
        X_transform_subband = zeros(2*B+1, B+1, N);
        beam_list2 = linspace(0, B, B+1);
        beam_list1 = linspace(0, 2*B, 2*B+1);

        for nn = 0:N-1
            y_array_space = Y_f_3d(:,:,nn+1).';

            if nn < N/2
                f_curr = fc + nn*freq_resolution;
            else
                f_curr = fc + nn*freq_resolution - N*freq_resolution;
            end

            % CZT along columns (J-dimension)
            A2 = 1;
            W2 = exp( 1i*pi*f_curr/((fc+W)*B));
            coeff2 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list2/B)).';
            temp1 = czt(y_array_space, B+1, W2, A2);
            temp1 = (temp1 .* coeff2).';

            % CZT along rows (K-dimension)
            A1 = exp(1i*pi*f_curr/(fc+W));
            W1 = exp(1i*pi*f_curr/((fc+W)*B));
            coeff1 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list1/B)).';
            coeff22 = exp(1i*pi*f_curr*(sqrt(M)/2-1/2)/(fc+W));
            temp2 = czt(temp1, 2*B+1, W1, A1);

            X_transform_subband(:,:,nn+1) = coeff22*(temp2 .* coeff1);
        end

        % Time-domain beam output (far-field)
        Y_time_beamspace = ifft(X_transform_subband, [], 3)/M;
        y_sub = squeeze(Y_time_beamspace(k_idx, j_idx, :));

        SNR_subband(ii,jj) = (norm(s_nyq)/norm(s_nyq - y_sub));

        %%%% subband low rank %%%%
        X_transform_subband_lowrank = zeros(2*B+1, B+1, N);

        for nn = 0:N-1
            if nn < N/2
                f_curr = fc + nn*freq_resolution;
            else
                f_curr = fc + nn*freq_resolution - N*freq_resolution;
            end

            % Precompute CZT parameters once per frequency bin
            A2 = 1;
            W2 = exp(1i*pi*f_curr/((fc+W)*B));
            coeff2 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list2/B)).';
            A1 = exp(1i*pi*f_curr/(fc+W));
            W1 = exp(1i*pi*f_curr/((fc+W)*B));
            coeff1 = exp(-1i*pi*f_curr*((sqrt(M)/2-1/2)/(fc+W))*(beam_list1/B)).';
            coeff22 = exp(1i*pi*f_curr*(sqrt(M)/2-1/2)/(fc+W));

            X_rank = zeros(2*B+1, B+1);
            for rr = 1:r_rank
                % Extract rank-r factors
                vr = V_corr(nn+1, :, rr).';
                ur = reshape(U_corr(nn+1, :, rr), [2*B+1, B+1]); 
                sr = S_corr(nn+1, rr);

                yr = vr .* Y_f(:, nn+1); 
                Y2 = reshape(yr, [sqrt(M), sqrt(M)]).';

                temp1 = czt(Y2, B+1, W2, A2);
                temp1 = (temp1 .* coeff2).';
                temp2 = czt(temp1, 2*B+1, W1, A1);
                X_ff = coeff22 * (temp2 .* coeff1);

                X_rank = X_rank + sr * (ur .* X_ff);
            end

            X_transform_subband_lowrank(:,:,nn+1) = X_rank;
        end

        % Time-domain beam output (low-rank corrected)
        Y_time_beamspace = ifft(X_transform_subband_lowrank, [], 3)/M;
        y_sub_lowrank = squeeze(Y_time_beamspace(k_idx, j_idx, :));

        SNR_subband_lowrank(ii,jj) = (norm(s_nyq)/norm(s_nyq - y_sub_lowrank));
    end
end

%% Plot results
figure;
plot(SNRs, SNRs + db(M)/2, 'LineWidth', 1)
hold on
grid on
plot(SNRs, db(mean(SNR_subband)),  '-*', 'LineWidth', 1)
plot(SNRs, db(mean(SNR_subband_lowrank)),    '-^', 'LineWidth', 1)
xlabel('Nominal SNR (dB)',      'Interpreter', 'latex')
ylabel('Beamformed SNR (dB)',   'Interpreter', 'latex')
legend({'Ideal', 'Subband Far-Field', ['Subband Low Rank: ', num2str(r_rank)]},'Interpreter', 'latex', 'FontSize', 11, 'Location', 'Northwest')

%% Supporting function
function X = sig_gen(a, f, n_sinusoids, t)
X = zeros(size(t));
for ii = 1:n_sinusoids
    X = X + a(ii)*exp(1i*2*pi*f(ii)*t);
end
end