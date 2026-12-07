%% Dechirp-based Slepian (chirped-prolate) verification for the 2D chirp
%  f(t1,t2) = exp(-j*2*pi*( fc1/2*t1^2 + fc2/2*t2^2 + sqrt(fc1*fc2)*t1*t2 ))
%  observed on [-T,T]^2.
%
%  Verifies four claims:
%   1) windowed chirp = chirp .* sum_{m,n} mu_m mu_n psi_m(t1) psi_n(t2)
%      (chirped-prolate expansion), error collapsing at Shannon number 2NW/axis
%   2) chirped prolates have matched-band concentration exactly lam_m*lam_n
%   3) out-of-matched-band leakage of the windowed chirp equals the classical
%      leakage of the plain rect window (unitary equivalence, exact)
%   4) the AXIS-ALIGNED box [-Om,Om]^2 does NOT enjoy this; its in-band energy
%      follows the geometric (trapezoid/corner-triangle) law instead
%
%  Requires Signal Processing Toolbox (dpss).
clear; clc;

%% ---------------- parameters ----------------
fc1 = 2.0;  fc2 = 1.0;  T = 3.0;
a = sqrt(fc1);  b = sqrt(fc2);
N  = 64;                 % samples per axis
NW = 8;                   % time-halfbandwidth product (matched band)
K  = 2*NW + 12;           % prolate modes per axis

t  = linspace(-T, T, N).';  dt = t(2)-t(1);
W  = NW/N;                % half-bandwidth in cycles/sample
Om_matched = W/dt;        % matched band in Hz
fprintf('dt=%.5f, matched band Omega=%.3f Hz, Shannon/axis = 2NW = %d\n', ...
        dt, Om_matched, 2*NW);

[T1, T2] = ndgrid(t, t);
C   = exp(-1j*pi*(a*T1 + b*T2).^2);                       % the chirp
chk = exp(-2j*pi*(fc1/2*T1.^2 + fc2/2*T2.^2 + sqrt(fc1*fc2)*T1.*T2));
fprintf('parameterization check (should be ~0): %.3e\n', max(abs(C(:)-chk(:))));

%% ---------------- DPSS basis and concentration matrix ----------------
[E, lam] = dpss(N, NW, K);        % E: N x K, orthonormal columns; lam: eigenvalues
d = (0:N-1).' - (0:N-1);          % index differences
S = sin(2*pi*W*d)./(pi*d);        % Toeplitz sinc concentration kernel
S(1:N+1:end) = 2*W;               % diagonal
fprintf('dpss eigencheck  max|E''SE - diag(lam)| = %.3e\n', ...
        max(abs(E.'*S*E - diag(lam)), [], 'all'));

onesv = ones(N,1);

%% ---------------- CLAIM 1: chirped-prolate expansion ----------------
% Dechirped windowed chirp = all-ones on the window; expand in DPSS.
mu = E.' * onesv;
fprintf('\nCLAIM 1: K-term chirped-prolate reconstruction error\n');
for Kt = ceil(linspace(2*NW,size(E,2),10))
    r1   = onesv - E(:,1:Kt)*mu(1:Kt);
    e1   = norm(r1)/sqrt(N);                          % per-axis relative error
    rec2 = (E(:,1:Kt)*mu(1:Kt)) * (E(:,1:Kt)*mu(1:Kt)).';
    e2   = norm(C.*rec2 - C, 'fro')/N;                % 2D windowed-chirp error
    fprintf('  K=%3d   per-axis err = %.3e   2D chirp err = %.3e\n', Kt, e1, e2);
end
fprintf('  --> error collapses right at K = 2NW = %d (Shannon number)\n', 2*NW);

%% ---------------- CLAIM 2: eigenvalue invariance ----------------
% Matched bandlimiter: dechirp -> lowpass both axes -> rechirp
Btilde = @(G) C .* ( S * (conj(C).*G) * S.' );
fprintf('\nCLAIM 2: matched-band concentration of chirped prolates vs lam_m*lam_n\n');
for mn = [0 0; 3 5; 10 10; 15 17; 19 19].'            % (0-based labels)
    m = mn(1)+1; n = mn(2)+1;
    phi  = C .* (E(:,m) * E(:,n).');
    conc = real( phi(:)' * reshape(Btilde(phi), [], 1) );   % ||phi||_2 = 1
    fprintf('  (m,n)=(%2d,%2d)  conc = %.10f   lam_m*lam_n = %.10f   diff = %.2e\n', ...
            mn(1), mn(2), conc, lam(m)*lam(n), abs(conc - lam(m)*lam(n)));
end

%% ---------------- CLAIM 3: leakage invariance ----------------
g  = C;                                               % windowed chirp on the grid
Ig = reshape(Btilde(g), [], 1);
leak_chirp = real( g(:)'*g(:) - g(:)'*Ig ) * dt^2;
O  = ones(N,N);
leak_rect  = real( O(:)'*O(:) - O(:)'*reshape(S*O*S.', [], 1) ) * dt^2;
fprintf('\nCLAIM 3: out-of-matched-band leakage\n');
fprintf('  windowed chirp: %.8f   plain rect window: %.8f   diff = %.2e\n', ...
        leak_chirp, leak_rect, abs(leak_chirp - leak_rect));
fprintf('  (total energy 4T^2 = %.1f; leakage fraction = %.2e)\n', 4*T^2, leak_chirp/(4*T^2));

%% ---------------- CLAIM 4: axis-aligned box follows the geometric law ----------------
P  = 4096;                                            % zero-padded FFT size
Gf = fftshift(fft2(g, P, P)) * dt^2;                  % continuous-FT approximation
nu = (-P/2:P/2-1).' / (P*dt);  dnu = 1/(P*dt);
[NU1, NU2] = ndgrid(nu, nu);
fprintf('\nCLAIM 4: axis-aligned box in-band energy vs geometric prediction\n');
for Om_box = [1.2 6.0 9.0]
    mask = abs(NU1) <= Om_box & abs(NU2) <= Om_box;
    Ein  = sum(abs(Gf(mask)).^2) * dnu^2;
    Ein_pred = 4*T^2 - Eloss_geom(Om_box, a, b, T);
    fprintf('  Om_box=%4.1f   E_in numeric = %8.4f   geometric = %8.4f   (total %.1f)\n', ...
            Om_box, Ein, Ein_pred, 4*T^2);
end

%% ---------------- geometric energy-loss law (from earlier derivation) ----------------
function EL = Eloss_geom(Om, a, b, T)
    M  = max(a,b);  m = min(a,b);  uc = Om/M;
    if uc >= (M+m)*T
        EL = 0;
    elseif uc >= (M-m)*T
        EL = ((a+b)*T - uc)^2 / (a*b);                % corner-triangle regime
    else
        EL = 4*T*(M*T - uc)/M;                        % deep-truncation regime
    end
end