%% Generate the power pattern of a non-isotropic antenna (half-wave dipole)
%  and save it for later use as sqrt(P) inside a steering vector.
%
%  Output file:   dipole_response.mat
%  Variables saved:
%       theta_grid   [num_theta x 1]   elevation samples in radians, 0..pi
%       phi_grid     [num_phi   x 1]   azimuth   samples in radians, 0..2*pi
%       P            [num_theta x num_phi]   normalized power pattern (linear, peak = 1)
%       g_field      [num_theta x num_phi]   field amplitude = sqrt(P)
%       freq         scalar, Hz
%
%  Requires: Antenna Toolbox.

clear; clc; close all;

%% 1. Build the antenna and pick a frequency
freq = 5e9;                           % 1 GHz
c    = physconst('lightspeed');
lam  = c / freq;

ant  = dipole;                        % default ~half-wave dipole at 75 MHz
ant.Length = 0.5 * lam;               % resize to half-wavelength at our freq
ant.Width  = 0.01 * lam;

figure('Name','Antenna geometry');
show(ant);
title(sprintf('Dipole, L = \\lambda/2 at %.2f GHz', freq/1e9));

%% 2. Define the angular grid
%  MATLAB's pattern() uses az in [-180,180] and el in [-90,90] (degrees).
%  We want spherical coordinates (theta, phi) where:
%       theta in [0, pi]      (0 = +z, pi/2 = xy-plane, pi = -z)
%       phi   in [0, 2*pi)    (azimuth around z)
%  Conversion:  el = 90 - theta_deg ,  az = phi_deg (wrapped to [-180,180])

num_theta = 181;                      % 1-degree resolution
num_phi   = 361;
theta_grid = linspace(0, pi, num_theta).';
phi_grid   = linspace(0, 2*pi, num_phi).';

theta_deg = rad2deg(theta_grid);
phi_deg   = rad2deg(phi_grid);

el_deg = 90 - theta_deg;              % elevation (deg)
az_deg = wrapTo180(phi_deg);          % azimuth   (deg)

%% 3. Query the antenna's field pattern on that grid
%  'Type','power' gives the radiation intensity (W/sr) on a linear scale.
%  We'll also grab 'efield' so you can keep complex info if you want later.
[P_raw, az_out, el_out] = pattern(ant, freq, az_deg, el_deg, ...
                                   'Type','power');
%  pattern() returns a matrix of size [numel(el_out) x numel(az_out)],
%  i.e. rows = elevation, cols = azimuth. Our theta grid matches el_out
%  via theta = 90 - el (no reshuffle needed if we built el_deg correctly).

%  Normalize so peak = 1 (purely a convention; remove if you need absolute units)
P = P_raw ./ max(P_raw(:));
g_field = sqrt(P);                    % <-- this is what you'll multiply into steering vectors

%% 4. Visualize
% 4a. Full 3D pattern using MATLAB's built-in (uses dB scale internally)
figure('Name','3D power pattern');
pattern(ant, freq);
title('Dipole power pattern (Antenna Toolbox)');

% 4b. Elevation cut at phi = 0  (the classic "figure-8" of a dipole)
figure('Name','Elevation cut, \phi = 0');
polarplot(theta_grid, P(:,1), 'LineWidth', 1.5);
set(gca,'ThetaZeroLocation','top','ThetaDir','clockwise');
title('Normalized power pattern P(\theta), \phi = 0');

% 4c. Sanity check against the analytical half-wave dipole formula
P_analytic = (cos((pi/2)*cos(theta_grid)) ./ sin(theta_grid)).^2;
P_analytic(~isfinite(P_analytic)) = 0;        % handle theta = 0, pi
P_analytic = P_analytic / max(P_analytic);

figure('Name','MATLAB vs analytical (phi = 0)');
plot(rad2deg(theta_grid), 10*log10(P(:,1)+eps), 'LineWidth',1.5); hold on;
plot(rad2deg(theta_grid), 10*log10(P_analytic+eps), '--', 'LineWidth',1.5);
grid on; xlabel('\theta (deg)'); ylabel('Normalized power (dB)');
legend('Antenna Toolbox','Analytical \lambda/2 dipole','Location','south');
ylim([-40 5]); title('Cross-check at \phi = 0');

%% 5. Save for downstream use (e.g. inside spherical_harmonic.m)
save('dipole_response.mat', ...
     'theta_grid','phi_grid','P','g_field','freq');

fprintf('Saved dipole_response.mat\n');
fprintf('  P:       %d x %d  (theta x phi)\n', size(P,1), size(P,2));
fprintf('  g_field: same size, equals sqrt(P)\n');
fprintf('Use g_field(i,j) as the element-pattern factor in your steering vector.\n');
