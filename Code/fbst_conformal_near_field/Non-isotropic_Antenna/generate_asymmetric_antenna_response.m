%% Generate a real asymmetric antenna field pattern (Antenna Toolbox)
%
%  Antenna: offset-fed rectangular microstrip patch.  The feed is displaced
%  from the patch center, which breaks phi symmetry and produces a realistic
%  non-isotropic pattern with m != 0 spherical-harmonic content.
%
%  Output file: asymmetric_antenna_response.mat
%  Variables:
%       theta_grid   [num_theta x 1]   elevation in radians, 0..pi
%       phi_grid     [num_phi   x 1]   azimuth   in radians, 0..2*pi
%       P            [num_theta x num_phi]   normalized power (peak = 1)
%       g_field      [num_theta x num_phi]   field amplitude = sqrt(P)
%       freq         scalar, Hz
%       antenna_type string
%       feed_offset  [1 x 2] feed offset from patch center (m)
%
%  Requires: Antenna Toolbox.

clear; clc; close all;

%% Antenna geometry
freq = 2.4e9;
c = physconst('lightspeed');
lam = c / freq;

ant = design(patchMicrostrip, freq);
feed_offset = [0.18 * ant.Length, 0.12 * ant.Width];
ant.FeedOffset = feed_offset;

figure('Name', 'Asymmetric antenna geometry');
show(ant);
title(sprintf('Offset-fed patch, f = %.2f GHz', freq / 1e9));

%% Angular grid (theta, phi) in radians
num_theta = 181;
num_phi = 361;
theta_grid = linspace(0, pi, num_theta).';
phi_grid = linspace(0, 2 * pi, num_phi).';

theta_deg = rad2deg(theta_grid);
phi_deg = rad2deg(phi_grid);
el_deg = 90 - theta_deg;
az_deg = wrapTo180(phi_deg);

%% Field pattern from Antenna Toolbox
[P_raw, ~, ~] = pattern(ant, freq, az_deg, el_deg, 'Type', 'power');
P = P_raw ./ max(P_raw(:));
g_field = sqrt(P);

%% Quick asymmetry check: equatorial phi variation
[~, itheta] = min(abs(theta_grid - pi / 2));
phi_variation = max(P(itheta, :)) - min(P(itheta, :));
fprintf('Equatorial phi variation (peak - min power): %.4f\n', phi_variation);
if phi_variation < 0.05
    warning(['Pattern is nearly phi-symmetric on the equator. ', ...
        'Increase feed_offset for stronger asymmetry.']);
end

%% Visualize
figure('Name', '3D power pattern (offset-fed patch)');
pattern(ant, freq);
title('Offset-fed patch power pattern');

figure('Name', 'Equatorial cut theta = pi/2');
plot(rad2deg(phi_grid), 10 * log10(P(itheta, :) + eps), 'LineWidth', 1.5);
grid on;
xlabel('\phi (deg)'); ylabel('Normalized power (dB)');
title('Equatorial cut (shows phi asymmetry)');

%% Save
antenna_type = 'offset-fed patchMicrostrip';
save('asymmetric_antenna_response.mat', ...
    'theta_grid', 'phi_grid', 'P', 'g_field', 'freq', ...
    'antenna_type', 'feed_offset');

fprintf('Saved asymmetric_antenna_response.mat\n');
fprintf('  Antenna : %s\n', antenna_type);
fprintf('  Feed offset (m): [%.4e, %.4e]\n', feed_offset(1), feed_offset(2));
fprintf('  P / g_field size: %d x %d (theta x phi)\n', size(P, 1), size(P, 2));
