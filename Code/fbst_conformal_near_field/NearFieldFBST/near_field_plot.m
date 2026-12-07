%% 3D visualization: planar array + near-field source + spherical wavefronts

clear; close all; clc;

% --- Parameters ---
c  = 3e8;
fc = 10e9;
lambda = c/fc;

% Planar array (Mx x My) in xy-plane, centered at origin
Mx = 64; My = 64;
d = lambda/2;

mx = (-(Mx-1)/2:(Mx-1)/2);
my = (-(My-1)/2:(My-1)/2);
[Xa,Ya] = meshgrid(mx*d, my*d);
Za = zeros(size(Xa));

% Source location (near-field), z>0 so it is above the array plane
rs = [0.30, 0.60, 0.50];   % [x_s, y_s, z_s] in meters

% --- Plot setup ---
figure('Color','w'); hold on;

% Plot array elements
scatter3(Xa(:), Ya(:), Za(:), 25, 'b', 'filled');

% Plot source
scatter3(rs(1), rs(2), rs(3), 80, 'r', 'filled');

% Draw a line from source to array center (optional)
plot3([rs(1) 0], [rs(2) 0], [rs(3) 0], 'k--', 'LineWidth', 1);

% --- Spherical wavefront shells ---
% Choose a few radii (like wavefronts). You can choose them as multiples of lambda,
% but visually it's often nicer to space them more widely.
radii = 0.4 + linspace(0,0.4,5);  % meters (edit these as you like)

% Sphere resolution
nTheta = 80; nPhi = 160;
[TH,PH] = meshgrid(linspace(0,pi,nTheta), linspace(0,2*pi,nPhi));

for r = radii
    % Sphere centered at rs
    Xs = rs(1) + r*sin(TH).*cos(PH);
    Ys = rs(2) + r*sin(TH).*sin(PH);
    Zs = rs(3) + r*cos(TH);

    % Clip to show only wavefronts "towards" the array (z >= 0 plane)
    % (since array is at z=0 and source is above it)
    mask = (Zs >= 0) & (Zs<=0.5);
    Xs(~mask) = NaN; Ys(~mask) = NaN; Zs(~mask) = NaN;

    % Draw the wavefront (wireframe-like, light)
    h = surf(Xs, Ys, Zs);
    set(h, 'FaceColor', 'none', 'EdgeColor', [0.2 0.2 0.2], 'LineStyle', '-', 'LineWidth', 0.1);
end

% --- Cosmetics ---
axis equal;
grid on;
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)');
% Show the array plane as a faint patch (optional)
xlim([min(Xa(:)) max(Xa(:))] + [-0.2 0.2]);
ylim([min(Ya(:)) max(Ya(:))] + [-0.2 0.2]);
zlim([0 max(rs(3)+max(radii))]);

% Nice view angle
% view(35, 25);
