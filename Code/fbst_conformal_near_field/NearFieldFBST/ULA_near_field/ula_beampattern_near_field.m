clear
clc
close all

%% set random number generator seed
seed = randi([1,10000]);
rng(seed)

B = 2^6; % no. of beams
M = 2^7; % array size
N = 2^5; % no. of samples
L = ceil(N); % no. of samples in frequency is 2*L
MN = M*N;

exp_fac = 1.005;

Theta = zeros(2*B+1,1);
idx = 100;%2*B;%randi(B,1);
for i=1:2*B+1
    Theta(i) = acos((i-1-B)/B);
end

fc = 20e9;  % center frequency
Ws = 5e9; % to prevent spatial aliasing
c = physconst('LightSpeed');
lambda = c/(fc+Ws); % wavelngth
eta = lambda/(2*c);
W = 5e9; % bandwidth
fs = 2*W; % sampling frequency
T = 1/fs;
phi = pi/4;
theta = pi/4;%Theta(idx); 
m = [(-M/2+1/2):(M/2-1/2)]';
x_pos = m*lambda/2; % sensor positions
u_s = cos(theta); % normal vector for determining delays

array_aperture = (M-1)*lambda/2;
a_0 = 20;
R = a_0*array_aperture; % radius of wrapping sphere

n = [0:N-1]/fs; % temporal sample vectors

freq_samples = exp_fac/(2*T*L)*linspace(-L,L,2*L+1);
delta = 1e-5;
%% planar approximation
tau = x_pos*u_s/c; % relative delays to phase centermi
t_planar = n - tau;
t_planar = t_planar(:);
demod_phase_planar = repmat(exp(-1i*2*pi*fc*tau),N,1);
F_basis_planar = exp(1i*2*pi*t_planar*freq_samples);%.*demod_phase_planar;
Phi_planar = ((F_basis_planar'*F_basis_planar + delta*eye(2*L+1))^(-1))*F_basis_planar';

%% near field delay configuration (assuming fresnel approximation)
s_vec_norm = x_pos.^2;
tau_fresnel_approx = -((x_pos*u_s).^2)/(2*R*c) + s_vec_norm/(2*R*c) ;
tau_near_field = tau + tau_fresnel_approx;
t_near_field = n - tau_near_field;
t_near_field = t_near_field(:);
demod_phase_fresnel = repmat(exp(-1i*2*pi*fc*tau_near_field),N,1);
F_basis_fresnel = exp(1i*2*pi*t_near_field*freq_samples);%.*demod_phase_fresnel;
Phi_fresnel = ((F_basis_fresnel'*F_basis_fresnel + delta*eye(2*L+1))^(-1))*F_basis_fresnel';

%% true delay configuration (assuming perfect spherical wave)
sensor_coord = [zeros(M,1) zeros(M,1) x_pos];
source_coord = R*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
tau_spherical = flip(vecnorm(sensor_coord-(source_coord.'),2,2)/c - R/c);
t_spherical = n - tau_spherical;
t_spherical = t_spherical(:);
demod_phase_spherical = repmat(exp(-1i*2*pi*fc*tau_spherical),N,1);
F_basis_spherical = exp(1i*2*pi*t_spherical*freq_samples);%.*demod_phase_spherical;
Phi_spherical = ((F_basis_spherical'*F_basis_spherical + delta*eye(2*L+1))^(-1))*F_basis_spherical';


% F_source = F_source.*demod_phase;
betas_no_null_near_field = Phi_spherical;
betas_no_null_far_field = Phi_planar;

%% equispaced sampled basis matrix
t_nyq = [0:N-1]/fs; % nyquist samples for testing
psi = exp(1i*2*pi*t_nyq'*freq_samples);
% for ll=1:2*L
%     f_l = (1/(2*T*L))*(ll-1-L);
%     psi(:,ll) = exp(1i*2*pi*f_l*t_nyq);
% end

%% compute beampattern
W = 5e9; % bandwidth
f_beam = fc;%linspace(fc-0.5*W,fc+0.5*W,1);
theta_beam = linspace(0,pi,2000);
theta_beam_zoomed = linspace(theta - 0.01,theta + 0.01, 50);
range_beams = linspace(2*array_aperture,30*array_aperture,100);
beam_pattern_fbst_near_field = zeros(length(f_beam),length(theta_beam),length(range_beams));
beam_pattern_fbst_far_field = zeros(length(f_beam),length(theta_beam),length(range_beams));

beam_pattern_fbst_near_field_zoomed = zeros(length(f_beam),length(theta_beam_zoomed));
beam_pattern_fbst_far_field_zoomed = zeros(length(f_beam),length(theta_beam_zoomed));

e_mod = exp(-1i*2*pi*fc*t_spherical);

beam_pattern = zeros(length(theta_beam), length(range_beams));

tau_focus = vecnorm(sensor_coord - source_coord.',2,2)/c - R/c;
a_focus = exp(-1i*2*pi*fc*tau_focus);

for rr = 1:length(range_beams)
    R_curr = range_beams(rr);
    for jj = 1:length(theta_beam)
        source_coord_jj = R_curr*[sin(theta_beam(jj))*cos(phi);
                                  sin(theta_beam(jj))*sin(phi);
                                  cos(theta_beam(jj))];
        tau_test = vecnorm(sensor_coord - source_coord_jj.',2,2)/c - R_curr/c;
        a_test = exp(-1i*2*pi*fc*tau_test);

        beam_pattern(jj,rr) = abs(a_focus' * a_test)/(norm(a_focus)*norm(a_test));
    end
end

imagesc(range_beams, rad2deg(theta_beam), db(beam_pattern));
axis xy; colorbar;
xlabel('Range');
ylabel('\theta (deg)');

for rr=1:length(range_beams)
    R_curr = range_beams(rr);

    for ii = 1:length(f_beam)
        for jj = 1:length(theta_beam)

            % source_coord_curr = R_curr*[sin(theta)*cos(phi);sin(theta)*sin(phi);cos(theta)];
            % tau_spherical_curr = flip(vecnorm(sensor_coord-(source_coord_curr.'),2,2)/c - R_curr/c);
            % t_spherical_curr = n - tau_spherical_curr;
            % t_spherical_curr = t_spherical_curr(:);

            fprintf('Range: %.2f, Frequency: %.2f, Angle: %.2f\n',range_beams(rr),f_beam(ii),theta_beam(jj));
            source_coord_jj = R_curr*[sin(theta_beam(jj))*cos(phi);sin(theta_beam(jj))*sin(phi);cos(theta_beam(jj))];
            tau_spherical_jj = flip(vecnorm(sensor_coord-(source_coord_jj.'),2,2)/c - R_curr/c);
            t_jj = n-tau_spherical_jj;
            t_jj =t_jj(:);
            % e_mod  = repmat(exp(-1i*2*pi*(fc)*(tau_jj)),N,1);
            e_jj = exp(1i*2*pi*(f_beam(ii))*t_jj).*e_mod;
    
            beam_pattern_fbst_near_field(ii,jj,rr) = norm(psi*(betas_no_null_near_field*e_jj))/sqrt(length(t_nyq));
            beam_pattern_fbst_far_field(ii,jj,rr) = norm(psi*(betas_no_null_far_field*e_jj))/sqrt(length(t_nyq));
                    % beam_pattern(ii,jj) = norm(V_nu*(Phi*e_jj))/norm(e_jj);%*norm(h_vec));
        end
    
        % %------- zoomed angles 
        % for jj = 1:length(theta_beam_zoomed)
        %     fprintf('Frequency: %.2f, Zoomed-Angle: %.2f\n',f_beam(ii),theta_beam_zoomed(jj));
        %     tau_jj = x_pos*sin(theta_beam_zoomed(jj))/c;
        %     source_coord_jj_zoomed = R*[sin(theta_beam_zoomed(jj))*cos(phi);sin(theta_beam_zoomed(jj))*sin(phi);cos(theta_beam_zoomed(jj))];
        %     tau_spherical_jj_zoomed = flip(vecnorm(sensor_coord-(source_coord_jj_zoomed.'),2,2)/c - R/c);
        %     t_jj = n-tau_spherical_jj_zoomed;
        %     t_jj =t_jj(:);
        %     % e_mod  = repmat(exp(-1i*2*pi*(fc)*(tau_jj)),N,1);
        %     e_jj = exp(1i*2*pi*(f_beam(ii))*t_jj).*e_mod;
        % 
        %     beam_pattern_fbst_near_field_zoomed(ii,jj) = norm(psi*(betas_no_null_near_field*e_jj))/sqrt(length(t_nyq));
        %     beam_pattern_fbst_far_field_zoomed(ii,jj) = norm(psi*(betas_no_null_far_field*e_jj))/sqrt(length(t_nyq));
        %             % beam_pattern(ii,jj) = norm(V_nu*(Phi*e_jj))/norm(e_jj);%*norm(h_vec));
        % end
    end
end



figure(1)
p2 = imagesc(range_beams,rad2deg(theta_beam),db(squeeze(beam_pattern_fbst_near_field)));
ylabel('$\theta$ (degrees)','Interpreter','latex','FontSize',12)
xlabel('range (m)','Interpreter','latex','FontSize',12)
colorbar
figure(2)
p1 = imagesc(range_beams,rad2deg(theta_beam),db(squeeze(beam_pattern_fbst_far_field)));
ylabel('$\theta$ (degrees)','Interpreter','latex','FontSize',12)
xlabel('range (m)','Interpreter','latex','FontSize',12)
colorbar
% legendHandles = [repmat(p0,50,1), p1, p2];
% legendLabels = {'Distortionless response','No Nulling', 'Projection Nulling'};
% lgd = legend(legendHandles, legendLabels);
% 
% legendChildren = findobj(lgd, 'Type', 'Line');
% set(legendChildren, 'LineWidth', 2); % Set solid lines for legend
% Dummy plots for solid legend entries with different styles
% legend_p0 = plot(-1, -1, 'r--', 'LineWidth', 2);  % Solid red
% legend_p1 = plot(-1, -1, 'k-', 'LineWidth', 2); % Dashed blue
% legend_p2 = plot(-1, -1, 'b-', 'LineWidth', 2); % Dashed blue
% legend_p3 = plot(-1, -1, 'g-', 'LineWidth', 2); % Dashed blue

% Legend
% legend({ 'FBST (Near Field)', 'FBST (Far Field)'},'location','northwest','Interpreter','latex','FontSize',12);
% legend({'Distortionless response','No Nulling', 'Projection Nulling'},'location','northwest','Interpreter','latex')
% xlim([0,180])
% ylim([-45,.5])

% First Inset
% ax1 = axes('Position', [0.55, 0.7, 0.2, 0.2]); % [x, y, width, height]
% box on;
% plot(rad2deg(theta_beam_zoomed(15:end-15)),zeros(length(theta_beam_zoomed(15:end-15)),1),'r--');
% hold on;
% plot(rad2deg(theta_beam_zoomed(15:end-15)), db(beam_pattern_fbst_near_field_zoomed(:,15:end-15)), 'Color',[0 0 0], 'LineWidth', 1);
% hold on
% plot(rad2deg(theta_beam_zoomed(15:end-15)), db(beam_pattern_fbst_far_field_zoomed(:,15:end-15)), 'Color',[0 0 1],'LineWidth',1);
% y1 = ylim;
% ylim([y1(1), 1.5]);
% set(gca, 'YTick', []);
% exportgraphics(gcf, 'ula_beam_pattern_combined.pdf', 'ContentType', 'vector');

%% supporting functions
function [X] = sig_gen(a,f,n_sinusoids,t)
X = zeros(size(t));
for ii = 1:n_sinusoids % For each antenna
    sig = (a(ii)*exp(1i*2*pi*f(ii)*(t)));
    X = X + sig;
end
end

function y = Psi_b3(z)
y = (z.^3/6 + z.^2 + 2*z + 4/3).*(-2<=z).*(z<-1);
y = y + (-z.^3/2-z.^2 + 2/3).*(-1<=z).*(z<0);
y = y + (z.^3/2 - z.^2 + 2/3).*(0<=z).*(z<1);
y = y + (-z.^3/6 + z.^2 - 2*z + 4/3).*(1<=z).*(z<2);
end

function y = Psi_sinc(z)
y = sinc(z);
end