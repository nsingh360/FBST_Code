M_lst = [2^10 2^12];
fc = 20e9;  % center frequency
c = physconst('LightSpeed');
Ws = 5e9; % to prevent spatial aliasing
fc_tilde = (fc+Ws); % adjustment for spatial aliasing
fc_norm = fc/fc_tilde;
lambda = c/(fc_tilde); % wavelngth

legend_cell = {};
figure;
for i = 1:length(M_lst)
    M = M_lst(i);
    array_aperture = sqrt(2)*(sqrt(M)-1)*lambda/2;
    R_num = linspace(2*array_aperture,500*array_aperture,100);

    a = 5*array_aperture;
    b = 8*array_aperture*array_aperture/lambda;

    load(sprintf("fresnel_error_%d.mat",M));

    semilogy(R_num,error_fresnel,'LineWidth',2);
    yl = ylim;   % current y limits
    hold on
    grid on
    patch([a b b a], [yl(1) yl(1) yl(2) yl(2)], ...
      [i/4 0.2 0.9], ...   % color
      'FaceAlpha', 0.4, ...
      'EdgeColor','none');
    hold on
    grid on
    legend_cell{2*i-1} = sprintf('Beamspace error M=%d',M);
    legend_cell{2*i} = sprintf('USW region M=%d, Aperture=%.2f m',M,array_aperture);
end
legend(legend_cell,'FontSize',12)
ylabel("Error")
%ylabel("$\frac{\vert\vert \mathbf{F}_f - \mathbf{F}_s\vert\vert_F^2}{\vert\vert \mathbf{F}_s\vert\vert^2_F}$","Interpreter","latex")
xlabel('Distance from array (m)')
set(gca, 'FontSize', 14)

exportgraphics(gcf, 'fresnel_error_plot.pdf', 'ContentType', 'vector');