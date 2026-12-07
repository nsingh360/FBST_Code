load('runtime_narrowband_cyl_S5Dp_tol1e-3.mat')
figure; hold on; grid on; box on
loglog(M_lst, runtime_bruteforce, '-*', 'LineWidth', 1)
loglog(M_lst, runtime_nufft, '-*', 'LineWidth', 1)
loglog(M_lst, runtime_lowrank, '-*', 'LineWidth', 1)
set(gca, 'XScale', 'log', 'YScale', 'log')
xlabel('Array size ($M$)', 'Interpreter', 'latex','FontSize',14)
ylabel('Runtime (s)', 'Interpreter', 'latex','FontSize',14)
legend({'Brute force', 'Type-3 3D-NUFFT', 'Proposed low-rank correction'}, 'Interpreter', 'latex', 'Location', 'northwest','FontSize',14);
exportgraphics(gcf,'nufft_runtime_comparison.pdf','ContentType','vector');