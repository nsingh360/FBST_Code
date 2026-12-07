clc
clear all
close all
M = 2^10;
N = 2^6;
SNRs = -30:6:30;

load("cylinder_algos_ag_vs_snr.mat");
load("cylinder_subband_ag_vs_snr.mat");

figure(1)
set(gcf,'Renderer','painters')
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNRrec_s)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNRrec_sE)),'-*','LineWidth',1)
hold on 
grid on
plot(SNRs,db(mean(SNRrec_s0)),'-*','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_lowrank)),'-^','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband)),'-^','LineWidth',1);


xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',14)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',14)
legend(["Ideal", "FBST (Cylindrical)", "FBST (Cylindrical - Low rank)", "FBST (Planar)", "Sub-band (Cylidrical - Low rank, N=1024)", "Sub-band (Planar, N=1024)"], "FontSize", 14, "Interpreter", "latex", "Location", "none", "Position", [0.1300 0.6430 0.6304, 0.2817])
exportgraphics(gcf, 'cyl_all_BSNR.pdf', 'ContentType', 'vector');