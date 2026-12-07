clc
close all
clear

M = 2^7;
SNRs = -30:6:30;

load("ula_M128_near_field_Q20_R13dot3.mat");
load("ula_M128_near_field_subband_N1024_R13dot3.mat")

figure(1)
set(gcf,'Renderer','painters');
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_fbst_spherical)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_fbst_near_field_fresnel)),'-*','LineWidth',1)
hold on 
grid on
plot(SNRs,db(mean(SNR_fbst_far_field)),'-*','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_near_field)),'-^','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_far_field)),'-^','LineWidth',1);
hold on
grid on

load("ula_M128_near_field_Q20_R274dot5.mat");
load("ula_M128_near_field_subband_N1024_R274dot5.mat")

plot(SNRs, db(mean(SNR_fbst_near_field_fresnel)),'-*','LineWidth',1)
hold on 
grid on
plot(SNRs,db(mean(SNR_fbst_far_field)),'-*','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_near_field)),'-^','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_far_field)),'-^','LineWidth',1);

xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',14)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',14)
legend(["Ideal", "FBST (Spherical)", "FBST (Fresnel - Low rank), R=13.3m", "FBST (Far field), R=13.3m", "Sub-Band (Fresnel - Low rank, N=1024), R=13.3m", "Sub-Band (Far field, N=1024), R=13.3m", "FBST (Fresnel - Low rank), R=274.5m", "FBST (Far field), R=274.5m", "Sub-Band (Fresnel - Low rank, N=1024), R=274.5m", "Sub-Band (Far field, N=1024), R=274.5m"], "FontSize", 9, "Interpreter", "latex", "Location", "none", "Position", [0.1297 0.6316 0.5154, 0.3049])
exportgraphics(gcf, 'ula_near_field_ag_vs_snr_off_grid.pdf', 'ContentType', 'vector');
