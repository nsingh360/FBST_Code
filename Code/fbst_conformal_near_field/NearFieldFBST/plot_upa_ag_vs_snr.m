clear 
clc
close all

M = 2^10;
SNRs = -30:6:30;

load("upa_M1024_near_field_Q20_R2dot5.mat");
load("upa_M1024_near_field_subband_N1024_R2dot5.mat")

figure(1)
set(gcf,'Renderer','painters')
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_fresnel_true)),'-*','LineWidth',1)
hold on
grid on
plot(SNRs, db(mean(SNR_fresnel_approx_fbst)),'-*','LineWidth',1)
hold on 
grid on
plot(SNRs,db(mean(SNR_planar)),'-*','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_near_field)),'-^','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_far_field)),'-^','LineWidth',1);



% load larger distance
load("upa_M1024_near_field_Q20_R37dot8.mat");
load("upa_M1024_near_field_subband_N1024_R37dot8.mat")
plot(SNRs, db(mean(SNR_fresnel_approx_fbst)),'-*','LineWidth',1)
hold on 
grid on
plot(SNRs,db(mean(SNR_planar)),'-*','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_near_field)),'-^','LineWidth',1);
hold on
grid on
plot(SNRs,db(mean(SNR_subband_far_field)),'-^','LineWidth',1);





xlabel('Nominal SNR (dB)','Interpreter','latex','FontSize',12)
ylabel('Beamformed SNR (dB)','Interpreter','latex','FontSize',12)
legend(["Ideal", "FBST (Spherical)", "FBST (Fresnel - Low rank) R=2.5m", "FBST (Far field), R=2.5m", "Sub-Band (Fresnel - Low rank, N=1024), R=2.5m", "Sub-Band (Far field, N=1024), R=2.5m", "FBST (Fresnel - Low rank) R=37.8m", "FBST (Far field), R=37.8m", "Sub-Band (Fresnel - Low rank, N=1024), R=37.8m", "Sub-Band (Far field, N=1024), R=37.8m"], "FontSize", 9.5, "Interpreter", "latex", "Location", "none", "Position", [0.1259 0.6173 0.5287, 0.3210])
exportgraphics(gcf, 'upa_near_field_ag_vs_snr_off_grid.pdf', 'ContentType', 'vector');
