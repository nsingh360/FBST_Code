clc
clear
close all

load("dipole_2.mat")
figure(1)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal_non_iso)),'-^','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_planar_non_iso)),'-o','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)),'-^','LineWidth',1);
hold on
grid on
load("dipole_6.mat")
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)),'-^','LineWidth',1);
hold on
grid on
load("dipole_12.mat")
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)),'-^','LineWidth',1);
xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
legend({'Ideal', 'FBST (Conformal Dipole gain)','FBST (Planar Dipole gain)','FBST (Shperical harmonic degree = 2)','FBST (Shperical harmonic degree = 6)','FBST (Shperical harmonic degree = 12)'},'Location','northwest','Interpreter','latex')
exportgraphics(gcf,"dipole_conformal.pdf", 'ContentType', 'vector');



load("cosine_patch_0.mat")
figure(2)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal_non_iso)),'-^','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_planar_non_iso)),'-o','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)),'-^','LineWidth',1);
hold on
grid on
load("cosine_patch_1.mat")
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)),'-^','LineWidth',1);
hold on
grid on
load("cosine_patch_2.mat")
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)),'-^','LineWidth',1);
xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
legend({'Ideal', 'FBST (Conformal Cosine patch gain)','FBST (Planar Cosine patch gain)','FBST (Shperical harmonic degree = 0)','FBST (Shperical harmonic degree = 1)','FBST (Shperical harmonic degree = 2)'},'Location','northwest','Interpreter','latex')
exportgraphics(gcf,"cosine_patch.pdf", 'ContentType', 'vector');

load("cardoiod_0.mat")
figure(3)
plot(SNRs,SNRs + db(M)/2,'LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal_non_iso)),'-^','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_planar_non_iso)),'-o','LineWidth',1)
hold on
grid on
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)),'-^','LineWidth',1);
hold on
grid on
load("cardoiod_1.mat")
plot(SNRs,db(mean(SNR_conformal_approx_non_iso)),'-^','LineWidth',1);
xlabel('Nominal SNR (dB)','Interpreter','latex')
ylabel('Beamformed SNR (dB)','Interpreter','latex')
legend({'Ideal', 'FBST (Conformal Cardoiod patch gain)','FBST (Planar Cardoiod patch gain)','FBST (Shperical harmonic degree = 0)','FBST (Shperical harmonic degree = 1)'},'Location','northwest','Interpreter','latex')
exportgraphics(gcf,"cardoiod_patch.pdf", 'ContentType', 'vector');
