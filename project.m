
%% Application of SVD in MIMO Wireless Communication Systems
% Final Project - MATH 630
% Hemanth Reddy Katikala

clear;
clc;
close all;

%% 1. Define MIMO channel matrices

H1 = [3 1;
      1 3];

H2 = sqrt(5)*ones(2,2);

Nt = 2;

%% 2. Singular Value Decomposition

[U1,S1,V1] = svd(H1);
[U2,S2,V2] = svd(H2);

disp('Full-rank channel:');
disp('U1 ='); disp(U1);
disp('S1 ='); disp(S1);
disp('V1 ='); disp(V1);

disp('Rank-deficient channel:');
disp('U2 ='); disp(U2);
disp('S2 ='); disp(S2);
disp('V2 ='); disp(V2);

%% 3. Eigenvalues and singular values

lambda1 = eig(H1'*H1);
lambda2 = eig(H2'*H2);

sigma1 = diag(S1);
sigma2 = diag(S2);

disp('Eigenvalues of H1^H H1:');
disp(lambda1);

disp('Eigenvalues of H2^H H2:');
disp(lambda2);

disp('Singular values of H1:');
disp(sigma1);

disp('Singular values of H2:');
disp(sigma2);

%% 4. Matrix rank

rank_H1 = rank(H1);
rank_H2 = rank(H2);

fprintf('Rank of H1 = %d\n', rank_H1);
fprintf('Rank of H2 = %d\n', rank_H2);

%% 5. Channel energy

energy_H1 = norm(H1,'fro')^2;
energy_H2 = norm(H2,'fro')^2;

fprintf('Energy of H1 = %.4f\n', energy_H1);
fprintf('Energy of H2 = %.4f\n', energy_H2);

%% 6. Verify SVD reconstruction

H1_rec = U1*S1*V1';
H2_rec = U2*S2*V2';

error_H1 = norm(H1-H1_rec,'fro');
error_H2 = norm(H2-H2_rec,'fro');

disp('Reconstructed H1:');
disp(H1_rec);

disp('Reconstructed H2:');
disp(H2_rec);

fprintf('Reconstruction error H1 = %.4e\n',error_H1);
fprintf('Reconstruction error H2 = %.4e\n',error_H2);

%% 7. Verify diagonalization of MIMO channel

H1_equivalent = U1'*H1*V1;
H2_equivalent = U2'*H2*V2;

disp('Equivalent channel H1:');
disp(H1_equivalent);

disp('Equivalent channel H2:');
disp(H2_equivalent);

%% 8. MIMO capacity calculation

SNR_dB = [0 10];
SNR = 10.^(SNR_dB/10);

C1 = zeros(size(SNR));
C2 = zeros(size(SNR));

for k = 1:length(SNR)

    rho = SNR(k);

    C1(k) = sum(log2(1 + (rho/Nt)*sigma1.^2));

    C2(k) = sum(log2(1 + (rho/Nt)*sigma2.^2));

end

%% 9. Display capacity results

Results = table(SNR_dB', C1', C2', ...
    'VariableNames', ...
    {'SNR_dB','Full_Rank','Rank_Deficient'});

disp(Results);

%% 10. Plot singular values

figure;
bar([sigma1 sigma2]);

xlabel('Spatial Mode');
ylabel('Singular Value');
title('Comparison of MIMO Channel Singular Values');

legend('Full-Rank Channel','Rank-Deficient Channel');
xticks([1 2]);
grid on;

%% 11. Plot channel capacity

figure;
bar([C1' C2']);

xlabel('SNR (dB)');
ylabel('Capacity (bits/s/Hz)');
title('MIMO Channel Capacity Comparison');

xticks([1 2]);
xticklabels({'0','10'});

legend('Full-Rank Channel','Rank-Deficient Channel');
grid on;
