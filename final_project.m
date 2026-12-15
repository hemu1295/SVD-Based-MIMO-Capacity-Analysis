
%% FINAL PROJECT
% Application of Singular Value Decomposition (SVD)
% in MIMO Wireless Communication Systems

clear;
clc;
close all;

%% EXPERIMENT 1: FULL-RANK VS RANK-DEFICIENT CHANNELS

H1 = [3 1;
      1 3];

H2 = sqrt(5)*[1 1;
              1 1];

% Number of transmit antennas
Nt = size(H1,2);

% Singular Value Decomposition
[U1,S1,V1] = svd(H1);
[U2,S2,V2] = svd(H2);

sigma1 = diag(S1);
sigma2 = diag(S2);

% Eigenvalues
lambda1 = sort(eig(H1'*H1),'descend');
lambda2 = sort(eig(H2'*H2),'descend');

% Channel rank
rank1 = rank(H1);
rank2 = rank(H2);

% Channel energy
energy1 = norm(H1,'fro')^2;
energy2 = norm(H2,'fro')^2;

% Condition number
cond1 = cond(H1);
cond2 = Inf;

% SVD reconstruction
H1_reconstructed = U1*S1*V1';
H2_reconstructed = U2*S2*V2';

error1 = norm(H1-H1_reconstructed,'fro');
error2 = norm(H2-H2_reconstructed,'fro');

% Equivalent diagonal channels
Heq1 = U1'*H1*V1;
Heq2 = U2'*H2*V2;

% Display results
disp('FULL-RANK CHANNEL');
disp(H1);
disp('Singular values:');
disp(sigma1);
disp('Eigenvalues:');
disp(lambda1);
disp('Equivalent diagonal channel:');
disp(Heq1);

disp('RANK-DEFICIENT CHANNEL');
disp(H2);
disp('Singular values:');
disp(sigma2);
disp('Eigenvalues:');
disp(lambda2);
disp('Equivalent diagonal channel:');
disp(Heq2);

Results = table( ...
    [rank1;rank2], ...
    [energy1;energy2], ...
    [cond1;cond2], ...
    [error1;error2], ...
    'VariableNames', ...
    {'Rank','Energy','ConditionNumber','SVD_Error'}, ...
    'RowNames', ...
    {'FullRank','RankDeficient'});

disp(Results);

% Figure 1: Singular value comparison
figure;
bar([sigma1 sigma2]);
xlabel('Spatial Mode');
ylabel('Singular Value');
title('Comparison of MIMO Channel Singular Values');
legend('Full-Rank Channel','Rank-Deficient Channel');
xticks([1 2]);
grid on;

%% EXPERIMENT 2: CHANNEL CAPACITY VS SNR

SNR_dB = 0:1:30;
rho = 10.^(SNR_dB/10);

C1 = zeros(size(rho));
C2 = zeros(size(rho));

for k = 1:length(rho)

    C1(k) = sum(log2(1 + ...
        (rho(k)/Nt)*sigma1.^2));

    C2(k) = sum(log2(1 + ...
        (rho(k)/Nt)*sigma2.^2));

end

% Verify capacity using determinant formula
C1_det = zeros(size(rho));
C2_det = zeros(size(rho));

for k = 1:length(rho)

    C1_det(k) = real(log2(det(eye(2) + ...
        (rho(k)/Nt)*(H1*H1'))));

    C2_det(k) = real(log2(det(eye(2) + ...
        (rho(k)/Nt)*(H2*H2'))));

end

fprintf('Capacity verification error H1: %.3e\n', ...
    max(abs(C1-C1_det)));

fprintf('Capacity verification error H2: %.3e\n', ...
    max(abs(C2-C2_det)));

% Figure 2: Capacity at selected SNR values
selected_SNR = [0 10];

idx = ismember(SNR_dB,selected_SNR);

figure;
bar(selected_SNR,[C1(idx)' C2(idx)']);
xlabel('SNR (dB)');
ylabel('Capacity (bits/s/Hz)');
title('MIMO Channel Capacity Comparison');
legend('Full-Rank Channel','Rank-Deficient Channel');
xticks(selected_SNR);
grid on;

% Figure 3: Continuous capacity analysis
figure;
plot(SNR_dB,C1,'LineWidth',2);
hold on;
plot(SNR_dB,C2,'--','LineWidth',2);
xlabel('SNR (dB)');
ylabel('Capacity (bits/s/Hz)');
title('MIMO Channel Capacity vs SNR');
legend('Full-Rank Channel','Rank-Deficient Channel', ...
    'Location','northwest');
grid on;

%% EXPERIMENT 3: CHANNEL CONDITIONING ANALYSIS

% Maintain constant channel energy
E = 20;

% Singular value ratio: sigma_min/sigma_max
q = linspace(0,1,101);

SNR_test_dB = [0 10 20];
rho_test = 10.^(SNR_test_dB/10);

C_condition = zeros(length(q),length(rho_test));

for k = 1:length(q)

    % Constant total singular value energy
    s1 = sqrt(E/(1+q(k)^2));
    s2 = q(k)*s1;

    singular_values = [s1;s2];

    for j = 1:length(rho_test)

        C_condition(k,j) = sum(log2(1 + ...
            (rho_test(j)/2)*singular_values.^2));

    end

end

% Figure 4: Conditioning and capacity
figure;
plot(q,C_condition(:,1),'LineWidth',2);
hold on;
plot(q,C_condition(:,2),'LineWidth',2);
plot(q,C_condition(:,3),'LineWidth',2);

xlabel('Singular Value Ratio: sigma_min/sigma_max');
ylabel('Capacity (bits/s/Hz)');
title('Effect of Channel Conditioning on Capacity');
legend('0 dB','10 dB','20 dB', ...
    'Location','best');
grid on;

%% EXPERIMENT 4: COMPLEX-VALUED 4x4 MIMO

% Reproducible complex unitary matrices
rng(42);

[Uc,~] = qr(randn(4)+1i*randn(4));
[Vc,~] = qr(randn(4)+1i*randn(4));

% Fixed energy for both channels
E4 = 16;

% Full-rank channel with four equal singular values
s_full = sqrt(E4/4)*ones(4,1);

% Rank-deficient channel with two nonzero modes
s_def = [sqrt(E4/2);
         sqrt(E4/2);
         0;
         0];

% Construct complex channel matrices
H4_full = Uc*diag(s_full)*Vc';
H4_def = Uc*diag(s_def)*Vc';

% Compute actual SVD
sigma4_full = svd(H4_full);
sigma4_def = svd(H4_def);

% Remove numerical roundoff near zero
sigma4_def(sigma4_def < 1e-12) = 0;

% Display results
disp('Complex 4x4 Full-Rank Channel');
disp(H4_full);

disp('Complex 4x4 Rank-Deficient Channel');
disp(H4_def);

fprintf('Full channel rank: %d\n',rank(H4_full));
fprintf('Deficient channel rank: %d\n',rank(H4_def));

fprintf('Full channel energy: %.4f\n', ...
    norm(H4_full,'fro')^2);

fprintf('Deficient channel energy: %.4f\n', ...
    norm(H4_def,'fro')^2);

C4_full = zeros(size(rho));
C4_def = zeros(size(rho));

for k = 1:length(rho)

    C4_full(k) = sum(log2(1 + ...
        (rho(k)/4)*sigma4_full.^2));

    C4_def(k) = sum(log2(1 + ...
        (rho(k)/4)*sigma4_def.^2));

end

% Figure 5: Complex 4x4 capacity comparison
figure;
plot(SNR_dB,C4_full,'LineWidth',2);
hold on;
plot(SNR_dB,C4_def,'--','LineWidth',2);

xlabel('SNR (dB)');
ylabel('Capacity (bits/s/Hz)');
title('Complex 4x4 MIMO Capacity Comparison');
legend('Rank 4 Channel','Rank 2 Channel', ...
    'Location','northwest');
grid on;

%% FINAL NUMERICAL RESULTS

test_SNR = [0 10 20 30];
idx = ismember(SNR_dB,test_SNR);

CapacityResults = table( ...
    test_SNR', ...
    C1(idx)', ...
    C2(idx)', ...
    C4_full(idx)', ...
    C4_def(idx)', ...
    'VariableNames', ...
    {'SNR_dB','Rank2_2x2','Rank1_2x2', ...
    'Rank4_4x4','Rank2_4x4'});

disp('FINAL CAPACITY RESULTS');
disp(CapacityResults);

disp('Simulation completed.');
