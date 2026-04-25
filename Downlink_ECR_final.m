%% ================================================================================
% DOWNLINK_ECR.M - Downlink ergodic communication rate
% ================================================================================
%
% Related result: Section III-A, Theorem 2 (p.1851)
% 
% Estimates the ergodic communication rate by Monte Carlo simulation.
%
% ================================================================================

% close all;
% clear;

%% ================================================================================
% Part 1: System parameters
% ================================================================================

N = 2;              % Number of receive antennas
M = 2;              % Number of transmit antennas
L = 4;              % Radar waveform length
K = 2;              % Number of communication users

% Transmit-side correlation matrix for communication channels.
R = ones(M,M);
for i = 1:M
    for j = 1:M
        R(i,j) = 0.8^(abs(i-j));  % Adjacent-antenna correlation coefficient
    end
end

% Monte Carlo setup
Monte_Carlo = 1e4;      % Number of trials
                        % Rate averaging is less sample-hungry than outage estimation.
                        
CSNR_dB = [-10:5:50];   % Communication SNR range in dB
                        % Wider range to show the high-SNR trend.
                        
% alpha = 0.5;            % FDSAC spectrum split for communication

%% ================================================================================
% Part 2: Result buffers
% ================================================================================
% 
% Rows are Monte Carlo trials and columns are SNR points.

Result_ISAC = ones(Monte_Carlo, length(CSNR_dB));     
    % ISAC with equal power allocation
    
% Result_FDSAC = ones(Monte_Carlo, length(CSNR_dB));    
    % FDSAC with equal power allocation
    
Result_ISAC1 = ones(Monte_Carlo, length(CSNR_dB));    
    % ISAC with DPC power allocation
    
% Result_FDSAC1 = ones(Monte_Carlo, length(CSNR_dB));   
    % FDSAC with DPC power allocation

result = ones(1, Monte_Carlo);  
    % Stores log_2 det(HH^H) for the high-SNR constant.

%% ================================================================================
% Part 3: Main Monte Carlo loop
% ================================================================================

for index = 1:Monte_Carlo
    index  % Progress counter
    
    % ====================================================================
    % Correlated Rayleigh fading channel
    % ====================================================================
    % H is K-by-M; R^(1/2) injects transmit correlation.
    
    H = (1/sqrt(2)*randn(K,M) + 1j*1/sqrt(2)*randn(K,M))*(R^0.5);
    
    % User channel row vectors.
    h1 = H(1,:);    % User 1 downlink channel
    h2 = H(2,:);    % User 2 downlink channel
    
    % Channel gains used by water filling.
    % v = [|h1|^2, |h2|^2]
    v = real([h1*h1', h2*h2']);
    
    % Water-filling iterations.
    iteration = 40;
    
    % ====================================================================
    % Rate evaluation for each SNR point
    % ====================================================================
    for index_dB = 1:length(CSNR_dB)
        % Convert dB to linear scale.
        pc = 10^(CSNR_dB(index_dB)/10);
        
        % Start DPC from equal power.
        p_dpc = pc/K * [1, 1];      % Initial ISAC DPC power
        % p_fdsac = pc/K * [1, 1];    % Initial FDSAC DPC power
        
        % ================================================================
        % Iterative water filling for DPC power allocation
        % ================================================================
        % This follows the DPC implementation used in the paper.
        % 
        % Reference:
        % Nihar Jindal, Wonjong Rhee, Sriram Vishwanath, Syed Ali Jafar, 
        % and Andrea Goldsmith, "Sum Power Iterative Water-filling for 
        % Multi-Antenna Gaussian Broadcast Channels," IEEE Transactions 
        % on Information Theory, Vol. 51, No. 4, pp. 1570-1580, April 2005.
        
        for j = 1:iteration
            % ISAC water filling. The cost term includes inter-user coupling.
            p_dpc1 = waterfill(pc, 1./(v - (p_dpc*((abs(h1*h2'))^2))./(1+p_dpc.*wrev(v))));
            
            % FDSAC water filling with the spectrum split.
            % p_fdsac1 = waterfill(pc, 1./(v - (p_fdsac*((abs(h1*h2'))^2))./(1+p_fdsac.*wrev(v)))*alpha);
            
            % Damped update for numerical stability.
            p_dpc = 1/2 * (p_dpc1 + p_dpc);
            % p_fdsac = 1/2 * (p_fdsac1 + p_fdsac);
        end
        
        % ================================================================
        % Communication rates
        % ================================================================
        
        % ISAC with equal power: R_d = log_2 det(I_K + (p_c/K)*HH^H).
        Result_ISAC(index, index_dB) = real(log2(det(eye(K) + pc/K*(H*H'))));
        
        % FDSAC equal-power branch, kept here for comparison.
        % Result_FDSAC(index, index_dB) = alpha * real(log2(det(eye(K) + pc/alpha/K*(H*H'))));
        
        % ISAC DPC: R_d = log_2 det(I_M + H^H*diag(p)*H).
        % 
        % DPC uses the water-filled power vector p_dpc.
        Result_ISAC1(index, index_dB) = real(log2(det(eye(M) + (H'*diag(p_dpc)*H))));
        
        % FDSAC DPC branch, kept for reference.
        % Result_FDSAC1(index, index_dB) = alpha * real(log2(det(eye(M) + 1/alpha*(H'*diag(p_fdsac)*H))));
    end
    
    % Channel-dependent constant for the high-SNR approximation.
    result(index) = real(log2(det(H*H')));
end

%% ================================================================================
% Part 4: Average rate and plot
% ================================================================================

% Ergodic rate is the Monte Carlo average of the instantaneous rates.

figure('Position', [100, 100, 1000, 700]);

plot(CSNR_dB, mean(Result_ISAC), '-o', 'LineWidth', 2, 'MarkerSize', 6, ...
    'DisplayName', 'ISAC Equal Power');
hold on;

% plot(CSNR_dB, mean(Result_FDSAC), '-s', 'LineWidth', 2, 'MarkerSize', 6, ...
%     'DisplayName', 'FDSAC Equal Power');
hold on;

plot(CSNR_dB, mean(Result_ISAC1), '--d', 'LineWidth', 2, 'MarkerSize', 6, ...
    'DisplayName', 'ISAC DPC');
hold on;

% plot(CSNR_dB, mean(Result_FDSAC1), '--s', 'LineWidth', 2, 'MarkerSize', 6, ...
%     'DisplayName', 'FDSAC DPC');
% hold on;

% Average constant term E{log_2 det(HH^H)}.
result = mean(result);

% ====================================================================
% High-SNR asymptote, Theorem 2
% ====================================================================
% 
% lim_{p_c -> infinity} R_{d,c}
%     = K*log_2(p_c/K) + E{log_2 det(H_d^H H_d)}
%
% The code uses K*log2(10.^(CSNR_dB/10)/K) + result.

% ISAC high-SNR asymptote; slope equals K.
plot(CSNR_dB, K*log2(10.^(CSNR_dB/10)/K) + result, ...
     'k-', 'LineWidth', 2, 'DisplayName', 'ISAC High-SNR asymptote (slope=K)');
hold on;

% FDSAC asymptote. Spectrum splitting reduces the effective slope to alpha*K.
% plot(CSNR_dB, alpha*(K*log2(10.^(CSNR_dB/10)/alpha/K) + result), ...
%      'k--', 'LineWidth', 2, 'DisplayName', 'FDSAC High-SNR asymptote (slope=αK)');

% Plot styling.
% axis([-10, 40, 0, 25]);
xlabel('Communication SNR (dB)', 'FontSize', 12);
ylabel('Ergodic Communication Rate (bps/Hz)', 'FontSize', 12);
title('Downlink ISAC vs FDSAC: Ergodic Communication Rate', 'FontSize', 14, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 11);
grid on;
set(gca, 'FontSize', 11);
