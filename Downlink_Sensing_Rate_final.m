%% ================================================================================
% DOWNLINK_SENSING_RATE.M - Downlink sensing rate
% ================================================================================
%
% Related result: Section III-B, Theorem 3 (p.1852)
% 
% Computes the downlink sensing rate, including interference from the
% communication signal covariance.
%
% ================================================================================

% close all;
% clear;

%% ================================================================================
% Part 1: Parameters and matrix setup
% ================================================================================

N = 4;              % Receive antennas for sensing
M = 4;              % Transmit antennas shared by communication and sensing
L = 4;              % Radar waveform length
K = 2;              % Number of communication users

% Target-response correlation matrix for sensing.
% This is separate from the communication-channel correlation matrix.
Rt = ones(M,M);
for i = 1:M
    for j = 1:M
        Rt(i,j) = 0.7^(abs(i-j));  % Sensing-side correlation coefficient
    end
end

% Communication-side transmit correlation matrix.
R = ones(M,M);
for i = 1:M
    for j = 1:M
        R(i,j) = 0.8^(abs(i-j));   % Communication-side correlation coefficient
    end
end

% Singular values of the target-response matrix for sensing water filling.
eig_t = svd(Rt);  % eig_t = [lambda_1, lambda_2, ...]

% Power and sampling parameters.
Pc = 7;                 % Communication power in dB
pc = 10^(Pc/10);        % Linear communication power
Monte_Carlo = 5e4;      % More trials are used to estimate the covariance.

% Accumulator for the communication-signal covariance matrix.
DPC_Cov = 0;            % MATLAB expands this to M-by-M during accumulation.

%% ================================================================================
% Part 2: Communication-signal covariance
% ================================================================================
% 
% Communication causes sensing interference through
%     sigma^2 = 1 + tr(R_T * Sigma),
% where Sigma = E{x_d x_d^H}.
%
% The larger sample count is used because every covariance entry is averaged.

for index = 1:Monte_Carlo
    
    % ====================================================================
    % Correlated Rayleigh fading channel
    % ====================================================================
    % H is the downlink communication channel matrix, size K-by-M.
    
    H = (1/sqrt(2)*randn(K,M) + 1j*1/sqrt(2)*randn(K,M))*(R^0.5);
    
    % User channel row vectors.
    h1 = H(1,:);    % User 1 downlink channel
    h2 = H(2,:);    % User 2 downlink channel
    
    % Channel gains used by water filling.
    % v = [|h1|^2, |h2|^2]
    v = real([h1*h1', h2*h2']);
    
    % ====================================================================
    % Iterative water filling for DPC power allocation
    % ====================================================================
    % DPC is used to optimize the communication power split.
    iteration = 40;
    p_dpc = pc/K * [1, 1];  % Start from equal power.
    
    for j = 1:iteration
        % Water-filling update for the current channel realization.
        p_dpc1 = waterfill(pc, 1./(v - (p_dpc*((abs(h1*h2'))^2))./(1+p_dpc.*wrev(v))));
        
        % Damped update for stability.
        p_dpc = 1/2 * (p_dpc1 + p_dpc);
    end
    
    % ====================================================================
    % Communication covariance under DPC
    % ====================================================================
% 
    % Under DPC, the two user streams are coupled by precoding.  The sensing
    % rate only needs their aggregate transmit covariance.
    %
    % M1 and M2 are the user covariance contributions; Sigma = M1 + M2.
    
    % Projection matrix used by the DPC covariance expression.
    % B1 = I - (h2'*h2)*p2 / (1 + p2*h2*h2')
    B1 = eye(M) - h2'*h2*p_dpc(2)/(1+p_dpc(2)*h2*h2');
    
    % User 1 covariance after the projection.
    M1 = B1*(h1'*h1)*B1*p_dpc(1)/(h1*B1*h1');
    
    % User 2 covariance, including the coupling from user 1.
    M2 = (h2'*h2)*p_dpc(2)*(1+h2*M1*h2')/(h2*h2');
    
    % Accumulate the total communication covariance.
    DPC_Cov = DPC_Cov + M1 + M2;
end

% Monte Carlo estimate of E{Sigma}.
DPC_Cov = DPC_Cov / Monte_Carlo;

% ====================================================================
% Interference interpretation
% ====================================================================
% trace(R_T * DPC_Cov) is the communication echo power seen by sensing.
% It raises the effective noise power to 1 + trace(R_T * DPC_Cov).
%
% More communication power increases the covariance and can reduce SR.

%% ================================================================================
% Part 3: Sensing-rate calculation
% ================================================================================


SNR_dB = [-10:5:40];        % Sensing SNR range in dB
                            % -10 dB to 40 dB, step 5 dB
                            
alpha = 0.5;                % FDSAC spectrum split

SR = ones(1, length(SNR_dB));   % ISAC sensing rate
SR1 = ones(1, length(SNR_dB));  % FDSAC sensing rate

for index = 1:length(SNR_dB)
    % ====================================================================
    % ISAC sensing rate with communication interference
    % ====================================================================
    
    ps = 10^(SNR_dB(index)/10);  % Linear sensing power
    
    % Effective noise power with communication interference.
    % sigma^2 = 1 + trace(R_T * DPC_Cov)
    sigma_sq = 1 + real(trace(Rt*DPC_Cov));
    
    % Theorem 3 uses water filling over the target-response eigenmodes:
    % max (N/L) * sum_m log_2(1 + sigma^{-2}*lambda_m*s_m).
    
    % Cost term for sensing water filling.
    s = waterfill(ps, sigma_sq ./ eig_t');
    
    % ISAC sensing rate with the N/L waveform factor.
    SR(index) = N/L * sum(log2(1 + 1/sigma_sq * s .* eig_t'));
    
    % ====================================================================
    % FDSAC sensing rate without communication interference
    % ====================================================================
    
    % FDSAC uses a reduced sensing bandwidth, with adjusted power density.
    ps_fdsac = 10^(SNR_dB(index)/10) / alpha;  
        % Compensate for the narrower sensing bandwidth.
    
    % No communication interference in the FDSAC sensing branch.
    s = waterfill(ps_fdsac, 1 ./ eig_t');
    
    % FDSAC sensing rate with the bandwidth factor.
    SR1(index) = alpha * N/L * sum(log2(1 + s .* eig_t'));
end


%% ================================================================================
% Part 4: Plot
% ================================================================================

figure('Position', [100, 100, 1000, 700]);

plot(SNR_dB, SR, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'ISAC');
hold on;

plot(SNR_dB, SR1, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'FDSAC');
hold on;

% ====================================================================
% High-SNR asymptotes, Remark 3
% ====================================================================
% 
% At high SNR:
% R_d,s ~= (N*M/L)*log_2(p_s) + constant
%
% ISAC slope = N*M/L.
% FDSAC slope = alpha*N*M/L.
%
% The larger ISAC slope is the main asymptotic advantage.

% ISAC high-SNR asymptote.
plot(SNR_dB, N/L*sum(log2(eig_t/M/(1 + real(trace(Rt*DPC_Cov))))) + ...
     N*M/L*log2(10.^(SNR_dB/10)), '--', 'LineWidth', 2, ...
     'DisplayName', 'ISAC asymptote (slope=NM/L)');
hold on;

% FDSAC high-SNR asymptote.
plot(SNR_dB, alpha*(N/L*sum(log2(eig_t/M)) + ...
     N*M/L*log2(10.^(SNR_dB/10)/alpha)), '--', 'LineWidth', 2, ...
     'DisplayName', 'FDSAC asymptote (slope=αNM/L)');

ylim([0, 15]);
xlabel('Sensing SNR (dB)', 'FontSize', 12);
ylabel('Sensing Rate (bps/Hz)', 'FontSize', 12);
title('Downlink ISAC vs FDSAC: Sensing Rate', 'FontSize', 14, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 11);
grid on;
set(gca, 'FontSize', 11);
