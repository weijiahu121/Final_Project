%% ================================================================================
% UPLINK_SENSING_RATE.M - Uplink sensing rate
% ================================================================================
%
% Related result: Section III-B (Uplink), Theorem 5 (p.1852)
% 
% Computes the uplink sensing rate. The sensing waveform is transmitted by
% the user side and received at the base station.
%
% Compared with the downlink case, the sensing waveform originates from the
% user side, so this rate expression has no communication-interference term.
% 
% ================================================================================

% close all;
% clear;

%% ================================================================================
% Part 1: System parameters
% ================================================================================

N = 2;              % Receive antennas at the base station
                    % Uplink sensing is received through N antennas.
                    
M = 2;              % Transmit antennas at the user side
                    % Users transmit the sensing waveform through M antennas.
                    
L = 4;              % Radar waveform length
                    % Also used as the number of time/frequency segments.
                    
K = 2;              % Number of communication users

% Target-response correlation matrix for sensing.
Rt = ones(M, M);
for i = 1:M
    for j = 1:M
        Rt(i,j) = 0.7^(abs(i-j));  % Sensing correlation coefficient
    end
end

% Singular values used by sensing water filling.
eig_t = svd(Rt);  % eig_t = [lambda_1, lambda_2, ...]

% Sensing SNR grid.
SNR_dB = [0:5:30];  % Sensing signal power in dB
                      % 0 dB to 30 dB, step 5 dB

% Result buffer.
SR = ones(1, length(SNR_dB));      % ISAC sensing rate


%% ================================================================================
% Part 2: Sensing-rate calculation
% ================================================================================
%
% Uplink sensing has a cleaner expression than downlink sensing:
% R_s = (N/L) * sum_m log_2(1 + lambda_m*s_m).
% The communication penalty appears in Uplink_ECR.m instead.

for index = 1:length(SNR_dB)
    % ====================================================================
    % ISAC uplink sensing rate
    % ====================================================================

    % All M transmit antennas are used for the sensing waveform.

    % Water filling maximizes sum log_2(1 + lambda_m*s_m).
    
    ps = 10^(SNR_dB(index)/10);  % Linear sensing power
    
    % Water-filled sensing power allocation.
    s = waterfill(ps, 1./eig_t');
    
    % ISAC sensing rate:
    % R_s = (N/L) * sum log_2(1 + lambda_m*s_m)
    % 
    % N/L is the waveform normalization factor.
    
    SR(index) = N/L * sum(log2(1 + s .* eig_t'));
   
end

%% ================================================================================
% Part 3: Plot and asymptote
% ================================================================================

figure('Position', [100, 100, 1000, 700]);

% ISAC sensing rate.
plot(SNR_dB, SR, '-o', 'LineWidth', 1, 'MarkerSize', 6, ...
    'DisplayName', 'ISAC');
hold on;

% ====================================================================
% ISAC high-SNR asymptote
% ====================================================================
%
% Uplink sensing high-SNR approximation:
%
% R_s ~= (N/L) * sum_m log_2(lambda_m/M) + (N*M/L)*log_2(p_s)
%
% The high-SNR slope is N*M/L.

plot(SNR_dB, N/L*sum(log2(eig_t/M)) + N*M/L*log2(10.^(SNR_dB/10)), ...
    '--', 'LineWidth', 1, 'DisplayName', 'ISAC asymptote (slope=NM/L)');

% Plot styling.
ylim([0, 30]);
xlabel('Sensing SNR (dB)', 'FontSize', 12);
ylabel('Sensing Rate (bps/Hz)', 'FontSize', 12);
legend('Location', 'best', 'FontSize', 11);
grid on;
set(gca, 'FontSize', 11);
