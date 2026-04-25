%% ================================================================================
% UPLINK_ECR.M - Uplink ergodic communication rate
% ================================================================================
%
% Related result: Section III-A (Uplink), Theorem 4 (p.1851)
% 
% Computes the uplink ergodic communication rate while accounting for
% interference from the sensing waveform.
%
% Downlink and uplink differ mainly in the interference direction:
% downlink communication interferes with sensing, while uplink sensing
% interferes with communication.
% 
% ================================================================================

% close all;
% clear;

%% ================================================================================
% Part 1: System parameters
% ================================================================================

N = 4;              % Receive antennas at the base station
                    % Uplink: the base station receives user signals.
                    
M = 4;              % Transmit antennas at the user side
                    % Uplink users transmit through M antennas.
                    
L = 4;              % Radar waveform length
                    % Also used as the number of time/frequency segments.
                    
K = 2;              % Number of communication users

% Target-response correlation matrix for sensing.
Rt = ones(M,M);
for i = 1:M
    for j = 1:M
        Rt(i,j) = 0.7^(abs(i-j));  % Sensing correlation coefficient
    end
end

% Singular values of Rt.
eig_t = svd(Rt);  % eig_t = [lambda_1, lambda_2, ...]

% Sensing power setup.
Ps = 10;            % Sensing waveform power
                    % In the uplink case, users transmit the sensing waveform.

% Power allocation for the sensing waveform.
s = waterfill(Ps, 1./eig_t');  % Water-filled sensing powers

% Interference from the sensing waveform to uplink communication.
% Radar_I(i) is the interference power in segment i.
Radar_I = zeros(L, 1);
Radar_I([1:M]) = s' .* eig_t;  
    % Radar_I = sensing power times the corresponding eigenvalue.
    % The remaining L-M segments have no sensing interference.

% Monte Carlo setup.
Monte_Carlo = 1e4;      % Number of trials
                        
CSNR_dB = [0:5:30];   % Communication SNR grid in dB

% Result buffer.
Result_ISAC = ones(Monte_Carlo, length(CSNR_dB));     
    % ISAC communication rate matrix

%% ================================================================================
% Part 2: Main Monte Carlo loop
% ================================================================================
%
% Uplink communication is averaged over L segments.  Each segment has its
% own sensing-interference power Radar_I(i).

for index = 1:Monte_Carlo
    index  % Progress counter
    
    % ====================================================================
    % Uplink communication channel
    % ====================================================================
    % H is K-by-N: K users transmitting to N receive antennas.
    % No spatial correlation matrix is used here.
    
    H = 1/sqrt(2)*randn(K, N) + 1j*1/sqrt(2)*randn(K, N);
    
    % ====================================================================
    % Rate evaluation for each SNR point
    % ====================================================================
    for index_dB = 1:length(CSNR_dB)
        % Convert dB to linear scale.
        pc = 10^(CSNR_dB(index_dB)/10);
        
        % ================================================================
        % ISAC uplink communication rate
        % ================================================================
% 
        % Both communication and sensing are transmitted from the user side.
        % The receiver sees segment-dependent sensing interference.
        % 
        % R_c = (1/L) * sum_i log_2 det(I_K + pc/(1+Radar_I(i))*HH^H)
        
        Tmp = 0;  % Accumulated rate over L segments
        
        for i = 1:L
            % Effective noise power for segment i.
            sigma = 1 + Radar_I(i);
            % sigma = thermal noise (1) + sensing interference.
            
            % Larger Radar_I(i) lowers the effective SNR in this segment.
            
            Tmp = Tmp + real(log2(det(eye(K) + pc/sigma*(H*H'))));
        end
        
        % Average over all L segments.
        Result_ISAC(index, index_dB) = 1/L * Tmp;
    end
end

%% ================================================================================
% Part 3: Plot and asymptote
% ================================================================================

figure('Position', [100, 100, 1000, 700]);

% ISAC communication rate.
plot(CSNR_dB, mean(Result_ISAC), '-o', 'LineWidth', 1, 'MarkerSize', 6, ...
    'DisplayName', 'ISAC');
hold on;

%% ================================================================================
% High-SNR asymptote, Theorem 4
% ================================================================================
%
% Uplink high-SNR approximation:
%
% R_{u,c} ~= (1/L) * sum_i [K*log_2(pc/(1+Radar_I(i))) + C_u]
%
% C_u = -K*euler_gamma + sum_{l=0}^{K-1} sum_{i=1}^{N-l-1} 1/i
%
% This constant depends only on the channel dimensions.

result = -K*double(eulergamma);  % Euler-constant term

% Add the channel-dimension constant.
for l = 0:(K-1)
    for i = 1:(N-l-1)
        result = result + 1/i;
    end
end

% ====================================================================
% ISAC high-SNR asymptote
% ====================================================================
% 
% (1/L) * sum_i [K*log_2(pc/(1+Radar_I(i))) + result/ln(2)]
% 
% The slope remains K, but the constant term depends on Radar_I(i).

Asym_ISAC = 0;
for i = 1:L
    sigma = 1 + Radar_I(i);  % Total noise including sensing interference
    
    % Main high-SNR term plus the constant term.
    Asym_ISAC = Asym_ISAC + K*log2(10.^(CSNR_dB/10)/sigma) + result/log(2);
end

plot(CSNR_dB, Asym_ISAC/L, 'LineWidth', 1, ...
    'DisplayName', 'ISAC asymptote');


% Plot styling.
axis([0, 30, 0, 20]);
xlabel('Communication SNR (dB)', 'FontSize', 12);
ylabel('Ergodic Communication Rate (bps/Hz)', 'FontSize', 12);
legend('Location', 'best', 'FontSize', 11);
grid on;
set(gca, 'FontSize', 11);
