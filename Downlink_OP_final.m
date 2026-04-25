%% Initialization
% close all;
% clear;

%% ================================================================================
% System parameters
% ================================================================================
% See Section II of the paper for the system model.

N = 2;              % Receive antennas at the base station
M = 2;              % Transmit antennas for communication and radar
L = 4;              % Radar waveform length in symbols
K = 2;              % Number of communication users
                    % Paper assumption: M >= K and N >= K

%% ================================================================================
% Transmit correlation matrix
% ================================================================================
% Theorem 1 assumes the same transmit correlation matrix for all users.

R = ones(M,M);              % Start from an M-by-M matrix
for i = 1:M
    for j = 1:M
        % Exponential correlation by antenna spacing.
        % R(i,j) = 0.8^|i-j|
        % Adjacent antennas have correlation 0.8.
        R(i,j) = 0.8^(abs(i-j));
    end
end
% Example result: R = [1.0  0.8]
%           [0.8  1.0]
% for M = 2.

%% ================================================================================
% Monte Carlo configuration
% ================================================================================

% Outage estimation needs many samples, especially at high SNR.
Monte_Carlo = 1e4;         % Inner-loop samples
Outer_Monte_Carlo = 1e3;    % Outer-loop channel realizations
% Total trials are the product of the two loop counts.

% Communication SNR grid in dB.
CSNR_dB = [-10:5:40];       % -10 dB to 40 dB, step 5 dB

% Outage counters.
Result_ISAC = zeros(1,length(CSNR_dB));     % ISAC, equal power
Result_FDSAC = zeros(1,length(CSNR_dB));    % FDSAC, equal power
Result_ISAC1 = zeros(1,length(CSNR_dB));    % ISAC, DPC
Result_FDSAC1 = zeros(1,length(CSNR_dB));   % FDSAC, DPC

% System-level split used by FDSAC.
alpha = 0.5;        % Fraction of spectrum assigned to communication
                    % See Section III-C.

R_target = 7;       % Target sum rate in bits/Hz
                    % Outage event: R_d < R_target

%% ================================================================================
% Main Monte Carlo loop
% ================================================================================

% The outer loop is parallelized to reduce runtime.
parfor outer_index = 1:Outer_Monte_Carlo
    % Inner loop over channel trials.
    for index = 1:Monte_Carlo
        % Progress counter.
        [outer_index, index]
        
        %% ====================================================================
        % Correlated Rayleigh fading channel
        % ====================================================================
        % Matches the channel model in equation (1) and Section II-A.
        
        % Step 1: uncorrelated complex Gaussian channel.
        % Each real and imaginary part follows N(0, 1/2).
        H_uncorr = (1/sqrt(2)*randn(K,M) + 1j*1/sqrt(2)*randn(K,M));
        
        % Step 2: apply spatial correlation across transmit antennas.
        % H = H_uncorr * R^(0.5)
        % This gives E{H^H * H} = R.
        H = H_uncorr * (R^0.5);
        
        % User channel row vectors.
        h1 = H(1,:);        % User 1 downlink channel
        h2 = H(2,:);        % User 2 downlink channel
        
        % ====================================================================
        % Channel gains for water filling
        % ====================================================================
        
        % Channel gain |h_k|^2 for each user.
        v = real([h1*h1', h2*h2']);
        
        % v = [|h1|^2, |h2|^2]
        % These values drive the iterative water-filling update.
        
        %% ====================================================================
        % Iterative water filling for DPC power allocation
        % ====================================================================
        % Related to Section III-A and the reference below:
        % Nihar Jindal et al., "Sum Power Iterative Water-filling for 
        % Multi-Antenna Gaussian Broadcast Channels", IEEE IT, 2005
        
        % Number of water-filling iterations.
        iteration = 40;
        
        % Temporary outage indicators for this trial.
        Result_ISAC_Tmp = ones(1,length(CSNR_dB));
        Result_FDSAC_Tmp = ones(1,length(CSNR_dB));
        Result_ISAC1_Tmp = ones(1,length(CSNR_dB));
        Result_FDSAC1_Tmp = ones(1,length(CSNR_dB));
        
        % Sweep communication SNR.
        for index_dB = 1:length(CSNR_dB)
            % Convert dB to linear scale.
            pc = 10^(CSNR_dB(index_dB)/10);
            
            % Start from equal power.
            p_dpc = pc/K*[1,1];        % pc/2 per user
            p_fdsac = pc/K*[1,1];
            
            % ================================================================
            % DPC power allocation by iterative water filling
            % ================================================================
            for j = 1:iteration
                % Objective: maximize log_2 det(I_M + H^H diag(p) H).
                % 
                % Water-filling form:
                % p_k = [μ - c_k]^+ 
                % where c_k is the user cost and mu is the water level.
                
                % Cross-channel coupling between the two users.
                cross_channel_gain = abs(h1*h2')^2;
                
                % Cost terms used by waterfill().
                cost_dpc = 1./(v - (p_dpc*cross_channel_gain)./(1+p_dpc.*wrev(v)));
                cost_fdsac = 1./(v - (p_fdsac*cross_channel_gain)./(1+p_fdsac.*wrev(v)))*alpha;
                
                % New power vectors from water filling.
                p_dpc1 = waterfill(pc, cost_dpc);
                p_fdsac1 = waterfill(pc, cost_fdsac);
                
                % Damped update.
                p_dpc = 1/2*(p_dpc1+p_dpc);
                p_fdsac = 1/2*(p_fdsac1+p_fdsac);
            end
            
            % After the fixed number of iterations, use the current powers.
            
            %% ============================================================
            % Sum rate with equal power
            % ============================================================
            % Corresponds to the downlink rate expression in equation (4).
            
            % ISAC equal-power rate.
            % R_d^{ISAC,EQ} = log_2 det(I_K + (pc/K)*H*H^H)
            R_ISAC_eq = log2(det(eye(K) + pc/K*(H*H')));
            
            % FDSAC equal-power rate. Only an alpha fraction of bandwidth is used.
            % R_d^{FDSAC,EQ} = α*log_2 det(I_K + (pc/αK)*H*H^H)
            R_FDSAC_eq = alpha*log2(det(eye(K) + pc/alpha/K*(H*H')));
            
            % Outage flag for equal power: 1 if R_d < R_target.
            Result_ISAC_Tmp(index_dB) = (sign(R_target - real(R_ISAC_eq))+1)/2;
            Result_FDSAC_Tmp(index_dB) = (sign(R_target - real(R_FDSAC_eq))+1)/2;
            
            %% ============================================================
            % Sum rate with DPC power allocation
            % ============================================================
            
            % DPC rate:
            % R_d^{DPC} = log_2 det(I_M + H^H*diag(p_dpc)*H)
            
            R_ISAC_dpc = log2(det(eye(M) + (H'*diag(p_dpc)*H)));
            R_FDSAC_dpc = alpha*log2(det(eye(M) + 1/alpha*(H'*diag(p_fdsac)*H)));
            
            % Outage flag for DPC.
            Result_ISAC1_Tmp(index_dB) = (sign(R_target - real(R_ISAC_dpc))+1)/2;
            Result_FDSAC1_Tmp(index_dB) = (sign(R_target - real(R_FDSAC_dpc))+1)/2;
            
        end % End SNR loop
        
        %% ====================================================================
        % Accumulate outage counts
        % ====================================================================
        % Each temporary vector contains 0/1 flags for this trial.
        
        Result_ISAC = Result_ISAC + Result_ISAC_Tmp;
        Result_FDSAC = Result_FDSAC + Result_FDSAC_Tmp;
        Result_ISAC1 = Result_ISAC1 + Result_ISAC1_Tmp;
        Result_FDSAC1 = Result_FDSAC1 + Result_FDSAC1_Tmp;
        
    end % End inner loop
    
end % End outer loop

%% ================================================================================
% Outage probability and plot
% ================================================================================

% Outage probability = outage count / total number of trials.
% P_d = Result_ISAC / (Monte_Carlo * Outer_Monte_Carlo)

% Use a semilog-y plot for outage probability.
semilogy(CSNR_dB, Result_ISAC/Monte_Carlo/Outer_Monte_Carlo, '-o', ...
         'DisplayName', 'ISAC Equal Power');
hold on;

semilogy(CSNR_dB, Result_FDSAC/Monte_Carlo/Outer_Monte_Carlo, '-s', ...
         'DisplayName', 'FDSAC Equal Power');
hold on;

semilogy(CSNR_dB, Result_ISAC1/Monte_Carlo/Outer_Monte_Carlo, '--d', ...
         'DisplayName', 'ISAC DPC');
hold on;

semilogy(CSNR_dB, Result_FDSAC1/Monte_Carlo/Outer_Monte_Carlo, '--s', ...
         'DisplayName', 'FDSAC DPC');
hold on;

% Plot labels.
xlabel('Communication SNR (dB)');
ylabel('Outage Probability');
title('Downlink ISAC vs FDSAC: Outage Probability');
grid on;
legend('Location', 'best');
