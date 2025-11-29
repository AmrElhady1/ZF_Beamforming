clc;
clear;
close all;

%% Parameters
N = 8;                  % Number of antennas at BS
K = 3;                  % Number of users
P_tx = 1;               % Total transmit power
sigma_n = 0.1;          % Noise std
time_steps = 5;          % Dynamic simulation steps

%% User angles (for visualization)
theta_users = [-30, 0, 40];  % degrees
d = 0.5;                     % antenna spacing
lambda = 1;                  
k0 = 2*pi/lambda;

%% Dynamic simulation loop
for t = 1:time_steps
    fprintf('=== Time Step %d ===\n', t);
    
    % --- Channel Matrix H (KxN) ---
    % Line of sight channel based on angle
    H = zeros(K,N);
    for u = 1:K
        theta_rad = (theta_users(u)+randn*2)*pi/180; % small variation
        H(u,:) = exp(1j*k0*d*(0:N-1)*sin(theta_rad));
    end
    
    % --- Zero Forcing Beamforming ---
    W = H' * inv(H*H');  % N x K
    % Normalize each column to meet transmit power
    for u = 1:K
        W(:,u) = sqrt(P_tx)/norm(W(:,u)) * W(:,u);
    end
    
    % --- Compute received signal and SINR ---
    SINR = zeros(1,K);
    for u = 1:K
        h = H(u,:);
        signal = abs(h*W(:,u))^2;
        interference = sum(abs(h*W).^2) - signal;
        SINR(u) = 10*log10(signal / (interference + sigma_n^2));
        fprintf('User %d | Angle %.1f° | SINR = %.2f dB\n', u, theta_users(u), SINR(u));
    end
    
    % --- Plot beam patterns ---
    theta = -90:0.1:90;
    figure(1); clf; hold on;
    for u = 1:K
        AF = zeros(size(theta));
        for idx = 1:length(theta)
            steering = exp(1j*k0*d*(0:N-1)*sin(theta(idx)*pi/180));
            AF(idx) = abs(steering * W(:,u));
        end
        plot(theta, 20*log10(AF/max(AF)), 'LineWidth',2, 'DisplayName',['User ',num2str(u)]);
    end
    grid on;
    xlabel('Angle (degrees)'); ylabel('Array Factor (dB)');
    title(['Zero Forcing Beamforming - Time Step ', num2str(t)]);
    ylim([-40 0]); xlim([-90 90]);
    legend('show'); drawnow;
    
    pause(2);
end
