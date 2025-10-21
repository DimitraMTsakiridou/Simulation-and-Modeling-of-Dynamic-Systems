%% System Parameters
A_real = [-2.15, 0.75; 0.25, 2];   % True A matrix
B_real = [0.5; 1.5];                % True B matrix (b2=1.5 >=1)
lambda = 5;                          % Filter parameter
gamma = 0.1;                         % Adaptive gain
tspan = [0 20];                      % Simulation time

% Input signal (rich excitation)
u_func = @(t) 2*sin(0.5*t) + 1.5*cos(1.2*t) + 0.8*sin(3*t);

% Initialize results structure
results = struct();

%% Design stabilizing controller
K = place(A_real, B_real, [-3, -4]); % Place poles at -3, -4 for stability

%% Part (a): Parameter Estimation without Bias
% Initial conditions with better initial estimates
Z0 = [0.1; 0.1; 0; 0; 0; -2.1; 0.7; 0.5; 0.2; 1.9; 1.4]; 

% Solve ODE
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'MaxStep', 0.05);
[t, Z] = ode45(@(t,Z) odefunc(t, Z, A_real, B_real, u_func, lambda, gamma, 0, [0;0], K), tspan, Z0, options);

% Extract results
x = Z(:,1:2); 
x_hat = zeros(length(t),2);
A_hat = zeros(2,2,length(t));
B_hat = zeros(2,1,length(t));

for i = 1:length(t)
    x_f = Z(i,3:4)';
    u_f = Z(i,5);
    phi = [x_f; u_f];
    Theta_hat = [Z(i,6:8); Z(i,9:11)];
    x_hat(i,:) = (Theta_hat * phi + lambda*x_f)';
    A_hat(:,:,i) = [Theta_hat(1,1:2); Theta_hat(2,1:2)];
    B_hat(:,:,i) = [Theta_hat(1,3); Theta_hat(2,3)];
end

% Calculate performance metrics
error_x = x - x_hat;
rms_error_x1 = rms(error_x(:,1));
rms_error_x2 = rms(error_x(:,2));
final_A_error = norm(A_hat(:,:,end) - A_real, 'fro');
final_B_error = norm(B_hat(:,:,end) - B_real);

% Store results
results.part_a = struct(...
    'RMS_Error_x1', rms_error_x1, ...
    'RMS_Error_x2', rms_error_x2, ...
    'Final_A_Error', final_A_error, ...
    'Final_B_Error', final_B_error, ...
    'A_hat_final', A_hat(:,:,end), ...
    'B_hat_final', B_hat(:,:,end) ...
);

% Essential plots for Part (a)
plot_essential_results(t, x, x_hat, A_hat, B_hat, A_real, B_real, 'Part (a): Without Bias Error');

%% Part (b): Parameter Estimation with Bias
% Disturbance function
w_bar1 = 0.01;
w_func1 = @(t) (w_bar1/sqrt(2)) * [sin(10*t); cos(15*t)]; 

w_bar2 = 0.02;
w_func2 = @(t) (w_bar2/sqrt(2)) * [sin(10*t); cos(15*t)]; 

% Case 1: ω_bar = 0.01
sigma = 0.005;  % σ-modification gain
[t1, Z1] = ode45(@(t,Z) odefunc(t, Z, A_real, B_real, u_func, lambda, gamma, sigma, w_func1(t), K), tspan, Z0, options);
[t2, Z2] = ode45(@(t,Z) odefunc(t, Z, A_real, B_real, u_func, lambda, gamma, sigma, w_func2(t), K), tspan, Z0, options);

% Process results for ω_bar=0.01
x1 = Z1(:,1:2); 
x_hat1 = zeros(length(t1),2);
A_hat1 = zeros(2,2,length(t1));
B_hat1 = zeros(2,1,length(t1));

for i = 1:length(t1)
    x_f = Z1(i,3:4)';
    u_f = Z1(i,5);
    phi = [x_f; u_f];
    Theta_hat = [Z1(i,6:8); Z1(i,9:11)];
    x_hat1(i,:) = (Theta_hat * phi + lambda*x_f)';
    A_hat1(:,:,i) = [Theta_hat(1,1:2); Theta_hat(2,1:2)];
    B_hat1(:,:,i) = [Theta_hat(1,3); Theta_hat(2,3)];
end

% Calculate performance metrics for ω=0.01
error_x1 = x1 - x_hat1;
rms_error_x1_w01 = rms(error_x1(:,1));
rms_error_x2_w01 = rms(error_x1(:,2));
final_A_error_w01 = norm(A_hat1(:,:,end) - A_real, 'fro');
final_B_error_w01 = norm(B_hat1(:,:,end) - B_real);

% Store results
results.part_b_w01 = struct(...
    'w_bar', w_bar1, ...
    'RMS_Error_x1', rms_error_x1_w01, ...
    'RMS_Error_x2', rms_error_x2_w01, ...
    'Final_A_Error', final_A_error_w01, ...
    'Final_B_Error', final_B_error_w01, ...
    'A_hat_final', A_hat1(:,:,end), ...
    'B_hat_final', B_hat1(:,:,end) ...
);

% Process results for ω_bar=0.02
x2 = Z2(:,1:2); 
x_hat2 = zeros(length(t2),2);
A_hat2 = zeros(2,2,length(t2));
B_hat2 = zeros(2,1,length(t2));

for i = 1:length(t2)
    x_f = Z2(i,3:4)';
    u_f = Z2(i,5);
    phi = [x_f; u_f];
    Theta_hat = [Z2(i,6:8); Z2(i,9:11)];
    x_hat2(i,:) = (Theta_hat * phi + lambda*x_f)';
    A_hat2(:,:,i) = [Theta_hat(1,1:2); Theta_hat(2,1:2)];
    B_hat2(:,:,i) = [Theta_hat(1,3); Theta_hat(2,3)];
end

% Calculate performance metrics for ω=0.02
error_x2 = x2 - x_hat2;
rms_error_x1_w02 = rms(error_x2(:,1));
rms_error_x2_w02 = rms(error_x2(:,2));
final_A_error_w02 = norm(A_hat2(:,:,end) - A_real, 'fro');
final_B_error_w02 = norm(B_hat2(:,:,end) - B_real);

% Store results
results.part_b_w02 = struct(...
    'w_bar', w_bar2, ...
    'RMS_Error_x1', rms_error_x1_w02, ...
    'RMS_Error_x2', rms_error_x2_w02, ...
    'Final_A_Error', final_A_error_w02, ...
    'Final_B_Error', final_B_error_w02, ...
    'A_hat_final', A_hat2(:,:,end), ...
    'B_hat_final', B_hat2(:,:,end) ...
);

% Essential plots for Part (b)
plot_essential_results(t1, x1, x_hat1, A_hat1, B_hat1, A_real, B_real, 'Part (b): With Bias Error (ω=0.01)');
plot_essential_results(t2, x2, x_hat2, A_hat2, B_hat2, A_real, B_real, 'Part (b): With Bias Error (ω=0.02)');

%% Error Analysis for Part (b)
A_error1 = zeros(1,length(t1));
A_error2 = zeros(1,length(t2));

for i = 1:length(t1)
    A_error1(i) = norm(A_hat1(:,:,i) - A_real, 'fro');
end
for i = 1:length(t2)
    A_error2(i) = norm(A_hat2(:,:,i) - A_real, 'fro');
end

% Plot parameter error comparison
figure('Name', 'Effect of ω on Parameter Estimation');
plot(t1, A_error1, 'b', 'LineWidth', 1.5); hold on;
plot(t2, A_error2, 'r', 'LineWidth', 1.5);
title('Effect of Disturbance Magnitude on Parameter Estimation Accuracy');
xlabel('Time (s)'); ylabel('||A_{hat} - A||_F');
legend('ω = 0.01', 'ω = 0.02', 'Location', 'best');
grid on;

%% Display Results Summary Table
fprintf('\n\n===== Summary of Results =====\n');

% Table header
fprintf('%-12s | %-6s | %-12s | %-12s | %-12s | %-12s\n', ...
        'Case', 'ω', 'RMS e_x1', 'RMS e_x2', 'Final ||A-Â||', 'Final ||B-B̂||');
fprintf([repmat('-', 1, 80) '\n']);

% Part (a) results
fprintf('%-12s | %-6s | %-12.4f | %-12.4f | %-12.4f | %-12.4f\n', ...
        'Part (a)', '0', ...
        results.part_a.RMS_Error_x1, ...
        results.part_a.RMS_Error_x2, ...
        results.part_a.Final_A_Error, ...
        results.part_a.Final_B_Error);

% Part (b) ω=0.01 results
fprintf('%-12s | %-6.2f | %-12.4f | %-12.4f | %-12.4f | %-12.4f\n', ...
        'Part (b)', w_bar1, ...
        results.part_b_w01.RMS_Error_x1, ...
        results.part_b_w01.RMS_Error_x2, ...
        results.part_b_w01.Final_A_Error, ...
        results.part_b_w01.Final_B_Error);

% Part (b) ω=0.02 results
fprintf('%-12s | %-6.2f | %-12.4f | %-12.4f | %-12.4f | %-12.4f\n', ...
        'Part (b)', w_bar2, ...
        results.part_b_w02.RMS_Error_x1, ...
        results.part_b_w02.RMS_Error_x2, ...
        results.part_b_w02.Final_A_Error, ...
        results.part_b_w02.Final_B_Error);

% Display final parameter estimates
fprintf('\n\n===== Final Parameter Estimates =====\n');
fprintf('Case: Part (a)\n');
fprintf('Estimated A = \n'); disp(results.part_a.A_hat_final);
fprintf('Estimated B = \n'); disp(results.part_a.B_hat_final);

fprintf('\nCase: Part (b) ω=0.01\n');
fprintf('Estimated A = \n'); disp(results.part_b_w01.A_hat_final);
fprintf('Estimated B = \n'); disp(results.part_b_w01.B_hat_final);

fprintf('\nCase: Part (b) ω=0.02\n');
fprintf('Estimated A = \n'); disp(results.part_b_w02.A_hat_final);
fprintf('Estimated B = \n'); disp(results.part_b_w02.B_hat_final);

function dZ = odefunc(t, Z, A_real, B_real, u_func, lambda, gamma, sigma, w, K)
    % State variables
    x = Z(1:2);
    x_f = Z(3:4);
    u_f = Z(5);
    theta_hat = Z(6:11);
    
    % Reshape parameter estimates
    Theta_hat = [theta_hat(1), theta_hat(2), theta_hat(3);
                 theta_hat(4), theta_hat(5), theta_hat(6)];
    
    % Input signal with stabilizing feedback
    u = -K*x + u_func(t);
    
    % System dynamics (with disturbance)
    dx = A_real*x + B_real*u + w;
    
    % Filter dynamics
    dx_f = -lambda*x_f + x;
    du_f = -lambda*u_f + u;
    
    % Regressor vector
    phi = [x_f; u_f];
    
    % Filtered transformation
    y = x - lambda*x_f;
    y_hat = Theta_hat*phi;
    e = y - y_hat;
    
    % Adaptive law with σ-modification
    dTheta_hat = -gamma*(e*phi') - sigma*Theta_hat;
    
    % Projection operator for constrained parameters
    % a11 ∈ [-3, -1]
    if (Theta_hat(1,1) <= -3 && dTheta_hat(1,1) < 0) || ...
       (Theta_hat(1,1) >= -1 && dTheta_hat(1,1) > 0)
        dTheta_hat(1,1) = 0;
    end
    
    % b2 ≥ 1
    if (Theta_hat(2,3) <= 1 && dTheta_hat(2,3) < 0)
        dTheta_hat(2,3) = 0;
    end
    
    % Convert to vector form
    dtheta_hat = dTheta_hat(:);
    
    % Ensure all are column vectors
    dx = dx(:);
    dx_f = dx_f(:);
    du_f = du_f(:);
    dtheta_hat = dtheta_hat(:);
    
    % Combine derivatives
    dZ = [dx; dx_f; du_f; dtheta_hat];
end

function plot_essential_results(t, x, x_hat, A_hat, B_hat, A_real, B_real, fig_title)
    % ===== PLOT 1: State Trajectories and Estimates =====
    figure('Name', fig_title);
    
    % State x1
    subplot(2,1,1);
    plot(t, x(:,1), 'b-', 'LineWidth', 1.5); hold on;
    plot(t, x_hat(:,1), 'r--', 'LineWidth', 1.5);
    title('State x_1: Actual vs Estimated');
    xlabel('Time (s)');
    ylabel('State Value');
    legend('Actual', 'Estimated', 'Location', 'best');
    grid on;
    
    % State x2
    subplot(2,1,2);
    plot(t, x(:,2), 'b-', 'LineWidth', 1.5); hold on;
    plot(t, x_hat(:,2), 'r--', 'LineWidth', 1.5);
    title('State x_2: Actual vs Estimated');
    xlabel('Time (s)');
    ylabel('State Value');
    legend('Actual', 'Estimated', 'Location', 'best');
    grid on;
    
    % ===== PLOT 2: State Estimation Error =====
    figure('Name', [fig_title, ' - Estimation Error']);
    error = x - x_hat;
    plot(t, error(:,1), 'g', 'LineWidth', 1.5); hold on;
    plot(t, error(:,2), 'm', 'LineWidth', 1.5);
    title('State Estimation Error');
    xlabel('Time (s)'); 
    ylabel('Error');
    legend('e_{x1}', 'e_{x2}', 'Location', 'best');
    grid on;
    
    % ===== PLOT 3: A Matrix Parameter Convergence =====
    figure('Name', [fig_title, ' - A Matrix Estimates']);
    
    % a11 estimate
    subplot(2,2,1);
    plot(t, squeeze(A_hat(1,1,:)), 'b-', 'LineWidth', 1.5); hold on;
    plot(t, A_real(1,1)*ones(size(t)), 'r--', 'LineWidth', 1.5);
    title('a11 Estimate');
    xlabel('Time (s)');
    legend('Estimated', 'True', 'Location', 'best');
    grid on;
    
    % a12 estimate
    subplot(2,2,2);
    plot(t, squeeze(A_hat(1,2,:)), 'b-', 'LineWidth', 1.5); hold on;
    plot(t, A_real(1,2)*ones(size(t)), 'r--', 'LineWidth', 1.5);
    title('a12 Estimate');
    xlabel('Time (s)');
    legend('Estimated', 'True', 'Location', 'best');
    grid on;
    
    % a21 estimate
    subplot(2,2,3);
    plot(t, squeeze(A_hat(2,1,:)), 'b-', 'LineWidth', 1.5); hold on;
    plot(t, A_real(2,1)*ones(size(t)), 'r--', 'LineWidth', 1.5);
    title('a21 Estimate');
    xlabel('Time (s)');
    legend('Estimated', 'True', 'Location', 'best');
    grid on;
    
    % a22 estimate
    subplot(2,2,4);
    plot(t, squeeze(A_hat(2,2,:)), 'b-', 'LineWidth', 1.5); hold on;
    plot(t, A_real(2,2)*ones(size(t)), 'r--', 'LineWidth', 1.5);
    title('a22 Estimate');
    xlabel('Time (s)');
    legend('Estimated', 'True', 'Location', 'best');
    grid on;
    
    % ===== PLOT 4: B Vector Parameter Convergence =====
    figure('Name', [fig_title, ' - B Vector Estimates']);
    
    % b1 estimate
    subplot(2,1,1);
    plot(t, squeeze(B_hat(1,1,:)), 'b-', 'LineWidth', 1.5); hold on;
    plot(t, B_real(1)*ones(size(t)), 'r--', 'LineWidth', 1.5);
    title('b1 Estimate');
    xlabel('Time (s)');
    ylabel('Parameter Value');
    legend('Estimated', 'True', 'Location', 'best');
    grid on;
    
    % b2 estimate
    subplot(2,1,2);
    plot(t, squeeze(B_hat(2,1,:)), 'b-', 'LineWidth', 1.5); hold on;
    plot(t, B_real(2)*ones(size(t)), 'r--', 'LineWidth', 1.5);
    title('b2 Estimate');
    xlabel('Time (s)');
    ylabel('Parameter Value');
    legend('Estimated', 'True', 'Location', 'best');
    grid on;
end

