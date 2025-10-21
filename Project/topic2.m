%% System Parameters (Common for both questions)
theta_true = [1.2; 1.8];  % True parameters [θ1; θ2]
dt = 0.01;                % Time step
t_train = 0:dt:20;        % Training time (0-20 sec)
N = length(t_train);      % Number of samples
N_train = round(N/2);     % Training set (first half)
N_val = N - N_train;      % Validation set (second half)

% Input signal (rich excitation)
u_train = 2*sin(t_train) + 1.5*cos(0.5*t_train) + 0.8*sin(2*t_train);

% Simulate true system
x_true = zeros(1, N);
dx_true = zeros(1, N);

x_true(1) = 0;  % Initial state
for k = 1:N
    dx_true(k) = -x_true(k)^3 + theta_true(1)*tanh(x_true(k)) + ...
                 theta_true(2)/(1+x_true(k)^2) + u_train(k);
    if k < N
        x_true(k+1) = x_true(k) + dx_true(k)*dt;
    end
end

% Split into training/validation
t_val = t_train(N_train+1:end);
x_val = x_true(N_train+1:end);
dx_val = dx_true(N_train+1:end);
u_val = u_train(N_train+1:end);

%% Question a: Model Structure Selection
% Model 1: Polynomial (3rd degree)
basis1 = @(x,u) [1; x; x^2; x^3; u];
p1 = 5;

% Model 2: Polynomial (5th degree)
basis2 = @(x,u) [1; x; x^2; x^3; x^4; x^5; u];
p2 = 7;

% Model 3: Gaussian (5 centers)
centers = [-2, -1, 0, 1, 2];
s = 1;  % Width
basis3 = @(x,u) [1; 
                 exp(-(x-centers(1))^2/(2*s^2));
                 exp(-(x-centers(2))^2/(2*s^2));
                 exp(-(x-centers(3))^2/(2*s^2));
                 exp(-(x-centers(4))^2/(2*s^2));
                 exp(-(x-centers(5))^2/(2*s^2));
                 u];
p3 = 7;

% Model 4: Known structure (comparison)
basis4 = @(x,u) [-x^3; tanh(x); 1/(1+x^2); u];  % Note: -x^3 not x^3
p4 = 4;

models = {basis1, basis2, basis3, basis4};
p = [p1, p2, p3, p4];
model_names = {'Poly3', 'Poly5', 'Gaussian5', 'TrueStruct'};

%% RLS Parameter Estimation (Real-time)
lambda_rls = 0.99;  % Forgetting factor
results = struct();

for m = 1:4
    basis = models{m};
    p_m = p(m);
    
    % RLS Initialization
    w_hat = zeros(p_m, 1);
    P = 1000 * eye(p_m);
    e_f = zeros(1, N);
    
    % Training phase
    for k = 1:N_train
        phi = basis(x_true(k), u_train(k));
        y = dx_true(k);
        e = y - w_hat'*phi;
        K = P*phi / (lambda_rls + phi'*P*phi);
        w_hat = w_hat + K*e;
        P = (P - K*phi'*P) / lambda_rls;
        e_f(k) = e;
    end
    
    % Validation phase (freeze parameters)
    for k = N_train+1:N
        phi = basis(x_true(k), u_train(k));
        y = dx_true(k);
        e = y - w_hat'*phi;
        e_f(k) = e;
    end
    
    % Store results
    results.(model_names{m}).w_hat = w_hat;
    results.(model_names{m}).e_f = e_f;
    results.(model_names{m}).MSE_train = mean(e_f(1:N_train).^2);
    results.(model_names{m}).MSE_val = mean(e_f(N_train+1:end).^2);
    results.(model_names{m}).AIC = N_val*log(mean(e_f(N_train+1:end).^2)) + 2*p_m;
end

%% Cross-Validation Results
fprintf('\n=== Cross-Validation Results ===\n');
fprintf('Model\t\tTrain MSE\tValidation MSE\tAIC\t\tParameters\n');
for m = 1:4
    name = model_names{m};
    fprintf('%s\t%.4f\t\t%.4f\t\t%.2f\t\t%d\n', ...
            name, results.(name).MSE_train, ...
            results.(name).MSE_val, results.(name).AIC, p(m));
end

%% Select Best Model (Minimum AIC)
AIC_vals = [results.Poly3.AIC, results.Poly5.AIC, ...
            results.Gaussian5.AIC, results.TrueStruct.AIC];
[~, best_idx] = min(AIC_vals);
best_name = model_names{best_idx};
best_model = models{best_idx};
best_w = results.(best_name).w_hat;

fprintf('\nSelected Model: %s (AIC = %.2f)\n', best_name, AIC_vals(best_idx));

%% Question b: Final Model Evaluation
% Total Modeling Error
total_error = sum(results.(best_name).e_f.^2)*dt;
fprintf('Total Modeling Error: %.4f\n', total_error);
fprintf('Model Complexity: %d parameters\n', p(best_idx));

%% Test with New Input (Closed-loop Simulation)
u_test = 3*cos(0.8*t_train) + sin(1.5*t_train) + 0.5*sin(0.2*t_train);

% Simulate true system with new input
x_test_true = zeros(1,N);
dx_test_true = zeros(1,N);
x_test_true(1) = 0;
for k = 1:N
    dx_test_true(k) = -x_test_true(k)^3 + theta_true(1)*tanh(x_test_true(k)) + ...
                      theta_true(2)/(1+x_test_true(k)^2) + u_test(k);
    if k < N
        x_test_true(k+1) = x_test_true(k) + dx_test_true(k)*dt;
    end
end

% Simulate selected model 
x_test_hat = zeros(1,N);
dx_test_hat = zeros(1,N);
x_test_hat(1) = 0;

for k = 1:N
    % Use estimated state (x_test_hat) - not true state
    phi = best_model(x_test_hat(k), u_test(k));
    
    % Add random disturbance (||w|| ≤ 0.01)
    disturbance = 0.01*randn(1);
    dx_test_hat(k) = best_w'*phi + disturbance;
    
    if k < N
        x_test_hat(k+1) = x_test_hat(k) + dx_test_hat(k)*dt;
    end
end

%% Stability Evaluation
error_test = x_test_true - x_test_hat;
RMS_error = rms(error_test(N_train+1:end)); 
max_error = max(abs(error_test));

fprintf('\nTest Results (New Input):\n');
fprintf('RMS Error: %.6f\n', RMS_error);
fprintf('Max Error: %.6f\n', max_error);

%% Function Approximation Comparison Plot
figure('Position', [100, 100, 900, 600]);
plot(t_val(1:500), dx_val(1:500), 'k', 'LineWidth', 3); hold on;
colors = lines(4);
for m = 1:4
    f_hat = zeros(500,1);
    for k = 1:500
        idx = N_train + k;
        phi = models{m}(x_true(idx), u_train(idx));
        f_hat(k) = results.(model_names{m}).w_hat'*phi;
    end
    plot(t_val(1:500), f_hat, '--', 'Color', colors(m,:), 'LineWidth', 1.5);
end

title('Function Approximation Comparison (First 5s of Validation Data)', 'FontSize', 14);
xlabel('Time (s)', 'FontSize', 12);
ylabel('dx/dt', 'FontSize', 12);
legend(['True System', model_names], 'Location', 'northeast', 'FontSize', 10);
grid on;
set(gca, 'FontSize', 10);
saveas(gcf, 'function_approximation_comparison.png');

%% Test Performance Plot
figure('Position', [100, 100, 1000, 700], 'Name', 'Test Performance');

% State comparison
subplot(3,1,[1,2]);
plot(t_train, x_test_true, 'Color', [0, 0.5, 0], 'LineWidth', 3); hold on;
plot(t_train, x_test_hat, 'r--', 'LineWidth', 2.5);
title(['State Trajectory - ', best_name, ' Model (Test Input)'], 'FontSize', 14);
xlabel('Time (s)', 'FontSize', 12);
ylabel('State x(t)', 'FontSize', 12);
legend('True State', 'Model Prediction', 'Location', 'best', 'FontSize', 10);
grid on;
set(gca, 'FontSize', 10);

% Prediction error
subplot(3,1,3);
area(t_train, error_test, 'FaceColor', [0.8, 0.2, 0.2], 'FaceAlpha', 0.3);
title('Prediction Error', 'FontSize', 14);
xlabel('Time (s)', 'FontSize', 12);
ylabel('Error', 'FontSize', 12);
ylim([min(error_test)-0.01, max(error_test)+0.01]);
grid on;
set(gca, 'FontSize', 10);

% Add RMS error annotation
annotation('textbox', [0.15, 0.05, 0.2, 0.05], 'String', ...
    sprintf('RMS Error: %.4f\nMax Error: %.4f', RMS_error, max_error), ...
    'FitBoxToText', 'on', 'BackgroundColor','white', 'FontSize', 10);
saveas(gcf, 'test_performance.png');

%% Stability Analysis with Different Initial Conditions
init_conds = [-1, 0, 1];  % Different initial states
figure('Name', 'Stability Analysis', 'Position', [100, 100, 1000, 900]);
colors = jet(length(init_conds));

for i = 1:3
    x0 = init_conds(i);
    
    % Simulate true system
    x_stab_true = zeros(1,N);
    x_stab_true(1) = x0;
    for k = 1:N-1
        dx = -x_stab_true(k)^3 + theta_true(1)*tanh(x_stab_true(k)) + ...
              theta_true(2)/(1+x_stab_true(k)^2) + u_test(k);
        x_stab_true(k+1) = x_stab_true(k) + dx*dt;
    end
    
    % Simulate model
    x_stab_hat = zeros(1,N);
    x_stab_hat(1) = x0;
    for k = 1:N-1
        phi = best_model(x_stab_hat(k), u_test(k));
        dx_hat = best_w'*phi + 0.01*randn(1);  % Add noise
        x_stab_hat(k+1) = x_stab_hat(k) + dx_hat*dt;
    end
    
    % Plot results
    subplot(3,1,i);
    % True state
    h_true = plot(t_train, x_stab_true, 'Color', colors(i,:), 'LineWidth', 3);
    hold on;
    % Model prediction
    h_model = plot(t_train, x_stab_hat, 'k--', 'LineWidth', 2.5);
    % Error band
    error_band = x_stab_hat - x_stab_true;
    h_band = fill([t_train, fliplr(t_train)], ...
                  [x_stab_true + error_band, fliplr(x_stab_true - error_band)], ...
                  [0.7, 0.7, 0.7], 'EdgeColor', 'none');
    set(h_band, 'FaceAlpha', 0.3);
    
    title(['Initial State = ', num2str(x0)], 'FontSize', 14);
    ylabel('State', 'FontSize', 12);
    grid on;
    set(gca, 'FontSize', 10);
    
    if i == 1
        legend([h_true, h_model, h_band], ...
               'True System', 'Model Prediction', 'Error Band', ...
               'Location', 'best', 'FontSize', 10);
    end
end
xlabel('Time (s)', 'FontSize', 12);
saveas(gcf, 'stability_analysis.png');

%% Model Comparison Table
model_comp = table();
model_comp.Model = model_names';
model_comp.Parameters = p';
model_comp.Train_MSE = [results.Poly3.MSE_train; results.Poly5.MSE_train; 
                        results.Gaussian5.MSE_train; results.TrueStruct.MSE_train];
model_comp.Validation_MSE = [results.Poly3.MSE_val; results.Poly5.MSE_val; 
                             results.Gaussian5.MSE_val; results.TrueStruct.MSE_val];
model_comp.AIC = [results.Poly3.AIC; results.Poly5.AIC; 
                  results.Gaussian5.AIC; results.TrueStruct.AIC];

% Sort by AIC
model_comp = sortrows(model_comp, 'AIC');
disp('Model Comparison:');
disp(model_comp);