%% Θέμα 1γ - Εκτίμηση με θόρυβο μέτρησης (Και για δύο εισόδους)
clear; clc; close all;

%% Παράμετροι συστήματος και θορύβου
m_true = 1.315; b_true = 0.225; k_true = 0.725;
eta0 = 0.25; f0 = 20;  % Πλάτος και συχνότητα θορύβου

input_cases = {'Σταθερή είσοδος u=2.5', 'Ημιτονοειδής είσοδος u=2.5sin(t)'};
u_funcs = {@(t) 2.5, @(t) 2.5*sin(t)};

for case_num = 1:2
    %% Προσομοίωση βασικού συστήματος
    [t, x_true] = ode45(@(t,x) [x(2); (u_funcs{case_num}(t)-b_true*x(2)-k_true*x(1))/m_true], [0 20], [0;0]);
    
    %% Εκτίμηση με θόρυβο μέτρησης
    noise = eta0*sin(2*pi*f0*t);
    x_measured = x_true(:,1) + noise;
    
    % Αρχικοποίηση εκτιμητή
    theta_hat = zeros(length(t),3); 
    theta_hat(1,:) = [1.0, 0.2, 0.5];
    x_hat = zeros(length(t),2);
    
    % Πίνακας προσαρμογής
    G = diag([0.05, 0.005, 0.005]);  
    
    for i = 2:length(t)
        e = x_measured(i-1) - x_hat(i-1,1);
        phi = [x_true(i-1,2); x_true(i-1,2); x_true(i-1,1)];
        theta_hat(i,:) = theta_hat(i-1,:) + (G*phi*e)'*(t(i)-t(i-1));
        
        % Φραγή παραμέτρων
        theta_hat(i,:) = max([0.5,0.05,0.1], min(theta_hat(i,:),[2.0,0.5,1.5]));
        
        % Προσομοίωση εκτιμητή
        mh = theta_hat(i,1); bh = theta_hat(i,2); kh = theta_hat(i,3);
        [~,x_temp] = ode45(@(t,x) [x(2); (u_funcs{case_num}(t)-bh*x(2)-kh*x(1))/mh], [t(i-1) t(i)], x_hat(i-1,:));
        x_hat(i,:) = x_temp(end,:);
    end
    
    %% Γραφικές παραστάσεις
    figure;
    sgtitle(sprintf('%s με θόρυβο μέτρησης (η0=%.2f)', input_cases{case_num}, eta0), 'FontWeight','bold');
    
    subplot(3,1,1);
    plot(t, x_true(:,1), 'b', t, x_measured, 'r:', t, x_hat(:,1), 'g--', 'LineWidth',1.5);
    legend('Πραγματική', 'Με θόρυβο', 'Εκτιμημένη');
    title('Σύγκριση καταστάσεων');
    grid on;
    
    subplot(3,1,2);
    plot(t, x_true(:,1)-x_hat(:,1), 'k', 'LineWidth',1.5);
    title('Σφάλμα εκτίμησης');
    grid on;
    
    subplot(3,1,3);
    plot(t, theta_hat(:,1), 'b', t, theta_hat(:,2), 'r', t, theta_hat(:,3), 'g', 'LineWidth',1.5);
    hold on;
    yline(m_true, 'b--'); yline(b_true, 'r--'); yline(k_true, 'g--');
    legend('m(t)', 'b(t)', 'k(t)', 'Πραγματικό m', 'Πραγματικό b', 'Πραγματικό k');
    title('Εκτίμηση παραμέτρων');
    grid on;
    
    %% Μελέτη επίδρασης πλάτους θορύβου
    eta_values = linspace(0, 0.5, 11);
    param_errors = zeros(length(eta_values),3);
    
    for j = 1:length(eta_values)
        current_noise = eta_values(j)*sin(2*pi*f0*t);
        x_current = x_true(:,1) + current_noise;
        
        theta_temp = zeros(length(t),3);
        theta_temp(1,:) = [1.0, 0.2, 0.5];
        x_temp = zeros(length(t),2);
        
        for i = 2:length(t)
            e = x_current(i-1) - x_temp(i-1,1);
            phi = [x_true(i-1,2); x_true(i-1,2); x_true(i-1,1)];
            theta_temp(i,:) = theta_temp(i-1,:) + (G*phi*e)'*(t(i)-t(i-1));
            theta_temp(i,:) = max([0.5,0.05,0.1], min(theta_temp(i,:),[2.0,0.5,1.5]));
            
            mh = theta_temp(i,1); bh = theta_temp(i,2); kh = theta_temp(i,3);
            [~,x_sim] = ode45(@(t,x) [x(2); (u_funcs{case_num}(t)-bh*x(2)-kh*x(1))/mh], [t(i-1) t(i)], x_temp(i-1,:));
            x_temp(i,:) = x_sim(end,:);
        end
        param_errors(j,:) = abs(theta_temp(end,:) - [m_true, b_true, k_true]);
    end
    
    figure;
    semilogy(eta_values, param_errors(:,1), 'b-o', eta_values, param_errors(:,2), 'r-s', eta_values, param_errors(:,3), 'g-d', 'LineWidth',1.5);
    xlabel('Πλάτος θορύβου η0');
    ylabel('Απόλυτο σφάλμα εκτίμησης (log scale)');
    title(sprintf('Επίδραση θορύβου - %s', input_cases{case_num}));
    legend('m', 'b', 'k', 'Location','northwest');
    grid on;
    
    fprintf('\n=== %s με θόρυβο ===\n', input_cases{case_num});
    fprintf('Τελικές εκτιμήσεις:\n');
    fprintf('m = %.4f (σφάλμα = %.2e)\n', theta_hat(end,1), abs(theta_hat(end,1)-m_true));
    fprintf('b = %.4f (σφάλμα = %.2e)\n', theta_hat(end,2), abs(theta_hat(end,2)-b_true));
    fprintf('k = %.4f (σφάλμα = %.2e)\n', theta_hat(end,3), abs(theta_hat(end,3)-k_true));
    fprintf('Τελικό σφάλμα θέσης: %.2e m\n\n', x_true(end,1)-x_hat(end,1));
end