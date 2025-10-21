%% Θέμα 1(α) - Εκτίμηση παραμέτρων με μέθοδο κλίσης
clear; clc; close all;

%% Δεδομένα 
m_true = 1.315;     
b_true = 0.225;     
k_true = 0.725;     

%% Προσομοίωση και εκτίμηση και για τις δύο περιπτώσεις εισόδου
cases = {'Σταθερή είσοδος u(t) = 2.5', 'Ημιτονοειδής είσοδος u(t) = 2.5*sin(t)'};
u_funcs = {@(t) 2.5, @(t) 2.5*sin(t)};

for case_num = 1:2
    u = u_funcs{case_num};
    odefun_true = @(t,x) [x(2); 
                         (u(t) - b_true*x(2) - k_true*x(1))/m_true];
    
    tspan = [0 20];
    x0 = [0; 0];
    options = odeset('RelTol',1e-6, 'AbsTol',1e-9);
    [t_true, x_true] = ode45(odefun_true, tspan, x0, options);
    
    
    theta_hat = zeros(length(t_true), 3);  
    theta_hat(1,:) = [1.0, 0.2, 0.5];     
    
    Gamma = diag([0.01, 0.001, 0.001]); 
    alpha = 0.1;                         
    e_filtered = 0;
    
    for i = 2:length(t_true)
        dt = t_true(i) - t_true(i-1);
        
        phi = [x_true(i,2); x_true(i,2); x_true(i,1)];
        e = x_true(i,1) - x_true(i,2);
        e_filtered = (1-alpha)*e_filtered + alpha*e;
        theta_hat_dot = Gamma * phi * e_filtered;
        theta_hat(i,:) = theta_hat(i-1,:) + (theta_hat_dot * dt);
        theta_hat(i,1) = max(0.1, theta_hat(i,1));
        theta_hat(i,2) = max(0.01, theta_hat(i,2));
        theta_hat(i,3) = max(0.1, theta_hat(i,3));
    end
    
    x_hat = zeros(length(t_true), 2);
    x_hat(1,:) = x0;
    
    for i = 2:length(t_true)
        dt = t_true(i) - t_true(i-1);
        m_hat = theta_hat(i,1);
        b_hat = theta_hat(i,2);
        k_hat = theta_hat(i,3);
        
        odefun_hat = @(t,x) [x(2); 
                            (u(t) - b_hat*x(2) - k_hat*x(1))/m_hat];
        [~,x_temp] = ode45(odefun_hat, [t_true(i-1) t_true(i)], x_hat(i-1,:), options);
        x_hat(i,:) = x_temp(end,:);
    end

    %% Γραφικές παραστάσεις
    figure;
    sgtitle(cases{case_num}, 'FontWeight', 'bold');
    
    subplot(2,1,1);
    plot(t_true, x_true(:,1), 'b', t_true, x_hat(:,1), 'r--', 'LineWidth',1.5);
    xlabel('Χρόνος [sec]'); ylabel('x(t) [m]');
    legend('Αληθινό', 'Εκτιμημένο', 'Location', 'best'); 
    title('Σύγκριση πραγματικής και εκτιμώμενης μετατόπισης');
    grid on;
    
    subplot(2,1,2);
    plot(t_true, x_true(:,1)-x_hat(:,1), 'k', 'LineWidth',1.5);
    xlabel('Χρόνος [sec]'); ylabel('e(t) [m]');
    title('Σφάλμα εκτίμησης μετατόπισης');
    grid on;
    
    figure;
    plot(t_true, theta_hat(:,1), 'b', 'LineWidth',1.5);
    hold on;
    plot(t_true, theta_hat(:,2), 'r', 'LineWidth',1.5);
    plot(t_true, theta_hat(:,3), 'g', 'LineWidth',1.5);
    plot(t_true, m_true*ones(size(t_true)), 'b--', 'LineWidth',1);
    plot(t_true, b_true*ones(size(t_true)), 'r--', 'LineWidth',1);
    plot(t_true, k_true*ones(size(t_true)), 'g--', 'LineWidth',1);
    xlabel('Χρόνος [sec]'); ylabel('Εκτιμώμενες παράμετροι');
    legend('m̂(t)', 'b̂(t)', 'k̂(t)', 'Πραγματικό m', 'Πραγματικό b', 'Πραγματικό k', ...
           'Location', 'best');
    title('Εκτίμηση παραμέτρων συστήματος');
    grid on;
    
    fprintf('\n=== Αποτελέσματα για %s ===\n', cases{case_num});
    fprintf('Τελικές εκτιμήσεις:\n');
    fprintf('m̂ = %.6f (πραγματικό = %.6f, σφάλμα = %.2e)\n', theta_hat(end,1), m_true, abs(theta_hat(end,1)-m_true));
    fprintf('b̂ = %.6f (πραγματικό = %.6f, σφάλμα = %.2e)\n', theta_hat(end,2), b_true, abs(theta_hat(end,2)-b_true));
    fprintf('k̂ = %.6f (πραγματικό = %.6f, σφάλμα = %.2e)\n', theta_hat(end,3), k_true, abs(theta_hat(end,3)-k_true));
    fprintf('Τελικό σφάλμα μετατόπισης: %.2e m\n\n', x_true(end,1)-x_hat(end,1));
end