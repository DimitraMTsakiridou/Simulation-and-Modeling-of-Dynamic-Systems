%% Θέμα 1β - Εκτίμηση παραμέτρων με μέθοδο Lyapunov
clear; clc; close all;

%% Δεδομένα 
m_true = 1.315;     
b_true = 0.225;     
k_true = 0.725;    


u = @(t) 2.5*sin(t);
odefun_true = @(t,x) [x(2); 
                     (u(t) - b_true*x(2) - k_true*x(1))/m_true];

tspan = [0 20];
x0 = [0; 0];
options = odeset('RelTol',1e-6, 'AbsTol',1e-9);
[t_true, x_true] = ode45(odefun_true, tspan, x0, options);

%% Εκτιμητές Lyapunov
structures = {'Παράλληλη Δομή', 'Μεικτή Δομή'};
theta_hat = cell(2,1);
x_hat = cell(2,1);

for struct_type = 1:2
    theta_hat{struct_type} = zeros(length(t_true), 3);
    theta_hat{struct_type}(1,:) = [0.8, 0.15, 0.6];  
    
    x_hat{struct_type} = zeros(length(t_true), 2);
    x_hat{struct_type}(1,:) = x0;
    
    G = diag([10, 1, 1]); 
    for i = 2:length(t_true)
        dt = t_true(i) - t_true(i-1);
        e = x_true(i-1,1) - x_hat{struct_type}(i-1,1);
        if struct_type == 1 
            phi = [x_hat{struct_type}(i-1,2); 
                  x_hat{struct_type}(i-1,2); 
                  x_hat{struct_type}(i-1,1)];
        else  
            phi = [x_true(i-1,2); 
                  x_true(i-1,2); 
                  x_true(i-1,1)];
        end
        
        theta_hat_dot = G * phi * e;
        theta_hat{struct_type}(i,:) = theta_hat{struct_type}(i-1,:) + (theta_hat_dot' * dt); 
        theta_hat{struct_type}(i,:) = max(0.1, theta_hat{struct_type}(i,:));
        
        m_hat = theta_hat{struct_type}(i,1);
        b_hat = theta_hat{struct_type}(i,2);
        k_hat = theta_hat{struct_type}(i,3);
        
        odefun_hat = @(t,x) [x(2); 
                            (u(t) - b_hat*x(2) - k_hat*x(1))/m_hat];
        [~,x_temp] = ode45(odefun_hat, [t_true(i-1) t_true(i)], x_hat{struct_type}(i-1,:), options);
        x_hat{struct_type}(i,:) = x_temp(end,:);
    end
    
    %% Γραφικές παραστάσεις
    figure;
    sgtitle(sprintf('Μέθοδος Lyapunov - %s', structures{struct_type}), 'FontWeight', 'bold');
    
    subplot(2,1,1);
    plot(t_true, x_true(:,1), 'b', t_true, x_hat{struct_type}(:,1), 'r--', 'LineWidth',1.5);
    xlabel('Χρόνος [sec]'); ylabel('x(t) [m]');
    legend('Αληθινό', 'Εκτιμημένο'); title('Σύγκριση καταστάσεων');
    grid on;
    
    subplot(2,1,2);
    plot(t_true, x_true(:,1)-x_hat{struct_type}(:,1), 'k', 'LineWidth',1.5);
    xlabel('Χρόνος [sec]'); ylabel('e(t) [m]');
    title('Σφάλμα εκτίμησης');
    grid on;
    
    figure;
    plot(t_true, theta_hat{struct_type}(:,1), 'b', 'LineWidth',1.5);
    hold on;
    plot(t_true, theta_hat{struct_type}(:,2), 'r', 'LineWidth',1.5);
    plot(t_true, theta_hat{struct_type}(:,3), 'g', 'LineWidth',1.5);
    plot(t_true, m_true*ones(size(t_true)), 'b--', 'LineWidth',1);
    plot(t_true, b_true*ones(size(t_true)), 'r--', 'LineWidth',1);
    plot(t_true, k_true*ones(size(t_true)), 'g--', 'LineWidth',1);
    xlabel('Χρόνος [sec]'); ylabel('Εκτιμώμενες παράμετροι');
    legend('m(t)', 'b(t)', 'k(t)', 'Πραγματικό m', 'Πραγματικό b', 'Πραγματικό k');
    title(sprintf('Εκτίμηση παραμέτρων - %s', structures{struct_type}));
    grid on;
    
    %% Εκτύπωση αποτελεσμάτων
    fprintf('\n=== %s ===\n', structures{struct_type});
    fprintf('Τελικές εκτιμήσεις:\n');
    fprintf('m = %.6f (σφάλμα = %.2e)\n', theta_hat{struct_type}(end,1), abs(theta_hat{struct_type}(end,1)-m_true));
    fprintf('b = %.6f (σφάλμα = %.2e)\n', theta_hat{struct_type}(end,2), abs(theta_hat{struct_type}(end,2)-b_true));
    fprintf('k = %.6f (σφάλμα = %.2e)\n', theta_hat{struct_type}(end,3), abs(theta_hat{struct_type}(end,3)-k_true));
    fprintf('Τελικό σφάλμα μετατόπισης: %.2e m\n\n', x_true(end,1)-x_hat{struct_type}(end,1));
end