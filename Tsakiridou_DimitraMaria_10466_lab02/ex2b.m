%% Θέμα 2β - Εκτιμητής παραμέτρων με μέθοδο Lyapunov (Lyapunov-based estimator)
clear; clc; close all;

%% Πραγματικές παράμετροι συστήματος
a1_true = 1.315;  a2_true = 0.725;  
a3_true = 0.225;  b_true = 1.175;
rd_bar = pi/10;   

%% Ορισμός επιθυμητής τροχιάς rd(t) (0 → rd_bar → 0 σε 20 sec)
rd = @(t) (t <= 10) .* (rd_bar * sin(pi*t/20)) + ...
          (t > 10)  .* (rd_bar * sin(pi*(20-t)/20));

%% Σχεδιασμός ελεγκτή ανάδρασης 
k1 = 5;     k2 = 5;       
phi0 = 10;  phi_inf = 0.01;  lambda = 0.5; 
rho = 10;                  
T = @(z) log((1+z)./(1-z)); 

phi = @(t) (phi0 - phi_inf)*exp(-lambda*t) + phi_inf;
u_controller = @(t, r, r_dot) -k2 * T((r_dot - (-k1 * T((r - rd(t))/phi(t))))/rho);

odefun_true = @(t, r) [r(2); 
                      -a1_true*r(2) - a2_true*sin(r(1)) + a3_true*r(2)^2*sin(2*r(1)) + ...
                      b_true * u_controller(t, r(1), r(2))];

r0 = [0; 0];  
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-9);
[t, r] = ode45(odefun_true, [0 20], r0, options);

%% 5. Εκτίμηση παραμέτρων με Lyapunov (Parallel Structure)
theta_hat = zeros(length(t), 4);  % [â1, â2, â3, b̂]
theta_hat(1,:) = [0.5, 0.5, 0.1, 0.5];  

Gamma = diag([0.1, 0.1, 0.01, 0.1]);  % Ρυθμός προσαρμογής

for i = 2:length(t)
    dt = t(i) - t(i-1);
    % Διάνυσμα παλινδρόμησης 
    phi_vec = [-r(i,2), -sin(r(i,1)), r(i,2)^2*sin(2*r(i,1)), u_controller(t(i), r(i,1), r(i,2))]';
    
    % Σφάλμα εκτίμησης 
    e = r(i,1) - rd(t(i));
    
    % Ενημέρωση εκτιμητή (θ̂_dot = Γ * φ * e)
    theta_hat(i,:) = theta_hat(i-1,:) + (Gamma * phi_vec * e)' * dt;
    
    % Φραγή για θετικές παραμέτρους
    theta_hat(i,:) = max(theta_hat(i,:), 0.01);
end

%% Γραφικές παραστάσεις
figure;
sgtitle('Θέμα 2β - Εκτίμηση Παραμέτρων με Lyapunov', 'FontWeight', 'bold');

subplot(3,1,1);
plot(t, r(:,1), 'b', t, arrayfun(rd, t), 'r--', 'LineWidth', 1.5);
xlabel('Χρόνος [sec]'); ylabel('Γωνία [rad]');
legend('Πραγματική r(t)', 'Επιθυμητή r_d(t)', 'Location', 'best');
title('Σύγκριση πραγματικής και επιθυμητής γωνίας roll');
grid on;

subplot(3,1,2);
plot(t, r(:,1) - arrayfun(rd, t), 'k', 'LineWidth', 1.5);
xlabel('Χρόνος [sec]'); ylabel('Σφάλμα [rad]');
title('Σφάλμα παρακολούθησης τροχιάς');
grid on;

subplot(3,1,3);
plot(t, theta_hat(:,1), 'b', t, theta_hat(:,2), 'r', ...
     t, theta_hat(:,3), 'g', t, theta_hat(:,4), 'm', 'LineWidth', 1.5);
hold on;
plot(t, a1_true*ones(size(t)), 'b--', t, a2_true*ones(size(t)), 'r--', ...
     t, a3_true*ones(size(t)), 'g--', t, b_true*ones(size(t)), 'm--', 'LineWidth', 1);
xlabel('Χρόνος [sec]'); ylabel('Παράμετροι');
legend('â1', 'â2', 'â3', 'b̂', 'Πραγματικό a1', 'Πραγματικό a2', 'Πραγματικό a3', 'Πραγματικό b', ...
       'Location', 'best', 'NumColumns', 2);
title('Εκτίμηση παραμέτρων με μέθοδο Lyapunov');
grid on;

fprintf('=== Αποτελέσματα Εκτίμησης ===\n');
fprintf('Τελικές εκτιμήσεις:\n');
fprintf('â1 = %.4f (σφάλμα: %.4f)\n', theta_hat(end,1), abs(theta_hat(end,1) - a1_true));
fprintf('â2 = %.4f (σφάλμα: %.4f)\n', theta_hat(end,2), abs(theta_hat(end,2) - a2_true));
fprintf('â3 = %.4f (σφάλμα: %.4f)\n', theta_hat(end,3), abs(theta_hat(end,3) - a3_true));
fprintf('b̂  = %.4f (σφάλμα: %.4f)\n', theta_hat(end,4), abs(theta_hat(end,4) - b_true));