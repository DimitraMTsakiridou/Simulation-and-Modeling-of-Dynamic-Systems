clear; clc; close all;

% Parameters
m_real = 0.75;
L_real = 1.25;
c_real = 0.15;
g = 9.81;
T_s = 0.1;  
T_final = 20;  
t = 0:T_s:T_final; 
N = length(t);
A0 = 4; 
omega = 2;
u = A0 * sin(omega * t); 


% Least Squares Method
q = zeros(1, N);
qd = zeros(1, N);
qdd = zeros(1, N);

for k = 2:N
    qdd(k) = (1/(m_real*L_real^2)) * (u(k) - c_real * qd(k-1) - m_real * g * L_real * q(k-1));
    qd(k) = qd(k-1) + qdd(k) * T_s;
    q(k) = q(k-1) + qd(k) * T_s;
end

X = [q' qd' u'];
Y = qdd';

Theta_hat = (X' * X) \ (X' * Y);

L_hat = -g / Theta_hat(1);
m_hat = 1 / (Theta_hat(3) * L_hat^2);
c_hat = -Theta_hat(2) * m_hat * L_hat^2;

fprintf('Εκτιμώμενες Τιμές Παραμέτρων:\n');
fprintf('L = %.4f m\n', L_hat);
fprintf('m = %.4f kg\n', m_hat);
fprintf('c = %.4f Ns/m\n', c_hat);

q_hat = zeros(1, N);
qd_hat = zeros(1, N);

for k = 2:N
    qdd_hat = (1/(m_hat * L_hat^2)) * (u(k) - c_hat * qd_hat(k-1) - m_hat * g * L_hat * q_hat(k-1));
    qd_hat(k) = qd_hat(k-1) + qdd_hat * T_s;
    q_hat(k) = q_hat(k-1) + qd_hat(k) * T_s;
end

% Plot results
figure;
subplot(2,1,1);
plot(t, q, 'b', 'LineWidth', 1.5); hold on;
plot(t, q_hat, 'r--', 'LineWidth', 1.5);
xlabel('Χρόνος [s]'); ylabel('Θέση q(t) [rad]');
title('Σύγκριση q(t) και εκτιμώμενου q̂(t)');
legend('Αληθινό q(t)', 'Εκτιμώμενο q̂(t)'); grid on;

subplot(2,1,2);
plot(t, q - q_hat, 'k', 'LineWidth', 1.5);
xlabel('Χρόνος [s]'); ylabel('Σφάλμα e_q(t)');
title('Σφάλμα εκτίμησης q(t)'); grid on;
