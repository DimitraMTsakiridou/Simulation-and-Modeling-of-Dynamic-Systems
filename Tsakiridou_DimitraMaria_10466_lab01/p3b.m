clear; clc; close all;

% Parameters
m_real = 0.75;
L_real = 1.25;
c_real = 0.15;
g = 9.81;
T_final = 20;
T_samples = [0.05, 0.1, 0.2, 0.5, 1.0];
errors = zeros(length(T_samples), 3);

for i = 1:length(T_samples)
    T_s = T_samples(i);
    t = 0:T_s:T_final;
    N = length(t);
    A0 = 4;
    omega = 2;
    u = A0 * sin(omega * t);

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
    
    errors(i, :) = [abs(m_hat - m_real), abs(L_hat - L_real), abs(c_hat - c_real)];
end

% Plot errors
figure;
plot(T_samples, errors, '-o', 'LineWidth', 2);
hold on;

yline(m_real, '--b', 'm_{real}', 'LineWidth', 1.5);
yline(L_real, '--r', 'L_{real}', 'LineWidth', 1.5);
yline(c_real, '--g', 'c_{real}', 'LineWidth', 1.5);

xlabel('Περίοδος Δειγματοληψίας T_s [sec]');
ylabel('Σφάλμα Εκτίμησης');
legend('Σφάλμα στο m', 'Σφάλμα στο L', 'Σφάλμα στο c', 'm_{real}', 'L_{real}', 'c_{real}');
title('Επίδραση της Περιόδου Δειγματοληψίας στην Εκτίμηση Παραμέτρων');
grid on;
hold off;
