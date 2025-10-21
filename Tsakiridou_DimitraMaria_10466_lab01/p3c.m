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
A0_values = [1, 2, 4, 8, 10];
errors_A0 = zeros(length(A0_values), 3);

for i = 1:length(A0_values)
    A0 = A0_values(i);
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
    
    errors_A0(i, :) = [abs(m_hat - m_real), abs(L_hat - L_real), abs(c_hat - c_real)];
end

% Plot errors
figure;
plot(A0_values, errors_A0, '-o', 'LineWidth', 2);
hold on;

yline(m_real, '--b', 'm_{real}', 'LineWidth', 1.5);
yline(L_real, '--r', 'L_{real}', 'LineWidth', 1.5);
yline(c_real, '--g', 'c_{real}', 'LineWidth', 1.5);

xlabel('Πλάτος Εισόδου A0');
ylabel('Σφάλμα Εκτίμησης');
legend('Σφάλμα στο m', 'Σφάλμα στο L', 'Σφάλμα στο c', 'm_{real}', 'L_{real}', 'c_{real}');
title('Επίδραση του Πλάτους Εισόδου στην Εκτίμηση Παραμέτρων');
grid on;
hold off;
