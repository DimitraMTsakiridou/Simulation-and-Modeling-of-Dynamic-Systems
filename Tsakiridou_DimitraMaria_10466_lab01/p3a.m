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

q = zeros(1, N);
qd = zeros(1, N);
qdd = zeros(1, N);

for k = 2:N
    qdd(k) = (1/(m_real*L_real^2)) * (u(k) - c_real * qd(k-1) - m_real * g * L_real * q(k-1));
    qd(k) = qd(k-1) + qdd(k) * T_s;
    q(k) = q(k-1) + qd(k) * T_s;
end

% Add Gaussian noise
noise_level = 0.05;
q_noisy = q + noise_level * randn(size(q));
qd_noisy = qd + noise_level * randn(size(qd));
qdd_noisy = qdd + noise_level * randn(size(qdd));

X_noisy = [q_noisy' qd_noisy' u'];
Y_noisy = qdd_noisy';
Theta_hat_noisy = (X_noisy' * X_noisy) \ (X_noisy' * Y_noisy);

L_hat_noisy = -g / Theta_hat_noisy(1);
m_hat_noisy = 1 / (Theta_hat_noisy(3) * L_hat_noisy^2);
c_hat_noisy = -Theta_hat_noisy(2) * m_hat_noisy * L_hat_noisy^2;

% Display Results
fprintf('Εκτιμώμενες Τιμές Παραμέτρων με Θόρυβο:\n');
fprintf('L = %.4f m\n', L_hat_noisy);
fprintf('m = %.4f kg\n', m_hat_noisy);
fprintf('c = %.4f Ns/m\n', c_hat_noisy);
