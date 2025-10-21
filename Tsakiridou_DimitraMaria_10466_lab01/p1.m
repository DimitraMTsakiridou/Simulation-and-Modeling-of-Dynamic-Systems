clc; clear; close all;

% Parameters
m = 0.75; 
L = 1.25; 
c = 0.15; 
g = 9.81;
A0 = 4; 
omega = 2;
Tsim = 20;
x0 = [0; 0];
tspan = [0 Tsim];

% Input function
u_func = @(t) A0 * sin(omega * t);

% ODE System
odefun = @(t, x) [x(2); -g/L*x(1) - c/(m*L^2)*x(2) + 1/(m*L^2)*u_func(t)];
[t, x] = ode45(odefun, tspan, x0);

% Plot results
figure;
subplot(2,1,1);
plot(t, x(:,1), 'b', 'LineWidth', 1.5);
xlabel('Χρόνος [s]'); ylabel('q(t) [rad]');
title('Γωνιακή Απόκλιση q(t)');
grid on;

subplot(2,1,2);
plot(t, x(:,2), 'r', 'LineWidth', 1.5);
xlabel('Χρόνος [s]'); ylabel('dq/dt [rad/s]');
title('Ταχύτητα q̇(t)');
grid on;
