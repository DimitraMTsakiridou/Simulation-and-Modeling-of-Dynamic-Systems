%% Θέμα 2(α) - Ελεγκτής ανάδρασης για μη-γραμμικό σύστημα roll angle
clear; clc; close all;

%% Πραγματικές παράμετροι συστήματος
a1 = 1.315;    a2 = 0.725;     a3 = 0.225;    b = 1.175;
rd_bar = pi/10;  
tspan = [0 20]; 

%% Ορισμός επιθυμητής τροχιάς rd(t) (από 0 → rd_bar → 0 σε 20 sec)
rd = @(t) (t <= 10) .* (rd_bar * sin(pi*t/20)) + ...
          (t > 10)  .* (rd_bar * sin(pi*(20-t)/20));

%% Παράμετροι ελεγκτή 
k1 = 5;          k2 = 5;        % Κέρδη ελεγκτή
phi0 = 10;       phi_inf = 0.01; % Όρια για φ(t)
lambda = 0.5;    rho = 10;      % Παράμετροι σύγκλισης

% Συνάρτηση μετασχηματισμού T(z) = ln((1+z)/(1-z))
T = @(z) log((1 + z) ./ (1 - z));

% Συνάρτηση φ(t) = (φ0 - φ∞)e^(-λt) + φ∞
phi = @(t) (phi0 - phi_inf) * exp(-lambda*t) + phi_inf;

%% Συνάρτηση ελεγκτή (εξισώσεις 3a, 3b)
u_controller = @(t, r, r_dot) ...
    -k2 * T( (r_dot - (-k1 * T( (r - rd(t)) / phi(t) ))) / rho );

%% Προσομοίωση συστήματος κλειστού βρόχου (d(t) = 0)
odefun = @(t, r) [r(2); 
                 -a1*r(2) - a2*sin(r(1)) + a3*r(2)^2 * sin(2*r(1)) + ...
                 b * u_controller(t, r(1), r(2))];

r0 = [0; 0]; 
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-9);
[t, r] = ode45(odefun, tspan, r0, options);

%% Υπολογισμός σφάλματος e(t) = r(t) - rd(t)
e = r(:,1) - arrayfun(rd, t);

%% Γραφική παράσταση 
figure;
plot(t, r(:,1), 'b-', 'LineWidth', 2); hold on;
plot(t, arrayfun(rd, t), 'r--', 'LineWidth', 2);
xlabel('Χρόνος [sec]', 'FontSize', 12);
ylabel('Γωνία [rad]', 'FontSize', 12);
title('Σύγκριση Πραγματικής και Επιθυμητής Γωνίας Roll', 'FontSize', 14);
legend('Πραγματική r(t)', 'Επιθυμητή r_d(t)', 'Location', 'northeast');
grid on;
set(gca, 'FontSize', 12);  

figure;
subplot(2,1,1);
plot(t, e, 'k', 'LineWidth', 1.5);
xlabel('Χρόνος [sec]'); ylabel('Σφάλμα [rad]');
title('Σφάλμα Παρακολούθησης e(t) = r(t) - r_d(t)');
grid on;

subplot(2,1,2);
u = arrayfun(@(i) u_controller(t(i), r(i,1), r(i,2)), 1:length(t));
plot(t, u, 'm', 'LineWidth', 1.5);
xlabel('Χρόνος [sec]'); ylabel('Είσοδος u(t)');
title('Ροπή Ελέγχου');
grid on;

fprintf('=== Αποτελέσματα Ελέγχου ===\n');
fprintf('Μέγιστο απόλυτο σφάλμα: %.4f rad\n', max(abs(e)));
fprintf('Σφάλμα σε t=20 sec: %.4f rad\n', e(end));