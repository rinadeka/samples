% Spring Model Parameters
K = 20.5;
C = 1.5;
t = linspace(0, 5, 100);  % Time vector

% Spring Model Equation z(t)
z = @(K, C, t) exp(-C*t/2) .* cos(sqrt(K - C^2/4) * t);

% Complex-step approximation for sensitivities
h = 1e-20;  % Small step size for complex step

% Sensitivity with respect to K and C
dz_dK = imag(z(K + h*1i, C, t)) / h;
dz_dC = imag(z(K, C + h*1i, t)) / h;

% Finite-difference approximation for sensitivities
h_fd = 1e-6;  % Step size for finite difference
dz_dK_fd = (z(K + h_fd, C, t) - z(K - h_fd, C, t)) / (2*h_fd);
dz_dC_fd = (z(K, C + h_fd, t) - z(K, C - h_fd, t)) / (2*h_fd);

% Plotting the sensitivities
figure;
subplot(2,1,1);
plot(t, dz_dK, 'r-', t, dz_dK_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('Time');
ylabel('dz/dK');

subplot(2,1,2);
plot(t, dz_dC, 'r-', t, dz_dC_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('Time');
ylabel('dz/dC');
