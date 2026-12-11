% Parameters and Initial Conditions
K = 20.5; 
C = 1.5;
z0 = 2; dz0 = -C;  % Initial conditions z(0) = 2, dz/dt(0) = -C
t = linspace(0, 5, 100);  % Time vector

% Define small steps for complex and finite differences
h = 1e-20;  % Small step size for complex-step
h_fd = 1e-6;  % Step size for finite-difference

% Define function for z(t) (solving second-order ODE)
% z'' + C z' + K z = 0
spring_model = @(t, K, C) z_solution(t, K, C, z0, dz0);

% Analytical Solutions for sensitivities
analytical_dz_dK = @(t, K, C) exp(-C*t/2) .* (-2*t ./ sqrt(4*K - C^2)) .* ...
                     sin(sqrt(K - C^2/4) * t);
analytical_dz_dC = @(t, K, C) exp(-C*t/2) .* ...
                     (t .* cos(sqrt(K - C^2/4) * t) - C*t ./ sqrt(4*K - C^2)) .* ...
                     sin(sqrt(K - C^2/4) * t);

% Complex-step approximation for sensitivity wrt K
dz_dK_complex = imag(spring_model(t, K + h*1i, C)) / h;

% Complex-step approximation for sensitivity wrt C
dz_dC_complex = imag(spring_model(t, K, C + h*1i)) / h;

% Finite-difference approximation for sensitivity wrt K
dz_dK_fd = (spring_model(t, K + h_fd, C) - spring_model(t, K - h_fd, C)) / (2 * h_fd);

% Finite-difference approximation for sensitivity wrt C
dz_dC_fd = (spring_model(t, K, C + h_fd) - spring_model(t, K, C - h_fd)) / (2 * h_fd);

% Plot the results

% Plot Sensitivity of z(t) with respect to K
figure;
plot(t, dz_dK_complex, 'r-', t, dz_dK_fd, 'b--', t, analytical_dz_dK(t, K, C), 'k-.');
legend('Complex-step', 'Finite-difference', 'Analytic');
xlabel('Time t'); ylabel('dz/dK');
title('Sensitivity of z(t) with respect to K');
% Save the figure as an EPS file
print('sensitivity_K', '-depsc');  % Save as EPS for LaTeX inclusion

% Plot Sensitivity of z(t) with respect to C
figure;
plot(t, dz_dC_complex, 'r-', t, dz_dC_fd, 'b--', t, analytical_dz_dC(t, K, C), 'k-.');
legend('Complex-step', 'Finite-difference', 'Analytic');
xlabel('Time t'); ylabel('dz/dC');
title('Sensitivity of z(t) with respect to C');
% Save the figure as an EPS file
print('sensitivity_C', '-depsc');  % Save as EPS for LaTeX inclusion


% Function to compute the solution for z(t)
function z = z_solution(t, K, C, z0, dz0)
    % Define the constants for the solution
    omega = sqrt(K - (C^2)/4);
    A = z0;
    B = (dz0 + (C/2) * z0) / omega;
    
    % Solution to the second-order ODE
    z = exp(-C*t/2) .* (A * cos(omega*t) + B * sin(omega*t));
end