% Heat Equation Parameters
L = 70; Tamb = 21.29; a = 0.95; b = 0.95;
h_val = 0.00191; k_val = 2.37; Phi_val = -18.4;

% Function for the analytic solution
f = @(x, Phi, h, k) analytic_solution(x, Phi, h, k, Tamb, a, b, L);

% Define the analytic_solution function
function Ts = analytic_solution(x, Phi, h, k, Tamb, a, b, L)
    % Compute gamma
    gamma = sqrt(2*(a+b)*h / (a*b*k));
    
    % Compute c1 and c2
    c1 = -(Phi / (k*gamma)) * (exp(gamma*L)*(h + k*gamma)) / (exp(-gamma*L)*(h - k*gamma) + exp(gamma*L)*(h + k*gamma));
    c2 = (Phi / (k*gamma)) + c1;
    
    % Solution for Ts(x)
    Ts = c1 * exp(-gamma*x) + c2 * exp(gamma*x) + Tamb;
end

% Compute sensitivities using complex-step approximation
x_values = linspace(10, L, 15);  % 15 equally spaced points
h = 1e-20;  % Small complex step size

df_dPhi = imag(f(x_values, Phi_val + h*1i, h_val, k_val)) / h;
df_dh = imag(f(x_values, Phi_val, h_val + h*1i, k_val)) / h;
df_dk = imag(f(x_values, Phi_val, h_val, k_val + h*1i)) / h;

% Finite-difference approximation
h_fd = 1e-6;
df_dPhi_fd = (f(x_values, Phi_val + h_fd, h_val, k_val) - f(x_values, Phi_val - h_fd, h_val, k_val)) / (2*h_fd);
df_dh_fd = (f(x_values, Phi_val, h_val + h_fd, k_val) - f(x_values, Phi_val, h_val - h_fd, k_val)) / (2*h_fd);
df_dk_fd = (f(x_values, Phi_val, h_val, k_val + h_fd) - f(x_values, Phi_val, h_val, k_val - h_fd)) / (2*h_fd);

% Plot the sensitivities
figure;
subplot(3,1,1);
plot(x_values, df_dPhi, 'r-', x_values, df_dPhi_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('x'); ylabel('df/dPhi');
title('Sensitivity of T_s with respect to \Phi');

subplot(3,1,2);
plot(x_values, df_dh, 'r-', x_values, df_dh_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('x'); ylabel('df/dh');
title('Sensitivity of T_s with respect to h');

subplot(3,1,3);
plot(x_values, df_dk, 'r-', x_values, df_dk_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('x'); ylabel('df/dk');
title('Sensitivity of T_s with respect to k');