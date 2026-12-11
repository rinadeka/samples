% Given parameters
L = 70; 
Tamb = 21.29; 
a = 0.95; b = 0.95; 
h_val = 0.00191; 
k_val = 2.37; 
Phi_val = -18.4;

% Function for the analytic solution
f = @(x, Phi, h, k) analytic_solution(x, Phi, h, k, Tamb, a, b, L);

% Define the analytic solution function
function Ts = analytic_solution(x, Phi, h, k, Tamb, a, b, L)
    % Compute gamma
    gamma = sqrt(2*(a+b)*h / (a*b*k));
    
    % Compute c1 and c2
    c1 = -(Phi / (k*gamma)) * (exp(gamma*L)*(h + k*gamma)) / (exp(-gamma*L)*(h - k*gamma) + exp(gamma*L)*(h + k*gamma));
    c2 = (Phi / (k*gamma)) + c1;
    
    % Solution for Ts(x)
    Ts = c1 * exp(-gamma*x) + c2 * exp(gamma*x) + Tamb;
end

% Spatial points
x_values = 10:4:70;  % 15 equally spaced points

% Step size for finite-difference and complex-step
h_step = 1e-6;  % For finite-difference
h_complex = 1e-20;  % For complex-step

% Complex-step sensitivities
df_dPhi_complex = imag(f(x_values, Phi_val + h_complex*1i, h_val, k_val)) / h_complex;
df_dh_complex = imag(f(x_values, Phi_val, h_val + h_complex*1i, k_val)) / h_complex;
df_dk_complex = imag(f(x_values, Phi_val, h_val, k_val + h_complex*1i)) / h_complex;

% Finite-difference sensitivities
df_dPhi_fd = (f(x_values, Phi_val + h_step, h_val, k_val) - f(x_values, Phi_val - h_step, h_val, k_val)) / (2*h_step);
df_dh_fd = (f(x_values, Phi_val, h_val + h_step, k_val) - f(x_values, Phi_val, h_val - h_step, k_val)) / (2*h_step);
df_dk_fd = (f(x_values, Phi_val, h_val, k_val + h_step) - f(x_values, Phi_val, h_val, k_val - h_step)) / (2*h_step);

% Plot sensitivities for Phi
figure;
plot(x_values, df_dPhi_complex, 'r-', x_values, df_dPhi_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('x (cm)'); ylabel('df/dPhi');
title('Sensitivity of T_s with respect to \Phi');

% Save the figure as an EPS file
print('phi_sens', '-depsc');  % Save as EPS for LaTeX inclusion

% Plot sensitivities for h
figure;
plot(x_values, df_dh_complex, 'r-', x_values, df_dh_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('x (cm)'); ylabel('df/dh');
title('Sensitivity of T_s with respect to h');

% Save the figure as an EPS file
print('h_sens', '-depsc');  % Save as EPS for LaTeX inclusion


% Plot sensitivities for k
figure;
plot(x_values, df_dk_complex, 'r-', x_values, df_dk_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('x (cm)'); ylabel('df/dk');
title('Sensitivity of T_s with respect to k');

% Save the figure as an EPS file
print('k_sens', '-depsc');  % Save as EPS for LaTeX inclusion
