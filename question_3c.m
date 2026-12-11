% Given parameters
L = 70; 
Tamb = 21.29; 
a = 0.95; b = 0.95; 
k_fixed = 2.37;  % Fix k at this value
Phi_val = -18.4; 
h_val = 0.00191;

% Function for the analytic solution (without k as an argument)
f_phi_h = @(x, Phi, h) analytic_solution(x, Phi, h, k_fixed, Tamb, a, b, L);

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
df_dPhi_complex = imag(f_phi_h(x_values, Phi_val + h_complex*1i, h_val)) / h_complex;
df_dh_complex = imag(f_phi_h(x_values, Phi_val, h_val + h_complex*1i)) / h_complex;

% Finite-difference sensitivities
df_dPhi_fd = (f_phi_h(x_values, Phi_val + h_step, h_val) - f_phi_h(x_values, Phi_val - h_step, h_val)) / (2*h_step);
df_dh_fd = (f_phi_h(x_values, Phi_val, h_val + h_step) - f_phi_h(x_values, Phi_val, h_val - h_step)) / (2*h_step);

% Construct the scaled sensitivity matrix S for Phi and h
S = [df_dPhi_complex(:), df_dh_complex(:)];

% Fisher information matrix F
F = S' * S;

% Singular values of the sensitivity matrix S
singular_values = svd(S);

% Eigenvalues of the Fisher information matrix F
eigenvalues = eig(F);

% Display the results
disp('Singular values of the scaled sensitivity matrix S:');
disp(singular_values);

disp('Eigenvalues of the scaled Fisher information matrix F:');
disp(eigenvalues);

% Plot sensitivities for Phi and h 
figure;
plot(x_values, df_dPhi_complex, 'r-', x_values, df_dPhi_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('x (cm)'); ylabel('df/dPhi');
title('Sensitivity of T_s with respect to \Phi (with k fixed)');

% Save the figure as an EPS file
print('phi_sens_fixed', '-depsc');  % Save as EPS for LaTeX inclusion

figure;
plot(x_values, df_dh_complex, 'r-', x_values, df_dh_fd, 'b--');
legend('Complex-step', 'Finite-difference');
xlabel('x (cm)'); ylabel('df/dh');
title('Sensitivity of T_s with respect to h (with k fixed)');

% Save the figure as an EPS file
print('phi_sens_fixed', '-depsc');  % Save as EPS for LaTeX inclusion
