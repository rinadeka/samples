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
    gamma = sqrt(2*(a+b)*h / (a*b*k));
    c1 = -(Phi / (k*gamma)) * (exp(gamma*L)*(h + k*gamma)) / (exp(-gamma*L)*(h - k*gamma) + exp(gamma*L)*(h + k*gamma));
    c2 = (Phi / (k*gamma)) + c1;
    Ts = c1 * exp(-gamma*x) + c2 * exp(gamma*x) + Tamb;
end

% Spatial points
x_values = 10:4:70;  % 15 equally spaced points

% Complex-step approximation
h_complex = 1e-20;  % Small step for complex-step

% Compute sensitivities with respect to Phi, h, and k
df_dPhi = imag(f(x_values, Phi_val + h_complex*1i, h_val, k_val)) / h_complex;
df_dh = imag(f(x_values, Phi_val, h_val + h_complex*1i, k_val)) / h_complex;
df_dk = imag(f(x_values, Phi_val, h_val, k_val + h_complex*1i)) / h_complex;

% Construct the scaled sensitivity matrix S
S = [df_dPhi(:), df_dh(:), df_dk(:)];

% Compute the scaled Fisher information matrix F
F = S' * S;

% Compute singular values of S
singular_values = svd(S);

% Compute eigenvalues of F
eigenvalues = eig(F);

% Display results
disp('Singular values of the scaled sensitivity matrix S:');
disp(singular_values);

disp('Eigenvalues of the scaled Fisher information matrix F:');
disp(eigenvalues);

% Interpretation of singular values and eigenvalues
if all(singular_values > 0)
    disp('The singular values indicate the parameters are locally identifiable.');
else
    disp('The singular values indicate potential parameter unidentifiability.');
end

if all(eigenvalues > 0)
    disp('The eigenvalues confirm that the Fisher information matrix is positive definite.');
else
    disp('The Fisher information matrix has zero or negative eigenvalues, indicating non-identifiability.');
end
