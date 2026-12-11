% Given nominal values for parameters
alpha1 = -389.4;
alpha11 = 761.3;
alpha111 = 61.5;
theta = [alpha1, alpha11, alpha111];

% Polarization values (17 equally spaced points in [0, 0.8])
P_values = linspace(0, 0.8, 17);

% Preallocate sensitivity matrix S (17 rows for each P value, 3 columns for the parameters)
S = zeros(length(P_values), length(theta));

% Loop over P values to compute the sensitivity matrix
for i = 1:length(P_values)
    P = P_values(i);
    
    % Sensitivity w.r.t. alpha1 (partial derivative of psi w.r.t. alpha1)
    dpsi_dalpha1 = P^2;
    
    % Sensitivity w.r.t. alpha11 (partial derivative of psi w.r.t. alpha11)
    dpsi_dalpha11 = P^4;
    
    % Sensitivity w.r.t. alpha111 (partial derivative of psi w.r.t. alpha111)
    dpsi_dalpha111 = P^6;
    
    % Store the sensitivities in the matrix
    S(i, :) = [dpsi_dalpha1, dpsi_dalpha11, dpsi_dalpha111];
end

% Compute the Fisher information matrix F = S' * S
F = S' * S;

% Compute the singular values of the sensitivity matrix S
singular_values_S = svd(S);

% Compute the eigenvalues of the Fisher information matrix F
eigenvalues_F = eig(F);

% Display the results
disp('Singular values of the scaled sensitivity matrix S:');
disp(singular_values_S);

disp('Eigenvalues of the Fisher information matrix F:');
disp(eigenvalues_F);
