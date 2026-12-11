% Define the Helmholtz energy function
function psi_val = psi_helmholtz(P, theta)
    alpha1 = theta(1);
    alpha11 = theta(2);
    alpha111 = theta(3);
    psi_val = alpha1 * P^2 + alpha11 * P^4 + alpha111 * P^6;
end

% Define the scalar response y(theta)
function y_val = y_response(theta)
    P_values = linspace(0, 0.8, 100);  % 100 points between 0 and 0.8
    y_val = trapz(P_values, arrayfun(@(P) psi_helmholtz(P, theta), P_values));
end

% Morris Screening with forward differences
r = 50;  % Number of runs
Delta = 1/20;  % Step size
theta_nominal = [-389.4, 761.3, 61.5];  % Nominal values of theta

mu_star = zeros(1, 3);  % Mean absolute effect
sigma_sq = zeros(1, 3);  % Variance of the effects

for param_idx = 1:3
    effects = zeros(1, r);  % Store the effects for this parameter
    for i = 1:r
        % Perturb the parameter
        theta_perturbed = theta_nominal;
        theta_perturbed(param_idx) = theta_perturbed(param_idx) + Delta;
        
        % Compute the forward difference effect
        effect = (y_response(theta_perturbed) - y_response(theta_nominal)) / Delta;
        effects(i) = effect;
    end
    % Compute mean absolute effect (mu_star) and variance (sigma_sq)
    mu_star(param_idx) = mean(abs(effects));
    sigma_sq(param_idx) = var(effects);
end

% Display results
fprintf('Morris Screening Results:\n');
for param_idx = 1:3
    fprintf('mu_star for alpha%d: %.5f\n', param_idx, mu_star(param_idx));
    fprintf('sigma^2 for alpha%d: %.5f\n', param_idx, sigma_sq(param_idx));
end

% Analytical derivative check
syms P alpha1 alpha11 alpha111
psi_sym = alpha1 * P^2 + alpha11 * P^4 + alpha111 * P^6;
y_sym = int(psi_sym, P, 0, 0.8);

dy_dalpha1 = diff(y_sym, alpha1);
dy_dalpha11 = diff(y_sym, alpha11);
dy_dalpha111 = diff(y_sym, alpha111);

fprintf('Analytical derivatives:\n');
fprintf('dy/dalpha1: %s\n', char(dy_dalpha1));
fprintf('dy/dalpha11: %s\n', char(dy_dalpha11));
fprintf('dy/dalpha111: %s\n', char(dy_dalpha111));
