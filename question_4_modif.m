% Helmholtz Energy Parameters
alpha1 = -389.4; alpha11 = 761.3; alpha111 = 61.5;
P = linspace(-0.8, 0.8, 100);  % Polarization values

% Helmholtz energy function
psi = alpha1 * P.^2 + alpha11 * P.^4 + alpha111 * P.^6;

% Plot Helmholtz energy
figure;
plot(P, psi, 'r', 'LineWidth', 3);
xlabel('Polarization P');
ylabel('Helmholtz Energy \psi');
title('Helmholtz Energy Function');
grid on;

% ----- MORRIS SCREENING -----

num_samples = 50;  % Number of samples
delta = 1/20;      % Step size for forward differences

% Parameter ranges (20% perturbation from nominal values)
alpha1_range = [0.8*alpha1, 1.2*alpha1];
alpha11_range = [0.8*alpha11, 1.2*alpha11];
alpha111_range = [0.8*alpha111, 1.2*alpha111];

% Random sampling of parameters
samples_alpha1 = alpha1_range(1) + (alpha1_range(2) - alpha1_range(1)) * rand(num_samples, 1);
samples_alpha11 = alpha11_range(1) + (alpha11_range(2) - alpha11_range(1)) * rand(num_samples, 1);
samples_alpha111 = alpha111_range(1) + (alpha111_range(2) - alpha111_range(1)) * rand(num_samples, 1);

% Function to compute the response y (integral of psi over P from 0 to 0.8)
response_y = @(alpha1, alpha11, alpha111) integral(@(P) (alpha1*P.^2 + alpha11*P.^4 + alpha111*P.^6), 0, 0.8);

% Compute elementary effects (Morris Screening)
mu_star = zeros(3, 1);  % Average absolute elementary effects
sigma2 = zeros(3, 1);   % Variance of elementary effects

for i = 1:num_samples
    % Sample parameter sets
    theta_base = [samples_alpha1(i), samples_alpha11(i), samples_alpha111(i)];
    
    % Baseline response
    y_base = response_y(theta_base(1), theta_base(2), theta_base(3));
    
    % Compute elementary effects for each parameter
    % Perturb alpha1
    y_alpha1 = response_y(theta_base(1) + delta, theta_base(2), theta_base(3));
    ee_alpha1 = (y_alpha1 - y_base) / delta;
    
    % Perturb alpha11
    y_alpha11 = response_y(theta_base(1), theta_base(2) + delta, theta_base(3));
    ee_alpha11 = (y_alpha11 - y_base) / delta;
    
    % Perturb alpha111
    y_alpha111 = response_y(theta_base(1), theta_base(2), theta_base(3) + delta);
    ee_alpha111 = (y_alpha111 - y_base) / delta;
    
    % Update average absolute elementary effects
    mu_star = mu_star + abs([ee_alpha1; ee_alpha11; ee_alpha111]);
    
    % Update variance of elementary effects
    sigma2 = sigma2 + ([ee_alpha1; ee_alpha11; ee_alpha111] - mu_star).^2;
end

% Finalize results
mu_star = mu_star / num_samples;
sigma2 = sigma2 / num_samples;

% Display results
disp('Morris Screening Results:');
disp(['mu_star for alpha1: ', num2str(mu_star(1))]);
disp(['mu_star for alpha11: ', num2str(mu_star(2))]);
disp(['mu_star for alpha111: ', num2str(mu_star(3))]);

disp(['sigma^2 for alpha1: ', num2str(sigma2(1))]);
disp(['sigma^2 for alpha11: ', num2str(sigma2(2))]);
disp(['sigma^2 for alpha111: ', num2str(sigma2(3))]);

% ----- SALTELLI SOBOL ANALYSIS -----

sobol_samples = 1000;
num_params = 3;
qmc_sampler = sobolset(num_params);
qmc_sampler = scramble(qmc_sampler, 'MatousekAffineOwen');
A = net(qmc_sampler, sobol_samples);
B = net(qmc_sampler, sobol_samples);

% Scale to parameter ranges
A(:,1) = alpha1_range(1) + (alpha1_range(2) - alpha1_range(1)) * A(:,1);
A(:,2) = alpha11_range(1) + (alpha11_range(2) - alpha11_range(1)) * A(:,2);
A(:,3) = alpha111_range(1) + (alpha111_range(2) - alpha111_range(1)) * A(:,3);

B(:,1) = alpha1_range(1) + (alpha1_range(2) - alpha1_range(1)) * B(:,1);
B(:,2) = alpha11_range(1) + (alpha11_range(2) - alpha11_range(1)) * B(:,2);
B(:,3) = alpha111_range(1) + (alpha111_range(2) - alpha111_range(1)) * B(:,3);

% Function evaluations
fA = zeros(sobol_samples, 1);
fB = zeros(sobol_samples, 1);
for i = 1:sobol_samples
    fA(i) = response_y(A(i,1), A(i,2), A(i,3));
    fB(i) = response_y(B(i,1), B(i,2), B(i,3));
end

fA_B = zeros(sobol_samples, num_params);
for j = 1:num_params
    ABi = A;
    ABi(:,j) = B(:,j);
    for i = 1:sobol_samples
        fA_B(i,j) = response_y(ABi(i,1), ABi(i,2), ABi(i,3));
    end
end

V = var(fA);
S1 = zeros(1, num_params);
ST = zeros(1, num_params);
for j = 1:num_params
    S1(j) = mean(fA .* (fA_B(:,j) - fB)) / V;
    ST(j) = 1 - (mean(fB .* (fA_B(:,j) - fA)) / V);
end

disp('Sobol Sensitivity Indices using Saltelli method:');
for j = 1:num_params
    disp(['S1 for parameter ', num2str(j), ': ', num2str(S1(j))]);
    disp(['ST for parameter ', num2str(j), ': ', num2str(ST(j))]);
end
