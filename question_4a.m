% Define the parameters
alpha1 = -389.4;
alpha11 = 761.3;
alpha111 = 61.5;

% Define the range of P
P = linspace(-0.8, 0.8, 1000);  % 1000 points for a smooth plot

% Calculate the Helmholtz energy
psi = alpha1 * P.^2 + alpha11 * P.^4 + alpha111 * P.^6;

% Plot the Helmholtz energy
figure;
plot(P, psi, 'LineWidth', 2);
xlabel('Polarization, P');
ylabel('Helmholtz Energy, \psi');
title('Helmholtz Energy as a Function of Polarization');
grid on;

% Save the figure as an EPS file
print('helmholtz_energy', '-depsc');  % Save as EPS for LaTeX inclusion