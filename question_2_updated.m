% Parameters and Initial Conditions
S0 = 900; I0 = 100; R0 = 0; N = 1000;
params = [0.2, 0.1, 0.15, 0.6];  % [gamma, k, delta, r]

% Time vector
tf = 5;  % Final time
dt = 0.01;  % Time step
t_data = 0:dt:tf;  % Time vector (51 equally spaced time points)

% Initial conditions for ODE solver
Y0 = [S0; I0; R0];

% ODE solver options
ode_options = odeset('RelTol', 1e-6);

% Solve the ODEs using ode45
[t, Y] = ode45(@SIR_rhs, t_data, Y0, ode_options, params);

% Function for the right-hand side of the SIR model
function dy = SIR_rhs(~, y, params)
    N = 1000;  % Total population size
    gamma = params(1);
    k = params(2);
    delta = params(3);
    r = params(4);

    % SIR model equations
    dS = delta * N - delta * y(1) - gamma * k * y(2) * y(1);
    dI = gamma * k * y(2) * y(1) - (r + delta) * y(2);
    dR = r * y(2) - delta * y(3);
    
    dy = [dS; dI; dR];  % Return derivatives
end

% Extract the recovered population (R) over time
R_t = Y(:, 3);

% Plot results
figure;
plot(t, Y(:, 1), 'b', 'LineWidth', 2); hold on;
plot(t, Y(:, 2), 'r', 'LineWidth', 2);
plot(t, Y(:, 3), 'g', 'LineWidth', 2);
legend('Susceptible', 'Infected', 'Recovered');
xlabel('Time');
ylabel('Population');
title('SIR Model Simulation');

% Save the figure as an EPS file
print('sir_simulation', '-depsc');  % Save as EPS for LaTeX inclusion

% Plot the recovered individuals R(t)
figure;
plot(t, R_t, 'g', 'LineWidth', 2);
xlabel('Time');
ylabel('Recovered Individuals R(t)');
title('Recovered Individuals Over Time');

% Save the figure as an EPS file
print('recovered_population', '-depsc');  % Save as EPS for LaTeX inclusion
