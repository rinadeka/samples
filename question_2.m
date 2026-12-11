% SIR Model Parameters
S0 = 900; I0 = 100; R0 = 0; N = 1000;
params = [0.2, 0.1, 0.15, 0.6];  % gamma, k, delta, r
tf = 5; dt = 0.01;
t_data = 0:dt:tf;
Y0 = [S0; I0; R0];

% Solve the ODE using ode45
ode_options = odeset('RelTol', 1e-6);
[t,Y] = ode45(@SIR_rhs, t_data, Y0, ode_options, params);

% Define the SIR_rhs function
function dy = SIR_rhs(t, y, params)
    N = 1000;
    gamma = params(1);
    k = params(2);
    delta = params(3);
    r = params(4);
    S = y(1);
    I = y(2);
    R = y(3);
    dy = [delta*N - delta*S - gamma*k*I*S;
          gamma*k*I*S - (r + delta)*I;
          r*I - delta*R];
end

% Plot the results
figure;
plot(t, Y(:,1), 'b', 'LineWidth', 2); hold on;
plot(t, Y(:,2), 'r', 'LineWidth', 2);
plot(t, Y(:,3), 'g', 'LineWidth', 2);
legend('Susceptible', 'Infected', 'Recovered');
xlabel('Time');
ylabel('Population');
title('SIR Model Simulation');
