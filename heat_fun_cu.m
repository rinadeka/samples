function J = heat_fun_cu(q, a, b, L, k_cu, u_amb_cu)

  global data_cu xdata

  h = q(1);  % Heat transfer coefficient
  Q = q(2);  % Heat source/sink term

  %
  % Construct constants and solution for the copper rod
  %
  gamma_cu = sqrt(2 * (a + b) * h / (a * b * k_cu));  % Calculate gamma for copper
  f1_cu = exp(gamma_cu * L) * (h + k_cu * gamma_cu);
  f2_cu = exp(-gamma_cu * L) * (h - k_cu * gamma_cu);
  f3_cu = f1_cu / (f2_cu + f1_cu);
  
  % Coefficients for temperature distribution along the rod
  c1_cu = -Q * f3_cu / (k_cu * gamma_cu);
  c2_cu = Q / (k_cu * gamma_cu) + c1_cu;

  % Temperature profile
  uvals_cu = c1_cu * exp(-gamma_cu * xdata) + c2_cu * exp(gamma_cu * xdata) + u_amb_cu;

  % Residuals: difference between measured data and model-predicted values
  res_cu = data_cu - uvals_cu;

  % Objective function to minimize (sum of squared residuals)
  J = res_cu * res_cu';

end
