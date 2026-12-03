clc;

rows = abs(obs.t_hr - 16) < 1e-6;

sats = [obs.SatX(rows), obs.SatY(rows), obs.SatZ(rows)];
P = obs.C1C_corr(rows);                                  
noIono = @(sats, p) zeros(size(sats, 1), 1);

% Evaluate the cost
b = 0;
theta = [NIST.p_true(:); b];
J = gps_cost(theta, sats, P, noIono)



