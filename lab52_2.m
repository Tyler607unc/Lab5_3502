%% 2.2
clc
clear

x = readmatrix('lab5_nist_vtec.csv')';
cc = readtable('lab5_gnss_obs.csv');
c1c = table2array(cc);

NIST = load('lab5_gnss.mat','NIST');

pos = lla2ecef_simple(40,-105,0);
lat_true = NIST.NIST.lat;
lon_true = NIST.NIST.lon;
idx = c1c(:,2) == 16;

s = c1c(idx,4:6);

P_obs = c1c(idx,9);

options = optimset('TolX',1e-3,'TolFun',1e-8,'MaxFunEvals',5000,...
    'MaxIter',2000);

theta0 = [pos; 0];

cost_fun = @(theta) sum((vecnorm(s - theta(1:3)',2,2) + theta(4) - P_obs).^2);

tic
[thetasol,fval,exitflag,output] = ...
    fminsearch(cost_fun,theta0,options);
runtime = toc;

pos_sol = thetasol(1:3);

b = thetasol(4);

p_true = NIST.NIST.p_true;

errorecef = pos_sol - p_true;

enucon = enu_matrix(lat_true,lon_true)*errorecef;

error3D = norm(errorecef);

initial_error = norm(pos - p_true);


fprintf('East Error: %.3f m\n',enucon(1));
fprintf('North Error: %.3f m\n',enucon(2));
fprintf('Up Error: %.3f m\n',enucon(3));
fprintf('3D Error: %.3f m\n',error3D);

fprintf('\nClock Bias: %.3f m\n',b);
fprintf('Clock Offset: %.9f seconds\n',b/299792458);

fprintf('Initial Guess Error: %.3f m\n',initial_error);

fprintf('Iterations: %d\n',output.iterations);
fprintf('Function Evaluations: %d\n',output.funcCount);
fprintf('Runtime: %.6f seconds\n',runtime);
fprintf('Final Cost: %.6f\n',fval);


fprintf('Total error in ENU coordinates is %d\n',norm(enucon))
fprintf(' error in ENU %d\n',enucon(1))
fprintf('Y error in ENU %d\n',enucon(2))
fprintf('Z error in ENU %d\n',enucon(3))