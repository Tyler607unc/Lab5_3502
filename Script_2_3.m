clc;
clear;
close all

%% a)
x = readmatrix('lab5_nist_vtec.csv');
[parameters, r2] = linear_regression2(x(:,1),x(:,2));
a1 = parameters(1);
a0 = parameters(2);
mtec = a1 * 16 + a0;

%% b)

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

b0 = thetasol(4);
theta02 = [pos; b0];

I = @(sats, p) iono_delay(elevation_deg(sats,p), mtec);
cost_fun_corr = @(theta) mean((vecnorm(s - theta(1:3)',2,2) + theta(4) + I(s, theta(1:3)) - P_obs).^2);
thetasol_corr = fminsearch(cost_fun_corr, theta02, options);

%% c)

pos_sol = thetasol_corr(1:3);

p_true = NIST.NIST.p_true;

errorecef =  pos_sol - p_true;

enucon = enu_matrix(lat_true,lon_true) * errorecef;

error3D = norm(errorecef);

fprintf('East Error: %.3f m\n',enucon(1));
fprintf('North Error: %.3f m\n',enucon(2));
fprintf('Up Error: %.3f m\n',enucon(3));
fprintf('3D Error: %.3f m\n',error3D);

%% d)

b = thetasol_corr(4);
fprintf('\nClock Bias: %.3f m\n',b);

%% e)

[lat_final,lon_final,h] = ecef2lla_simple(pos_sol);

fprintf('Final Latitude: %.6f deg\n',lat_final);
fprintf('Final Longitude: %.6f deg\n',lon_final);
fprintf('Final Height: %.3f m\n',h);




