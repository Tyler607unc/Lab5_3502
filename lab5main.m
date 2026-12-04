%%

clc; clear; close all;

load('lab5_gnss.mat');
load('lab5_nist_vtec.mat');

t_vtec = nist_vtec.t_hr(:);
vtec = nist_vtec.vtec(:);
f1 = consts.f1;

tol = 1e-6;
inWindow = t_vtec >= 14 - tol & t_vtec <= 18 + tol;

%% 1.1
figure('Name', 'Task 1.1');
plot(t_vtec, vtec, 'LineWidth', 1.5);
xline(14, '--r', '14 UTC');
xline(18, '--r', '18 UTC');
grid on;
xlim([0 24]);
xlabel('Time (hr UTC)');
ylabel('VTEC (TECU)');
title('Task 1.1: VTEC at NIST over the Full Day');
subtitle('Fitting window: 14-18 hr UTC (8-12 local)');

%% 1.3
x1 = [0, 1, 2, 3, 4; 1, 3, 5, 7, 9];
[r2_test1, line1] = Linear_Regression(x1);
assert(abs(r2_test1 - 1) < 1e-8, 'Test 1 failed: r^2 should be 1');
assert(max(abs(line1(2,:) - (2*x1(1,:) + 1))) < 1e-8, ...
    'Test 1 failed: fit should be y = 2x + 1');

x2 = [0, 1, 2, 3; 1, 0, 3, 2];
[r2_test2, line2] = Linear_Regression(x2);
assert(abs(r2_test2 - 0.36) < 1e-8, 'Test 2 failed: r^2 should be 0.36');
assert(max(abs(line2(2,:) - (0.6*x2(1,:) + 0.6))) < 1e-8, ...
    'Test 2 failed: fit should be y = 0.6x + 0.6');

fprintf('\nTask 1.3: both regression tests passed\n');

%% 1.5
[parameters, r2_window] = linear_regression2(t_vtec(inWindow), vtec(inWindow));
a0 = parameters(1);
a1 = parameters(2);
tecModel = @(t) a1*t + a0;

vtecFit = tecModel(t_vtec);
rmse_window = sqrt(mean((vtec(inWindow) - vtecFit(inWindow)).^2));
r2_all = 1 - sum((vtec - vtecFit).^2) / sum((vtec - mean(vtec)).^2);
rmse_all = sqrt(mean((vtec - vtecFit).^2));

fprintf('\nTask 1.5: TEC model fit (14-18 hr UTC)\n');
fprintf('  a0 = %.4f TECU\n', a0);
fprintf('  a1 = %.4f TECU/hr\n', a1);
fprintf('  Window:   r^2 = %.4f, RMSE = %.4f TECU\n', r2_window, rmse_window);
fprintf('  Full day: r^2 = %.4f, RMSE = %.4f TECU\n', r2_all, rmse_all);

figure('Name', 'Task 1.5');
plot(t_vtec, vtec, 'o', 'MarkerSize', 4);
hold on;
tLine = linspace(0, 24, 200);
plot(tLine, tecModel(tLine), 'LineWidth', 2);
xline(14, '--r');
xline(18, '--r');
yline(0, 'k');
hold off;
grid on;
xlim([0 24]);
xlabel('Time (hr UTC)');
ylabel('VTEC (TECU)');
title('Task 1.5: Linear TEC Model Fit on 14-18 hr UTC');
legend('GloTEC VTEC data', sprintf('Fit: VTEC = %.3f t %+.2f', a1, a0), ...
    'Location', 'northwest');

%% 1.7
K = 40.3e16 / f1^2;
fprintf('\nTask 1.7a: K = %.4f m/TECU\n', K);

elevations = 10:0.5:90;
fitTimes = [14, 16, 18];

figure('Name', 'Task 1.7');
hold on;
for k = 1:numel(fitTimes)
    vtecAtTime = tecModel(fitTimes(k));
    plot(elevations, iono_delay(elevations, vtecAtTime), 'LineWidth', 2);
    fprintf('  %d:00 UTC: VTEC = %.2f TECU, delay at 10 deg = %.2f m, at 90 deg = %.2f m\n', ...
        fitTimes(k), vtecAtTime, iono_delay(10, vtecAtTime), iono_delay(90, vtecAtTime));
end
hold off;
grid on;
xlabel('Elevation Angle (deg)');
ylabel('L1 Ionospheric Delay (m)');
title('Task 1.7: Ionospheric Delay vs Elevation');
legend('14:00 UTC', '16:00 UTC', '18:00 UTC');

%% Week 2 setup
p_true = NIST.p_true(:);
E = enu_matrix(NIST.lat, NIST.lon);

p0 = lla2ecef_simple(40, -105, 0);
b0 = 100;
theta0 = [p0(:); b0];

options = optimset('TolX', 1e-3, 'TolFun', 1e-8, ...
    'MaxFunEvals', 5000, 'MaxIter', 2000);

noIono = @(sats, p) zeros(size(sats, 1), 1);

%% 2.2
[sats, P] = get_epoch(obs, 16);

tic;
[theta22, J22, ~, output22] = fminsearch(@(th) gps_cost(th, sats, P, noIono), ...
    theta0, options);
runtime22 = toc;

enu22 = E * (theta22(1:3) - p_true);

fprintf('\nTask 2.2: 16:00 UTC, no correction\n');
fprintf('  East = %.3f m, North = %.3f m, Up = %.3f m, 3D = %.3f m\n', ...
    enu22, norm(enu22));
fprintf('  Clock offset b = %.3f m (%.3e s)\n', theta22(4), theta22(4)/consts.c);
fprintf('  Iterations = %d, Function evaluations = %d\n', ...
    output22.iterations, output22.funcCount);
fprintf('  Run time = %.4f s, Final cost J = %.4f m^2\n', runtime22, J22);
fprintf('  Initial guess distance from truth = %.1f m\n', norm(p0(:) - p_true));

%% 2.3
tec16 = tecModel(16);
tecIono16 = @(sats, p) iono_delay(elevation_deg(sats, p), tec16);

theta23 = fminsearch(@(th) gps_cost(th, sats, P, tecIono16), theta0, options);
enu23 = E * (theta23(1:3) - p_true);

fprintf('\nTask 2.3: 16:00 UTC, TEC corrected (VTEC = %.2f TECU)\n', tec16);
compare23 = table([enu22(1); enu23(1)], [enu22(2); enu23(2)], ...
    [enu22(3); enu23(3)], [norm(enu22); norm(enu23)], [theta22(4); theta23(4)], ...
    'VariableNames', {'East_m', 'North_m', 'Up_m', 'ThreeD_m', 'ClockOffset_m'}, ...
    'RowNames', {'No correction', 'TEC corrected'});
disp(compare23);

[lat23, lon23, h23] = ecef2lla_simple(theta23(1:3));
fprintf('  Corrected position: lat = %.6f deg, lon = %.6f deg, h = %.2f m\n', ...
    lat23, lon23, h23);

%% 2.4
epochTimes = unique(obs.t_hr);
winTimes = epochTimes(epochTimes >= 14 - tol & epochTimes <= 18 + tol);
nEpochs = numel(winTimes);

errNo = zeros(nEpochs, 3);
errTec = zeros(nEpochs, 3);

for k = 1:nEpochs
    t = winTimes(k);
    [sats, P] = get_epoch(obs, t);
    tecNow = tecModel(t);
    tecIono = @(sats, p) iono_delay(elevation_deg(sats, p), tecNow);

    thetaNo = fminsearch(@(th) gps_cost(th, sats, P, noIono), theta0, options);
    thetaTec = fminsearch(@(th) gps_cost(th, sats, P, tecIono), theta0, options);

    errNo(k, :) = (E * (thetaNo(1:3) - p_true))';
    errTec(k, :) = (E * (thetaTec(1:3) - p_true))';
end

names = {'East', 'North', 'Up'};
figure('Name', 'Task 2.4');
for c = 1:3
    subplot(3, 1, c);
    plot(winTimes, errNo(:, c), 'o-', winTimes, errTec(:, c), 's-');
    grid on;
    ylabel([names{c} ' Error (m)']);
    legend('No Correction', 'TEC Corrected', 'Location', 'best');
end
xlabel('Time (hr UTC)');
sgtitle('Task 2.4: Position Error vs NIST, 14-18 hr UTC');

rmsH = @(e) sqrt(mean(e(:,1).^2 + e(:,2).^2));
rmsV = @(e) sqrt(mean(e(:,3).^2));
rms3D = @(e) sqrt(mean(sum(e.^2, 2)));

fprintf('\nTask 2.4: RMS errors over %d epochs (14-18 hr UTC)\n', nEpochs);
rmsTable = table([rmsH(errNo); rmsH(errTec)], [rmsV(errNo); rmsV(errTec)], ...
    [rms3D(errNo); rms3D(errTec)], ...
    'VariableNames', {'Horizontal_m', 'Vertical_m', 'ThreeD_m'}, ...
    'RowNames', {'No correction', 'TEC corrected'});
disp(rmsTable);

[~, i3] = min(abs(epochTimes - 3));
t3 = epochTimes(i3);
[sats, P] = get_epoch(obs, t3);

tec3 = tecModel(t3);
tecActual3 = interp1(t_vtec, vtec, t3);
tecIono3 = @(sats, p) iono_delay(elevation_deg(sats, p), tec3);

theta3No = fminsearch(@(th) gps_cost(th, sats, P, noIono), theta0, options);
theta3Tec = fminsearch(@(th) gps_cost(th, sats, P, tecIono3), theta0, options);

enu3No = E * (theta3No(1:3) - p_true);
enu3Tec = E * (theta3Tec(1:3) - p_true);

fprintf('Outside the window, t = %.2f hr UTC\n', t3);
fprintf('  Line-model VTEC = %.2f TECU, GloTEC VTEC = %.2f TECU\n', tec3, tecActual3);
fprintf('  No correction: E = %.2f, N = %.2f, U = %.2f, 3D = %.2f m\n', ...
    enu3No, norm(enu3No));
fprintf('  TEC corrected: E = %.2f, N = %.2f, U = %.2f, 3D = %.2f m\n', ...
    enu3Tec, norm(enu3Tec));


%%Functions

function J = gps_cost(theta, sats, P, iono)

p = theta(1:3);
p = p(:);
b = theta(4);

geometricRange = sqrt(sum((sats - p.').^2, 2));
delay = iono(sats, p);

predictedRange = geometricRange + b + delay(:);
J = mean((P(:) - predictedRange).^2);
end

function I = iono_delay(el_deg, vtec)

f1 = 1575.42e6;
Re = 6371000;
h = 350000;

K = 40.3e16 / f1^2;
F_el = 1 ./ sqrt(1 - ((Re .* cosd(el_deg)) ./ (Re + h)).^2);

I = K .* F_el .* vtec;
end

function [sats, P] = get_epoch(obs, t)
rows = abs(obs.t_hr - t) < 1e-6;
sats = [obs.SatX(rows), obs.SatY(rows), obs.SatZ(rows)];
P = obs.C1C_corr(rows);
end

function [parameters, rsquared] = linear_regression2(X, Y)

DataNum = numel(X);
a1 = (DataNum*sum(X.*Y) - sum(X)*sum(Y)) / (DataNum*sum(X.^2) - (sum(X))^2);
a0 = (sum(Y) - a1*sum(X)) / DataNum;
PredictedY = X*a1 + a0;
MeanY = (1/DataNum)*sum(Y);
Sr = sum((PredictedY - Y).^2);
St = sum((Y - MeanY).^2);
rsquared = (St - Sr)/St;
parameters = [a0, a1];
end

function [r2, l] = Linear_Regression(x)

n = length(x(1,:));
xy = zeros(1,n);
for i = 1:n
    xy(i) = x(1,i)*x(2,i);
end
sumxy = sum(xy);
sumx = sum(x(1,:));
sumy = sum(x(2,:));
sumx2 = sum(x(1,:).^2);

a1 = (n*sumxy - sumx*sumy)/(n*sumx2 - sumx^2);
a0 = (sumy - a1*sumx)/n;
yfit = a1.*x(1,:) + a0;

fprintf('a1 value is %d\n', a1)
fprintf('a0 value is %d\n', a0)

l = [x(1,:); yfit];

ybar = sumy/n;
sr = zeros(1,n);
st = zeros(1,n);
for k = 1:n
    sr(k) = (x(2,k) - yfit(k)).^2;
    st(k) = (x(2,k) - ybar).^2;
end
St = sum(st);
Sr = sum(sr);
r2 = (St - Sr)/St;
end
