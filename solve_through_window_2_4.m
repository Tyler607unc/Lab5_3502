clc;
clear;
close all

x = readmatrix('lab5_nist_vtec.csv');
win = x(:,1) >= 14 & x(:,1) <= 18;
[parameters, r2] = linear_regression2(x(win,1), x(win,2));
a1 = parameters(1);
a0 = parameters(2);

cc = readtable('lab5_gnss_obs.csv');
c1c = table2array(cc);

NIST = load('lab5_gnss.mat','NIST');
lat_true = NIST.NIST.lat;
lon_true = NIST.NIST.lon;
p_true = NIST.NIST.p_true(:);
E = enu_matrix(lat_true, lon_true);

pos = lla2ecef_simple(40,-105,0);
b0 = 0;
theta0 = [pos(:); b0];

options = optimset('TolX',1e-3,'TolFun',1e-8,'MaxFunEvals',5000,...
    'MaxIter',2000);

noIono = @(sats, p) zeros(size(sats,1),1);

tol = 1e-6;
epochTimes = unique(c1c(:,2));
winTimes = epochTimes(epochTimes >= 14 - tol & epochTimes <= 18 + tol);
nEp = numel(winTimes);

errNo  = zeros(nEp,3);
errTec = zeros(nEp,3);

for k = 1:nEp
    t = winTimes(k);
    idx = abs(c1c(:,2) - t) < tol;
    s = c1c(idx,4:6);
    P_obs = c1c(idx,9);

    mtec = a1*t + a0;
    I = @(sats, p) iono_delay(elevation_deg(sats,p), mtec);

    thNo  = fminsearch(@(th) gps_cost(th, s, P_obs, noIono), theta0, options);
    thTec = fminsearch(@(th) gps_cost(th, s, P_obs, I),      theta0, options);

    errNo(k,:)  = (E * (thNo(1:3)  - p_true))';
    errTec(k,:) = (E * (thTec(1:3) - p_true))';
end

names = {'East','North','Up'};
figure
for c = 1:3
    subplot(3,1,c)
    plot(winTimes, errNo(:,c), 'o-', winTimes, errTec(:,c), 's-')
    grid on
    ylabel([names{c} ' Error (m)'])
    legend('No Correction','TEC Corrected','Location','best')
end
xlabel('Time (hr UTC)')
sgtitle('Position Error vs NIST, 14-18 hr UTC')

rmsH  = @(e) sqrt(mean(e(:,1).^2 + e(:,2).^2));
rmsV  = @(e) sqrt(mean(e(:,3).^2));
rms3D = @(e) sqrt(mean(sum(e.^2,2)));

rmsTable = table([rmsH(errNo); rmsH(errTec)], ...
                 [rmsV(errNo); rmsV(errTec)], ...
                 [rms3D(errNo); rms3D(errTec)], ...
    'VariableNames', {'Horizontal_m','Vertical_m','ThreeD_m'}, ...
    'RowNames', {'No Correction','TEC Corrected'});
disp(rmsTable)

[~, i3] = min(abs(epochTimes - 3));
t3 = epochTimes(i3);
idx = abs(c1c(:,2) - t3) < tol;
s = c1c(idx,4:6);
P_obs = c1c(idx,9);

mtec3 = a1*t3 + a0;
vtecReal = interp1(x(:,1), x(:,2), t3);
I3 = @(sats, p) iono_delay(elevation_deg(sats,p), mtec3);

th3No  = fminsearch(@(th) gps_cost(th, s, P_obs, noIono), theta0, options);
th3Tec = fminsearch(@(th) gps_cost(th, s, P_obs, I3),     theta0, options);

enu3No  = E * (th3No(1:3)  - p_true);
enu3Tec = E * (th3Tec(1:3) - p_true);

fprintf('\nOutside window, t = %.2f hr UTC\n', t3);
fprintf('Line Model VTEC: %.2f TECU, GloTEC VTEC: %.2f TECU\n', mtec3, vtecReal);
fprintf('No Correction  E: %.2f  N: %.2f  U: %.2f  3D: %.2f m\n', enu3No, norm(enu3No));
fprintf('TEC Corrected  E: %.2f  N: %.2f  U: %.2f  3D: %.2f m\n', enu3Tec, norm(enu3Tec));
