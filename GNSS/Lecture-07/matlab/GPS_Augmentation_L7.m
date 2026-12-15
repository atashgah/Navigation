%% GNSS Lecture 7 — GPS Augmentation
% Synthetic demonstration of standalone positioning, local DGPS,
% wide-area correction interpolation, and qualitative A-GPS/TTFF.
% All coordinates/ranges are synthetic; this is not a certified GNSS receiver.
clear; clc; close all;
rng(7);

%% Geometry and truth
n = 8;
az = linspace(0,2*pi,n+1)'; az(end) = [];
az = az + 0.13;
el = deg2rad([25 38 52 65 30 45 58 72]');

u = [cos(el).*cos(az), cos(el).*sin(az), sin(el)];
sat = 20.2e6*u;                         % synthetic satellite coordinates (m)
ref = [0 0 0];
rover = [1500 900 30];

%% Synthetic pseudorange errors
common = [7 -4.5 5.5 -6 3 8 -2.5 4]';
refNoise = 0.35*randn(n,1);
roverNoise = 0.45*randn(n,1);

prRef = rangeToSat(ref,sat) + common + refNoise;
prRover = rangeToSat(rover,sat) + common + roverNoise;

%% Standalone GPS solution
[xStandalone,~] = solveGPS(sat,prRover);

%% Local-area DGPS
% Reference station knows its coordinates and computes predicted - measured.
corrLocal = rangeToSat(ref,sat) - prRef;
prRoverLocal = prRover + corrLocal;
[xLocal,~] = solveGPS(sat,prRoverLocal);

%% Wide-area differential concept (IDW interpolation)
stations = [-5000 -4000 0;
             5000 -4000 0;
            -5000  4000 0;
             5000  4000 0];
stationCorr = zeros(size(stations,1),n);
for k = 1:size(stations,1)
    spatial = 0.00025*stations(k,1) - 0.00018*stations(k,2);
    stationCorr(k,:) = -(common + spatial + 0.25*randn(n,1))';
end
d = vecnorm(stations(:,1:2)-rover(1:2),2,2);
if any(d < 1e-9)
    w = zeros(size(d)); [~,idx] = min(d); w(idx)=1;
else
    q = 1./d.^2; w = q/sum(q);
end
corrWide = w'*stationCorr;
[xWide,~] = solveGPS(sat,prRover+corrWide');

%% Report
pos = [xStandalone; xLocal; xWide];
labels = {'Standalone';'Local DGPS';'Wide-area'};
err = vecnorm(pos-rover,2,2);
disp(table(labels,pos(:,1),pos(:,2),pos(:,3),err, ...
    'VariableNames',{'Solution','X_m','Y_m','Z_m','Error3D_m'}));
fprintf('Wide-area station weights: ');
fprintf('%.3f ',w); fprintf('\n');

%% Position error comparison
figure('Name','GPS augmentation position error');
bar(err); grid on;
set(gca,'XTickLabel',labels);
ylabel('3-D position error (m)');
title('Illustrative GPS augmentation: position error');

%% A-GPS: qualitative TTFF trend (not measured receiver performance)
signal = linspace(-160,-128,160);
base = 5 + 105*exp(-(signal+160)/8.5);
figure('Name','A-GPS TTFF');
plot(signal,base,'LineWidth',1.8); hold on;
plot(signal,0.72*base,'LineWidth',1.8);
plot(signal,0.48*base,'LineWidth',1.8);
plot(signal,0.32*base,'LineWidth',1.8);
grid on; xlabel('Illustrative signal strength (dBm)');
ylabel('Illustrative TTFF (s)');
title('A-GPS aiding information and time to first fix');
legend('Almanac only','Ephemeris + time', ...
    '+ approximate position','+ predicted Doppler/code phase', ...
    'Location','northeast');

%% SBAS / GBAS architecture comparison
figure('Name','SBAS versus GBAS');
axis off;
data = {'Feature','SBAS','GBAS'; ...
        'Correction delivery','Satellite broadcast','Ground radio link'; ...
        'Typical coverage','Wide region','Local service area'; ...
        'Aviation example','WAAS','Airport GBAS'; ...
        'Shared purpose','Corrections + integrity','Corrections + integrity'};
uitable('Data',data,'ColumnName',{},'RowName',{}, ...
    'Units','normalized','Position',[0.05 0.15 0.9 0.7]);

%% Local functions
function r = rangeToSat(x,sat)
    r = vecnorm(sat-x,2,2);
end

function [x,cb] = solveGPS(sat,pr)
    x = [0;0;0]; cb = 0;
    for iter = 1:20
        delta = sat-x';
        rho = vecnorm(delta,2,2);
        H = [-delta./rho, ones(size(rho))];
        residual = pr-(rho+cb);
        dx = H\residual;
        x = x+dx(1:3);
        cb = cb+dx(4);
        if norm(dx)<1e-5, break; end
    end
    x = x';
end
