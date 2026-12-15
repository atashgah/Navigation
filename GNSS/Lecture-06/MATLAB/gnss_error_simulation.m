function results = gnss_error_simulation()
% GNSS Lecture 6: GPS/GNSS error-source simulation.
% Topics: clock/orbit errors, ionosphere, troposphere, multipath/noise,
% UERE, and satellite-geometry effects on position accuracy.
%
% Self-contained: base MATLAB only; no Mapping/GNSS toolbox required.
% The residual error-budget values are illustrative teaching assumptions,
% not a receiver performance specification.

clc;
close all;
rng(42);

% Constants
c = 299792458;                 % speed of light [m/s]
fL1 = 1575.42e6;               % GPS L1 [Hz]
fL2 = 1227.60e6;               % GPS L2 [Hz]
Re_km = 6371.0;
hIono_km = 350.0;

% Figure output folder (created next to this MATLAB file)
thisFile = mfilename('fullpath');
if isempty(thisFile)
    baseDir = pwd;
else
    baseDir = fileparts(thisFile);
end
outDir = fullfile(baseDir, '..', 'outputs');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% 1) Clock and orbital error: range equivalent of a clock offset
clockOffset_s = 1e-6;
clockRangeError_m = c * clockOffset_s;
fprintf('1 microsecond clock offset = %.2f m of range.\n', clockRangeError_m);

%% 2) Ionospheric delay: frequency dependence and code/phase sign
verticalTEC_TECU = 10.0;
TEC_electrons_m2 = verticalTEC_TECU * 1e16;
ionoL1_m = 40.3 * TEC_electrons_m2 / fL1^2;
ionoL2_m = 40.3 * TEC_electrons_m2 / fL2^2;

freq = linspace(0.8e9, 2.0e9, 300);
ionoFreq_m = 40.3 * TEC_electrons_m2 ./ freq.^2;

fig = figure('Color','w','Name','Ionospheric frequency dependence');
subplot(1,2,1);
plot(freq/1e9, ionoFreq_m, 'LineWidth', 2);
hold on;
xline(fL1/1e9, '--', 'GPS L1');
xline(fL2/1e9, '--', 'GPS L2');
grid on;
xlabel('Signal frequency (GHz)');
ylabel('First-order code delay (m)');
title('Ionospheric delay varies as 1/f^2');

subplot(1,2,2);
bar([ionoL1_m, -ionoL1_m]);
set(gca, 'XTickLabel', {'Code range', 'Carrier-phase contribution'});
ylabel('First-order ionospheric term (m)');
title('Opposite signs for code and carrier phase');
grid on;
saveas(fig, fullfile(outDir, '02_ionosphere_frequency_and_sign.png'));

% Demonstrate first-order dual-frequency cancellation using code ranges.
trueRange_m = 20200000;
noiseL1_m = 0.25 * randn;
noiseL2_m = 0.25 * randn;
P1_m = trueRange_m + ionoL1_m + noiseL1_m;
P2_m = trueRange_m + ionoL2_m + noiseL2_m;
P_IF_m = (fL1^2 * P1_m - fL2^2 * P2_m) / (fL1^2 - fL2^2);

%% 3) Elevation dependence of ionospheric and tropospheric delays
elCurve_deg = linspace(5, 90, 200);
elCurve_rad = deg2rad(elCurve_deg);
ratio = Re_km .* cos(elCurve_rad) ./ (Re_km + hIono_km);
ionoMapping = 1 ./ sqrt(1 - ratio.^2); % thin-shell mapping factor
ionoSlantL1_m = ionoL1_m .* ionoMapping;

% Classroom secant mapping approximation for neutral-atmosphere delay.
ZHD_m = 2.30;
ZWD_m = 0.15;
tropoSlant_m = (ZHD_m + ZWD_m) ./ sind(max(elCurve_deg, 5));

fig = figure('Color','w','Name','Atmospheric delays versus elevation');
plot(elCurve_deg, ionoSlantL1_m, 'LineWidth', 2);
hold on;
plot(elCurve_deg, tropoSlant_m, 'LineWidth', 2);
grid on;
xlabel('Satellite elevation angle (deg)');
ylabel('Slant range delay (m)');
title('Elevation dependence of atmospheric range delays');
legend('First-order L1 ionosphere', ...
       'Troposphere (secant approximation)', 'Location','northeast');
saveas(fig, fullfile(outDir, '01_atmospheric_delays_vs_elevation.png'));

%% 4) Local multipath and satellite orbit/clock error illustrations
% Synthetic multipath histories at two different receiver locations.
time_s = linspace(0, 300, 600);
multipathA_m = 0.32*sin(2*pi*time_s/74) + ...
               0.12*sin(2*pi*time_s/29) + 0.04*randn(size(time_s));
multipathB_m = 0.28*sin(2*pi*time_s/51 + 1.1) + ...
               0.10*sin(2*pi*time_s/37 + 0.5) + 0.04*randn(size(time_s));
fig = figure('Color','w','Name','Local multipath');
plot(time_s, multipathA_m, 'LineWidth', 1.2);
hold on;
plot(time_s, multipathB_m, 'LineWidth', 1.2);
yline(0, 'k-');
grid on;
xlabel('Time (s)');
ylabel('Synthetic multipath range error (m)');
title('Multipath is receiver-environment dependent');
legend('Receiver A', 'Receiver B', 'Location','best');
saveas(fig, fullfile(outDir, '03_local_multipath_example.png'));

% A satellite-position error affects range through its line-of-sight projection.
azExample = deg2rad(35);
elExample = deg2rad(40);
losENU = [cos(elExample)*sin(azExample); ...
          cos(elExample)*cos(azExample); sin(elExample)];
satellitePositionErrorENU_m = [0.8; -0.5; 0.3];
orbitRangeError_m = -dot(losENU, satellitePositionErrorENU_m);
satelliteClockOffset_s = 2e-9;
satelliteClockRangeMagnitude_m = c * abs(satelliteClockOffset_s);

%% 5) UERE: root-sum-square of independent residual components
% Illustrative 1-sigma residual values after nominal corrections [m].
componentNames = {'Ephemeris'; 'Satellite clock'; 'Ionosphere'; ...
                  'Troposphere'; 'Multipath'; 'Receiver noise'};
sigmaComponents_m = [0.70; 0.50; 0.80; 0.20; 0.40; 0.30];
sigmaUERE_m = sqrt(sum(sigmaComponents_m.^2));

fig = figure('Color','w','Name','UERE error budget');
bar(sigmaComponents_m);
set(gca, 'XTick', 1:numel(componentNames), ...
         'XTickLabel', componentNames);
xtickangle(25);
ylabel('Illustrative 1-sigma residual (m)');
title(sprintf('UERE error budget (RSS = %.2f m)', sigmaUERE_m));
grid on;
saveas(fig, fullfile(outDir, '04_uere_error_budget.png'));

%% 6) Geometry: same UERE, different position accuracy
% Azimuth is clockwise from north. Local axes are East, North, Up.
azOpen_deg = 0:45:315;
elOpen_deg = [25 35 50 40 65 55 30 45];
azPoor_deg = [0 15 30 45 60 75 90 105];
elPoor_deg = [15 20 25 18 28 22 17 26];

Hopen = makeDesignMatrix(azOpen_deg, elOpen_deg);
Hpoor = makeDesignMatrix(azPoor_deg, elPoor_deg);
dopOpen = calculateDOP(Hopen);
dopPoor = calculateDOP(Hpoor);

nMC = 3000;
rangeErrOpen_m = sigmaUERE_m .* randn(size(Hopen,1), nMC);
rangeErrPoor_m = sigmaUERE_m .* randn(size(Hpoor,1), nMC);
stateErrOpen = Hopen \ rangeErrOpen_m;
stateErrPoor = Hpoor \ rangeErrPoor_m;
posErrOpen = stateErrOpen(1:3,:).';
posErrPoor = stateErrPoor(1:3,:).';
normOpen_m = sqrt(sum(posErrOpen.^2, 2));
normPoor_m = sqrt(sum(posErrPoor.^2, 2));
rmseOpen_m = sqrt(mean(normOpen_m.^2));
rmsePoor_m = sqrt(mean(normPoor_m.^2));
predOpen_m = dopOpen.PDOP * sigmaUERE_m;
predPoor_m = dopPoor.PDOP * sigmaUERE_m;

fig = figure('Color','w','Name','Geometry and position error');
subplot(1,3,1);
scatter(posErrOpen(:,1), posErrOpen(:,2), 10, 'filled');
grid on;
xlabel('East position error (m)'); ylabel('North position error (m)');
title(sprintf('Open sky: PDOP = %.2f', dopOpen.PDOP));

subplot(1,3,2);
scatter(posErrPoor(:,1), posErrPoor(:,2), 10, 'filled');
grid on;
xlabel('East position error (m)'); ylabel('North position error (m)');
title(sprintf('Clustered: PDOP = %.2f', dopPoor.PDOP));

subplot(1,3,3);
hold on;
drawSimpleBox(1, normOpen_m);
drawSimpleBox(2, normPoor_m);
set(gca, 'XTick', [1 2], 'XTickLabel', {'Open sky', 'Clustered'});
xlim([0.5 2.5]);
grid on;
ylabel('3-D position-error magnitude (m)');
title('Position error distribution');
saveas(fig, fullfile(outDir, '05_geometry_and_position_error.png'));

%% Results summary
fprintf('\nGNSS Lecture 6 — GPS/GNSS error-source simulation\n');
fprintf('--------------------------------------------------\n');
fprintf('2 ns satellite-clock residual magnitude: %.3f m\n', satelliteClockRangeMagnitude_m);
fprintf('Example orbit-error LOS projection: %+.3f m\n', orbitRangeError_m);
fprintf('Vertical TEC: %.1f TECU\n', verticalTEC_TECU);
fprintf('Vertical L1 first-order code delay: %.3f m\n', ionoL1_m);
fprintf('Vertical L2 first-order code delay: %.3f m\n', ionoL2_m);
fprintf('L1 carrier-phase ionospheric term: -%.3f m\n', ionoL1_m);
fprintf('Dual-frequency ionosphere-free code error in noisy example: %+.3f m\n', ...
        P_IF_m - trueRange_m);
fprintf('Illustrative UERE (RSS): %.3f m\n', sigmaUERE_m);
fprintf('\nGeometry comparison (same UERE):\n');
fprintf('Open sky : PDOP=%.3f, 3-D RMSE=%.3f m, PDOP x UERE=%.3f m\n', ...
        dopOpen.PDOP, rmseOpen_m, predOpen_m);
fprintf('Clustered: PDOP=%.3f, 3-D RMSE=%.3f m, PDOP x UERE=%.3f m\n', ...
        dopPoor.PDOP, rmsePoor_m, predPoor_m);
fprintf('\nFigures saved in: %s\n', outDir);

results = struct();
results.clock_error_1us_m = clockRangeError_m;
results.iono_L1_m = ionoL1_m;
results.iono_L2_m = ionoL2_m;
results.ionosphere_free_error_m = P_IF_m - trueRange_m;
results.orbit_range_error_m = orbitRangeError_m;
results.satellite_clock_range_magnitude_m = satelliteClockRangeMagnitude_m;
results.sigma_UERE_m = sigmaUERE_m;
results.DOP_open_sky = dopOpen;
results.DOP_clustered = dopPoor;
results.RMSE_open_sky_m = rmseOpen_m;
results.RMSE_clustered_m = rmsePoor_m;
results.predicted_open_sky_m = predOpen_m;
results.predicted_clustered_m = predPoor_m;
end

function H = makeDesignMatrix(azimuth_deg, elevation_deg)
az = deg2rad(azimuth_deg(:));
el = deg2rad(elevation_deg(:));
uEast = cos(el) .* sin(az);
uNorth = cos(el) .* cos(az);
uUp = sin(el);
H = [-uEast, -uNorth, -uUp, ones(size(uEast))];
end

function dop = calculateDOP(H)
Q = pinv(H' * H);
dop.GDOP = sqrt(trace(Q));
dop.PDOP = sqrt(trace(Q(1:3,1:3)));
dop.HDOP = sqrt(Q(1,1) + Q(2,2));
dop.VDOP = sqrt(Q(3,3));
dop.TDOP = sqrt(Q(4,4));
end

function drawSimpleBox(xPosition, values)
% Toolbox-free box-and-whisker summary using empirical quartiles.
values = sort(values(:));
q1 = empiricalQuantile(values, 0.25);
q2 = empiricalQuantile(values, 0.50);
q3 = empiricalQuantile(values, 0.75);
iqrValue = q3 - q1;
lowFence = q1 - 1.5 * iqrValue;
highFence = q3 + 1.5 * iqrValue;
inside = values(values >= lowFence & values <= highFence);
lowWhisker = min(inside);
highWhisker = max(inside);

boxWidth = 0.42;
patch([xPosition-boxWidth/2, xPosition+boxWidth/2, ...
       xPosition+boxWidth/2, xPosition-boxWidth/2], ...
      [q1 q1 q3 q3], [0.80 0.85 0.90], 'FaceAlpha', 0.45);
plot([xPosition-boxWidth/2 xPosition+boxWidth/2], [q2 q2], 'k-', 'LineWidth', 1.6);
plot([xPosition xPosition], [lowWhisker q1], 'k-');
plot([xPosition xPosition], [q3 highWhisker], 'k-');
plot([xPosition-0.12 xPosition+0.12], [lowWhisker lowWhisker], 'k-');
plot([xPosition-0.12 xPosition+0.12], [highWhisker highWhisker], 'k-');
outliers = values(values < lowWhisker | values > highWhisker);
if ~isempty(outliers)
    plot(xPosition * ones(size(outliers)), outliers, 'k.', 'MarkerSize', 5);
end
end

function value = empiricalQuantile(sortedValues, probability)
% Linear interpolation equivalent to the common (n-1)*p quantile rule.
n = numel(sortedValues);
position = 1 + (n - 1) * probability;
lo = floor(position);
hi = ceil(position);
if lo == hi
    value = sortedValues(lo);
else
    fraction = position - lo;
    value = sortedValues(lo) + fraction * (sortedValues(hi) - sortedValues(lo));
end
end
