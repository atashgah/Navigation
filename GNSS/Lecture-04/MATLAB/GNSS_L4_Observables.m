%% GNSS Lecture 4 — GPS Observables (MATLAB)
% Demonstrates:
% 1) Code pseudorange and nonlinear least-squares position/clock solution
% 2) Carrier-phase observable with integer ambiguity
% 3) Doppler and line-of-sight range rate
% 4) Animated 2D observables and 3D satellite-receiver geometry
%
% Measurement models (carrier phase expressed in meters):
% rho = r + c*dt_r - c*dt_s + I + T + noise
% Phi = r + c*dt_r - c*dt_s - I + T + lambda*N + noise
% f_D = -range_rate/lambda
%
% Synthetic data are used for teaching. This is not a RINEX processor.
% Requires MATLAB R2019b or later (tiledlayout and string arrays).

clear; close all; clc;
rng(7);

c = 299792458;                 % speed of light (m/s)
fL1 = 1575.42e6;               % GPS L1 carrier frequency (Hz)
lambda = c/fL1;                % L1 wavelength (m)
numSat = 6;

%% 1. Synthetic satellite-receiver geometry
rTrue = [1.20e6; -4.50e6; 4.00e6];   % receiver position (m)
dtR = 75e-9;                         % receiver clock offset (s)
dtS = [12; -8; 20; -15; 5; -3]*1e-9; % satellite clock offsets (s)
I = [4.0; 5.0; 3.5; 6.0; 4.5; 3.0]; % ionospheric code delay (m)
T = [2.3; 2.0; 2.5; 1.8; 2.1; 2.4]; % tropospheric delay (m)

sigmaCode = 0.8;       % code measurement noise standard deviation (m)
sigmaPhase = 0.005;    % carrier-range noise standard deviation (m)
sigmaDoppler = 0.03;  % Doppler noise standard deviation (Hz)

% Unit line-of-sight vectors: one row per satellite.
u = [ 0.80  0.10 -0.30;
     -0.20  0.90  0.25;
      0.15 -0.35  0.92;
     -0.75 -0.30 -0.55;
      0.35 -0.85 -0.25;
     -0.45  0.40  0.80];
u = u ./ vecnorm(u, 2, 2);

rangesTrue = [2.15; 2.25; 2.05; 2.30; 2.20; 2.10]*1e7; % m
satPos = rTrue.' + u.*rangesTrue;  % numSat-by-3 satellite positions (m)

satVel = [ -900  1200  300;
            700  -500  900;
           1100   300 -700;
           -400  -900  600;
            500   800 -400;
           -800   200  700];       % satellite velocities (m/s)
vReceiver = [35; -12; 4];          % receiver velocity (m/s)

% Geometric range and line-of-sight range rate.
d = satPos - rTrue.';               % receiver-to-satellite vector (m)
geom = vecnorm(d, 2, 2);            % geometric range (m), numSat-by-1
los = d ./ geom;                    % unit LOS vectors, numSat-by-3
rangeRate = sum(los .* (satVel - vReceiver.'), 2); % m/s

%% 2. Generate the three GPS observables
rho = geom + c*dtR - c*dtS + I + T ...
    + sigmaCode*randn(numSat,1);    % code pseudorange (m)

% Integer ambiguities are assigned as simulation truth. A real receiver
% does not know these values initially and must estimate/resolve them.
N = [81234; 65421; 92345; 71234; 84567; 76543]; % cycles
phiCycles = (geom + c*dtR - c*dtS - I + T)/lambda ...
    + N + (sigmaPhase/lambda)*randn(numSat,1);
PhiMeters = lambda*phiCycles;       % carrier observable expressed in meters

% Positive range rate means increasing separation; therefore f_D is negative.
fD = -rangeRate/lambda + sigmaDoppler*randn(numSat,1); % Hz

%% 3. Estimate receiver position and receiver clock bias from code
% Unknown state x = [x y z b]^T, with b = c*dt_receiver in meters.
% Satellite positions, satellite clock offsets, and atmospheric delays are
% treated as known in this illustrative least-squares example.
xhat = [0; 0; 0; 0];
for k = 1:20
    delta = satPos - xhat(1:3).';
    predGeom = vecnorm(delta, 2, 2);
    H = [-delta ./ predGeom, ones(numSat,1)];
    predictedRho = predGeom + xhat(4) - c*dtS + I + T;
    residual = rho - predictedRho;

    % Backslash solves the overdetermined least-squares system directly.
    dx = H \ residual;
    xhat = xhat + dx;

    if norm(dx) < 1e-4
        break;
    end
end

fprintf('True receiver position (m):      [%10.3f %10.3f %10.3f]\n', rTrue);
fprintf('Estimated receiver position (m): [%10.3f %10.3f %10.3f]\n', xhat(1:3));
fprintf('Position error norm (m): %.3f\n', norm(xhat(1:3)-rTrue));
fprintf('Estimated receiver clock bias (ns): %.3f\n', xhat(4)/c*1e9);

%% 4. Carrier phase and integer ambiguity
% The ambiguity contribution is lambda*N. N remains constant during
% continuous carrier tracking, provided no cycle slip occurs.
carrierAmbiguityTerm = lambda*N;
fprintf('\nSatellite 1 carrier ambiguity: %d cycles = %.3f m\n', ...
    N(1), carrierAmbiguityTerm(1));
fprintf('Satellite 1 carrier observable: %.3f m\n', PhiMeters(1));

%% 5. Doppler and line-of-sight range rate
rangeRateFromDoppler = -lambda*fD;
fprintf('\nSatellite 1: geometric range rate = %.3f m/s\n', rangeRate(1));
fprintf('Satellite 1: Doppler measurement  = %.3f Hz\n', fD(1));
fprintf('Satellite 1: rate from Doppler    = %.3f m/s\n', ...
    rangeRateFromDoppler(1));

%% 6. Animated observables for one satellite
% A small time-varying range-rate model is used for visualization.
% The carrier integer ambiguity is held fixed (no simulated cycle slip).
t = linspace(0, 60, 121);
figure('Color','w','Name','GPS Observables - Animated Example');
tl = tiledlayout(3,1,'TileSpacing','compact');

ax1 = nexttile;
hold(ax1,'on'); grid(ax1,'on');
h1 = animatedline(ax1,'LineWidth',1.8);
ylabel(ax1,'Pseudorange (m)');
title(ax1,'Code pseudorange');

ax2 = nexttile;
hold(ax2,'on'); grid(ax2,'on');
h2 = animatedline(ax2,'LineWidth',1.8);
ylabel(ax2,'Carrier range (m)');
title(ax2,'Carrier phase in meters');

ax3 = nexttile;
hold(ax3,'on'); grid(ax3,'on');
h3 = animatedline(ax3,'LineWidth',1.8);
ylabel(ax3,'Doppler (Hz)');
xlabel(ax3,'Time (s)');
title(ax3,'Doppler');

for k = 1:numel(t)
    tau = t(k);
    deltaRange = rangeRate(1)*tau + 0.5*0.015*tau^2;

    rho_k = rho(1) + deltaRange;
    Phi_k = PhiMeters(1) + deltaRange; % fixed ambiguity, no cycle slip
    fd_k = -(rangeRate(1) + 0.015*tau)/lambda;

    addpoints(h1, tau, rho_k);
    addpoints(h2, tau, Phi_k);
    addpoints(h3, tau, fd_k);
    drawnow limitrate;
end

title(tl,'One satellite link: code, carrier phase, and Doppler');

%% 7. Animated 3D GPS-like constellation
% A dedicated function creates an Earth-centered 3D scene with six
% 24 satellites in simplified circular orbits, a moving Earth-fixed receiver,
% orbital trails, and receiver-to-satellite LOS links when above an elevation
% mask. This is a pedagogical orbital model, not broadcast GPS ephemerides.
GNSS_L4_3D_Constellation();

%% 8. Summary table
Observable = ["Code pseudorange"; "Carrier phase (meters)"; "Doppler"];
MeasuredValue = [rho(1); PhiMeters(1); fD(1)];
Unit = ["m"; "m"; "Hz"];
disp(table(Observable, MeasuredValue, Unit));
