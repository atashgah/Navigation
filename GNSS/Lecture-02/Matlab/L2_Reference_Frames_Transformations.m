%% Lecture 2 - Reference Frames and Coordinate Transformations
% Global Positioning: Concepts to Smartphone Applications
% Dr. Amiri Atashgah - University of Tehran
%
% Convention used throughout:
%   r_DEST = C_DEST_SRC * r_SRC
% Angles are in radians. DCMs are right-handed and map source components
% into destination components. The Euler sequence is explicitly defined
% below; adapt signs/order if your textbook uses another convention.

clear; clc; close all;

%% 1) Elementary rotations and a simple ECI -> ECEF example
theta = deg2rad(30);
C_ECEF_ECI = Rz(-theta);       % ECI components -> ECEF components
r_ECI = [1; 0; 0];
r_ECEF = C_ECEF_ECI * r_ECI;

fprintf('ECI -> ECEF for theta = 30 deg:\n');
disp(r_ECEF);

%% 2) ECEF <-> local-level ENU
% Example point: geodetic latitude = 45 deg, longitude = 30 deg.
lat = deg2rad(45);
lon = deg2rad(30);
C_ECEF_ENU = dcmECEF_ENU(lat, lon);  % ENU -> ECEF
C_ENU_ECEF = C_ECEF_ENU.';           % ECEF -> ENU

r_ENU = [100; 20; 5];
r_ECEF_local = C_ECEF_ENU * r_ENU;
r_ENU_recovered = C_ENU_ECEF * r_ECEF_local;

fprintf('ENU vector [m]:\n'); disp(r_ENU);
fprintf('Same vector expressed in ECEF [m]:\n'); disp(r_ECEF_local);
fprintf('Recovered ENU vector [m]:\n'); disp(r_ENU_recovered);
assert(norm(r_ENU - r_ENU_recovered) < 1e-10, 'ENU/ECEF round-trip failed.');

%% 3) ENU <-> NED convention conversion
% NED = [North; East; Down], ENU = [East; North; Up].
C_ENU_NED = [0 1 0; 1 0 0; 0 0 -1];
C_NED_ENU = C_ENU_NED.';
r_NED = [20; 100; -5];
r_ENU = C_ENU_NED * r_NED;
r_NED_check = C_NED_ENU * r_ENU;
assert(norm(r_NED - r_NED_check) < 1e-12, 'ENU/NED round-trip failed.');
fprintf('NED [N;E;D] -> ENU [E;N;U]:\n'); disp(r_ENU);

%% 4) Wander frame
% Wander x-axis is rotated counter-clockwise from East toward North by +alpha.
% ENU components -> wander components: Rz(-alpha).
alpha = deg2rad(20);
C_WANDER_ENU = Rz(-alpha);
C_ENU_WANDER = C_WANDER_ENU.';
r_W = C_WANDER_ENU * r_ENU;
r_ENU_check = C_ENU_WANDER * r_W;
assert(norm(r_ENU - r_ENU_check) < 1e-12, 'Wander-frame round-trip failed.');
% ECEF <-> wander, chained exactly as in the lecture.
C_ECEF_WANDER = C_ECEF_ENU * C_ENU_WANDER;
C_WANDER_ECEF = C_ECEF_WANDER.';

%% 5) Body <-> ENU using the lecture-specific Euler sequence
yaw = deg2rad(20);
pitch = deg2rad(5);
roll = deg2rad(-10);
% Follow the explicit R_b^l matrix printed on lecture slide 19:
% C_ENU_BODY = Rz(yaw)*Rx(pitch)*Ry(roll).
C_ENU_BODY = Rz(yaw) * Rx(pitch) * Ry(roll);
C_BODY_ENU = C_ENU_BODY.';
r_BODY = [1; 0.2; -0.1];
r_ENU_from_body = C_ENU_BODY * r_BODY;
r_BODY_check = C_BODY_ENU * r_ENU_from_body;
assert(norm(r_BODY - r_BODY_check) < 1e-12, 'Body/ENU round-trip failed.');
% Recover yaw, pitch and roll using the equations shown on slide 19.
pitch_check = atan2(C_ENU_BODY(3,2), hypot(C_ENU_BODY(1,2), C_ENU_BODY(2,2)));
yaw_check = -atan2(C_ENU_BODY(1,2), C_ENU_BODY(2,2));
roll_check = -atan2(C_ENU_BODY(3,1), C_ENU_BODY(3,3));
assert(norm([yaw; pitch; roll] - [yaw_check; pitch_check; roll_check]) < 1e-10, ...
    'Yaw/pitch/roll extraction check failed.');

%% 6) Chain transformations: Body -> ENU -> ECEF -> ECI
C_ECEF_BODY = C_ECEF_ENU * C_ENU_BODY;
% The inverse of ECI -> ECEF is its transpose.
C_ECI_ECEF = C_ECEF_ECI.';
C_ECI_BODY = C_ECI_ECEF * C_ECEF_BODY;
r_ECI_from_body = C_ECI_BODY * r_BODY;

fprintf('Body vector expressed in ECI (chained DCMs):\n');
disp(r_ECI_from_body);

%% 7) Small rotations (the exact sequence shown on lecture slide 14)
% C_D_A = Ry(-alpha)*Rx(-beta)*Rz(-gamma).
alpha = deg2rad(0.1);
beta  = deg2rad(-0.2);
gamma = deg2rad(0.15);
C_D_A_exact = Ry(-alpha) * Rx(-beta) * Rz(-gamma);
C_D_A_small = [1, gamma, -alpha; -gamma, 1, beta; alpha, -beta, 1];
fprintf('Exact three-angle matrix C_D_A:\n'); disp(C_D_A_exact);
fprintf('First-order small-angle approximation:\n'); disp(C_D_A_small);
fprintf('Approximation error (Frobenius norm): %.3e\n', ...
    norm(C_D_A_exact - C_D_A_small, 'fro'));

%% 8) DCM quality checks
checkDCM(C_ECEF_ECI, 'C_ECEF_ECI');
checkDCM(C_ECEF_ENU, 'C_ECEF_ENU');
checkDCM(C_ENU_BODY, 'C_ENU_BODY');
checkDCM(C_ECEF_WANDER, 'C_ECEF_WANDER');
checkDCM(C_D_A_exact, 'C_D_A_exact');
checkDCM(C_ECI_BODY, 'C_ECI_BODY');

fprintf('\nAll reference-frame examples and round-trip checks passed.\n');

%% Local functions (MATLAB R2016b or newer)
function C = Rx(a)
    c = cos(a); s = sin(a);
    C = [1 0 0; 0 c -s; 0 s c];
end

function C = Ry(a)
    c = cos(a); s = sin(a);
    C = [c 0 s; 0 1 0; -s 0 c];
end

function C = Rz(a)
    c = cos(a); s = sin(a);
    C = [c -s 0; s c 0; 0 0 1];
end

function C = dcmECEF_ENU(phi, lambda)
    % Maps ENU components into ECEF components.
    sp = sin(phi); cp = cos(phi);
    sl = sin(lambda); cl = cos(lambda);
    C = [-sl, -sp*cl, cp*cl; ...
          cl, -sp*sl, cp*sl; ...
          0,       cp,     sp];
end

function checkDCM(C, matrixName)
    orthError = norm(C*C.' - eye(3), 'fro');
    determinant = det(C);
    fprintf('%s: orthogonality error = %.3e, determinant = %.12f\n', ...
        matrixName, orthError, determinant);
    assert(orthError < 1e-10, [matrixName ' is not orthogonal.']);
    assert(abs(determinant - 1) < 1e-10, [matrixName ' determinant is not +1.']);
end
