%% Lecture 2 - Animated Reference Frames and Graph Tests
% Additional demonstrations for YouTube and GitHub.
% Uses the exact conventions defined in the companion lecture code:
%   r_DEST = C_DEST_SRC * r_SRC
%   C_ECEF_ECI = Rz(-theta)
%   C_ENU_BODY = Rz(yaw) * Rx(pitch) * Ry(roll)
% Angles are in radians internally.

clear; clc; close all;

thisFolder = fileparts(mfilename('fullpath'));
if isempty(thisFolder), thisFolder = pwd; end
outDir = fullfile(thisFolder, 'outputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1) Numerical test suite
fprintf('LECTURE 2 - ANIMATION / GRAPH TESTS\n');

theta = deg2rad(37);
C_ECEF_ECI = Rz(-theta);
checkDCM(C_ECEF_ECI, 'C_ECEF_ECI');

lat = deg2rad(42); lon = deg2rad(17);
C_ECEF_ENU = dcmECEF_ENU(lat, lon); % ENU -> ECEF
checkDCM(C_ECEF_ENU, 'C_ECEF_ENU');
v_ENU = [120; -35; 8];
v_ECEF = C_ECEF_ENU * v_ENU;
v_ENU_back = C_ECEF_ENU.' * v_ECEF;
roundTripENU = norm(v_ENU - v_ENU_back);
assert(roundTripENU < 1e-10, 'ECEF/ENU round-trip failed.');

C_ENU_BODY = Rz(deg2rad(28)) * Rx(deg2rad(-7)) * Ry(deg2rad(13));
checkDCM(C_ENU_BODY, 'C_ENU_BODY');
v_BODY = [1; 0.3; -0.2];
roundTripBody = norm(C_ENU_BODY.' * (C_ENU_BODY * v_BODY) - v_BODY);
assert(roundTripBody < 1e-12, 'Body/ENU round-trip failed.');

alpha = deg2rad(0.3); beta = deg2rad(-0.2); gamma = deg2rad(0.15);
C_exact = Ry(-alpha) * Rx(-beta) * Rz(-gamma);
C_small = [1 gamma -alpha; -gamma 1 beta; alpha -beta 1];
smallAngleError = norm(C_exact - C_small, 'fro');

fprintf('ENU round-trip error:       %.3e\n', roundTripENU);
fprintf('Body round-trip error:      %.3e\n', roundTripBody);
fprintf('Small-angle matrix error:   %.3e\n', smallAngleError);
fprintf('All numerical assertions passed.\n\n');

%% 2) Graph: elementary Rz matrix elements versus angle
angleDeg = linspace(0, 360, 721);
M11 = cosd(angleDeg); M12 = -sind(angleDeg);
M21 = sind(angleDeg); M22 = cosd(angleDeg);
M33 = ones(size(angleDeg));
fig = figure('Name', 'Rotation matrix elements', 'Color', 'w');
plot(angleDeg, M11, 'LineWidth', 1.8); hold on;
plot(angleDeg, M12, 'LineWidth', 1.8);
plot(angleDeg, M21, 'LineWidth', 1.8);
plot(angleDeg, M22, 'LineWidth', 1.8);
plot(angleDeg, M33, '--', 'LineWidth', 1.8);
grid on; xlim([0 360]); ylim([-1.1 1.1]);
xticks(0:45:360);
xlabel('Rotation angle (degrees)'); ylabel('Matrix element value');
title('Elements of the elementary z-axis rotation matrix');
legend('C_{11}', 'C_{12}', 'C_{21}', 'C_{22}', 'C_{33}', 'Location', 'best');
saveas(fig, fullfile(outDir, '01_rotation_matrix_elements_matlab.png'));

%% 3) Graph: exact versus first-order small-angle approximation
maxAngleDeg = linspace(0, 20, 201);
exactError = zeros(size(maxAngleDeg));
smallOrthError = zeros(size(maxAngleDeg));
for k = 1:numel(maxAngleDeg)
    epsAngle = deg2rad(maxAngleDeg(k));
    a = epsAngle; b = -0.7 * epsAngle; g = 0.5 * epsAngle;
    Cex = Ry(-a) * Rx(-b) * Rz(-g);
    Cap = [1 g -a; -g 1 b; a -b 1];
    exactError(k) = norm(Cex - Cap, 'fro');
    smallOrthError(k) = norm(Cap * Cap.' - eye(3), 'fro');
end
fig = figure('Name', 'Small angle error', 'Color', 'w');
plot(maxAngleDeg, exactError, 'LineWidth', 2); hold on;
plot(maxAngleDeg, smallOrthError, '--', 'LineWidth', 2);
grid on;
xlabel('Maximum angle magnitude (degrees)'); ylabel('Frobenius norm');
title('Accuracy limits of the first-order small-angle approximation');
legend('||C exact - C first-order||_F', 'Approximation orthogonality defect', ...
    'Location', 'northwest');
saveas(fig, fullfile(outDir, '02_small_angle_error_matlab.png'));

%% 4) Graph: DCM orthogonality and determinant through yaw sweep
yawDeg = linspace(-180, 180, 361);
orthError = zeros(size(yawDeg)); determinant = zeros(size(yawDeg));
for k = 1:numel(yawDeg)
    C = Rz(deg2rad(yawDeg(k))) * Rx(deg2rad(12)) * Ry(deg2rad(-8));
    orthError(k) = norm(C * C.' - eye(3), 'fro');
    determinant(k) = det(C);
end
fig = figure('Name', 'DCM quality', 'Color', 'w');
yyaxis left;
plot(yawDeg, orthError, 'LineWidth', 2);
ylabel('Orthogonality error ||CC^T-I||_F');
yyaxis right;
plot(yawDeg, determinant, '--', 'LineWidth', 2);
ylabel('det(C)'); ylim([0.95 1.05]);
xlabel('Yaw angle (degrees)'); grid on;
title('DCM quality checks for the lecture body-to-ENU sequence');
saveas(fig, fullfile(outDir, '03_dcm_quality_matlab.png'));

%% 5) Graph: ECEF and local ENU frames at a geodetic test location
C_ECEF_ENU = dcmECEF_ENU(lat, lon);
localOrigin = C_ECEF_ENU(:,3); % ellipsoid-normal Up direction (unit sphere)
fig = figure('Name', 'ECEF and ENU frames', 'Color', 'w');
[xs, ys, zs] = sphere(36);
surf(xs, ys, zs, 'FaceAlpha', 0.12, 'EdgeColor', [0.75 0.75 0.75]);
hold on; axis equal; grid on;
quiver3(0,0,0,1.3,0,0,'LineWidth',1.8,'MaxHeadSize',0.25);
quiver3(0,0,0,0,1.3,0,'LineWidth',1.8,'MaxHeadSize',0.25);
quiver3(0,0,0,0,0,1.3,'LineWidth',1.8,'MaxHeadSize',0.25);
text(1.38,0,0,'ECEF X'); text(0,1.38,0,'ECEF Y'); text(0,0,1.38,'ECEF Z');
plot3(localOrigin(1),localOrigin(2),localOrigin(3),'ko','MarkerFaceColor','k');
localNames = {'East','North','Up'};
for k = 1:3
    vec = C_ECEF_ENU(:,k);
    quiver3(localOrigin(1),localOrigin(2),localOrigin(3), ...
        0.55*vec(1),0.55*vec(2),0.55*vec(3), ...
        'LineWidth',2.2,'MaxHeadSize',0.35);
    text(localOrigin(1)+0.62*vec(1), localOrigin(2)+0.62*vec(2), ...
        localOrigin(3)+0.62*vec(3), ['ENU ' localNames{k}]);
end
xlabel('ECEF X'); ylabel('ECEF Y'); zlabel('ECEF Z');
title('ECEF and local ENU frames: latitude 42°, longitude 17°');
view(35, 25);
saveas(fig, fullfile(outDir, '04_ecef_enu_frames_matlab.png'));

%% 6) Graph: components of an inertially fixed vector in rotating ECEF
thetaVec = linspace(0, 2*pi, 500);
r_ECI = [1; 0.35; 0.2];
r_ECEF = zeros(3, numel(thetaVec));
for k = 1:numel(thetaVec)
    r_ECEF(:,k) = Rz(-thetaVec(k)) * r_ECI;
end
idealHours = thetaVec / (2*pi) * 23.9345;
fig = figure('Name', 'Vector in rotating ECEF', 'Color', 'w');
plot(idealHours, r_ECEF(1,:), 'LineWidth', 1.8); hold on;
plot(idealHours, r_ECEF(2,:), 'LineWidth', 1.8);
plot(idealHours, r_ECEF(3,:), 'LineWidth', 1.8);
grid on; xlabel('Elapsed time (hours; one idealized Earth rotation)');
ylabel('Vector component (normalized units)');
title('Components of an inertially fixed vector in the rotating ECEF frame');
legend('ECEF x','ECEF y','ECEF z','Location','best');
saveas(fig, fullfile(outDir, '05_eci_fixed_vector_in_ecef_matlab.png'));

%% 7) Animation: ECEF axes rotate relative to fixed ECI axes
nFrames = 48;
fig = figure('Name', 'ECI and ECEF rotation', 'Color', 'w');
[xs, ys, zs] = sphere(28);
surf(xs, ys, zs, 'FaceAlpha', 0.10, 'EdgeColor', 'none');
hold on; axis equal; grid on;
axis([-1.5 1.5 -1.5 1.5 -1.5 1.5]);
xlabel('X'); ylabel('Y'); zlabel('Z'); view(35, 25);
axisLinesECI = gobjects(1,3); axisLinesECEF = gobjects(1,3);
axisColors = lines(3); axisNames = {'X','Y','Z'};
for k = 1:3
    basis = eye(3);
    axisLinesECI(k) = plot3([0 basis(1,k)], [0 basis(2,k)], ...
        [0 basis(3,k)], '-', 'Color', axisColors(k,:), 'LineWidth', 1.8);
    axisLinesECEF(k) = plot3([0 0], [0 0], [0 0], '--', ...
        'Color', axisColors(k,:), 'LineWidth', 3);
end
r_ECI = [1; 0.35; 0.2];
hPoint = plot3(r_ECI(1),r_ECI(2),r_ECI(3),'ko','MarkerFaceColor','k','MarkerSize',7);
hCoordinateText = text(-1.45,1.28,1.3,'','FontSize',9,'BackgroundColor','w');
legend([axisLinesECI axisLinesECEF hPoint], ...
    {'ECI X','ECI Y','ECI Z','ECEF X','ECEF Y','ECEF Z','Fixed vector'}, ...
    'Location','eastoutside');
for k = 1:nFrames
    theta = 2*pi*(k-1)/(nFrames-1);
    C_ECEF_ECI = Rz(-theta);
    C_ECI_ECEF = C_ECEF_ECI.';
    for j = 1:3
        ecefAxisInECI = C_ECI_ECEF(:,j);
        set(axisLinesECEF(j), 'XData',[0 ecefAxisInECI(1)], ...
            'YData',[0 ecefAxisInECI(2)], 'ZData',[0 ecefAxisInECI(3)]);
    end
    % A fixed inertial vector has changing ECEF components.
    r_ECEF_now = C_ECEF_ECI * r_ECI;
    % Display the changing coordinates of the same inertially fixed vector.
    set(hCoordinateText,'String',sprintf('Fixed vector components in ECEF\n[%.2f, %.2f, %.2f]', ...
        r_ECEF_now(1),r_ECEF_now(2),r_ECEF_now(3)));
    title(sprintf('ECI fixed; ECEF rotates about z | Earth angle = %.0f°', rad2deg(theta)));
    drawnow;
    if k == 1
        frame = getframe(fig); [im, map] = rgb2ind(frame2im(frame), 256);
        imwrite(im, map, fullfile(outDir,'eci_ecef_rotation_matlab.gif'), ...
            'gif', 'LoopCount', Inf, 'DelayTime', 1/12);
    else
        frame = getframe(fig); [im, map] = rgb2ind(frame2im(frame), 256);
        imwrite(im, map, fullfile(outDir,'eci_ecef_rotation_matlab.gif'), ...
            'gif', 'WriteMode', 'append', 'DelayTime', 1/12);
    end
end

%% 8) Animation: body axes move relative to ENU using lecture Euler sequence
fig = figure('Name', 'Body attitude relative to ENU', 'Color', 'w');
axis equal; grid on; hold on; view(35,25);
axis([-1.2 1.2 -1.2 1.2 -1.2 1.2]);
xlabel('East'); ylabel('North'); zlabel('Up');
enuColors = lines(3); enuNames = {'ENU East','ENU North','ENU Up'};
for k = 1:3
    b = eye(3);
    plot3([0 b(1,k)], [0 b(2,k)], [0 b(3,k)], ':', ...
        'Color',enuColors(k,:), 'LineWidth',1.6);
end
bodyLines = gobjects(1,3); bodyNames = {'Body x','Body y','Body z'};
for k = 1:3
    bodyLines(k) = plot3([0 0],[0 0],[0 0],'-', ...
        'Color',enuColors(k,:), 'LineWidth',3);
end
legend([bodyLines], bodyNames, 'Location','eastoutside');
for k = 1:nFrames
    phase = 2*pi*(k-1)/(nFrames-1);
    yaw = deg2rad(65)*(k-1)/(nFrames-1);
    pitch = deg2rad(18)*sin(phase);
    roll = deg2rad(25)*cos(phase);
    % Explicit lecture sequence: the rightmost rotation acts first.
    C_ENU_BODY = Rz(yaw) * Rx(pitch) * Ry(roll);
    for j = 1:3
        b = C_ENU_BODY(:,j);
        set(bodyLines(j),'XData',[0 b(1)],'YData',[0 b(2)],'ZData',[0 b(3)]);
    end
    title(sprintf('Body axes in ENU | yaw %.0f°, pitch %.0f°, roll %.0f°', ...
        rad2deg(yaw),rad2deg(pitch),rad2deg(roll)));
    drawnow;
    if k == 1
        frame = getframe(fig); [im, map] = rgb2ind(frame2im(frame), 256);
        imwrite(im, map, fullfile(outDir,'body_attitude_in_enu_matlab.gif'), ...
            'gif', 'LoopCount', Inf, 'DelayTime', 1/12);
    else
        frame = getframe(fig); [im, map] = rgb2ind(frame2im(frame), 256);
        imwrite(im, map, fullfile(outDir,'body_attitude_in_enu_matlab.gif'), ...
            'gif', 'WriteMode', 'append', 'DelayTime', 1/12);
    end
end

fprintf('\nMATLAB graph files and GIF animations saved in:\n%s\n', outDir);
fprintf('Lecture 2 animation and graph tests completed.\n');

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
    sp = sin(phi); cp = cos(phi); sl = sin(lambda); cl = cos(lambda);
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
