%% Basic Navigational Mathematics — MATLAB examples
% Based on the lecture slides: vector components, DCMs, angular velocity, skew-symmetric 
% matrices, least squares, and first-order linearization. Run this script section-by-section 
% or press Run.

clear; clc; close all;
format short g;
%% 1) Vector components and Direction Cosine Matrix (DCM)
% r_k contains components of the same physical vector in frame k.

r_k = [10; 0; 0];
theta = deg2rad(30);

R_mk = [cos(theta), -sin(theta), 0;
    sin(theta),  cos(theta), 0;
    0,           0,          1];  % maps k-components to m-components

r_m = R_mk * r_k;

disp('1) VECTOR COMPONENTS AND DCM');
disp('r in frame k:'); disp(r_k);
disp('R_mk:'); disp(R_mk);
disp('r in frame m:'); disp(r_m);
fprintf('Lengths before/after: %.4f, %.4f\n', norm(r_k), norm(r_m));
fprintf('Orthogonality error ||C*C'' - I||: %.3e\n', ...
    norm(R_mk*R_mk' - eye(3)));
fprintf('det(R): %.4f\n', det(R_mk));

% Reverse transformation: for an orthogonal DCM, inverse = transpose.
r_k_recovered = R_mk' * r_m;
disp('Recovered r in frame k:'); disp(r_k_recovered);

% Composition example: rightmost matrix acts first.
phi = deg2rad(15);
R_x = [1 0 0; 0 cos(phi) -sin(phi); 0 sin(phi) cos(phi)];
R_nk = R_x * R_mk;
disp('Composed transform R_nk = R_x(15 deg)*R_mk:'); disp(R_nk);
%% 2) Angular velocity and skew-symmetric matrix

omega = [0.2; -0.1; 0.5];   % rad/s
r = [2; 1; -0.5];

Omega = [    0,      -omega(3),  omega(2);
    omega(3),      0,     -omega(1);
    -omega(2),  omega(1),      0];

disp('2) ANGULAR VELOCITY AND SKEW MATRIX');
disp('omega (rad/s):'); disp(omega);
disp('[omega]_x:'); disp(Omega);
disp('Omega'' + Omega (should be zero):'); disp(Omega' + Omega);
disp('Omega*r:'); disp(Omega*r);
disp('cross(omega,r):'); disp(cross(omega,r));
fprintf('Cross-product consistency: %d\n', ...
    norm(Omega*r - cross(omega,r)) < 1e-12);

% First-order illustration of dr/dt = omega x r.
dt = 0.01;
r_next = r + dt * Omega*r;
disp('First-order r(t+dt) approximation:'); disp(r_next);
%% 3) Linear least-squares estimation
% Estimate y = a + b*t from noisy observations.

rng(7);                         % reproducible example
t = linspace(0,10,15)';
a_true = 2.0;
b_true = 0.8;
y = a_true + b_true*t + 0.7*randn(size(t));

H = [ones(size(t)), t];
x_hat = H \ y;                  % numerically preferred LS solution
y_hat = H*x_hat;
residual = y - y_hat;

disp('3) LINEAR LEAST-SQUARES ESTIMATION');
disp('Estimated [a; b]:'); disp(x_hat);
fprintf('True [a; b] = [%.2f; %.2f]\n', a_true, b_true);
fprintf('Residual sum of squares: %.4f\n', residual'*residual);
fprintf('Rank(H): %d\n', rank(H));

figure;
plot(t,y,'o','DisplayName','Measurements'); hold on;
plot(t,y_hat,'-','LineWidth',1.5,'DisplayName','Least-squares fit');
xlabel('Time'); ylabel('Measurement');
title('Linear Least-Squares Estimation');
grid on; legend('Location','best');
%% 4) First-order linearization
% Nonlinear measurement: z = h(x) = x^2. Around x0: h(x0+dx) ~= h(x0) + H*dx, 
% H = dh/dx evaluated at x0.

x0 = 3.0;
dx = 0.2;
h = @(x) x.^2;
Jacobian = 2*x0;

exact_value = h(x0 + dx);
linear_value = h(x0) + Jacobian*dx;

disp('4) FIRST-ORDER LINEARIZATION');
fprintf('Nominal state x0: %.3f\n',x0);
fprintf('Perturbation dx: %.3f\n',dx);
fprintf('Jacobian: %.3f\n',Jacobian);
fprintf('Exact h(x0+dx): %.4f\n',exact_value);
fprintf('First-order approximation: %.4f\n',linear_value);
fprintf('Approximation error: %.4f\n',exact_value-linear_value);

dx_values = linspace(-0.8,0.8,200);
exact_curve = h(x0+dx_values);
linear_curve = h(x0) + Jacobian*dx_values;

figure;
plot(dx_values,exact_curve,'LineWidth',1.5,'DisplayName','Nonlinear model');
hold on;
plot(dx_values,linear_curve,'--','LineWidth',1.5, ...
    'DisplayName','First-order model');
xline(0,':');
xlabel('State error dx'); ylabel('Measurement');
title('Local Linearization Around the Nominal State');
grid on; legend('Location','best');