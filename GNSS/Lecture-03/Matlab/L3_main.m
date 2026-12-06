%% Lecture 3 — Time Derivatives and Earth Model
clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

fprintf('L3 MATLAB validation\n');
% Round-trip geodetic/ECEF tests
cases = [0 0 0; 45 30 1200; -70 150 25000; 89 -40 100];
for k=1:size(cases,1)
    phi=deg2rad(cases(k,1)); lam=deg2rad(cases(k,2)); h=cases(k,3);
    xyz=l3_earth_model('geodetic2ecef',phi,lam,h);
    llh=l3_earth_model('ecef2geodetic',xyz);
    assert(abs(llh(1)-phi)<1e-9);
    assert(abs(atan2(sin(llh(2)-lam),cos(llh(2)-lam)))<1e-9);
    assert(abs(llh(3)-h)<1e-3);
end
disp('PASS: WGS-84 geodetic/ECEF round-trip checks');

% DCM derivative finite-difference check
w=[0;0;0.8]; t=0.4; dt=1e-6;
C=@(tt) [cos(0.8*tt) -sin(0.8*tt) 0; ...
         sin(0.8*tt)  cos(0.8*tt) 0; 0 0 1];
CdotFD=(C(t+dt)-C(t-dt))/(2*dt);
Cdot=l3_earth_model('dcmderivative',C(t),w);
fprintf('DCM derivative finite-difference error: %.3e\n',norm(CdotFD-Cdot));

phi=deg2rad(45); radii=l3_earth_model('radii',phi);
fprintf('At 45 deg: N = %.3f m, M = %.3f m\n',radii{1},radii{2});
fprintf('Somigliana normal gravity at 45 deg: %.8f m/s^2\n', ...
    l3_earth_model('gravity',phi,0));

%% Animated example 1: rotating reference frame
figure('Name','Rotating-frame transport animation','Color','w');
axis equal; grid on; view(35,25); xlim([-1.5 1.5]); ylim([-1.5 1.5]); zlim([-0.5 1.2]);
xlabel('x_A'); ylabel('y_A'); zlabel('z_A');
title('Rotating frame: axes and a vector fixed in B');
hold on;
wz=0.8; vB=[1;0.55;0.25];
for k=1:120
    cla; hold on; grid on; axis equal;
    xlim([-1.5 1.5]); ylim([-1.5 1.5]); zlim([-0.5 1.2]); view(35,25);
    xlabel('x_A'); ylabel('y_A'); zlabel('z_A');
    th=2*pi*(k-1)/119; C=[cos(th) -sin(th) 0; sin(th) cos(th) 0; 0 0 1];
    cols={'r','g','b'};
    for j=1:3
        quiver3(0,0,0,C(1,j),C(2,j),C(3,j),1,'Color',cols{j},'LineWidth',2);
    end
    r=C*vB;
    quiver3(0,0,0,r(1),r(2),r(3),1,'k','LineWidth',2,'MaxHeadSize',.25);
    quiver3(0,0,0,0,0,.7,1,'m','LineWidth',2);
    title(sprintf('Rotating frame: t = %.2f s',th/wz));
    drawnow; pause(0.025);
end

%% Animated example 2: WGS-84 ellipsoid and moving geodetic point
figure('Name','WGS-84 animated point','Color','w');
[a,f]=deal(6378137,1/298.257223563); b=a*(1-f);
[u,v]=meshgrid(linspace(0,2*pi,70),linspace(-pi/2,pi/2,36));
X=a*cos(v).*cos(u)/1e6; Y=a*cos(v).*sin(u)/1e6; Z=b*sin(v)/1e6;
surf(X,Y,Z,'EdgeColor','none','FaceAlpha',0.22); hold on; axis equal;
xlabel('ECEF x (10^6 m)'); ylabel('ECEF y (10^6 m)'); zlabel('ECEF z (10^6 m)');
title('WGS-84 ellipsoid: geodetic point and ellipsoid normal');
phi=deg2rad(35); h=1500;
for k=1:120
    lam=2*pi*(k-1)/119;
    xyz=l3_earth_model('geodetic2ecef',phi,lam,h)/1e6;
    n=[cos(phi)*cos(lam);cos(phi)*sin(lam);sin(phi)];
    q=xyz+0.55*n;
    cla; surf(X,Y,Z,'EdgeColor','none','FaceAlpha',0.22); hold on;
    plot3(xyz(1),xyz(2),xyz(3),'ro','MarkerFaceColor','r','MarkerSize',7);
    plot3([xyz(1) q(1)],[xyz(2) q(2)],[xyz(3) q(3)],'r-','LineWidth',2);
    axis equal; xlabel('ECEF x (10^6 m)'); ylabel('ECEF y (10^6 m)');
    zlabel('ECEF z (10^6 m)'); title('WGS-84 geodetic point and local ellipsoid normal');
    drawnow; pause(0.025);
end
