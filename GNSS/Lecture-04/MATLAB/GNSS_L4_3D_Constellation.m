function GNSS_L4_3D_Constellation()
% GNSS Lecture 4 — Animated 3D GPS Constellation (MATLAB)
% Twenty-four illustrative GPS-like satellites in six circular orbital planes.
% The receiver is fixed on Earth's surface in the Earth-fixed frame.
% The animation is plotted in an Earth-centered inertial-like frame.
%
% IMPORTANT:
% - This is a pedagogical, simplified circular-orbit model.
% - It is not the operational GPS constellation or a broadcast ephemeris model.
% - Satellite visibility is approximated using a spherical Earth and elevation mask.
%
% MATLAB R2018a or later recommended.


%% 1. Constants and simulation settings
muEarth = 3.986004418e14;       % Earth gravitational parameter (m^3/s^2)
Re = 6371e3;                    % spherical Earth radius (m)
omegaEarth = 7.2921151467e-5;   % Earth rotation rate (rad/s)
semiMajorAxis = 26560e3;        % illustrative GPS orbital radius (m)
meanMotion = sqrt(muEarth/semiMajorAxis^3); % rad/s

numPlanes = 6;
satellitesPerPlane = 4;
numSat = numPlanes*satellitesPerPlane;
inc = deg2rad(55);              % illustrative orbital inclination
raanPlane = deg2rad(0:60:300);
planeIndex = repelem(1:numPlanes,satellitesPerPlane);
initialAnomaly = zeros(1,numSat);
for p = 1:numPlanes
    for q = 1:satellitesPerPlane
        m = (p-1)*satellitesPerPlane + q;
        initialAnomaly(m) = deg2rad((q-1)*90 + (p-1)*12);
    end
end
minElevationDeg = 5;            % display LOS only above this elevation mask

simulationDuration = 2*3600;   % 2 hours
numFrames = 241;
time = linspace(0,simulationDuration,numFrames);
plotScale = 1e6;                % plot distances in millions of meters

% Illustrative receiver location (not a user location).
receiverLatitude = deg2rad(35);
receiverLongitude = deg2rad(51);
receiverECEF = Re * [cos(receiverLatitude)*cos(receiverLongitude); ...
                    cos(receiverLatitude)*sin(receiverLongitude); ...
                    sin(receiverLatitude)];

%% 2. Precompute orbit rotations and satellite positions
R1 = [1 0 0; 0 cos(inc) -sin(inc); 0 sin(inc) cos(inc)];
R3 = zeros(3,3,numPlanes);
for p = 1:numPlanes
    Om = raanPlane(p);
    R3(:,:,p) = [cos(Om) -sin(Om) 0; ...
                 sin(Om)  cos(Om) 0; ...
                 0       0       1];
end

satHistory = zeros(numFrames,numSat,3);
receiverHistory = zeros(numFrames,3);
elevationHistory = zeros(numFrames,numSat);

for k = 1:numFrames
    tk = time(k);

    % Earth-fixed receiver transformed into the inertial plotting frame.
    thetaEarth = omegaEarth*tk;
    Rearth = [cos(thetaEarth) -sin(thetaEarth) 0; ...
              sin(thetaEarth)  cos(thetaEarth) 0; ...
              0                0               1];
    receiverNow = Rearth*receiverECEF;
    receiverHistory(k,:) = receiverNow.';

    % Circular Keplerian motion for each illustrative satellite.
    satNow = zeros(numSat,3);
    up = receiverNow/norm(receiverNow);
    for m = 1:numSat
        argumentLatitude = initialAnomaly(m) + meanMotion*tk;
        positionPerifocal = semiMajorAxis * ...
            [cos(argumentLatitude); sin(argumentLatitude); 0];
        positionInertial = R3(:,:,planeIndex(m))*R1*positionPerifocal;
        satNow(m,:) = positionInertial.';

        lineOfSight = positionInertial - receiverNow;
        lineOfSight = lineOfSight/norm(lineOfSight);
        elevationHistory(k,m) = asind(max(-1,min(1,dot(lineOfSight,up))));
    end
    satHistory(k,:,:) = reshape(satNow,[1 numSat 3]);
end

%% 3. Create the 3D Earth and orbital scene
fig = figure('Color','w','Name','GNSS — Animated 3D Constellation');
ax = axes('Parent',fig);
hold(ax,'on'); grid(ax,'on'); axis(ax,'equal');

[xEarth,yEarth,zEarth] = sphere(64);
hEarth = surf(ax,Re/plotScale*xEarth,Re/plotScale*yEarth, ...
    Re/plotScale*zEarth,'FaceColor',[0.18 0.48 0.72], ...
    'EdgeColor','none','FaceAlpha',0.96);

% Equator and reference meridians.
a = linspace(0,2*pi,361);
plot3(ax,Re/plotScale*cos(a),Re/plotScale*sin(a),zeros(size(a)), ...
    'Color',[0.92 0.94 0.98],'LineWidth',0.9);
for lon = [0 pi/2 pi 3*pi/2]
    lat = linspace(-pi/2,pi/2,181);
    x = Re*cos(lat)*cos(lon)/plotScale;
    y = Re*cos(lat)*sin(lon)/plotScale;
    z = Re*sin(lat)/plotScale;
    plot3(ax,x,y,z,'Color',[0.86 0.90 0.95],'LineWidth',0.7);
end

planeColors = lines(numPlanes);
hOrbit = gobjects(numPlanes,1);
hSat = gobjects(numSat,1);
hSatTrail = gobjects(numSat,1);
hLOS = gobjects(numSat,1);
hSatLabel = gobjects(numSat,1);

% Draw one nominal circular orbit path for each of the six planes.
uOrbit = linspace(0,2*pi,361);
for p = 1:numPlanes
    orbitPoints = R3(:,:,p)*R1 * ...
        [semiMajorAxis*cos(uOrbit); semiMajorAxis*sin(uOrbit); zeros(size(uOrbit))];
    hOrbit(p) = plot3(ax,orbitPoints(1,:)/plotScale, ...
        orbitPoints(2,:)/plotScale,orbitPoints(3,:)/plotScale,':', ...
        'Color',planeColors(p,:)*0.68,'LineWidth',1.0);
end

for m = 1:numSat
    thisColor = planeColors(planeIndex(m),:);
    hSatTrail(m) = plot3(ax,NaN,NaN,NaN,'-', ...
        'Color',thisColor,'LineWidth',1.1);
    hLOS(m) = plot3(ax,NaN,NaN,NaN,'--', ...
        'Color',thisColor,'LineWidth',0.9);
    hSat(m) = plot3(ax,NaN,NaN,NaN,'^','MarkerSize',8, ...
        'MarkerFaceColor',thisColor,'MarkerEdgeColor','k', ...
        'LineStyle','none');
    hSatLabel(m) = text(ax,0,0,0,sprintf(' G%02d',m), ...
        'Color',thisColor,'FontWeight','bold','FontSize',7.5);
end

hReceiverTrail = plot3(ax,NaN,NaN,NaN,'r-','LineWidth',2.2);
hReceiver = plot3(ax,NaN,NaN,NaN,'o','MarkerSize',9, ...
    'MarkerFaceColor',[1 0.2 0.15],'MarkerEdgeColor','k');
hReceiverLabel = text(ax,0,0,0,' Receiver','Color',[0.75 0.05 0.05], ...
    'FontWeight','bold','FontSize',9);
hVisibility = text(ax,-29,27,27,'','FontWeight','bold', ...
    'Color',[0.08 0.12 0.20],'FontSize',10);

xlabel(ax,'X (10^6 m)'); ylabel(ax,'Y (10^6 m)'); zlabel(ax,'Z (10^6 m)');
axis(ax,[-30 30 -30 30 -30 30]);
view(ax,38,24);
set(ax,'FontSize',10,'LineWidth',0.8);
titleHandle = title(ax,'Simplified 24-satellite GPS-like constellation — 3D animation');
camlight(ax,'headlight'); lighting(ax,'gouraud');
rotate3d(fig,'on');

% Video export is optional. Set true to save an MP4 in the current folder.
recordVideo = false;
if recordVideo
    writer = VideoWriter('GNSS_L4_3D_Constellation.mp4','MPEG-4');
    writer.FrameRate = 20;
    writer.Quality = 95;
    open(writer);
end

%% 4. Animate satellites, receiver, orbital trails, and visible LOS links
for k = 1:numFrames
    receiverNow = receiverHistory(k,:)/plotScale;
    satNow = squeeze(satHistory(k,:,:))/plotScale;

    set(hReceiver,'XData',receiverNow(1),'YData',receiverNow(2), ...
        'ZData',receiverNow(3));
    set(hReceiverLabel,'Position',receiverNow + [0.25 0.25 0.25]);
    set(hReceiverTrail,'XData',receiverHistory(1:k,1)/plotScale, ...
        'YData',receiverHistory(1:k,2)/plotScale, ...
        'ZData',receiverHistory(1:k,3)/plotScale);

    visibleCount = 0;
    for m = 1:numSat
        set(hSat(m),'XData',satNow(m,1),'YData',satNow(m,2), ...
            'ZData',satNow(m,3));
        set(hSatLabel(m),'Position',satNow(m,:) + [0.25 0.25 0.25]);
        set(hSatTrail(m),'XData',satHistory(1:k,m,1)/plotScale, ...
            'YData',satHistory(1:k,m,2)/plotScale, ...
            'ZData',satHistory(1:k,m,3)/plotScale);

        % Show a receiver-to-satellite link only when above the elevation mask.
        if elevationHistory(k,m) >= minElevationDeg
            visibleCount = visibleCount + 1;
            set(hLOS(m),'XData',[receiverNow(1) satNow(m,1)], ...
                'YData',[receiverNow(2) satNow(m,2)], ...
                'ZData',[receiverNow(3) satNow(m,3)],'Visible','on');
        else
            set(hLOS(m),'Visible','off');
        end
    end

    set(hVisibility,'String',sprintf( ...
        'Time: %5.1f min   |   Visible satellites: %d / %d   |   Elevation mask: %.1f deg', ...
        time(k)/60,visibleCount,numSat,minElevationDeg));
    titleHandle.String = sprintf('Simplified 24-satellite GPS-like constellation — t = %.1f min',time(k)/60);

    drawnow;
    if recordVideo
        writeVideo(writer,getframe(fig));
    end
end

if recordVideo
    close(writer);
    fprintf('Saved animation: GNSS_L4_3D_Constellation.mp4\n');
end

fprintf('Animation complete. Maximum visible satellites in this scenario: %d of %d.\n', ...
    max(sum(elevationHistory >= minElevationDeg,2)),numSat);

end % GNSS_L4_3D_Constellation
