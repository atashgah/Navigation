%% GPS / GNSS Lecture 5 — Realistic Educational Simulation
% Topics demonstrated:
%   1) Three GPS segments (space, control, user)
%   2) Nominal 24-slot / 6-plane constellation geometry
%   3) GPS L1 C/A PRN generation and acquisition (Doppler + code phase)
%   4) Ranging code versus navigation data (1 ms vs 20 ms)
%   5) L1 / L2 dual-frequency ionosphere-free pseudorange positioning
%   6) Modern civil signal frequencies: L2C, L5 and L1C
%
% This is an educational system-level model, not an ICD-compliant receiver.
% It uses circular satellite orbits, simplified atmosphere and synthetic
% residual errors. See README.md for assumptions and limitations.
%
% Requirements: MATLAB R2019b or later recommended; base MATLAB only.
% Run this file from MATLAB. Outputs are written to MATLAB/Results.

clear; clc; close all;
rng(7);

%% Constants and lecture parameters
c = 299792458;
muEarth = 3.986004418e14;
Re = 6378137;
omegaEarth = 7.2921151467e-5;
Rorbit = 26560000;
inc = deg2rad(55);
planes = 6; satsPerPlane = 4; nSats = 24;
Torb = 2*pi*sqrt(Rorbit^3/muEarth);
fL1 = 1575.42e6; fL2 = 1227.60e6; fL5 = 1176.45e6;
chipRate = 1.023e6; navRate = 50;
elevMask = deg2rad(10);

scriptDir = fileparts(mfilename('fullpath'));
outDir = fullfile(scriptDir, 'Results');
if ~exist(outDir, 'dir'), mkdir(outDir); end

fprintf('GPS / GNSS Lecture 5 simulation\n');
fprintf('Nominal constellation: %d slots, %d planes, inclination 55 deg\n', nSats, planes);
fprintf('Orbit radius: %.1f km; altitude: %.1f km; period: %.2f h\n', ...
    Rorbit/1000, (Rorbit-Re)/1000, Torb/3600);

%% 1. Three GPS segments architecture
fig = figure('Color','w','Position',[100 100 1200 580]); axis off; hold on;
axis([0 12 0 6]);
boxX = [0.45 4.45 8.45]; boxW = 3.1; boxY = 2.1; boxH = 2.5;
colors = {[0.86 0.93 1.0],[0.90 0.96 0.90],[1.0 0.94 0.84]};
titles = {'SPACE SEGMENT','CONTROL SEGMENT','USER SEGMENT'};
texts = {sprintf('24-slot nominal model\nBroadcast PRN ranging codes\nNavigation data: orbit + clock'), ...
         sprintf('Monitor orbit and clock\nEstimate corrections / health\nUpload navigation data'), ...
         sprintf('Acquire and track signals\nForm code / phase / Doppler\nEstimate position, velocity, time')};
for k=1:3
    rectangle('Position',[boxX(k) boxY boxW boxH],'Curvature',0.08, ...
        'FaceColor',colors{k},'EdgeColor',[0.14 0.28 0.42],'LineWidth',1.8);
    text(boxX(k)+boxW/2,boxY+boxH-0.5,titles{k},'HorizontalAlignment','center', ...
        'FontWeight','bold','FontSize',12,'Color',[0.08 0.23 0.38]);
    text(boxX(k)+boxW/2,boxY+0.95,texts{k},'HorizontalAlignment','center', ...
        'FontSize',10.5,'Color',[0.12 0.19 0.24],'VerticalAlignment','middle');
end
annotation('arrow',[0.30 0.36],[0.60 0.60],'LineWidth',1.8);
annotation('arrow',[0.63 0.69],[0.60 0.60],'LineWidth',1.8);
text(6,5.35,'GPS SYSTEM ARCHITECTURE — THREE INTERDEPENDENT SEGMENTS', ...
    'HorizontalAlignment','center','FontSize',14,'FontWeight','bold');
text(6,0.85,'The receiver turns satellite radio measurements into a PVT solution.', ...
    'HorizontalAlignment','center','FontSize',11);
saveas(fig,fullfile(outDir,'01_three_gps_segments.png'));

%% 2. 3-D nominal constellation and animated orbital motion
fig = figure('Color','w','Position',[100 80 900 760]);
[xE,yE,zE] = sphere(35);
hEarth=surf(xE*Re/1000,yE*Re/1000,zE*Re/1000,'FaceColor',[0.35 0.62 0.82], ...
    'FaceAlpha',0.45,'EdgeColor','none'); hold on;
hOrbit=[];
for p=0:planes-1
    u = linspace(0,2*pi,240);
    raan = deg2rad(60*p);
    x = Rorbit/1000*cos(u);
    y = Rorbit/1000*sin(u)*cos(inc);
    z = Rorbit/1000*sin(u)*sin(inc);
    xp = x*cos(raan)-y*sin(raan);
    yp = x*sin(raan)+y*cos(raan);
    hTmp=plot3(xp,yp,z,'LineWidth',1.0);
    if p==0, hOrbit=hTmp; end
end
satXYZ = zeros(nSats,3);
for k=1:nSats, satXYZ(k,:) = satelliteECI(0,k,Rorbit,muEarth,inc); end
hSats=scatter3(satXYZ(:,1)/1000,satXYZ(:,2)/1000,satXYZ(:,3)/1000,38,[0.82 0.15 0.13],'filled');
rxXYZ = geodetic2ecef(35.70,51.40,1200);
hReceiver=scatter3(rxXYZ(1)/1000,rxXYZ(2)/1000,rxXYZ(3)/1000,80,[0.1 0.55 0.25],'^','filled');
axis equal; grid on; xlim([-29000 29000]); ylim([-29000 29000]); zlim([-29000 29000]);
 xlabel('ECI X (km)'); ylabel('ECI Y (km)'); zlabel('ECI Z (km)');
title('Nominal GPS-like constellation: 24 slots in 6 orbital planes');
legend([hEarth hOrbit hSats hReceiver],{'Earth','Orbital plane','GPS-like satellites','Example receiver'},'Location','northwest');
view(38,25); saveas(fig,fullfile(outDir,'02_gps_constellation_3d.png'));

% GIF propagation: one nominal orbital period represented by 24 frames.
gifFile = fullfile(outDir,'gps_constellation_animation.gif');
figA = figure('Color','w','Position',[100 80 900 700]);
for frame=1:24
    clf; surf(xE*Re/1000,yE*Re/1000,zE*Re/1000,'FaceColor',[0.35 0.62 0.82], ...
        'FaceAlpha',0.45,'EdgeColor','none'); hold on;
    for p=0:planes-1
        u=linspace(0,2*pi,180); raan=deg2rad(60*p);
        x=Rorbit/1000*cos(u); y=Rorbit/1000*sin(u)*cos(inc); z=Rorbit/1000*sin(u)*sin(inc);
        plot3(x*cos(raan)-y*sin(raan),x*sin(raan)+y*cos(raan),z,'LineWidth',0.8);
    end
    tFrame=(frame-1)*Torb/24; pNow=zeros(nSats,3);
    for k=1:nSats, pNow(k,:)=satelliteECI(tFrame,k,Rorbit,muEarth,inc); end
    scatter3(pNow(:,1)/1000,pNow(:,2)/1000,pNow(:,3)/1000,34,[0.82 0.15 0.13],'filled');
    axis equal; grid on; xlim([-29000 29000]); ylim([-29000 29000]); zlim([-29000 29000]);
    xlabel('ECI X (km)'); ylabel('ECI Y (km)'); zlabel('ECI Z (km)');
    title(sprintf('GPS-like constellation propagation — t = %.2f h',tFrame/3600)); view(38,25);
    drawnow;
    fr=getframe(figA); [im,map]=rgb2ind(frame2im(fr),256);
    if frame==1
        imwrite(im,map,gifFile,'gif','LoopCount',Inf,'DelayTime',0.20);
    else
        imwrite(im,map,gifFile,'gif','WriteMode','append','DelayTime',0.20);
    end
end
close(figA);

%% 3. User-segment visibility and a 120-second PVT simulation
latDeg=35.70; lonDeg=51.40; hM=1200;
rxTrue=geodetic2ecef(latDeg,lonDeg,hM);
enuR=ecefToENU(latDeg,lonDeg);
satClockM=randn(nSats,1)*1.0;
satOrbitErr=randn(nSats,3)*0.7;
durationS=750; % 12.5 minutes: matches one 25-frame legacy LNAV cycle.
results=zeros(durationS,13);
snapshot=struct();
x0=[rxTrue(:)+[250;-180;120];0];
for it=1:durationS
    t=it-1;
    satVisible=[]; elev=[]; az=[]; ids=[]; ranges=[]; iono=[]; tropo=[]; orbTerm=[];
    for k=1:nSats
        satApprox=satelliteECEF(t,k,Rorbit,muEarth,inc,omegaEarth);
        tau=norm(satApprox-rxTrue)/c;
        satTx=satelliteECEF(t-tau,k,Rorbit,muEarth,inc,omegaEarth);
        satRx=earthRotateToReceive(satTx,tau,omegaEarth);
        [azK,elK]=azEl(rxTrue,satRx,enuR);
        if elK<elevMask, continue; end
        rho=norm(satRx-rxTrue); uLOS=(satRx-rxTrue)/rho;
        mapping=1/sqrt(1-(Re*cos(elK)/(Re+350000))^2);
        ionoK=(7.0+0.6*sin(2*pi*t/300+0.2*k))*mapping;
        tropoK=2.3/max(sin(elK),0.08);
        satVisible=[satVisible;satRx(:)']; %#ok<AGROW>
        elev=[elev;elK]; az=[az;azK]; ids=[ids;k]; ranges=[ranges;rho]; %#ok<AGROW>
        iono=[iono;ionoK]; tropo=[tropo;tropoK]; orbTerm=[orbTerm;dot(uLOS,satOrbitErr(k,:)')]; %#ok<AGROW>
    end
    nVis=numel(ids);
    if nVis<4, continue; end
    recClock=75+0.12*t+2*sin(2*pi*t/180);
    mpSigma=0.25+1.0*exp(-rad2deg(elev)/18);
    common=ranges+recClock-satClockM(ids)+tropo+orbTerm;
    noise1=1.2*randn(nVis,1); noise2=1.2*randn(nVis,1);
    multipath=mpSigma.*randn(nVis,1);
    pL1=common+iono+multipath+noise1;
    pL2=common+iono*(fL1/fL2)^2+multipath+noise2;
    pIF=(fL1^2*pL1-fL2^2*pL2)/(fL1^2-fL2^2);
    solL1=solveWLS(satVisible,pL1,elev,x0);
    solIF=solveWLS(satVisible,pIF,elev,x0);
    errL1=solL1(1:3)-rxTrue(:); errIF=solIF(1:3)-rxTrue(:);
    los=(satVisible-rxTrue(:)') ./ vecnorm(satVisible-rxTrue(:)',2,2);
    G=[-los ones(nVis,1)]; Q=pinv(G'*G); pdop=sqrt(trace(Q(1:3,1:3)));
    results(it,:)=[t nVis pdop norm(errL1) norm(errIF) errL1' errIF' solL1(4) solIF(4)];
    if it==1
        snapshot.ids=ids; snapshot.az=az; snapshot.el=elev; snapshot.pL1=pL1; snapshot.pL2=pL2; snapshot.pIF=pIF;
    end
end
valid=results(:,2)>=4; results=results(valid,:);

% Skyplot / elevation snapshot.
fig=figure('Color','w','Position',[100 100 1200 560]);
subplot(1,2,1);
polarplot(deg2rad(snapshot.az),90-rad2deg(snapshot.el),'o','MarkerFaceColor',[0.22 0.55 0.42]);
ax=gca; ax.ThetaZeroLocation='top'; ax.ThetaDir='clockwise'; ax.RLim=[0 90];
ax.RTick=[0 30 60 80]; ax.RTickLabel={'90','60','30','10'};
title('Visible satellites at t = 0 s (10° mask)');
subplot(1,2,2);
bar(rad2deg(snapshot.el),'FaceColor',[0.22 0.55 0.42]); hold on; yline(10,'r--','10° mask');
xticks(1:numel(snapshot.ids)); xticklabels(compose('G%02d',snapshot.ids)); xtickangle(45);
ylabel('Elevation (degrees)'); title(sprintf('Tracked satellites (%d visible)',numel(snapshot.ids))); grid on;
saveas(fig,fullfile(outDir,'03_skyplot_visibility.png'));

%% 4. C/A ranging code and 50-bps navigation data
ca=generateCACode(1);
fig=figure('Color','w','Position',[100 100 1100 650]);
subplot(2,1,1);
showChips=120; stairs((0:showChips-1)/chipRate*1e3,ca(1:showChips),'LineWidth',1.0);
xlabel('Time (ms)'); ylabel('C/A chip'); ylim([-1.35 1.35]); grid on;
title('GPS L1 C/A ranging code — 1,023 chips per 1-ms epoch');
subplot(2,1,2);
navBits=[1 0 1 1 0 0 1 0 1 0]; bitT=(0:numel(navBits)-1)/navRate*1e3;
levels=1-2*navBits; stairs(bitT,levels,'LineWidth',2); hold on;
for ms=0:200, xline(ms,'Color',[0.90 0.90 0.90]); end
for ms=0:20:200, xline(ms,'b--','Alpha',0.45); end
xlim([0 200]); ylim([-1.35 1.35]); xlabel('Time (ms)'); ylabel('Navigation bit');
yticks([-1 1]); yticklabels({'1','0'}); grid on;
title('Navigation data: 50 bit/s → 20 ms per bit; C/A code repeats every 1 ms');
saveas(fig,fullfile(outDir,'04_ca_code_vs_navigation_message.png'));

%% 5. Complex-baseband C/A signal acquisition: Doppler and code phase
prn=1; samplesPerChip=4; fs=chipRate*samplesPerChip;
codeSamples=repelem(ca,samplesPerChip); n=length(codeSamples); tt=(0:n-1)'/fs;
trueDoppler=1750; trueDelay=613;
clean=circshift(codeSamples(:),trueDelay).*exp(1j*2*pi*trueDoppler*tt);
noise=0.72*(randn(n,1)+1j*randn(n,1))/sqrt(2);
rx=clean+noise;
dopplerBins=-5000:250:5000;
codeFFTConj=conj(fft(codeSamples(:)));
corrMap=zeros(numel(dopplerBins),n);
for ii=1:numel(dopplerBins)
    wiped=rx.*exp(-1j*2*pi*dopplerBins(ii)*tt);
    cc=ifft(fft(wiped).*codeFFTConj);
    corrMap(ii,:)=abs(cc);
end
[peakVal,ind]=max(corrMap(:)); [bestI,bestSample]=ind2sub(size(corrMap),ind);
estDoppler=dopplerBins(bestI); estCode=(bestSample-1)/samplesPerChip;
heat=reshape(corrMap',samplesPerChip,1023,[]); heat=squeeze(max(heat,[],1))';
fig=figure('Color','w','Position',[100 100 1150 720]);
subplot(2,1,1); plot(tt(1:240)*1e3,real(rx(1:240))); hold on; plot(tt(1:240)*1e3,imag(rx(1:240)));
xlabel('Time (ms)'); ylabel('Amplitude'); title('Synthetic 1-ms complex-baseband GPS L1 C/A signal');
legend('I component','Q component'); grid on;
subplot(2,1,2); imagesc(0:1022,dopplerBins,heat); axis xy; colorbar; hold on;
plot(estCode,estDoppler,'rx','MarkerSize',12,'LineWidth',2);
xlabel('Code phase (chips)'); ylabel('Doppler frequency (Hz)');
title(sprintf('PRN %d acquisition search: Doppler × code phase',prn));
saveas(fig,fullfile(outDir,'05_acquisition_doppler_codephase.png'));

%% 6. PVT performance: L1 versus dual-frequency ionosphere-free code
fig=figure('Color','w','Position',[100 100 1100 680]);
subplot(2,1,1);
plot(results(:,1),results(:,4),'LineWidth',1.4); hold on;
plot(results(:,1),results(:,5),'LineWidth',1.4);
ylabel('3D position error (m)'); title('Static receiver PVT: code pseudorange solution');
legend('Single-frequency L1','Dual-frequency ionosphere-free'); grid on;
subplot(2,1,2);
plot(results(:,1),results(:,3),'LineWidth',1.4); hold on;
yyaxis right; plot(results(:,1),results(:,2),'--','LineWidth',1.2);
ylabel('Visible satellites'); yyaxis left; ylabel('PDOP'); xlabel('Simulation time (s)'); grid on;
title('Satellite geometry and visibility');
saveas(fig,fullfile(outDir,'06_pvt_error_pdop.png'));

%% 7. Traditional and modern civil GPS frequency plan
fig=figure('Color','w','Position',[100 100 1200 460]);
subplot(1,2,1); hold on;
freqs=[fL5 fL2 fL1]/1e6; labels={'L5','L2 / L2C','L1 / L1C'};
for k=1:3
    plot([freqs(k)-7 freqs(k)+7],[k k],'LineWidth',7);
    scatter(freqs(k),k,55,'k','filled');
    text(freqs(k),k+0.16,sprintf('%s  %.2f MHz',labels{k},freqs(k)), ...
        'HorizontalAlignment','center','FontSize',9);
end
xlim([1125 1625]); ylim([0.4 3.6]); yticks([]); xlabel('Frequency (MHz)');
grid on; title('Carrier frequencies');
subplot(1,2,2); axis off;
text(0.02,0.84,'L5: Protected aeronautical band; wider-band signal design.','Units','normalized','FontSize',10.5);
text(0.02,0.53,'L2C: Second civil frequency; supports dual-frequency ionospheric correction.','Units','normalized','FontSize',10.5);
text(0.02,0.22,'L1C: Improved civil design and GNSS interoperability.','Units','normalized','FontSize',10.5);
title('Purpose / feature');
sgtitle('GPS civil signal frequency plan discussed in the lecture');
saveas(fig,fullfile(outDir,'07_gps_signal_frequencies.png'));

%% 8. CSV outputs and summary
colNames={'time_s','visible_satellites','PDOP','L1_3D_error_m','IF_3D_error_m', ...
    'L1_error_X_m','L1_error_Y_m','L1_error_Z_m','IF_error_X_m','IF_error_Y_m','IF_error_Z_m', ...
    'L1_receiver_clock_bias_m','IF_receiver_clock_bias_m'};
T=array2table(results,'VariableNames',colNames);
writetable(T,fullfile(outDir,'pvt_time_series.csv'));
Ts=table(snapshot.ids(:),rad2deg(snapshot.az(:)),rad2deg(snapshot.el(:)),snapshot.pL1(:), ...
    snapshot.pL2(:),snapshot.pIF(:),'VariableNames', ...
    {'PRN','Azimuth_deg','Elevation_deg','Pseudorange_L1_m','Pseudorange_L2_m','P_IF_m'});
writetable(Ts,fullfile(outDir,'visible_satellite_snapshot.csv'));
Ta=table(prn,trueDoppler,estDoppler,trueDelay/samplesPerChip,estCode,peakVal/mean(corrMap(:)), ...
    'VariableNames',{'PRN','True_Doppler_Hz','Estimated_Doppler_Hz', ...
    'True_Code_Phase_chips','Estimated_Code_Phase_chips','Peak_Correlation'});
writetable(Ta,fullfile(outDir,'acquisition_summary.csv'));

fid=fopen(fullfile(outDir,'simulation_summary.txt'),'w');
fprintf(fid,'GPS / GNSS Lecture 5 simulation summary\n');
fprintf(fid,'======================================\n');
fprintf(fid,'Epochs: %d\n',size(results,1));
fprintf(fid,'Mean visible satellites: %.2f\n',mean(results(:,2)));
fprintf(fid,'Mean PDOP: %.3f\n',mean(results(:,3)));
fprintf(fid,'L1 3D RMS position error: %.3f m\n',sqrt(mean(results(:,4).^2)));
fprintf(fid,'Ionosphere-free 3D RMS position error: %.3f m\n',sqrt(mean(results(:,5).^2)));
fprintf(fid,'Acquisition Doppler: true %.1f Hz, estimated %.1f Hz\n',trueDoppler,estDoppler);
fprintf(fid,'Acquisition code phase: true %.2f chips, estimated %.2f chips\n',trueDelay/samplesPerChip,estCode);
fprintf(fid,'\nModel notes: nominal 24-slot circular-orbit constellation; simplified atmosphere;\n');
fprintf(fid,'synthetic clock/orbit residuals; GPS L1 C/A PRN acquisition at complex baseband.\n');
fclose(fid);

fprintf('\nSimulation complete. Results saved to:\n%s\n',outDir);
fprintf('Mean visible satellites: %.2f\n',mean(results(:,2)));
fprintf('Mean PDOP: %.3f\n',mean(results(:,3)));
fprintf('L1 3D RMS error: %.2f m\n',sqrt(mean(results(:,4).^2)));
fprintf('Iono-free 3D RMS error: %.2f m\n',sqrt(mean(results(:,5).^2)));
fprintf('Acquisition estimate: %.0f Hz, %.2f chips\n',estDoppler,estCode);

%% Local functions — base MATLAB only
function code=generateCACode(prn)
    taps=[2 6;3 7;4 8;5 9;1 9;2 10;1 8;2 9;3 10;2 3;3 4;5 6;6 7;7 8;8 9;9 10; ...
          1 4;2 5;3 6;4 7;5 8;6 9;1 3;4 6;5 7;6 8;7 9;8 10;1 6;2 7;3 8;4 9];
    if prn<1 || prn>32, error('PRN must be between 1 and 32.'); end
    g1=ones(1,10); g2=ones(1,10); codeBits=zeros(1,1023);
    for q=1:1023
        out1=g1(10); out2=xor(g2(taps(prn,1)),g2(taps(prn,2)));
        codeBits(q)=xor(out1,out2);
        fb1=xor(g1(3),g1(10));
        fb2=xor(xor(xor(xor(xor(g2(2),g2(3)),g2(6)),g2(8)),g2(9)),g2(10));
        g1=[fb1 g1(1:9)]; g2=[fb2 g2(1:9)];
    end
    code=1-2*double(codeBits);
end

function r= satelliteECI(t,k,R,mu,inc)
    plane=floor((k-1)/4); slot=mod(k-1,4);
    raan=deg2rad(60*plane); n=sqrt(mu/R^3);
    u0=2*pi*slot/4+2*pi*plane/24; u=n*t+u0;
    xo=R*cos(u); yo=R*sin(u);
    xi=xo; yi=yo*cos(inc); zi=yo*sin(inc);
    r=[xi*cos(raan)-yi*sin(raan), xi*sin(raan)+yi*cos(raan), zi]';
end

function r=satelliteECEF(t,k,R,mu,inc,omega)
    ri=satelliteECI(t,k,R,mu,inc); th=omega*t;
    r=[cos(th)*ri(1)+sin(th)*ri(2); -sin(th)*ri(1)+cos(th)*ri(2); ri(3)];
end

function r=earthRotateToReceive(rTx,tau,omega)
    a=omega*tau;
    r=[cos(a)*rTx(1)+sin(a)*rTx(2); -sin(a)*rTx(1)+cos(a)*rTx(2); rTx(3)];
end

function xyz=geodetic2ecef(latDeg,lonDeg,h)
    a=6378137; f=1/298.257223563; e2=f*(2-f);
    lat=deg2rad(latDeg); lon=deg2rad(lonDeg); N=a/sqrt(1-e2*sin(lat)^2);
    xyz=[(N+h)*cos(lat)*cos(lon); (N+h)*cos(lat)*sin(lon); (N*(1-e2)+h)*sin(lat)];
end

function R=ecefToENU(latDeg,lonDeg)
    lat=deg2rad(latDeg); lon=deg2rad(lonDeg);
    R=[-sin(lon) cos(lon) 0; -sin(lat)*cos(lon) -sin(lat)*sin(lon) cos(lat); ...
       cos(lat)*cos(lon) cos(lat)*sin(lon) sin(lat)];
end

function [az,el]=azEl(rx,sat,Renu)
    enu=Renu*(sat-rx); e=enu(1); n=enu(2); u=enu(3);
    az=mod(atan2(e,n),2*pi); el=atan2(u,hypot(e,n));
end

function sol=solveWLS(satXYZ,p,elev,x0)
    x=x0(1:3); cb=x0(4);
    for it=1:12
        d=satXYZ-x'; ranges=sqrt(sum(d.^2,2)); los=d./ranges;
        H=[-los ones(size(los,1),1)]; residual=p-(ranges+cb);
        sigma=1+2./max(sin(elev),0.12); sw=1./sigma;
        Hw=H.*sw; rw=residual.*sw;
        dx=(Hw'*Hw)\(Hw'*rw); x=x+dx(1:3); cb=cb+dx(4);
        if norm(dx(1:3))<1e-4 && abs(dx(4))<1e-4, break; end
    end
    sol=[x;cb];
end
