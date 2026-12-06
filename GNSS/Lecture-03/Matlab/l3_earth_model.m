function out = l3_earth_model(action, varargin)
% L3 Earth model and rotating-frame utilities.
% DCM convention: C_A_B maps components in B to components in A.
% omega_BA_A is angular velocity of B relative to A, resolved in A.
switch lower(action)
    case 'skew'
        w = varargin{1}(:);
        out = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0];
    case 'dcmderivative'
        C = varargin{1}; w = varargin{2}(:);
        out = l3_earth_model('skew',w)*C;
    case 'transport'
        r = varargin{1}(:); rdotB = varargin{2}(:); w = varargin{3}(:);
        out = rdotB + cross(w,r);
    case 'acceleration'
        r=varargin{1}(:); v=varargin{2}(:); aRel=varargin{3}(:);
        w=varargin{4}(:); alpha=varargin{5}(:);
        if numel(varargin)>=6, a0=varargin{6}(:); else, a0=zeros(3,1); end
        out = a0+aRel+2*cross(w,v)+cross(alpha,r)+cross(w,cross(w,r));
    case 'radii'
        phi=varargin{1}; [a,f]=wgs84(); e2=f*(2-f);
        den=sqrt(1-e2*sin(phi).^2);
        N=a./den; M=a*(1-e2)./den.^3;
        out={N,M};
    case 'geodetic2ecef'
        phi=varargin{1}; lam=varargin{2}; h=varargin{3};
        [a,f]=wgs84(); e2=f*(2-f); N=a./sqrt(1-e2*sin(phi).^2);
        out=[(N+h).*cos(phi).*cos(lam); ...
             (N+h).*cos(phi).*sin(lam); ...
             (N*(1-e2)+h).*sin(phi)];
    case 'ecef2geodetic'
        xyz=varargin{1}(:); [a,f]=wgs84(); e2=f*(2-f);
        x=xyz(1); y=xyz(2); z=xyz(3); p=hypot(x,y);
        lam=atan2(y,x);
        if p<1e-9
            phi=sign(z)*pi/2; b=a*(1-f); h=abs(z)-b;
        else
            phi=atan2(z,p*(1-e2)); h=0;
            for k=1:20
                N=a/sqrt(1-e2*sin(phi)^2);
                hNew=p/cos(phi)-N;
                phiNew=atan2(z,p*(1-e2*N/(N+hNew)));
                if abs(phiNew-phi)<1e-13 && abs(hNew-h)<1e-7
                    phi=phiNew; h=hNew; break
                end
                phi=phiNew; h=hNew;
            end
            N=a/sqrt(1-e2*sin(phi)^2); h=p/cos(phi)-N;
        end
        out=[phi;lam;h];
    case 'gravity'
        phi=varargin{1}; if numel(varargin)>=2, h=varargin{2}; else, h=0; end
        [a,~]=wgs84(); e2=6.6943799901413165e-3;
        gammaE=9.7803253359; k=0.00193185265241;
        s2=sin(phi).^2;
        gamma0=gammaE*(1+k*s2)./sqrt(1-e2*s2);
        out=gamma0.*(1-2*h/a+3*(h/a).^2);
    otherwise
        error('Unknown action: %s',action);
end
end

function [a,f]=wgs84()
a=6378137.0; f=1/298.257223563;
end
