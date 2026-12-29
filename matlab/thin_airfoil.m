function [cl,cm,A,alpha0] = thin_airfoil(series,alpha,flap,hinge,modes)
% Angles in degrees. Positive flap deflection is down.
if nargin < 3, flap = 0; end
if nargin < 4, hinge = 0.75; end
if nargin < 5, modes = 12; end
if isstring(series) && isscalar(series), series = char(series); end
if ~ischar(series) || size(series,1) ~= 1 || isempty(regexp(series,'^[0-9]{4}$','once'))
    error('Use a four-digit NACA string.')
end
m = str2double(series(1))/100;
p = str2double(series(2))/10;
if xor(m == 0,p == 0)
    error('Invalid camber or camber location.')
end
validateattributes(alpha,{'numeric'},{'real','finite','scalar'})
validateattributes(flap,{'numeric'},{'real','finite','scalar'})
validateattributes(hinge,{'numeric'},{'real','scalar','>',0,'<',1})
validateattributes(modes,{'numeric'},{'real','scalar','integer','>=',2})

b = acos(1-2*p);
h = acos(1-2*hinge);
delta = deg2rad(flap);
A = zeros(1,modes+1);
for n = 0:modes
    s = 0;
    if m > 0
        s = m*segment(n,b,p)/p^2 + m*(segment(n,pi,p)-segment(n,b,p))/(1-p)^2;
    end
    s = s - delta*(J(n,pi)-J(n,h));
    A(n+1) = 2*s/pi;
end
A(1) = deg2rad(alpha) - A(1)/2;
cl = pi*(2*A(1)+A(2));
cm = pi*(A(3)-A(2))/4;
alpha0 = alpha - rad2deg(cl/(2*pi));
end

function y = segment(n,t,p)
y = (2*p-1)*J(n,t) + (J(n-1,t)+J(n+1,t))/2;
end

function y = J(n,t)
if n == 0
    y = t;
else
    y = sin(n*t)/n;
end
end
