function dcp = pressure_jump(A,theta)
% Lower minus upper Cp. The chord angle theta is in radians.
validateattributes(theta,{'numeric'},{'real','>',0,'<=',pi})
g = A(1)./tan(theta/2);
for n = 1:numel(A)-1
    g = g + A(n+1)*sin(n*theta);
end
dcp = 4*g;
end
