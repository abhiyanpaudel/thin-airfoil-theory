[cl,cm] = thin_airfoil('0012',3);
assert(abs(cl-2*pi*deg2rad(3)) < 1e-12 && abs(cm) < 1e-12)
[cl,cm] = thin_airfoil('2512',0);
assert(abs(cl-0.08*pi) < 1e-12 && abs(cm+0.02*pi) < 1e-12)

k = 0.75;
h = acos(1-2*k);
d = deg2rad(5);
[cl,cm] = thin_airfoil('0012',0,5,k);
assert(abs(cl-2*d*(pi-h+sin(h))) < 1e-12)
assert(abs(cm-d*(sin(2*h)/4-sin(h)/2)) < 1e-12)

theta = ((1:1024)-0.5)*pi/1024;
x = (1-cos(theta))/2;
for series = {'0012','2412','4412'}
    [~,~,~,a0] = thin_airfoil(series{1},0,4);
    [cl,cm,A] = thin_airfoil(series{1},a0+rad2deg(0.5/(2*pi)),4);
    dcl = pressure_jump(A,theta).*sin(theta)*pi/2048;
    assert(abs(cl-0.5) < 1e-12 && abs(sum(dcl)-cl) < 1e-12)
    assert(abs(sum((0.25-x).*dcl)-cm) < 1e-12)
end
disp('Flat plate, camber, flap and pressure integrations passed.')
