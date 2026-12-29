clear
cl_target = 0.5;
theta = ((1:600)-0.5)*pi/600;
x = (1-cos(theta))/2;
figure
hold on
for code = {'0012','2412','4412'}
    series = code{1};
    [~,~,~,alpha0] = thin_airfoil(series,0);
    alpha = alpha0 + rad2deg(cl_target/(2*pi));
    [cl,cm,A] = thin_airfoil(series,alpha);
    fprintf('NACA %s    alpha = %7.4f deg    cl = %.4f    cm_c4 = %8.5f\n',series,alpha,cl,cm)
    plot(x,pressure_jump(A,theta),'DisplayName',series)
end
xlabel('x/c')
ylabel('C_{p,lower} - C_{p,upper}')
xlim([0.01 1])
legend show
grid on
