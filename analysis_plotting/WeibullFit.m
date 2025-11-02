
%%% Fitting velocity data with Weibull Distribution

file='VAISALA_20220215.nc';

info=ncinfo(file);
epoch_time=ncread(file,'epoch_time');
vais_time=datetime(epoch_time,'ConvertFrom','epochtime','TimeZone','America/Denver');

speed=ncread(file,'Sm_wind_spd_avg');

%%% Stack height
h0=20;

%%% Fit Weibull to speed data
pd = fitdist(speed,'Weibull');
x_values = linspace(0,15,10000);
y = pdf(pd,x_values);

%%% Pull random list of velocities
test_vel=random(pd,[1000,1]);
test_time= datetime('02/14/2022 20:36:41');
classes=zeros(length(test_vel),1);

for n=1:length(test_vel)
    vel=test_vel(n);
    [cls,~]=stability_class_conc(vel,test_time);
    classes(n)=cls;
end

%%% Choose x,y,z in meters
xx=100;
yy=linspace(-50,50,400);
zz=40;

test_conc=zeros(length(test_vel),1);
test_sigz=zeros(length(test_vel),1);
test_sigy=zeros(length(test_vel),1);
test_h=zeros(length(test_vel),1);
test_xf=zeros(length(test_vel),1);
if isscalar(yy)
    for m=1:length(test_vel)
        vel=test_vel(m);
        stability=classes(m);
        [CCC,sigma_y,sigma_z,height,x_f]=GaussianConcPoint(xx,yy,zz,vel,stability);
        test_conc(m)=CCC;
        test_sigy(m)=sigma_y;
        test_sigz(m)=sigma_z;
        test_h(m)=height;
        test_xf(m)=x_f;
    end
else
    for m=1:length(test_vel)
        vel=test_vel(m);
        stability=classes(m);
        [CCC,sigma_y,sigma_z,height,x_f]=GaussianConcCube(xx,yy,zz,h0,vel,stability);
        CCC=mean(CCC);
        test_conc(m)=CCC;
        test_sigy(m)=sigma_y;
        test_sigz(m)=sigma_z;
        test_h(m)=height;
        test_xf(m)=x_f;
    end
end


figure
subplot(3,2,1)
histogram(speed,20,'Normalization','probability')
hold on
plot(x_values,y)
hold off
legend('Vaisala','Weibull')
title('Data')
subplot(3,2,2)
scatter(linspace(1,1001,1000),classes,'.')
title('Stability Class')
subplot(3,2,3)
scatter(linspace(1,1001,1000),test_conc,'.')
title('Concentration')
subplot(3,2,4)
scatter(linspace(1,1001,1000),test_sigz,'.')
title('sigma y')
subplot(3,2,5)
scatter(linspace(1,1001,1000),test_h,'.')
title('height')
subplot(3,2,6)
scatter(linspace(1,1001,1000),test_sigy,'.')
title('sigma z')

figure
subplot(3,2,1)
histogram(speed,20,'Normalization','probability')
hold on
plot(x_values,y)
hold off
legend('Vaisala','Weibull')
ylabel('probability')
xlabel('speed (m/s)')
subplot(3,2,2)
gscatter(test_vel,test_conc,classes)
ylabel('conc (ppm)')
xlabel('speed (m/s)')
subplot(3,2,3)
gscatter(test_vel,test_h,classes)
ylabel('height (m)')
xlabel('speed (m/s)')
subplot(3,2,4)
histogram(classes,'Normalization','probability')
ylabel('probability')
xlabel('stability class')
subplot(3,2,5)
scatter(test_vel,classes,'.')
ylabel('stability class')
xlabel('speed (m/s)')

test_error=std(test_conc);



