
file='VAISALA_20220215.nc';

% Stack height, DIAL height with respect to stack
h0=20;
hd=5;

%%% Constants with time (raval is running average value for map in min, sraval is running average for speed in sec)
raval=350;
sraval=600;
N=86400;

%%% Make indexing vectors
vec=zeros(N,1);
startind=64800;
endind=startind+raval*60-1;
positions=[startind:endind];
vec(positions)=1;

%%% Load in VAISALA data
info=ncinfo(file);
epoch_time=ncread(file,'epoch_time');
speeds=ncread(file,'Sm_wind_spd_avg');
directions=ncread(file,'Dm_wind_dir_avg');
dates=datetime(epoch_time,'ConvertFrom','epochtime','TimeZone','America/Denver');

%%% Resize data and indexing vector
speed=speeds(vec>0);
direction=directions(vec>0);
date=dates(vec>0);

times=median(reshape(date,sraval,[]));
avgspeeds=mean(reshape(speed,sraval,[]));
Las=length(avgspeeds);
avgdirs=angle_avg(direction,sraval);

%%% Determine wind direction angles
Wdirs=wrapTo360(180+avgdirs);
Ldir=length(avgdirs);


x=rand([1000,1])*290+10;
y=zeros(size(x));
z1=zeros(size(x));
z2=zeros(size(x));
Lx=length(x);

%%% Create points for the fake gas cloud
Points=zeros(3,Lx,Las);
for n=1:Las
    u=avgspeeds(n);
    tm=times(n);
    dir=Wdirs(n);
    for b=1:Lx
        x0=x(b);
        [stability,~]=stability_class_conc(u,tm);
        [sigma_y,sigma_z]=dispersionCoeffs(x0,stability);
        [h,~]=plumerise(x0,u,stability);
        y(b)=normrnd(0,2*sigma_y);
        z1(b)=normrnd(h+h0,2*sigma_z);
    end
    xp=x*sind(dir)+y*cosd(dir);
    yp=x*cosd(dir)+y*sind(dir);
    Points(1,:,n)=xp;
    Points(2,:,n)=yp;
    Points(3,:,n)=z1;
end


%%% Decide how long you want the DIAL beam to go, all in meters
spacer=300;
Mn=0;
Mx=3000;
r=[Mn:spacer:Mx];
Lr=length(r);

% Determine where smoke stack is with relation to DIAL, dist is meters
% between stack and DIAL, ang is angle relative to North
dist=1130;
ang=6;
x0=dist*sind(ang);
y0=dist*cosd(ang);

% Stack/DIAL difference
hdiff=1;

%%% Theta is degrees from North for DIAL shot angle, phi is degrees above horizontal
theta=10;
phi=2;
[xdp,ydp,zdp]=DIALpath(0,0,hd,r,theta,phi);

%%% Make fake stack
[X,Y,Z] = cylinder(2);
Z=Z*20;

%%% Make plume movie
h = figure;
h.Position=[100,100,700,500];
loops=Las;
axis tight manual % this ensures that getframe() returns a consistent size
filename = 'rMoving_Plume.gif';

for n = 1:loops

    % plot here
    scatter3(Points(1,:,n),Points(2,:,n),Points(3,:,n),'.','k');
    hold on
    surf(X,Y,Z,'FaceLighting','gouraud');
    mycolors = [0 0 1];
    colormap(mycolors);
    shading interp
    plot3(xdp-x0,ydp-y0,zdp-hdiff,'LineWidth',2)
    axis equal
    xlim([-2 300])
    ylim([-75 75])
    zlim([0 100])
    title(sprintf('Time: %s, Speed (m/s): %3.2f, Direction (deg from N): %d',times(n),avgspeeds(n),round(Wdirs(n))))
    hold off
    
    drawnow 
    % Capture the plot as an image 
    frame = getframe(h); 
    im = frame2im(frame); 
    [imind,cm] = rgb2ind(im,256); 
    % Write to the GIF File 
    if n == 1 
        imwrite(imind,cm,filename,'gif', 'Loopcount',inf, 'DelayTime',1); 
    else 
        imwrite(imind,cm,filename,'gif','WriteMode','append', 'DelayTime',1); 
    end 
end

