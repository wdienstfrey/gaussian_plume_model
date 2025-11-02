
file1='VAISALA_20211127.nc';
file2='VAISALA_20211128.nc';
%%% Decide how long you want the DIAL beam to go, all in meters
spacer=1;
Mn=0;
Mx=7500;
r=[Mn:spacer:Mx];
Lr=length(r);
%%% Determine Rangebins
wanted_bin=250;
shaper=wanted_bin/spacer;

% Determine where smoke stack is with relation to DIAL, dist is meters
% between stack and DIAL, ang is angle relative to North
dist=1130;
ang=10;
x0=dist*sind(ang);
y0=dist*cosd(ang);

% Stack height, DIAL height with respect to plume
h0=20;
hd=5;

%%% Theta is degrees from North for DIAL shot angle, phi is degrees above horizontal
theta=12;
phi=1.87;

%%% Constants with time (raval is running average value for map in min, sraval is running average for speed in sec)
raval=420;
sraval=600;
N=2*86400;

%%% Make indexing vectors
vec=zeros(N,1);
startind=64800;
endind=startind+raval*60-1;
positions=[startind:endind];
vec(positions)=1;

%%% Load in VAISALA data (1 file)
% epoch_time=ncread(file1,'epoch_time');
% speeds=ncread(file1,'Sm_wind_spd_avg');
% directions=ncread(file1,'Dm_wind_dir_avg');
% dates=datetime(epoch_time,'ConvertFrom','epochtime','TimeZone','America/Denver');

%%% Load in VAISALA data (2 files)
epoch_time1=ncread(file1,'epoch_time');
speeds1=ncread(file1,'Sm_wind_spd_avg');
directions1=ncread(file1,'Dm_wind_dir_avg');
epoch_time2=ncread(file2,'epoch_time');
speeds2=ncread(file2,'Sm_wind_spd_avg');
directions2=ncread(file2,'Dm_wind_dir_avg');
epoch_time=cat(1,epoch_time1,epoch_time2);
dates=datetime(epoch_time,'ConvertFrom','epochtime','TimeZone','America/Denver');
speeds=cat(1,speeds1,speeds2);
directions=cat(1,directions1,directions2);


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

%%% Make concentration map
Rsize=size(reshape(r(1:end-1),shaper,[]));
Concmap_f=zeros(Lr,Las);
Concmap=zeros(Rsize(2),Las);
[xdp,ydp,zdp]=DIALpath(0,0,hd,r,theta,phi);
for b=1:Las
    u=avgspeeds(b);
    time=times(b);
    Wdir=Wdirs(b);

    [stability,~]=stability_class_conc(u,time);

    alpha=sind(Wdir)*(xdp-x0)+cosd(Wdir)*(ydp-y0);
    beta=-cosd(Wdir)*(xdp-x0)+sind(Wdir)*(ydp-y0);
    f=zeros(Lr,1);
    heights=zeros(Lr,1);
    sy=zeros(Lr,1);
    sz=zeros(Lr,1);
    for w=1:Lr
        [f(w),heights(w),sy(w),sz(w)]=GaussianConcPoint(alpha(w),beta(w),zdp(w),h0,u,stability);
    end
    Concmap_f(:,b)=f;
    f_reshape=reshape(f(1:end-1),shaper,[]);
    Concmap(:,b)=mean(f_reshape);
end

Concmap=Concmap+405+10.*rand(size(Concmap));
Concmap_f=Concmap_f+405+10.*rand(size(Concmap_f));
Concmap(1,end)=350;
Concmap_f(1,end)=350;

gaw_cmap2 = [128/255, 0, 128/255
    7/255, 30/255, 70/255
    7/255, 47/255, 107/255
    8/255, 82/255, 156/255
    33/255, 113/255, 181/255
    66/255, 146/255, 199/255
    90/255, 160/255, 205/255
    120/255, 191/255, 214/255
    170/255, 220/255, 230/255
    219/255, 245/255, 255/255
    240/255, 252/255, 255/255
    255/255, 240/255, 245/255
    255/255, 224/255, 224/255
    252/255, 187/255, 170/255
    252/255, 146/255, 114/255
    251/255, 106/255, 74/255
    240/255, 60/255, 43/255
    204/255, 24/255, 30/255
    166/255, 15/255, 20/255
    120/255, 10/255, 15/255
    95/255, 0/255, 0/255
    255/255, 0/255, 255/255];

figure
subplot(1,2,1)
b=pcolor(Concmap_f);
set(b, 'EdgeColor', 'none');
colormap(gaw_cmap2)
colorbar
ylabel('Rangebin (1 m)')
xlabel('Timebin (10 min)')
subplot(1,2,2)
b=pcolor(Concmap);
set(b, 'EdgeColor', 'none');
colormap(gaw_cmap2)
colorbar
ylabel('Rangebin (250 m)')
xlabel('Timebin (10 min)')


