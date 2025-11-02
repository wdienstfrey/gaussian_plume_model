file1='VAISALA_20220215.nc';

% Stack height
h0=20;

%%% x,y=r,z vectors (all in m)
Xmn=1;
Xmx=500;
Zmn=h0-10;
Zmx=h0+100;
Rmn=-50;
Rmx=50;
spacer=101;
x=linspace(Xmn,Xmx,Xmx);
z=linspace(Zmn,Zmx,111);
Lx=length(x);
Lz=length(z);
r=linspace(Rmn,Rmx,spacer);

%%% Theta angle from North, phi is inclination angle
theta=10;
phi=1.87;

%%% Constants with time (raval is running average value for map in min, sraval is running average for speed in sec)
raval=1440;
sraval=600;
N=86400;

%%% Make indexing vectors
vec=zeros(N,1);
startind=1;
endind=startind+raval*60-1;
positions=[startind:endind];
vec(positions)=1;

%%% Load in VAISALA data (1 file)
epoch_time=ncread(file1,'epoch_time');
speeds=ncread(file1,'Sm_wind_spd_avg');
directions=ncread(file1,'Dm_wind_dir_avg');
dates=datetime(epoch_time,'ConvertFrom','epochtime','TimeZone','America/Denver');

%%% Resize data and indexing vector
speed=speeds(vec>0);
direction=directions(vec>0);
date=dates(vec>0);

times=median(reshape(date,sraval,[]));
avgspeeds=reshape(speed,sraval,[]);
Las=size(avgspeeds,2);
avgdirs=reshape(direction,sraval,[]);

%%% Make running average within each 10 minute segment, sp is running avg spacer in seconds
bns=3;
Lbn=size(avgspeeds,1);
sp=Lbn/bns;

avgspeeds_r=zeros(bns,Las);
avgdirs_r=zeros(bns,Las);
for n=1:Las
    aspeeds=mean(reshape(avgspeeds(:,n),sp,[]));
    adirs=angle_avg(avgdirs(:,n),sp);
    avgspeeds_r(:,n)=aspeeds;
    avgdirs_r(:,n)=adirs;
end

%%% Determine wind direction angles
Wdirs=wrapTo360(180+avgdirs_r);
DIALdirs=theta*ones(bns,Las);
angles=acosd(cosd(DIALdirs).*cosd(Wdirs)+sind(DIALdirs).*sind(Wdirs));

%%% Create concentration maps
Concmap=zeros(Lz,Lx,Las);
Concerrmap=zeros(Lz,Lx,Las);
for n=1:Las
    cmap_10=zeros(Lz,Lx,bns);
    for q=1:bns
        u=avgspeeds_r(q,n);
        Wdir=angles(q,n);
        tm=times(n);
        stability=stability_class_conc(u,tm);
        [Concs,sy,sz] = GaussianConcCube(x,r,z,h0,u,stability);
        for k=1:Lx
            for b=1:Lz
                x0=x(k);
                y0=0;
                z0=z(b);
                [xdp,ydp,zdp]=DIALpath(x0,y0,z0,r,Wdir,phi);
                xdp=round(xdp);
                ydp=round(ydp)+51;
                zdp=round(zdp)-10;
                f=zeros(spacer,1);
                for w=1:spacer
                    if xdp(w)<=0 || xdp(w)>500
                        f(w)=0;
                    elseif zdp(w)<=0 || zdp(w)>111
                        f(w)=0;
                    else
                        f(w)=Concs(xdp(w),ydp(w),zdp(w));
                    end
                end
                cmap_10(b,k,q)=mean(f);
            end
        end
    end
    Concmap(:,:,n)=mean(cmap_10,3);
    concerrs=std(cmap_10,0,3);
    Concerrmap(:,:,n)=max(concerrs,4);
end


%%% Restructure concentration and stdev of concentration to make optimal position map
concs_recolor=Concmap(:)/mean(Concmap(:));
dimc=size(Concmap);
Nc=length(concs_recolor);
for t=1:Nc
    if concs_recolor(t)>6
        concs_recolor(t)=0;
    elseif concs_recolor(t)>3
        concs_recolor(t)=0.5;
    elseif concs_recolor(t)>1
        concs_recolor(t)=1;
    elseif concs_recolor(t)>=.25
        concs_recolor(t)=0.5;
    elseif concs_recolor(t)<.25
        concs_recolor(t)=0;
    end
end
concs_recolor=reshape(concs_recolor,dimc);

concerr_recolor=Concerrmap(:)/mean(Concmap(:));
dimc=size(Concerrmap);
Nc=length(concerr_recolor);
for t=1:Nc
    if concerr_recolor(t)>1
        concerr_recolor(t)=0;
    elseif concerr_recolor(t)>0.6
        concerr_recolor(t)=0.5;
    elseif concerr_recolor(t)>0.2
        concerr_recolor(t)=1;
    elseif concerr_recolor(t)>0.1
        concerr_recolor(t)=0.5;
    elseif concerr_recolor(t)<=0.1
        concerr_recolor(t)=0;
    end
end
concerr_recolor=reshape(concerr_recolor,dimc);

%%% Make plume movie (plume image every 10 min)
h = figure;
h.Position=[100,100,1000,300];
loops=Las;
axis tight manual % this ensures that getframe() returns a consistent size
filename = 'Concmap_1Day.gif';

for n = 1:loops
    cmap=Concmap(:,:,n);
    cmaperr=Concerrmap(:,:,n);
    c1=concs_recolor(:,:,n);
    c2=concerr_recolor(:,:,n);

    % plot here
    subplot(1,3,1)
    colormap('turbo')
    i=pcolor(x,z,cmap);
    set(i, 'EdgeColor', 'none');
    title('Concentration')
    xlabel('x(m)')
    ylabel('z(m)')
    clim([0,1000])
    col=colorbar;
    col.Label.String = 'Concentration (ppm)';
    
    subplot(1,3,2)
    colormap('turbo')
    i=pcolor(x,z,cmaperr);
    set(i, 'EdgeColor', 'none');
    title('Concentration Variation')
    xlabel('x(m)')
    ylabel('z(m)')
    clim([0,1000])
    col=colorbar;
    col.Label.String = 'Variation Concentration (ppm)';
    
    subplot(1,3,3)
    colormap('copper')
    contourf(c1.*c2)
    title('Optimal Position')
    xlabel('x(m)')
    ylabel('z(m)')
    col=colorbar;
    col.Label.String = '(au)';
    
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


