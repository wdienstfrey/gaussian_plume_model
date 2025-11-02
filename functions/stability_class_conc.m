% inputs: speed vector, time vector in datetime
% if data given in sets per day and measurement taken every second:
    % spacer=1200
% for time use:
    % g_time=reshape(time,spacer,[]);
    % avg_time=mean(g_time);
% Convert dates to datetime
    % dates=datetime(avg_time,'ConvertFrom','epochtime','TimeZone','America/Denver');
% Make sure speed is same size at time vector

%%% takes speeds and times, gives pasquill stability class, net radiation index
function [stability_class,nri] = stability_class_conc(speed,time)
    %%% Constants
    cloud_cov=0.4;
    ceiling=6000;

    %%% determining wind velocity at specific height
    nanDex=isnan(speed);
    windv=(speed(nanDex==0));
    
    %%% determining day or night
    dates=time(nanDex==0);
    days=dates.Day;
    hours=dates.Hour;
    mins=dates.Minute;
    nightinds=hours<=6 | hours>=18;
    dayinds=(nightinds==0);
    
    %%% determining solar altitude
    h=0.25.*(60.*hours+mins-720);
    phi=40.0150;
    delta=-23.45.*cosd((360/365).*(days+10));
    sinalpha=sind(phi).*sind(delta)+cosd(phi).*cosd(delta).*cosd(h);
    solar_alt=asind(sinalpha);
    
    %%% Initial parameters and table for Pasquill stability classes
    NRI_inds=[4,3,2,1,0,-1,-2];
    windvel=[2,4,6,7,9,10,11,12,12]./1.944;
    % Pasquill is windvelxNRI_inds
    Pasquill=[1,1,2,3,4,6,7;
        1,2,2,3,4,6,7;
        1,2,3,4,4,5,6;
        2,2,3,4,4,5,6;
        2,2,3,4,4,4,5;
        2,3,3,4,4,4,5;
        3,3,4,4,4,4,5;
        3,3,4,4,4,4,4;
        3,4,4,4,4,4,4];
    
    %%% Determine wind velocity index
    wind_ind=zeros(length(windv),1);
    for n=1:length(windv)
        if windv(n)<windvel(1)
            wind_ind(n)=1;
        elseif windv(n)<windvel(2)
            wind_ind(n)=2;
        elseif windv(n)<windvel(3)
            wind_ind(n)=4;
        elseif windv(n)<windvel(4)
            wind_ind(n)=4;
        elseif windv(n)<windvel(5)
            wind_ind(n)=5;
        elseif windv(n)<windvel(6)
            wind_ind(n)=6;
        elseif windv(n)<windvel(7)
            wind_ind(n)=7;
        elseif windv(n)<windvel(8)
            wind_ind(n)=8;
        elseif windv(n)>=windvel(8)
            wind_ind(n)=9;
        end
    end
    
    %%% Determine NRI index
    nri=zeros(1,length(windv));
    for i=1:length(windv)
        if cloud_cov==1 && ceiling<7000
            nri(i)=0;
        % night
        elseif nightinds(i)==1
            if cloud_cov<=0.4
                nri(i)=-2;
            elseif cloud_cov>0.4
                nri(i)=-1;
            end
        % day
        elseif dayinds(i)==1
            if 60<solar_alt(i)
                Insolation=4;
            elseif 35<solar_alt(i) && solar_alt(i)<=60
                Insolation=3;
            elseif 15<solar_alt(i) && solar_alt(i)<=35
                Insolation=2;
            elseif solar_alt(i)<=15
                Insolation=1;
            end
        
            if cloud_cov<=0.5
                nri(i)=Insolation;
            elseif cloud_cov>0.5
                if cloud_cov==1
                    nri(i)=insolation-1;
                elseif ceiling<7000
                    nri(i)=insolation-2;
                elseif 7000<=ceiling && ceiling<16000
                    nri(i)=insolation-1;
                else
                    nri(i)=insolation;
                end
                if nri(i)<1
                    nri(i)=1;
                end
            end
        end
    end
    
    %%% Determine stability classes
    NRI_ind=zeros(1,length(nri));
    for j=1:length(NRI_ind)
        NRI_ind(j)=find(nri(j)==NRI_inds);
    end
    stability_class=diag(Pasquill(wind_ind,NRI_ind));
end