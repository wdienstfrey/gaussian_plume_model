


function [avg_vector,std_vector] = angle_avg(angle_vector,spacer)
    % if data given in sets per day and measurement taken every second:
    % spacer=1200
    % if you just want average over full vector:
    % spacer=length(angle_vector)
    % for time use:
    % g_time=reshape(time,spacer,[]);
    % avg_time=mean(g_time);
    sins=sind(angle_vector);
    coss=cosd(angle_vector);
    sinshape=reshape(sins,spacer,[]);
    cosshape=reshape(coss,spacer,[]);
    sinavg=mean(sinshape);
    cosavg=mean(cosshape);
    avg_vector=atan2d(sinavg,cosavg);
    for n=1:length(avg_vector)
        if avg_vector(n)<0
            avg_vector(n)=360+avg_vector(n);
        end
    end

    n=length(sinshape(:,1));
    X=(sum(sinshape)/n).^2;
    Y=(sum(cosshape)/n).^2;
    std_vector=(X+Y).^(1/2);
    %if avg_vector<0
    %    avg_vector=360+avg_vector;
    %end

