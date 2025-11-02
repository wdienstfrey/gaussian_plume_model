
function [h,x_f] = plumerise(x,u,stability)
% [h,x_f] = plumerise(x,u,stability)
% Takes x vector in m, wind speed in m/s, and stability class
% Returns plumerise as a function of x and distance to maximum height
    x=x/1000;
    %%% Constants dependent on smoke stack
    Ts=573;
    Ta=293;
    d=1.0668;
    vs=10;
    g=9.8;
    F=g*vs*(d^2)/4*(1-Ta/Ts);

    if isscalar(x)
        dimx=1;
        Nx=1;
    else
        dimx=size(x);
        x=x(:);
        Nx=length(x);
    end

    h=ones(length(x),1);
    if stability<5
        if F>=55
            x_star=34*F^(2/5);
        elseif F<55
            x_star=14*F^(5/8);
        end
        x_f=x_star*3.5;
        for n=1:length(x)
            if x(n)*1000<x_f
                h(n)=1.6*F^(1/3)*((x(n)*1000)^(2/3))/u;
            elseif x(n)*1000>=x_star
                h(n)=1.6*F^(1/3)*((3.5*x_star)^(2/3))/u;
            end
        end
    elseif stability>=5
        if stability==5
            s=(g/Ta)*0.02;
        else
            s=(g/Ta)*0.035;
        end
        height=(2.6*(F/(u*s))^(1/3));
        x_f=2.07*(u/sqrt(s));
        for n=1:length(x)
            if x(n)*1000<x_f
                h(n)=sqrt((1-(1000*x(n)-x_f)^2/(x_f^2))*height^2);
            else
                h(n)=height;
            end
        end
    end
    
    if isscalar(x)
        h=h;
    else
        h=reshape(h,dimx);
    end
end
