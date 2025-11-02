function [sigma_y,sigma_z] = dispersionCoeffs(x,stability)
% [sigma_y,sigma_z] = dispersionCoeffsJ(x,stability)
% Takes a vector in the along flow direction x in m and the stability class,
% Returns dispersion coefficients as functions of x
x=x/1000;

Aa=[122.8,158.08,170.22,179.52,217.410,258.89,346.75,453.85]';
Ab=[0.9447,1.0542,1.0932,1.1262,1.2644,1.4094,1.7283,2.1166]';
Ac=24.1670;
Ad=2.5334;

Ba=[90.673,98.483,109.3];
Bb=[0.93198,0.98332,1.0971];
Bc=18.333;
Bd=1.8096;

Ca=61.141;
Cb=0.91465;
Cc=12.5;
Cd=1.0857;

Da=[34.459,32.093,32.093,33.504,36.65,44.053];
Db=[0.86974,0.81066,0.64403,0.60486,0.56589,0.51179];
Dc=8.333;
Dd=0.72382;

Ea=[24.26,23.331,21.628,21.628];
Eb=[0.8366,0.81956,0.7566,0.63077];
Ec=6.25;
Ed=0.54287;

Fa=[15.209,14.457,13.953,13.953,14.823,16.187,17.836,22.651,27.074,34.219];
Fb=[0.81558,0.78407,0.68465,0.63227,0.54503,0.46490,0.41507,0.32681,0.27436,0.21716];
Fc=4.1667;
Fd=0.36191;

pasquill=stability;

% Record dimensions of input
if isscalar(x)
    dimx=1;
    Nx=1;
else
    dimx=size(x);
    x=x(:);
    Nx=length(x);
end

%%% Determine dispersion coefficients
sigma_z=zeros(1,length(x));
if pasquill==1
    for n=1:length(x)
        if x(n)<=.100
            sigma_z(n)=Aa(1)*(x(n)^Ab(1));
        elseif .100<x(n) && x(n)<=.15
            sigma_z(n)=Aa(2)*(x(n)^Ab(2));
        elseif .15<x(n) && x(n)<=0.2
            sigma_z(n)=Aa(3)*(x(n)^Ab(3));
        elseif 0.2<x(n) && x(n)<=0.25
            sigma_z(n)=Aa(4)*(x(n)^Ab(4));
        elseif 0.25<x(n) && x(n)<=0.3
            sigma_z(n)=Aa(5)*(x(n)^Ab(5));
        elseif 0.3<x(n) && x(n)<=0.4
            sigma_z(n)=Aa(6)*(x(n)^Ab(6));
        elseif 0.4<x(n) && x(n)<=0.5
            sigma_z(n)=Aa(7)*(x(n)^Ab(7));
        elseif 0.5<x(n) && x(n)<=3.11
            sigma_z(n)=Aa(8)*(x(n)^Ab(8));
        elseif 3.11<x(n)
            sigma_z(n)=Aa(9)*(x(n)^Ab(9));
        else
            sigma_z=5000;
        end
    end
    theta=0.017453293.*(Ac-Ad.*log(x));
    sigma_y=x.*(465.11628.*tan(theta));
elseif pasquill==2
    for n=1:length(x)
        if x(n)<=.200
            sigma_z(n)=Ba(1)*(x(n)^Bb(1));
        elseif .200<x(n) && x(n)<=.4
            sigma_z(n)=Ba(2)*(x(n)^Bb(2));
        elseif 0.4<x(n)
            sigma_z(n)=Ba(3)*(x(n)^Bb(3));
        end
    end
    theta=0.017453293.*(Bc-Bd.*log(x));
    sigma_y=x.*(465.11628.*tan(theta));
elseif pasquill==3
    sigma_z=Ca*(x.^Cb);
    theta=0.017453293.*(Cc-Cd.*log(x));
    sigma_y=x.*(465.11628.*tan(theta));
elseif pasquill==4
    for n=1:length(x)
        if x(n)<=.30
            sigma_z(n)=Da(1)*(x(n)^Db(1));
        elseif .30<x(n) && x(n)<=1
            sigma_z(n)=Da(2)*(x(n)^Db(2));
        elseif 1<x(n) && x(n)<=3
            sigma_z(n)=Da(3)*(x(n)^Db(3));
        elseif 3<x(n) && x(n)<=10
            sigma_z(n)=Da(4)*(x(n)^Db(4));
        elseif 10<x(n) && x(n)<=30
            sigma_z(n)=Da(5)*(x(n)^Db(5));
        elseif 30<x(n)
            sigma_z(n)=Da(6)*(x(n)^Db(6));
        end
    end
    theta=0.017453293.*(Dc-Dd.*log(x));
    sigma_y=x.*(465.11628.*tan(theta));
elseif pasquill==5
    for n=1:length(x)
        if x(n)<=.100
            sigma_z(n)=Ea(1)*(x(n)^Eb(1));
        elseif .100<x(n) && x(n)<=.300
            sigma_z(n)=Ea(2)*(x(n)^Eb(2));
        elseif .300<x(n) && x(n)<=1.000
            sigma_z(n)=Ea(3)*(x(n)^Eb(3));
        elseif 1.000<x(n) && x(n)<=2.000
            sigma_z(n)=Ea(4)*(x(n)^Eb(4));
        end
    end
    theta=0.017453293.*(Ec-Ed.*log(x));
    sigma_y=x.*(465.11628.*tan(theta));
elseif pasquill>5
    for n=1:length(x)
        if x(n)<=.200
            sigma_z(n)=Fa(1)*(x(n)^Fb(1));
        elseif .200<x(n) && x(n)<=.7
            sigma_z(n)=Fa(2)*(x(n)^Fb(2));
        elseif .7<x(n) && x(n)<=1
            sigma_z(n)=Fa(3)*(x(n)^Fb(3));
        elseif 1<x(n) && x(n)<=2
            sigma_z(n)=Fa(4)*(x(n)^Fb(4));
        elseif 2<x(n) && x(n)<=3
            sigma_z(n)=Fa(5)*(x(n)^Fb(5));
        elseif 3<x(n) && x(n)<=7
            sigma_z(n)=Fa(6)*(x(n)^Fb(6));
        elseif 7<x(n) && x(n)<=15
            sigma_z(n)=Fa(7)*(x(n)^Fb(7));
        elseif 15<x(n) && x(n)<=30
            sigma_z(n)=Fa(8)*(x(n)^Fb(8));
        elseif 30<x(n) && x(n)<=60
            sigma_z(n)=Fa(9)*(x(n)^Fb(9));
        elseif 60<x(n)
            sigma_z(n)=Fa(10)*(x(n)^Fb(10));
        end
    end
    theta=0.017453293.*(Fc-Fd.*log(x));
    sigma_y=x.*(465.11628.*tan(theta));
end

if ~isscalar(x)
    sigma_z=reshape(sigma_z,dimx);
    sigma_y=reshape(sigma_y,dimx);
end

end



