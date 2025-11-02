

function [Conc] = GaussianConcPoint(x,y,z,h0,u,stability)
% [Conc,Amp,Yshape,Zshape,sigma_y,sigma_z,height,x_f] = GaussianConcPoint(x,y,z,h0,u,stability)
% Takes x,y,z point in m, stack height in m, wind speed in m/s, and stability class
% Returns concentration in ppm

    if x<0
        Conc=0;
        return
    end
    
    [height,~]=plumerise(x,u,stability);
    h=height+h0;
    Q=1000;

    [sigma_y,sigma_z]=dispersionCoeffs(x,stability);

    % amplitude
    Amp=Q/((2*u*pi)*(sigma_y*sigma_z));

    % y shape
    Yshape=exp(-(y^2)/(2*(sigma_y)^2));

    % z shape
    Zshape=exp((-(z-h)^2)/(2*(sigma_z)^2))+exp(-(z+h)^2)/(2*(sigma_z)^2);

    % Concentration
    Conc=Amp*Yshape*Zshape;
    % Convert to ppm
    T=298;
    P=101325;
    R=8.314;
    M=44.01;
    Conc=Conc*1000000*R*T/(M*P);
end