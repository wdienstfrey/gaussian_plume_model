
function [Concs,sigma_y,sigma_z,heights,x_f] = GaussianConcCube(x,y,z,h0,u,stability)
% [Concs,sigma_y,sigma_z,heights,x_f] = GaussianConcYZsection(x,y,z,u,stability)
% Takes x,y,z vectors (m), speed, and stability class
% gives a column of concentrations at different z's for a given x averaged over range bin
    Nx=length(x);
    Ny=length(y);
    Nz=length(z);
    Concs=zeros(Nx,Ny,Nz);
    heights=zeros(Nx,1);
    for n=1:Nx
        xr=x(n);
        [height,x_f]=plumerise(xr,u,stability);
        h=height+h0;
        heights(n)=h;
        Q=1000;
    
        [sigma_y,sigma_z]=dispersionCoeffs(xr,stability);
    
        % amplitude
        Amp=Q/((2*u*pi)*(sigma_y*sigma_z));
    
        % y shape
        Yshape=exp(-(y.^2)/(2*(sigma_y)^2));
    
        % z shape
        Zshape=exp((-(z-h).^2)./(2*(sigma_z)^2))+exp(-(z+h).^2)./(2*(sigma_z)^2);
    
        % Concentration
        Conc=Amp*Yshape'*Zshape;
        % Convert to ppm and average over rangebin
        T=298;
        P=101325;
        R=8.314;
        M=44.01;
        Conc=Conc*1000000*R*T/(M*P);
        Concs(n,:,:)=Conc;
    end
end