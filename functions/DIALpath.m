
function [xx,yy,zz] = DIALpath(x0,y0,z0,r,theta,phi)
% [xx,yy,zz] = DIALpath(x0,y0,z0,r,theta,phi)
% Takes r a vector associated with rangebins and delegates the size of the output, theta is 
% the angle DIAL is pointed in xy plane and phi is inclination angle with respect to ground
% Returns x,y,z vectors associated with points in the plume reference frame
    xx=x0+r*sind(theta)*cosd(phi);
    yy=y0+r*cosd(theta)*cosd(phi);
    zz=z0+r*sind(phi);
end

