function [mu2percent] = weib2_pcnt(a,b)
% Evaluates second moment of wiebull distribution and returns as a
% percentage of the mean speed

mu2 = weib2(a,b);
mu1 = weib1(a,b);

% mu2=sqrt(a^(2)*(gamma(1+2/b)-(gamma(1+1/b))^2));
mu2percent=(mu2/mu1)*100;
end