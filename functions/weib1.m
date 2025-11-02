function [mu1] = weib1(a,b)
% Evaluates first moment of weibull distribution
mu1=a*gamma(1+1/b);
end