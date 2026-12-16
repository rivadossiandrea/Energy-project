function psi = fg_psiNTS(u, P)
% FG_PSINTS  NTS characteristic exponent, BM p.20 (D.4), alpha ~= 0:
%   psi(u) = (1-a)/(k a) [ 1 - ( k/(1-a) * w(u,1) )^a ],
%   w(u,z) = sigma^2 u^2 z^2/2 - i theta u z + (1-a)/k.
a = P.alpha; k = P.kappa; s = P.sigma; th = P.theta;
w = 0.5*s^2*u.^2 - 1i*th*u + (1-a)/k;
psi = (1-a)/(k*a) * (1 - (k/(1-a)*w).^a);
end
