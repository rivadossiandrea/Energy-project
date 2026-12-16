function [ell, omega] = fg_decay(P, dt)
% FG_DECAY  Decay constants of |phi_Z(u - i a)| for the error bound, BM p.9-10, p.21.
%   infinite activity (0<alpha<1): |phi| ~ exp(-ell |u|^omega), omega = 2 alpha
%       OU-NTS: ell = (s^2/2)^a ((1-a)/k)^(1-a) (1-e^{-2 a b dt})/(2 a^2 b)   (Lemma 5)
%       NTS-OU: ell = (s^2/2)^a/a ((1-a)/k)^(1-a) (1-e^{-2 a b dt})          (Lemma D.5)
%   finite activity (alpha<0): power law |u|^{-omega}, omega = 2|alpha|, ell = NaN.
a = P.alpha; k = P.kappa; s = P.sigma; b = P.b;
if a < 0 % FA case: CF decays as a |u|^(-omega)
    ell = NaN; omega = 2*abs(a); return;
end
% IA
omega = 2*a;
c = (s^2/2)^a * ((1-a)/k)^(1-a);
switch P.model 
    case 'OUNTS', ell = c*(1-exp(-2*a*b*dt))/(2*a^2*b);
    case 'NTSOU', ell = c/a*(1-exp(-2*a*b*dt));
    otherwise,    ell = NaN; omega = NaN;
end
end
