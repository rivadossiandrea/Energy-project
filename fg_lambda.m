function Lam = fg_lambda(P, dt)
% FG_LAMBDA  Intensity of the finite-activity OU-NTS, BM p.9:  Lambda = (1-a) dt /(kappa |a|).
Lam = (1-P.alpha)*dt/(P.kappa*abs(P.alpha));
end

