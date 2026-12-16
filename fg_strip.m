function [pp, pm] = fg_strip(P)
% FG_STRIP  Analyticity strip (-p+, p-) of phi_Z, BM p.21 Lemma D.1 (and Prop. 1-2).
if strcmp(P.model,'GAUSS'), pp = Inf; pm = Inf; return; end
A  = sqrt(P.theta^2 + 2*P.sigma^2*(1-P.alpha)/P.kappa);
pp = (A - P.theta)/P.sigma^2;
pm = (A + P.theta)/P.sigma^2;
end
