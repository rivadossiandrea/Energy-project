function c = fg_cumulants_exact(P, t, K)
% FG_CUMULANTS_EXACT  Exact cumulants c_1..c_K of X_t (X_0 = 0).
%   OU-NTS: c_k(X_t) = (1-e^{-k b t})/(k b) c_k(L_1)   BM p.4 (7)
%   NTS-OU: c_k(X_t) = (1-e^{-k b t}) c_k(X)           BM p.5 (10)
%   c_k(L_1) = NTS cumulants, BM p.21 Lemma D.2 (D.6).  Gaussian OU: c_2 = sigma^2 (1-e^{-2bt})/(2b), others 0.
if nargin < 3, K = 4; end
c = zeros(1,K);
b = P.b;
if strcmp(P.model,'GAUSS')
    c(1) = 0; c(2) = P.sigma^2*(1-exp(-2*b*t))/(2*b); return;
end
a = P.alpha; k = P.kappa; s = P.sigma; th = P.theta;
for kk = 1:K
    ck = 0;
    for n = 0:floor(kk/2)
        ck = ck + factorial(kk)/(factorial(n)*factorial(kk-2*n)) * th^(kk-2*n) * (s^2/2)^n * ...
             exp(gammaln(kk-n-a) - gammaln(1-a)) * (k/(1-a))^(kk-n-1);
    end
    if strcmp(P.model,'OUNTS'), c(kk) = (1-exp(-kk*b*t))/(kk*b)*ck;
    else,                       c(kk) = (1-exp(-kk*b*t))*ck;
    end
end
end
