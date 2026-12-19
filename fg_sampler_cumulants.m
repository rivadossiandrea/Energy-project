function c = fg_sampler_cumulants(Sm, K)
% FG_SAMPLER_CUMULANTS  Cumulants c_1..c_K of the law that the sampler actually samples from (deterministic, no MC noise).
%   Law = body (restricted grid, trapezoid of x^k dPhat) + exponential tails (closed form with E[Y^j]=j!)
%   [+ atom at 0 with probability e^{-Lambda} for the finite-activity process].
if nargin < 2, K = 4; end
x = Sm.xin(:); P = Sm.Pin(:); dP = diff(P);
m = zeros(1,K);
for k = 1:K
    body = sum(0.5*(x(1:end-1).^k + x(2:end).^k) .* dP);
    lt = 0; rt = 0;
    for j = 0:k
        bc = factorial(k)/(factorial(j)*factorial(k-j));
        lt = lt + bc * Sm.xb^(k-j) * (-1/Sm.lm)^j * factorial(j);
        rt = rt + bc * Sm.xe^(k-j) * ( 1/Sm.lp)^j * factorial(j);
    end
    m(k) = body + Sm.Pmin*lt + (1-Sm.Pmax)*rt;
end
if Sm.FA, m = (1 - exp(-Sm.Lam))*m; end           % atom at 0 does not contribute to raw moments k>=1
mu = zeros(1,K); mu(1) = m(1);                      % central moments
mu2 = m(2) - m(1)^2; mu3 = m(3) - 3*m(1)*m(2) + 2*m(1)^3;
mu4 = m(4) - 4*m(1)*m(3) + 6*m(1)^2*m(2) - 3*m(1)^4;
c = [m(1), mu2, mu3, mu4 - 3*mu2^2];
c = c(1:min(K,4));
end
