function Z = fg_sample(Sm, n, U)
% FG_SAMPLE  n samples of the innovation Z_dt.
%   Algorithm 1 (infinite activity): Z = Phat^{-1}(U).
%   Algorithm 2 (finite activity)  : B ~ Bernoulli(1-e^{-Lambda}); Z = 0 if B=0, Z = Phat_C^{-1}(U) if B=1.
%   Optional U: uniforms to use (e.g. 1-U for antithetic variates).  For FA, U is n-by-2 = [uB, uZ].
if Sm.FA
    if nargin < 3, U = rand(n,2); end
    B = U(:,1) < 1 - exp(-Sm.Lam);          % at least one jump
    Z = zeros(n,1);
    Z(B) = fg_invcdf(Sm, U(B,2));
else
    if nargin < 3, U = rand(n,1); end
    Z = fg_invcdf(Sm, U);
end
end
