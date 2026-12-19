function T = fg_rand_ets(alpha, lambda, n)
% FG_RAND_ETS  n samples of the exponentially tilted stable law ETS(alpha,lambda):
%   E[exp(-s T)] = exp( -[ (lambda+s)^alpha - lambda^alpha ] ),  0<alpha<1, lambda>0.
%   Acceptance/rejection (Devroye 2009): draw S ~ stable(alpha), accept with probability exp(-lambda S);
%   the expected number of trials is exp(lambda^alpha), which explodes for large lambda^alpha.
%   Infinite divisibility (Hofert 2011) makes it fast: T = sum_{k=1}^m m^(-1/alpha) T_k with T_k i.i.d.
%   ETS(alpha, lambda m^(-1/alpha)), whose tilt satisfies lambda'^alpha = lambda^alpha/m <= 1  (exact, not an approximation).
m    = max(1, ceil(lambda^alpha));
lam1 = lambda * m^(-1/alpha);
T = zeros(n,1);
for k = 1:m
    Tk   = zeros(n,1);
    pend = (1:n)';                      % samples still to be accepted
    while ~isempty(pend)                % A-R
        S   = fg_randstable(alpha, numel(pend));
        acc = rand(numel(pend),1) <= exp(-lam1*S);
        Tk(pend(acc)) = S(acc);
        pend = pend(~acc);
    end
    T = T + m^(-1/alpha) * Tk;
end
end
