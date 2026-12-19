function G = fg_randg(a, n)
% FG_RANDG  n samples of Gamma(a,1) (shape a, scale 1) without toolboxes: Marsaglia-Tsang (2000);
%   for a<1 use G(a) = G(a+1) U^(1/a).
if a < 1
    G = fg_randg(a+1, n) .* rand(n,1).^(1/a); return;
end
d = a - 1/3; c = 1/sqrt(9*d);
G = zeros(n,1); pend = (1:n)';
while ~isempty(pend)
    k = numel(pend);
    x = randn(k,1); v = (1 + c*x).^3; u = rand(k,1);
    ok = (v > 0) & (log(u) < 0.5*x.^2 + d - d*v + d*log(max(v, realmin)));
    G(pend(ok)) = d*v(ok);
    pend = pend(~ok);
end
end
