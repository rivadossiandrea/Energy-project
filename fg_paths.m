function X = fg_paths(P, T, Q, Nsim, M, opts)
% FG_PATHS  Simulate X_{t_j}, j=0..Q, on an equally spaced grid t_j = j T/Q, X_0 = 0 (FGMC, BM p.5 (11)).
%   X(:,j+1) = exp(-b dt) X(:,j) + Z_j,  Z_j i.i.d. ~ Z_dt  (one sampler, built once: BM p.7).
%   Returns Nsim-by-(Q+1).  GAUSS uses the exact Gaussian innovation (benchmark).
%   opts.anti = true : antithetic variates (U -> 1-U) are NOT averaged here; see fg_paths_anti.
if nargin < 6, opts = struct(); end
dt = T/Q;
X  = zeros(Nsim, Q+1);
g  = exp(-P.b*dt);
if strcmp(P.model,'GAUSS')
    s = P.sigma*sqrt((1-exp(-2*P.b*dt))/(2*P.b));
    for j = 1:Q, X(:,j+1) = g*X(:,j) + s*randn(Nsim,1); end
    return;
end
Sm = fg_build_sampler(P, dt, M, opts);
for j = 1:Q
    X(:,j+1) = g*X(:,j) + fg_sample(Sm, Nsim);
end
end
