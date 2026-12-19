function out = fg_barrier_mc(P, T, Q, Nsim, M, K, H, opts)
% FG_BARRIER_MC  Up-and-out calls with discrete (Q-step) monitoring and the European call on the same paths.
%   S_t = exp(X_t + f_t), F_0 = 1, X_{t_j} simulated with the FGMC step (BM p.5 (11)); the paths are generated
%   step by step with a running maximum (no Nsim x Q matrix in memory).
%   Payoff up-and-out: (S_T - K)^+ * 1{ max_{j=1..Q} S_{t_j} < H },  S_0 = 1 < H.
%   H may be a vector.  opts: options of fg_build_sampler (e.g. opts.hrule = 'halfwidth').
if nargin < 8, opts = struct(); end
dt = T/Q; g = exp(-P.b*dt); f = fg_ft(P, (1:Q)*dt);
if strcmp(P.model,'GAUSS')
    sg = P.sigma*sqrt((1-exp(-2*P.b*dt))/(2*P.b)); Sm = [];
else
    Sm = fg_build_sampler(P, dt, M, opts);
    out.h = Sm.h; out.nvalid = Sm.nvalid;
end
X = zeros(Nsim,1); runmax = zeros(Nsim,1); meanS = zeros(1,Q);
for j = 1:Q
    if isempty(Sm), Z = sg*randn(Nsim,1); else, Z = fg_sample(Sm, Nsim); end
    X = g*X + Z; % evolution on the time grid
    S = exp(X + f(j)); % price
    runmax = max(runmax, S); 
    meanS(j) = mean(S);
end
ST = S; payE = max(ST - K, 0);
out.european = mean(payE); out.sdE = std(payE)/sqrt(Nsim);
out.meanS_maxdev = max(abs(meanS - 1));                % E[S_t] = F_0 at every monitoring date
for k = 1:numel(H)
    alive = runmax < H(k); % 1 --> path survives
    pay = payE .* alive;
    out.barrier(k) = mean(pay); out.sdB(k) = std(pay)/sqrt(Nsim);
    out.koprob(k)  = 1 - mean(alive);
    out.nalive(k) = sum(alive);
    out.nKO(k) = sum(~alive);% probability of being knocked out
end
end
