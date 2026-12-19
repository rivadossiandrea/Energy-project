function Z = fg_sample_ed_ounts(P, dt, n)
% FG_SAMPLE_ED_OUNTS  Exact decomposition (ED) of the innovation of the SYMMETRIC OU-NTS process.
%   Reference: P. Sabino, "Normal tempered stable processes and the pricing of energy derivatives",
%   SIAM J. Financial Math. 14(1) (2023) 99-126, doi 10.1137/21M1425207 (ED algorithm of Section 3, cited as
%   "Algorithm 3.1" in Baviera-Manzoni p.11).  NOTE: the published text is behind a paywall; this code follows the
%   freely available preprint arXiv:2105.03071v1 (Prop. 3.1 / Algorithm 1 there).  Equation and algorithm numbers
%   of the published version may differ.  The law of the output is checked against the project's own
%   characteristic function (BM (B.3)) and the FFT CDF in test6_ed_law.m, independently of any numbering.
%       Z_dt  =d  sigma sqrt(M1 + M2) N,   N ~ N(0,1) independent
%   with omega = exp(-2 b dt), beta = (1-alpha)/kappa, c = beta^(1-alpha)/Gamma(1-alpha):
%     M1 ~ TS(alpha, beta/omega, c (1-omega^alpha)/(2 alpha b))   tempered stable   -> fg_rand_ets
%     M2 = sum_{k=1}^{P} J_k, P ~ Poisson(Lambda_omega), J_k ~ Gamma(1-alpha, rate beta V_k),
%          V_k with density f_V(v) = alpha omega^alpha/D (v^alpha - 1)/v on [1, 1/omega],
%          D = 1 - omega^alpha + omega^alpha log omega^alpha,   Lambda_omega = beta D/(2 b alpha^2 omega^alpha).
%   Valid for theta = 0 and 0 < alpha < 1 only (the algorithm does not cover asymmetric or finite-activity cases).
if ~strcmp(P.model,'OUNTS') || P.theta ~= 0 || P.alpha <= 0 || P.alpha >= 1
    error('fg_sample_ed_ounts: only the symmetric OU-NTS with 0<alpha<1 is covered by the exact decomposition');
end
a = P.alpha; b = P.b; beta = (1-a)/P.kappa; om = exp(-2*b*dt);
% --- M1: TS law with Laplace exponent kap0 [ (beta1+s)^a - beta1^a ], rewritten as kap0^(1/a) * ETS(a, lam)
kap0  = beta^(1-a) * (1 - om^a) / (2*a^2*b);
beta1 = beta/om;
lam   = beta1 * kap0^(1/a);
M1 = kap0^(1/a) * fg_rand_ets(a, lam, n);
% --- M2: compound Poisson
D   = 1 - om^a + om^a*a*log(om);
Lam = beta*D/(2*b*a^2*om^a);
K   = fg_randpoiss(Lam, n);
M2  = zeros(n,1); Ntot = sum(K);
if Ntot > 0 % check if jumps occur
    idx = repelem((1:n)', K);                       % path of every jump
    V   = invFV(rand(Ntot,1), a, om, D);            % density (21) by inversion
    J   = fg_randg(1-a, Ntot) ./ (beta*V);          % Gamma(1-alpha) with rate beta*V
    M2  = accumarray(idx, J, [n 1]);                % we are summing up every jump belonging to the same simulation
end
Z = P.sigma * sqrt(M1 + M2) .* randn(n,1);          % Final: Z_i = sd * sqrt(M_1,i + M_2,i) * G_i. G_i is a N(0,1)
end

function v = invFV(u, a, om, D)
% Inverse of F_V(v) = om^a (v^a - 1 - a log v)/D on [1,1/om]: Newton steps safeguarded by bisection.
lo = ones(size(u)); hi = ones(size(u))/om; v = 0.5*(lo+hi);
for it = 1:25
    F  = om^a*(v.^a - 1 - a*log(v))/D - u;
    pos = F > 0; hi(pos) = v(pos); lo(~pos) = v(~pos);
    dF = om^a*a*(v.^a - 1)./v/D;
    vn = v - F./dF;
    bad = ~(vn > lo & vn < hi) | ~isfinite(vn); % the output could be out of the interval or not finite
    vn(bad) = 0.5*(lo(bad) + hi(bad)); % if it's bad --> bisection
    v = vn;
end
end