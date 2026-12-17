% RUN_II_CDF_ERROR
% Point (ii): error of the reconstructed CDF of Z_1 as a function of N = 2^M
% (2^M = number of points of the FFT / of the midpoint rule),
% compared with Proposition 6 (BM p.10): exponential decay (IA), power-law decay (FA).
% E_M = max_x |P_ref(x) - Phat_M(x)| over the test points xt;
% Phat_M is the sum (15) (BM p.6) with the rule of BM sect. 5.3 for the step h.
% For the FA process the error refers to the CDF of Z^C (conditional on at least one jump).
clear; format short g;

fa  = 0.9;   % shift: a = +fa*p+/2 for x >= 0 and a = -fa*p-/2 for x < 0.
% Admissible shifts are |a| < p/2: Prop. 4 (BM p.9) needs phi_Z(-2ia) to exist, and it
% blows up when |a| -> p/2. On the other hand the discretisation error
% ~ exp(-2*pi*|a|/h) is smaller for larger |a|. fa = 0.9 is a heuristic compromise (not optimised).
xt  = linspace(-1,1,101)';   % 101 equidistant test points in [-1,1]: Z_1 has std ~0.18 (OU-NTS) / 0.12 (NTS-OU),
% so the interval covers the bulk and the tails. The error is ABSOLUTE (not relative).
Ms  = 4:18;                  % N = 2^M, M = 4,...,18
cases = {{'OUNTS',0.8},{'OUNTS',0.4},{'OUNTS',-1},{'NTSOU',0.8},{'NTSOU',0.4}};
dt = 1;                      % length of the interval of the innovation Z_dt
Err = zeros(numel(Ms), numel(cases)); hs = Err; Mrefs = zeros(1,numel(cases)); referr = Mrefs;
for c = 1:numel(cases)
    P  = fg_params(cases{c}{1}, cases{c}{2});
    FA = fg_isFA(P);                          % finite activity?
    if FA
        Mref = max(Ms) + 4;                   % power-law decay: go well beyond the largest N tested
    else
        [ell, om] = fg_decay(P, dt);          % exponential decay |phi| ~ exp(-ell*u^om)
        tol_tail = 1e-12;                     % target size of the neglected tail
        umax = (-log(tol_tail)/ell)^(1/om);   % exp(-ell*umax^om) = tol_tail
        Mref = ceil(log2(umax/0.01)) + 1;     % N_ref*h = 2^Mref * 0.01 >= umax, +1 safety factor 2
    end
    Pref  = fg_cdf_test_points(P, dt, Mref,   0.01, xt, fa);   % reference CDF
    Pref1 = fg_cdf_test_points(P, dt, Mref-1, 0.01, xt, fa);   % one doubling less: estimate of the reference error
    referr(c) = max(abs(Pref - Pref1)); Mrefs(c) = Mref;
    [pp,~] = fg_strip(P); ap = fa*pp/2;
    for k = 1:numel(Ms)
        N = 2^Ms(k);
        if FA, h = 0.01; else, h = max((2*pi*ap/(ell*N^om))^(1/(om+1)), 0.01); end   % BM p.10
        Pm = fg_cdf_test_points(P, dt, Ms(k), h, xt, fa);
        Err(k,c) = max(abs(Pm - Pref)); hs(k,c) = h;
    end
    fprintf('%s alpha=%g done: Mref=%d, |Pref(M)-Pref(M-1)| = %.1e\n', P.model, P.alpha, Mref, referr(c));
end
save('-v7','Run_ii_results.mat','Ms','Err','hs','cases','Mrefs','referr');

fprintf('\n   M      N   '); for c=1:numel(cases), fprintf(' %s(%g) ', cases{c}{1}, cases{c}{2}); end; fprintf('\n');
for k=1:numel(Ms), fprintf('%4d %7d', Ms(k), 2^Ms(k)); fprintf(' %10.2e', Err(k,:)); fprintf('\n'); end

% ---------------- figure ----------------
% left : all models, error vs N (exact zeros -> NaN so that they are not drawn); N^-2 = bound (FA), N^-3 = observed
% right: IA models only, M <= 10 (afterwards the errors are at the rounding level ~1e-15), vs N^(omega/(omega+1))
try
    E = Err; E(E <= 0) = NaN;
    figure('visible','off');
    subplot(1,2,1);
    loglog(2.^Ms, E, 'o-'); hold on; grid on;
    kf = find(Ms == 12); cfa = 3;                       % FA column
    loglog(2.^Ms, Err(kf,cfa)*(2.^Ms/2^12).^(-2), 'k--');
    loglog(2.^Ms, Err(kf,cfa)*(2.^Ms/2^12).^(-3), 'k:');
    xlabel('N = 2^M'); ylabel('max_x |P - P_{ref}|'); title('CDF error of Z_1');
    legend('OU-NTS .8','OU-NTS .4','OU-NTS -1 (FA)','NTS-OU .8','NTS-OU .4','N^{-2} (bound)','N^{-3}','Location','southwest');
    subplot(1,2,2);
    sel = Ms <= 10;
    for c = [1 2 4 5]
        P = fg_params(cases{c}{1}, cases{c}{2}); [~,om] = fg_decay(P,dt);
        semilogy((2.^Ms(sel)).^(om/(om+1)), E(sel,c), 'o-'); hold on;
    end
    grid on; xlabel('N^{\omega/(\omega+1)}'); ylabel('error'); title('infinite activity (M \leq 10)');
    legend('OU-NTS .8','OU-NTS .4','NTS-OU .8','NTS-OU .4','Location','northeast');
    print('-dpng','Run_ii_cdf_error.png');
catch
    disp('plot skipped (no graphics available)');
end