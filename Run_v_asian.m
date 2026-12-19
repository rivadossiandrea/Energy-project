% RUN_V_ASIAN  Point (v): arithmetic Asian call (BM p.14 (25)), T = 2, monthly monitoring Q = 24, 1e6 paths,
% F_0 = 1, strikes K = e^chi, chi in {0.2, 0, -0.2}*sqrt(T)  (OTM, ATM, ITM).
%   * geometric Asian call: exact Lewis price (fg_geom_asian_call) vs simulation  -> test of the joint law of the path
%   * geometric Asian payoff as control variate for the arithmetic one; beta from an independent pilot sample
%   * second (classical) control variate: the arithmetic average A itself, E[A] = F_0 = 1 (E[S_t] = F_0 for every t)
%   * Gaussian OU benchmark.
% Prices in % of F_0, standard deviations (SD = std(payoff)/sqrt(n)) in bp.
cases_idx = 1:6;
format short g;
rng(1);
Nsim = 1e6; Npilot = 1e4; M = 16; T = 2;
Q = 24; % monthly monitoring for T = 2 years
dt = T/Q; % interval between two observations
chi  = sqrt(T)*[0.2 0 -0.2]; K = exp(chi); names = {'OTM','ATM','ITM'};
cases = {{'OUNTS',0.8},{'OUNTS',0.4},{'OUNTS',-1},{'NTSOU',0.8},{'NTSOU',0.4},{'GAUSS',0}};

R = struct('model', {}, 'alpha', {}, ...
    'priceA', {}, 'sdA', {}, ...
    'priceCV', {}, 'sdCV', {}, ...
    'vrf', {}, 'CG', {}, ...
    'meanPG', {}, 'z', {}, 'vrf2', {}, ...
    'rho', {}, 'beta', {}, 'meanA', {}, 'zA', {}, 'pA', {});

for i = cases_idx
    P  = fg_params(cases{i}{1}, cases{i}{2});
    tj = (1:Q)*dt; % observed dates
    f = fg_ft(P, tj);  % f_{t_j}, deterministic function for every t_j
    % --- simulation (sampler built once for the step dt) ---
    tic; X = fg_paths(P, T, Q, Nsim, M); % Simulation of trajectories (Nsim x (Q+1) matrix) every column contains every value of the process at each date
    Y = X(:,2:end) + f; clear X;     % We exclude X_0 and we add the deterministic part                         % log S_{t_j}
    A = mean(exp(Y),2);  G = exp(mean(Y,2)); clear Y;  % Arithmetic and geometric average with columns
    tsim = toc;
    

    % --- statistical test for E[A] = 1 ---
    meanA = mean(A);
    seA = std(A)/sqrt(Nsim);
    zA = (meanA - 1)/seA;
    pvalA = erfc(abs(zA)/sqrt(2));

    fprintf('Test E[A] = 1: mean = %.6f | z = %.3f | p-value = %.4f\n', ...
        meanA, zA, pvalA);


    % --- exact geometric price (Lewis) ---
    tic; [CG, mG] = fg_geom_asian_call(P, T, Q, chi); tlew = toc;
    % --- independent pilot sample for the control-variate coefficients ---
    Xp = fg_paths(P, T, Q, Npilot, M); Yp = Xp(:,2:end) + f; Ap = mean(exp(Yp),2); Gp = exp(mean(Yp,2));
    fprintf('\n=== %s | alpha = %g ===\n', P.model, P.alpha);
    fprintf('%5s %7s | %9s %7s | %9s %7s %6s | %9s %9s %6s | %7s | %6s %7s\n', ...
        'Type', 'Strike', 'arith[%]','SD[bp]', 'CV_geo[%]','SD[bp]','VRF', ...
        'geoLewis%','geoMC[%]','z', 'VRF(A)', 'rho', 'beta');

    for k = 1:numel(K)
        PA = max(A - K(k), 0);  PG = max(G - K(k), 0);
        priceA = mean(PA);
        sA = std(PA)/sqrt(Nsim);
        % Control variate with the geometric payoff
        PAp = max(Ap - K(k),0);
        PGp = max(Gp - K(k),0);

        beta = fg_cov(PAp, PGp)/var(PGp);
        rho = fg_cov(PAp, PGp)/(std(PAp)*std(PGp));

        est = PA - beta*(PG - CG(k));
        pC = mean(est);
        sC = std(est)/sqrt(Nsim);
        vrf = var(PA)/var(est);
        % control variate with the arithmetic average itself (mean 1)
        beta2 = fg_cov(PAp, Ap)/var(Ap);
        est2 = PA - beta2*(A - 1); vrf2 = var(PA)/var(est2);
        z = (mean(PG) - CG(k))/(std(PG)/sqrt(Nsim));
        fprintf('%5s %7.4f | %9.3f %7.2f | %9.3f %7.3f %6.1f | %9.4f %9.4f %6.2f | %7.1f | %6.3f %7.3f\n', ...
            names{k}, K(k), ...
            100*priceA, 1e4*sA, 100*pC, 1e4*sC, vrf, ...
            100*CG(k), 100*mean(PG), z, vrf2, rho, beta);
        R(i,k) = struct('model',P.model,'alpha',P.alpha, ...
            'priceA',priceA,'sdA',sA,'priceCV',pC,'sdCV',sC, ...
            'vrf',vrf,'CG',CG(k),'meanPG',mean(PG),'z',z,'vrf2',vrf2, ...
            'rho',rho,'beta',beta, ...
            'meanA',meanA,'zA',zA,'pA',pvalA);
    end
end
save('-v7','Run_v_results.mat','R');
