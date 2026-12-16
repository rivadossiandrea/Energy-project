% RUN_III_CUMULANTS  Point (iii): simulate X_1 with 1e7 samples, M = 16; compare the first four cumulants
% with the exact ones (cf. Tables 3 and 5, BM p.12-13) and report the computational times.

clear; format short g;
rng(1);                                     % the experiment must be reproducible

Nsim = 1e7; M = 16; T = 1;                  % given data
cases = {{'OUNTS',0.8},{'OUNTS',0.4},{'OUNTS',-1},{'NTSOU',0.8},{'NTSOU',0.4}};
thetas = [0 0.1];                           % thetas to analyze

for th = thetas

    fprintf('\n <><><> theta = %g <><><> \n', th);

    fprintf('%-6s %5s | %-21s | %-21s | %-21s | %-21s | %8s | %8s | %8s\n', ...
        'model','alpha','c1*1e3 (true/FGMC)','c2*1e3','c3*1e3','c4*1e3', ...
        'build[s]','sample[s]','total[s]');

    for i = 1:numel(cases)

        P = fg_params(cases{i}{1}, cases{i}{2}, th);

        % Build the FGMC sampler (FFT + inverse CDF interpolation)
        tic;
        Sm = fg_build_sampler(P, T, M);
        t_build = toc;

        % Generate Nsim samples using the precomputed sampler
        tic;
        Z = fg_sample(Sm, Nsim);
        t_sample = toc;

        t_total = t_build + t_sample;

        % Exact and empirical cumulants
        ce = 1e3*fg_cumulants_exact(P, T, 4);
        cs = 1e3*fg_sample_cumulants(Z);

        fprintf('%-6s %5.1f | %9.3f / %-9.3f | %9.3f / %-9.3f | %9.3f / %-9.3f | %9.3f / %-9.3f | %8.2f | %8.2f | %8.2f\n', ...
            P.model, P.alpha, ...
            ce(1),cs(1), ce(2),cs(2), ce(3),cs(3), ce(4),cs(4), ...
            t_build, t_sample, t_total);

    end

    % Gaussian OU benchmark - page 2 BM
    P = fg_params('GAUSS');

    tic;
    Z = sqrt(P.sigma^2*(1-exp(-2*P.b*T))/(2*P.b))*randn(Nsim,1);
    t_gauss = toc;

    ce = 1e3*fg_cumulants_exact(P,T,4);
    cs = 1e3*fg_sample_cumulants(Z);

    fprintf('%-6s %5s | %9.3f / %-9.3f | %9.3f / %-9.3f | %9.3f / %-9.3f | %9.3f / %-9.3f | %8s | %8.2f | %8.2f\n', ...
        'GAUSS','-', ...
        ce(1),cs(1), ce(2),cs(2), 0,cs(3), 0,cs(4), ...
        '-', t_gauss, t_gauss);

end