% RUN_VI_BARRIER  Point (vi) [facultative]: daily-monitored up-and-out calls, T = 1, K = 1, H in {1.25, 1.5}, 2e5 paths, Q = 252.
%   (a) rule of BM sect. 5.3 for h versus the half-width rule (fix for small time steps, fg_build_sampler 'halfwidth')
%   (b) validation: European call with the daily scheme vs the Lewis formula
%   (c) barrier prices for the five processes and the Gaussian OU
cases_idx = 1:6; 
format short g; rng(3);
Nsim = 2e5; M = 16; T = 1;
Q = 252; % in the project guidelines is not specified how many negotiations
         % we have during the year. Conventionally we have 21 days of
         % negotiations every day (21*12=252)
K = 1; H = [1.25 1.5];
cases = {{'OUNTS',0.8},{'OUNTS',0.4},{'OUNTS',-1},{'NTSOU',0.8},{'NTSOU',0.4},{'GAUSS',0}};
fprintf('%-6s %5s %-9s | %7s %7s | %8s %8s %6s | %8s %8s %8s %8s | %6s %6s | %8s %8s %8s %8s | %7s %7s %7s %7s\n', ...
    'model','alpha','h-rule','h','pi/h', ...
    'Eur MC%','Lewis%','z','UO(1.25)','SD[bp]','UO(1.5)','SD[bp]', ...
    'KO1.25','KO1.5','Alive1.25','KO#1.25','Alive1.5','KO#1.5', ...
    'L+','L-','B/L+','B/L-');
R = cell(1,6);
for i = cases_idx
    R{i} = struct();
    P = fg_params(cases{i}{1}, cases{i}{2});
    CL = fg_lewis_call(P, T, log(K)); % independent reference from Monte Carlo
    if strcmp(P.model,'GAUSS'), rules = {'-'}; else, rules = {'paper','halfwidth'}; end
    for r = rules % we apply the pricing with every rule for every model, we are switching the choice of h
        o.hrule = r{1};
        tic; out = fg_barrier_mc(P, T, Q, Nsim, M, K, H, o); tt = toc;
        if strcmp(P.model,'GAUSS'), hh = NaN; else, hh = out.h; end
        z = (out.european - CL)/out.sdE;
        if strcmp(P.model,'GAUSS')
            Lplus = NaN; Lminus = NaN;
            ratioPlus = NaN; ratioMinus = NaN;
        elseif strcmp(r{1},'halfwidth')
            [pp,pm] = fg_strip(P);
            Lplus = 1/pp;
            Lminus = 1/pm;
            B = pi/out.h;
            ratioPlus = B/Lplus;
            ratioMinus = B/Lminus;
        else
            Lplus = NaN; Lminus = NaN;
            ratioPlus = NaN; ratioMinus = NaN;
        end

        fprintf('%-6s %5.1f %-9s | %7.4f %7.2f | %8.3f %8.3f %6.2f | %8.4f %8.2f %8.4f %8.2f | %6.3f %6.3f | %8d %8d %8d %8d | %7.3f %7.3f %7.3f %7.3f (%.0fs, max|E[S_t]-1|=%.1e)\n', ...
            P.model, P.alpha, r{1}, hh, pi/hh, ...
            100*out.european, 100*CL, z, ...
            100*out.barrier(1), 1e4*out.sdB(1), ...
            100*out.barrier(2), 1e4*out.sdB(2), ...
            out.koprob(1), out.koprob(2), ...
            out.nalive(1), out.nKO(1), ...
            out.nalive(2), out.nKO(2), ...
            Lplus, Lminus, ratioPlus, ratioMinus, ...
            tt, out.meanS_maxdev);
        R{i}.(strrep(r{1},'-','gauss')) = out;
    end
end
save('-v7','Run_vi_results.mat','R');
