% RUN_VII_ED  Point (vii) [facultative]: exact decomposition (ED, Sabino 2023) versus FGMC for the SYMMETRIC OU-NTS.
%   Z_1 (T = 1, X_0 = 0), 1e7 samples, theta = 0, alpha in {0.8, 0.6, 0.4, 0.2}; FGMC with M = 16.
%   Accuracy: first four cumulants (exact: BM (7), Lemma D.2) and the ATM European call (Lewis); time: build + sampling.
%   FGMC deterministic bias: cumulants of the law actually sampled (fg_sampler_cumulants), no Monte Carlo noise.
format short g;
rng(7);

N = 1e7;
chunk = 2.5e6; % we  analyze in 4 blocks
M = 16;
T = 1;
alphas = [0.8 0.6 0.4 0.2];

cases_idx = 1:numel(alphas);

R = struct('alpha',{}, 'tb',{}, 'tF',{}, 'tE',{}, ...
    'cF',{}, 'cE',{}, 'ce',{}, ...
    'errF',{}, 'errE',{}, 'sdF',{}, 'sdE',{});
for i = cases_idx
    P = fg_params('OUNTS', alphas(i));
    f = fg_ft(P, T);
    ce = fg_cumulants_exact(P, T, 4);
    CL = fg_lewis_call(P, T, 0);
    % ---- FGMC ----
    tic; Sm = fg_build_sampler(P, T, M); tb = toc;
    [mF, pF, sF, tF] = fg_chunk_stats(@(n) fg_sample(Sm, n), N, chunk, f, 1);
    cF = fg_raw2cum(mF); biasF = fg_sampler_cumulants(Sm, 4)./ce - 1;
    % ---- ED ----
    [mE, pE, sE, tE] = fg_chunk_stats(@(n) fg_sample_ed_ounts(P, T, n), N, chunk, f, 1);
    cE = fg_raw2cum(mE);
    fprintf('%5.1f %-5s | %8.2f %8.2f | %10.3f %10.4f | %10.2f %10.2f | %9.2f %6.1f\n', P.alpha,'exact',0,0,1e3*ce(2),1e3*ce(4),0,0,0,NaN);
    fprintf('%5.1f %-5s | %8.2f %8.2f | %10.3f %10.4f | %10.2f %10.2f | %9.2f %6s\n', P.alpha,'FGMC',tb,tF,1e3*cF(2),1e3*cF(4),1e4*(pF-CL),1e4*sF,tb+tF,'');
    fprintf('%5.1f %-5s | %8.2f %8.2f | %10.3f %10.4f | %10.2f %10.2f | %9.2f %6.1f\n', P.alpha,'ED',0,tE,1e3*cE(2),1e3*cE(4),1e4*(pE-CL),1e4*sE,tE,tE/(tb+tF));
    fprintf('       FGMC deterministic bias of the sampled law: c2 %+.1e, c4 %+.1e (relative)\n', biasF(2), biasF(4));
    R(i) = struct('alpha',P.alpha,'tb',tb,'tF',tF,'tE',tE,'cF',cF,'cE',cE,'ce',ce,'errF',pF-CL,'errE',pE-CL,'sdF',sF,'sdE',sE);
end
save('-v7','Run_vii_results.mat','R');
