% RUN_IV_EUROPEAN  Point (iv): European calls, T = 1, F_0 = 1, 30 strikes with moneyness chi in sqrt(T)(-0.2,0.2).
% S_T = exp(X_T + f_T), f_T = -Psi_Z(-i,T), X_0 = 0 => X_T = Z_T (one FGMC step, BM p.11, p.13).
% Compared with the Lewis formula; metrics as in Table 6 (BM p.14): MAX, RMSE [bp], MAPE [%], SD [bp], time [s].
clear; format short g;
rng(1);
Nsim = 1e7; M = 16; T = 1; F0 = 1;
chi = sqrt(T)*linspace(-0.2, 0.2, 30);  K = exp(chi)*F0;
cases = {{'OUNTS',0.8},{'OUNTS',0.4},{'OUNTS',-1},{'NTSOU',0.8},{'NTSOU',0.4},{'GAUSS',0}};
fprintf('%-6s %5s | %8s %8s %8s %8s %8s | %6s\n','model','alpha','MAX[bp]','RMSE[bp]','MAPE[%]','SD[bp]','CIok','t[s]');
for i = 1:numel(cases)
    P  = fg_params(cases{i}{1}, cases{i}{2});
    Ct = fg_lewis_call(P, T, chi, F0);                   % "true" prices
    tic;
    % 10^7 simulations with Monte Carlo
    if strcmp(P.model,'GAUSS')
        Z = sqrt(P.sigma^2*(1-exp(-2*P.b*T))/(2*P.b))*randn(Nsim,1);
    else
        Sm = fg_build_sampler(P, T, M);
        Z  = fg_sample(Sm, Nsim);
    end
    ST = exp(Z + fg_ft(P, T)); % Simulated price
    tt = toc;                                        % simulation time (as in the paper: not the pricing)
    Cm = zeros(size(K)); sd = Cm;
    for k = 1:numel(K)
        pay = max(ST - K(k), 0); % European payoff
        Cm(k) = mean(pay); sd(k) = std(pay)/sqrt(Nsim); % mean of payoffs & standard error
    end
    err  = Cm - Ct;
    MAX  = 1e4*max(abs(err));
    RMSE = 1e4*sqrt(mean(err.^2));
    MAPE = 100*mean(abs(err)./Ct);
    SD   = 1e4*mean(sd);
    ciok = mean(abs(err) <= 1.96*sd);                % fraction of strikes inside the 95% CI
    fprintf('%-6s %5.1f | %8.2f %8.2f %8.3f %8.2f %8.2f | %6.2f\n', P.model, P.alpha, MAX, RMSE, MAPE, SD, ciok, tt);
    R(i).P = P; R(i).Ct = Ct; R(i).Cm = Cm;
end

% Display the 30 European call prices for each model
for i = 1:numel(R)

    fprintf('\n%s, alpha = %.1f\n', R(i).P.model, R(i).P.alpha);

    prices = table(chi(:), exp(chi(:)), ...
        R(i).Ct(:), R(i).Cm(:), ...
        1e4*(R(i).Cm(:)-R(i).Ct(:)), ...
        'VariableNames', ...
        {'Chi','Strike','Lewis','FGMC','Error_bp'});

    disp(prices);
end

save('-v7','Run_iv_results.mat','R','chi');
