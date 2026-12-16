% RUN_II_CDF_ERROR
% Point (ii): error of the reconstructed CDF of Z_1 as a function of N =
% 2^M, (2^M is the dimension of the discretization)
% compared with Proposition 6 (BM p.10): exponential decay (IA), power-law decay (FA).
% E_M = max_x |P_ref(x) - Phat_M(x)| over test points; Phat_M is the sum (15) with the rule of BM sect. 5.3 for h.
% For the FA process the error refers to the CDF of Z^C (conditional on at least one jump).
clear; format short g;
fa  = 0.9;                         % shift: a = +fa*p+/2 (x>=0), a = -fa*p-/2 (x<0), we chose 0.9 because the shift must be near to the limit of the strip.
                                   % Page 5/6 of the paper states "The incorporation of the complex shift 𝑎 ≠ 0 constitutes the key novelty of our approach, and distinguishes it from alternative 
                                   % methods based on the Hilbert transform (which corresponds to the case 𝑎 = 0; see, e.g., [17,18] for applications to plain Lévy pro
                                   % The shift removes the pole at the origin, a well-known source of numerical instability . 
                                   % Conversely, when computed inside the
                                   % analytical strip, the shifted integral (13) does not present any singularity."
xt  = linspace(-1,1,101)';         % We chose the interval [-1, 1] because this interval is symmetric around zero. We evaluate 101 points in order to study the error.
                                   % We study 101 equidistant that go from
                                   % -1, -1 + delta_x, -1 + 2*delta_x,
                                   % ..., 1
                                   
Ms  = 4:18;                        % We want to study many grids: their sizes are getting "denser" as M grows. Recall: N = 2^M 
cases = {{'OUNTS',0.8},{'OUNTS',0.4},{'OUNTS',-1},{'NTSOU',0.8},{'NTSOU',0.4}}; % These are the 5 cases that we are going to study
dt = 1;                                         % We build the distribution from t = 1 
Err = zeros(numel(Ms), numel(cases)); hs = Err; % numel(Ms) are the FFT dimensions that we are going to try, while numel(cases) is the number of models
for c = 1:numel(cases)
    P = fg_params(cases{c}{1}, cases{c}{2});
    FA = fg_isFA(P);                            % Check if the activity is finite
    
    % reference: fine step and large N (IA: CF negligible beyond N*h ~ 300; FA: truncation ~ (N h)^-2)
    
    if (FA),  Mref = max(Ms) + 4; 
                                                % FA: the characteristic function has power-law decay.
                                                % A larger reference truncation level is therefore used.
    else
        [ell, om] = fg_decay(P, dt);            % Retrieve the exponential decay parameters of the characteristic function.
        tol_tail = 1e-12;                       % Set the target tolerance for the asymptotic characteristic-function decay.
        umax = (-log(tol_tail)/ell)^(1/om);     % Determine the frequency cutoff from exp(-ell*umax^om) = tol_tail.
        Mref = ceil(log2(umax/0.01)) + 1;       % Determine the reference grid size using h = 0.01,
                                                % with an additional safety factor of 2.
    end
    Pref = fg_cdf_test_points(P, dt, Mref, 0.01, xt, fa); % reference CDF
    [pp,~] = fg_strip(P); ap = fa*pp/2;
    for k = 1:numel(Ms)
        N = 2^Ms(k);                            % Computes the number of grid points as N = 2^M.
        if FA, h = 0.01; else, h = max((2*pi*ap/(ell*N^om))^(1/(om+1)), 0.01); end %p. 10 BM
        % Reconstruct the CDF of the innovation at the test points xt using Fourier inversion.
        Pm = fg_cdf_test_points(P, dt, Ms(k), h, xt, fa); % page 5 - BM
        Err(k,c) = max(abs(Pm - Pref)); hs(k,c) = h; % computation of the error with our benchmark, used h_s
    end
    fprintf('%s alpha=%g done\n', P.model, P.alpha);
end
save('-v7','Run_ii_results.mat','Ms','Err','hs','cases');
% Print the results table: for each M, display the number of integration
% points N = 2^M and the maximum absolute CDF error for each test case.
fprintf('\n   M      N   '); for c=1:numel(cases), fprintf(' %s(%g) ', cases{c}{1}, cases{c}{2}); end; fprintf('\n');
for k=1:numel(Ms), fprintf('%4d %7d', Ms(k), 2^Ms(k)); fprintf(' %10.2e', Err(k,:)); fprintf('\n'); end


try
    figure('visible','off');
    subplot(1,2,1);
    loglog(2.^Ms, max(Err,1e-17), 'o-'); hold on; grid on;
    loglog(2.^Ms, 1e-3*(2.^Ms/2.^Ms(1)).^(-2), 'k--');
    xlabel('N = 2^M'); ylabel('max_x |P - P_{FFT}|'); title('CDF error of Z_1');
    legend('OU-NTS .8','OU-NTS .4','OU-NTS -1 (FA)','NTS-OU .8','NTS-OU .4','N^{-2}','Location','southwest');
    subplot(1,2,2);
    for c = [1 2 4 5]
        P = fg_params(cases{c}{1}, cases{c}{2}); [~,om] = fg_decay(P,dt);
        semilogy((2.^Ms).^(om/(om+1)), max(Err(:,c),1e-17), 'o-'); hold on;
    end
    grid on; xlabel('N^{\omega/(\omega+1)}'); ylabel('error'); title('infinite activity: exponential decay');
    print('-dpng','Run_ii_cdf_error.png');
catch
    disp('plot skipped (no graphics available)');
end