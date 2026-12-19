function K = fg_randpoiss(lam, n)
% FG_RANDPOISS  n samples of Poisson(lam), lam moderate: number of arrivals in [0,1] of a rate-lam
%   Poisson process (exponential inter-arrival times).  Vectorised, no toolbox.
K = zeros(n,1); t = zeros(n,1); act = (1:n)';
while ~isempty(act)
    t(act) = t(act) - log(rand(numel(act),1))/lam;
    still  = t(act) < 1;
    K(act(still)) = K(act(still)) + 1;
    act = act(still);
end
end
