function f = fg_ft(P, t)
% FG_FT  Deterministic drift f_t = -Psi_Z(-i,t): makes E[S_t] = F_0 (BM p.11).
%   t may be a vector; requires -i inside the analyticity strip (p+ > 1).
f = zeros(size(t));
for j = 1:numel(t)
    f(j) = -real(fg_logcf(-1i, t(j), P));
end
end
