function C = fg_lewis_call(P, T, chi, F0)
% FG_LEWIS_CALL  European call prices by the Lewis formula (BM p.13; Azzone p.30-31, Thm 2.6 with alpha = -1/2).
%   S_T = F0 exp(Z_T + f_T), f_T = -Psi_Z(-i,T)  (so E[S_T] = F0),   chi = log(K/F0)
%   C(K) = F0 { m - e^{chi/2}/pi * int_0^inf Re[ e^{-i u chi} phi_Y(u - i/2) ] / (u^2 + 1/4) du },  m = phi_Y(-i) (=1)
%   phi_Y(u) = exp( Psi_Z(u,T) - i u Psi_Z(-i,T) ).   Needs p+ > 1 (BM p.5), p- > 1/2.
%   Finite activity: phi_Z does not vanish at infinity (atom at 0), so the atom is removed analytically:
%   E[(F0 e^Y - K)^+] = e^{-L} (F0 e^f - K)^+ + (1-e^{-L}) E[(F0 e^{Z^C+f} - K)^+],  L = Lambda(T)  (BM p.7)
%   and the second term uses the conditional CF phi^C (m = phi_{Y^C}(-i) is then different from 1).
if nargin < 4, F0 = 1; end
Pm1 = real(fg_logcf(-1i, T, P));                  % Psi_Z(-i,T), real;  f_T = -Pm1
FA  = fg_isFA(P);
if FA
    L    = fg_lambda(P, T);
    phiY = @(u) exp(-1i*u*Pm1) .* (exp(fg_logcf(u,T,P) + L) - 1) / (exp(L) - 1);   % conditional CF of Y^C
else
    phiY = @(u) exp(fg_logcf(u, T, P) - 1i*u*Pm1);
end
m = real(phiY(-1i));
C = zeros(size(chi));
for k = 1:numel(chi)
    f = @(u) real(exp(-1i*u*chi(k)) .* phiY(u - 0.5i)) ./ (u.^2 + 0.25);
    I = integral(f, 0, Inf, 'AbsTol', 1e-13, 'RelTol', 1e-12);
    Ck = m - exp(chi(k)/2)/pi*I;
    if FA
        Ck = exp(-L)*max(exp(-Pm1) - exp(chi(k)), 0) + (1-exp(-L))*Ck;
    end
    C(k) = F0*Ck;
end
end
