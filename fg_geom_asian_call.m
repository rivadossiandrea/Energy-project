function [C, mG] = fg_geom_asian_call(P, T, Q, chi)
% FG_GEOM_ASIAN_CALL  Exact price of the geometric Asian call, F_0 = 1, zero rates, strike K = e^chi.
%   G = ( prod_j S_{t_j} )^{1/Q} = e^{Y_G},   S_t = exp(X_t + f_t),  t_j = j T/Q, dt = T/Q.
%   X_{t_j} = sum_{m<=j} e^{-b dt (j-m)} Z_m  =>  sum_j X_{t_j} = sum_m c_m Z_m,
%   c_m = (1-e^{-b dt (Q-m+1)})/(1-e^{-b dt}),  Z_m i.i.d. ~ Z_dt.   (equivalently int g dL, g(s)=c_m e^{-b(t_m-s)} on (t_{m-1},t_m])
%   Y_G = fbar + (1/Q) sum_m c_m Z_m,  fbar = mean_j f_{t_j},  f_t = -Psi_Z(-i,t),
%   phi_{Y_G}(u) = exp( i u fbar + sum_m Psi_Z(c_m u/Q, dt) ).
%   Lewis with a general mean m_G = phi_{Y_G}(-i) = E[G]  (derivation: residue at w=-i gives m_G instead of 1):
%   C(K) = m_G - e^{chi/2}/pi * int_0^inf Re[ e^{-i u chi} phi_{Y_G}(u - i/2) ] / (u^2 + 1/4) du.
%   FA (OU-NTS, alpha<0): all-atom event {Z_1=...=Z_Q=0} has probability e^{-Lambda(T)}, with G = e^{fbar};
%   it is removed analytically (otherwise the integrand decays only like e^{-Lambda(T)}/u^2).
dt   = T/Q;
tj   = (1:Q)*dt;
fbar = mean(fg_ft(P, tj)); % mean of the deterministic part
cm   = (1 - exp(-P.b*dt*(Q - (1:Q)' + 1))) / (1 - exp(-P.b*dt)); % Each innovation Z_m affects not only the price at time t_m, but also
                                                                 % all subsequent observations, with an exponentially decreasing impact
                                                                 % due to mean reversion. The coefficient c_m sums these contributions
                                                                 % over all monitoring dates, measuring the total weight of Z_m in the
                                                                 % geometric average. Earlier innovations therefore have larger weights.
phi  = @(u) exp(geom_logphi(u, P, dt, cm, Q, fbar));
FA   = fg_isFA(P);

% We are distinguishing the FA case because its geometric mean in this case
% is particular: it has a discrete component. The jumps may be equal to
% zero and so the probability could be positive. We highlight P(Z_k = 0) =
% exp(-lambda * delta_t) and P(Z_1 = ... = Z_Q = 0) = exp(-Q * lambda *
% delta_t)

if FA
    LamT = Q*fg_lambda(P, dt);
    pNoJump = exp(-LamT);
    phi  = @(u) (phi(u) - pNoJump*exp(1i*u*fbar)) / (1 - pNoJump);     % conditional CF 
end

% In the IA case, the situation is different: infinitely many jumps occur
% over every time interval of positive length. Therefore, the probability
% of observing no jumps is zero, P(Z_k = 0) = 0, and consequently
% P(Z_1 = ... = Z_Q = 0) = 0. Hence, the distribution of the geometric
% average has no discrete component associated with the no-jump event,
% and no special correction to the characteristic function is needed.

m  = real(phi(-1i)); % expected value of geometric mean
C  = zeros(size(chi));
for k = 1:numel(chi)
    f = @(u) real(exp(-1i*u*chi(k)) .* phi(u - 0.5i)) ./ (u.^2 + 0.25); % Integrand of Lewis
    I = integral(f, 0, Inf, 'AbsTol', 1e-13, 'RelTol', 1e-12);
    Ck = m - exp(chi(k)/2)/pi*I; % theoretical price
    if FA, Ck = pNoJump*max(exp(fbar) - exp(chi(k)), 0) + (1-pNoJump)*Ck; end % correction for FA case
    C(k) = Ck;
end

% Recover the unconditional expected value of the geometric average.
% In the FA case, combine the no-jump and jump contributions;
% in the IA case, m is already the unconditional expectation.

if FA, mG = pNoJump*exp(fbar) + (1-pNoJump)*m; else, mG = m; end
end

% logarithm of geometric mean's CF
function lp = geom_logphi(u, P, dt, cm, Q, fbar)
lp = 1i*u*fbar; % det. part
for k = 1:Q
    lp = lp + fg_logcf(cm(k)/Q*u, dt, P); % every log-increment with its own increment
end
end
