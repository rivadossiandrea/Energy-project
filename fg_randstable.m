function S = fg_randstable(alpha, n)
% FG_RANDSTABLE  n samples of the positive alpha-stable law, 0<alpha<1, with Laplace transform
%   E[exp(-s S)] = exp(-s^alpha)   (Kanter 1975; used by Devroye 2009 and Hofert 2011).
Th = pi*rand(n,1);                      % Theta ~ U(0,pi)
E  = -log(rand(n,1));                   % E ~ Exp(1)
S  = (sin(alpha*Th) ./ sin(Th).^(1/alpha)) .* (sin((1-alpha)*Th) ./ E).^((1-alpha)/alpha);
end
