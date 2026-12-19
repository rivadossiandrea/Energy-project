% Lewis code vs Black formula on the Gaussian OU (independent check) + OU-NTS martingale check
clear; format long g;
P = fg_params('GAUSS'); T = 1;
s2 = P.sigma^2*(1-exp(-2*P.b*T))/(2*P.b);         % Var(Z_T); Y ~ N(-s2/2, s2)
chi = [-0.2 0 0.2];
Phi = @(x) 0.5*erfc(-x/sqrt(2));
d1 = (-chi + s2/2)/sqrt(s2); d2 = d1 - sqrt(s2);
Cb = Phi(d1) - exp(chi).*Phi(d2);
Cl = fg_lewis_call(P,T,chi);
printf('Gaussian: Black %s\n          Lewis %s\n', mat2str(Cb,10), mat2str(Cl,10));
% Lewis at chi -> -inf must tend to 1 (E[S]=1); deep ITM
tic; C = fg_lewis_call(fg_params('OUNTS',-1),T,[-0.2 0 0.2]); printf('OU-NTS a=-1 Lewis: %s  (%.1fs)\n', mat2str(C,10), toc);
tic; C = fg_lewis_call(fg_params('OUNTS',0.8),T,[-0.2 0 0.2]); printf('OU-NTS a=.8 Lewis: %s  (%.1fs)\n', mat2str(C,10), toc);
