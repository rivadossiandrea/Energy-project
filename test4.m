% Geometric Asian call: Lewis vs Kemna-Vorst closed form (Gaussian OU) + E[G] < 1 check
clear; format long g;
P = fg_params('GAUSS'); T = 2; Q = 24; dt = T/Q;
chi = sqrt(T)*[0.2 0 -0.2];
cm = (1-exp(-P.b*dt*(Q-(1:Q)+1)))/(1-exp(-P.b*dt));
s2 = P.sigma^2*(1-exp(-2*P.b*dt))/(2*P.b);
fbar = mean(fg_ft(P,(1:Q)*dt));
V = s2/Q^2*sum(cm.^2);
K = exp(chi); Phi = @(x) 0.5*erfc(-x/sqrt(2));
d1 = (fbar + V - log(K))/sqrt(V); d2 = d1 - sqrt(V);
Cb = exp(fbar+V/2)*Phi(d1) - K.*Phi(d2);
[Cl, mG] = fg_geom_asian_call(P,T,Q,chi);
printf('Gaussian KV  : %s\nGaussian Lewis: %s  (E[G]=%g vs exp(fbar+V/2)=%g)\n', mat2str(Cb,10), mat2str(Cl,10), mG, exp(fbar+V/2));
tic; [C1,m1] = fg_geom_asian_call(fg_params('OUNTS',0.8),T,Q,chi); printf('OU-NTS .8 geom: %s  E[G]=%g (%.1fs)\n', mat2str(C1,8), m1, toc);
tic; [C2,m2] = fg_geom_asian_call(fg_params('OUNTS',-1),T,Q,chi); printf('OU-NTS -1 geom: %s  E[G]=%g (%.1fs)\n', mat2str(C2,8), m2, toc);
tic; [C3,m3] = fg_geom_asian_call(fg_params('NTSOU',0.4),T,Q,chi); printf('NTS-OU .4 geom: %s  E[G]=%g (%.1fs)\n', mat2str(C3,8), m3, toc);
