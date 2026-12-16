% quick tests
clear; format long g;
% (1) Gaussian CF -> CDF with the FFT machinery (should match the exact normal CDF)
P = fg_params('GAUSS'); dt = 1;
s2 = P.sigma^2*(1-exp(-2*P.b*dt))/(2*P.b);
phi = @(u) exp(-0.5*u.^2*s2);
M=14; h=0.5;
[x,Pn] = fg_cdf_fft(phi,-2,h,M); [~,Pp] = fg_cdf_fft(phi,2,h,M);
Pc=Pn; r=x>=0; Pc(r)=Pp(r);
ex = 0.5*erfc(-x/sqrt(2*s2));
idx = abs(x)<1;
printf('Gaussian check: max|P-Phi| = %g\n', max(abs(Pc(idx)-ex(idx))));
% (2) OU-NTS log-CF quadrature vs adaptive integral
P = fg_params('OUNTS',0.8); u = [0.3, 5, 40, 200];
Pq = fg_logcf(u,1,P);
for i=1:numel(u)
  f = @(s) arrayfun(@(ss) fg_psiNTS(u(i)*exp(-P.b*ss),P), s);
  Pi = integral(f,0,1,'AbsTol',1e-13,'RelTol',1e-12,'ArrayValued',true);
  printf('u=%g  quad=%g%+gi   integral=%g%+gi\n',u(i),real(Pq(i)),imag(Pq(i)),real(Pi),imag(Pi));
end
% (3) strip and f_t
[pp,pm]=fg_strip(fg_params('OUNTS',0.8)); printf('p+ p- (alpha=.8) = %g %g\n',pp,pm);
printf('f_1 (OU-NTS .8) = %g ; E[exp(Z1+f1)] check via psi: %g\n', fg_ft(fg_params('OUNTS',0.8),1), ...
   exp(fg_ft(fg_params('OUNTS',0.8),1)+real(fg_logcf(-1i,1,fg_params('OUNTS',0.8)))));
