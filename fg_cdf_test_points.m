function Pt = fg_cdf_test_points(P, dt, M, h, xt, fa)
% FG_CDF_TEST_POINTS  Reconstructed CDF (conditional CDF for the FA case) at the points xt, two shifts a<0 / a>0.
[pp, pm] = fg_strip(P);
% We build the characteristic function:
if fg_isFA(P)
    Lam = fg_lambda(P,dt); phi = @(u) (exp(fg_logcf(u,dt,P)+Lam)-1)/(exp(Lam)-1);
else
    phi = @(u) exp(fg_logcf(u,dt,P));
end
N = 2^M; Pt = zeros(size(xt(:)));
neg = xt(:) < 0;
if any(neg),  Pt(neg)  = fg_cdf_direct(phi, -fa*pm/2, h, N, xt(neg), pp); end
if any(~neg), Pt(~neg) = fg_cdf_direct(phi,  fa*pp/2, h, N, xt(~neg), pp); end
end
