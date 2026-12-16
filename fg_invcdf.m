function z = fg_invcdf(Sm, U)
% FG_INVCDF  Inverse of the reconstructed CDF at uniforms U (interpolation inside, exponential tails outside).
z  = zeros(size(U));
mid = (U >= Sm.Pmin) & (U <= Sm.Pmax);
lo  = U < Sm.Pmin;
hi  = U > Sm.Pmax;
z(mid) = ppval(Sm.pp, U(mid));
z(lo)  = Sm.xb + log(U(lo)/Sm.Pmin) / Sm.lm;
z(hi)  = Sm.xe - log((1-U(hi))/(1-Sm.Pmax)) / Sm.lp;
end
