function Pt = fg_cdf_direct(phi, a, h, N, xt, pp, pm)
% FG_CDF_DIRECT  Direct evaluation of the sum (15) (BM p.6) at arbitrary points xt, N terms, step h.
%   Same discretisation as fg_cdf_fft (same truncation + discretisation error), no FFT grid needed.
%   pp, pm : strip (-pp, pm) of phi; the shift must satisfy -pm < a < pp, a ~= 0  (BM p.5 (13)-(14)).
if a == 0 || a >= pp || a <= -pm
    error('fg_cdf_direct: shift a=%g is outside the admissible set (-%g,%g), a ~= 0', a, pm, pp);
end
xt = xt(:); L = numel(xt); Pt = zeros(L,1); blk = 2^14;
for n0 = 0:blk:N-1
    n  = (n0:min(n0+blk,N)-1);
    un = (n+0.5)*h;
    q  = phi(un(:) - 1i*a) ./ (1i*un(:) + a);
    Pt = Pt + real(exp(-1i*xt*un) * q);
end
Ra = double(a > 0);                 % R_a = 1 for 0<a<p+, 0 for -p-<a<0
Pt = Ra - (h/pi) * exp(-a*xt) .* Pt;
end