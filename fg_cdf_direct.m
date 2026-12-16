function Pt = fg_cdf_direct(phi, a, h, N, xt, pp)
% FG_CDF_DIRECT  Direct evaluation of the sum (15) (BM p.6) at arbitrary points xt (column), N terms, step h.
%   Same discretisation as fg_cdf_fft (so same truncation+discretisation error), no FFT grid needed.
xt = xt(:); % column vector
L = numel(xt); % where we compute the CDF
Pt = zeros(L,1); % results
blk = 2^14; % memory limit
for n0 = 0:blk:N-1
    n  = (n0:min(n0+blk,N)-1);
    un = (n+0.5)*h;
    q  = phi(un(:) - 1i*a) ./ (1i*un(:) + a);
    Pt = Pt + real(exp(-1i*xt*un) * q);
end

if a > 0
    R_a = double(a < pp);
else
    R_a = 0;
end

Pt = R_a - (h/pi) * exp(-a*xt) .* Pt;
end
