function [x, Phat] = fg_cdf_fft(phi, a, h, M, pp, pm)
% FG_CDF_FFT  CDF reconstruction from the CF with ONE FFT, shifted contour.
%   BM p.5 (13)-(14), p.6 (15):
%     P(x) ~ R_a - h e^{-a x}/pi * Re( sum_{n=0}^{N-1} phi((n+1/2)h - i a)/(i (n+1/2) h + a) * e^{-i x (n+1/2) h} )
%   phi : handle, phi(u) = CF at the (complex) points u
%   a   : shift (a>0 -> R_a = 1 ; a<0 -> R_a = 0), must lie inside (-p-/2, p+/2)
%   h   : integration step in Fourier space,  M : N = 2^M points
%   pp, pm (optional): strip (-pp,pm); if given, the admissibility of the shift is checked
%   x-grid is symmetric (x_1 = -x_N), spacing dx = 2 pi/(N h).
if nargin >= 6 && (a == 0 || a >= pp || a <= -pm)
    error('fg_cdf_fft: shift a=%g is outside the admissible set (-%g,%g), a ~= 0', a, pm, pp);
end
N  = 2^M;
dx = 2*pi/(N*h);
j  = (0:N-1).';
x  = (-(N-1)/2 + j)*dx;
un = (j + 0.5)*h;
q  = phi(un - 1i*a) ./ (1i*un + a) .* exp(-1i*x(1)*un);
S  = fft(q) .* exp(-1i*pi*j/N);        % e^{-i x_m u_n} = e^{-i x_1 u_n} e^{-2 pi i m n/N} e^{-i pi m/N}
Ra = double(a > 0);
Phat = Ra - (h/pi) * exp(-a*x) .* real(S);
end