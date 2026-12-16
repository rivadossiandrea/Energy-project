function [x, w] = fg_gl(n)
% FG_GL  Gauss-Legendre nodes/weights on [-1,1] (Golub-Welsch), cached.
persistent cn cx cw
if ~isempty(cn) && cn == n, x = cx; w = cw; return; end
k = 1:n-1;
beta = k ./ sqrt(4*k.^2 - 1);
T = diag(beta,1) + diag(beta,-1);
[V, D] = eig(T);
[x, i] = sort(diag(D));
w = 2 * (V(1,i).^2).';
cn = n; cx = x; cw = w;
end
