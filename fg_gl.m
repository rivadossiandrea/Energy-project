function [x, w] = fg_gl(n)
% FG_GL  Gauss-Legendre nodes/weights on [-1,1] (Golub-Welsch).
%   The nodes of every n already used are kept in memory: fg_logcf alternates between
%   several values of n (50,100,200,...), a one-entry cache would recompute the
%   eigenvalue problem at every call.
persistent keys nodes weights
if isempty(keys), keys = []; nodes = {}; weights = {}; end
i = find(keys == n, 1);
if ~isempty(i), x = nodes{i}; w = weights{i}; return; end
k = 1:n-1;
beta = k ./ sqrt(4*k.^2 - 1);
T = diag(beta,1) + diag(beta,-1);
[V, D] = eig(T);
[x, j] = sort(diag(D));
w = 2 * (V(1,j).^2).';
keys(end+1) = n; nodes{end+1} = x; weights{end+1} = w;
end