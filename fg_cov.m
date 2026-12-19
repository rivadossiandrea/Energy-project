function c = fg_cov(x, y)
% FG_COV  Sample covariance of two vectors (N-1 normalisation, consistent with var).

x = x(:); y = y(:);
c = sum((x-mean(x)).*(y-mean(y)))/(numel(x)-1);
end
