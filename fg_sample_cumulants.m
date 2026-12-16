function c = fg_sample_cumulants(x)
% FG_SAMPLE_CUMULANTS  First four sample cumulants.
x = x(:); m = mean(x); d = x - m;
m2 = mean(d.^2); m3 = mean(d.^3); m4 = mean(d.^4);
c = [m, m2, m3, m4 - 3*m2^2];
end
