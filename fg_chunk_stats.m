function [m, price, sd, tgen] = fg_chunk_stats(gen, N, chunk, f, K)
% FG_CHUNK_STATS  Draw N samples Z in chunks (memory) from gen(n) and accumulate
%   raw moments E[Z^k], k=1..4, and the call price E[(e^{Z+f}-K)^+] with its standard deviation.
%   tgen = time spent in gen only (sample generation), as in the "Sampling" column of Table 3.
m = zeros(1,4); s1 = 0; s2 = 0; tgen = 0; done = 0;
while done < N
    n = min(chunk, N-done);
    tic; Z = gen(n); tgen = tgen + toc;
    m = m + [sum(Z), sum(Z.^2), sum(Z.^3), sum(Z.^4)];
    pay = max(exp(Z+f) - K, 0); s1 = s1 + sum(pay); s2 = s2 + sum(pay.^2);
    done = done + n;
end
m = m/N; price = s1/N; sd = sqrt((s2/N - price^2)/N);
end
