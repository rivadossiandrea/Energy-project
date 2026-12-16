FGMC library (Project 9) - Fast and General Monte Carlo for Levy-driven OU processes
Equation / page numbers refer to Baviera-Manzoni (2026), J. Comput. Appl. Math. 487, 117768 [BM].

Core
  fg_params.m           parameter struct ('OUNTS' | 'NTSOU' | 'GAUSS', alpha, theta)
  fg_psiNTS.m           NTS characteristic exponent (D.4)
  fg_logcf.m            log-CF of the innovation Psi_Z(u,dt): (B.3) by Gauss-Legendre, (B.4) closed form, Gaussian
  fg_strip.m            analyticity strip (-p+,p-), Lemma D.1
  fg_isFA.m, fg_lambda.m  finite-activity flag, intensity Lambda
  fg_decay.m            (ell, omega) of the CF decay, Lemma 5 / D.5
  fg_cdf_fft.m          CDF from the CF with one FFT, (13)-(15)
  fg_build_sampler.m    Algorithm 1/2: two shifts, monotone restriction, interpolation, exponential tails
  fg_invcdf.m, fg_sample.m   inverse CDF and sampling of Z_dt (Bernoulli step for FA)
  fg_paths.m            paths X_{t_j} on an equally spaced grid, (11)
  fg_ft.m               f_t = -Psi_Z(-i,t)
  fg_cumulants_exact.m, fg_sample_cumulants.m   exact / sample cumulants (7),(10),(D.6)
Experiments
  Run_ii_cdf_error.m    point (ii): CDF error vs N          (helpers: fg_cdf_direct.m, fg_cdf_test_points.m)
  Run_iii_cumulants.m   point (iii): 1e7 samples, cumulants and times
Tests
  test1.m, test2.m      sanity checks (Gaussian CDF, quadrature vs integral, cumulants)
