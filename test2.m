clear; format short g;
cases = {{'OUNTS',0.8},{'OUNTS',0.4},{'OUNTS',-1},{'NTSOU',0.8},{'NTSOU',0.4}};
for i=1:numel(cases)
  P = fg_params(cases{i}{1},cases{i}{2});
  tic; Sm = fg_build_sampler(P,1,16); tb=toc;
  tic; Z = fg_sample(Sm,1e6); ts=toc;
  ce = fg_cumulants_exact(P,1,4); cs = fg_sample_cumulants(Z);
  printf('%s a=%g | h=%g nvalid=%d tailmass=%.1e | build %.2fs sample(1e6) %.2fs\n',P.model,P.alpha,Sm.h,Sm.nvalid,Sm.tailmass,tb,ts);
  printf('   exact*1e3: %s\n   sim  *1e3: %s\n', mat2str(1e3*ce,5), mat2str(1e3*cs,5));
end
