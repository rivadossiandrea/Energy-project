clear; format short g;
cases = {{'OUNTS',0.8},{'OUNTS',0.4},{'OUNTS',-1},{'NTSOU',0.8},{'NTSOU',0.4}};
for dt = [1/252 1]
  printf('\n##### dt = %g  (M=16) #####\n', dt);
  printf('%-6s %5s %-9s | %8s %8s %8s %8s | %7s | rel.err c2   c4\n','model','alpha','h-rule','h','pi/h','1/p','dx/std','nvalid');
  for i=1:numel(cases)
    P = fg_params(cases{i}{1},cases{i}{2}); [pp,~]=fg_strip(P); ce = fg_cumulants_exact(P,dt,4);
    for rule = {'paper','halfwidth'}
      o.hrule = rule{1}; Sm = fg_build_sampler(P,dt,16,o);
      cs = fg_sampler_cumulants(Sm,4); dx = 2*pi/(2^16*Sm.h);
      printf('%-6s %5.1f %-9s | %8.4f %8.2f %8.4f %8.3f | %7d | %9.1e %9.1e\n', P.model,P.alpha,rule{1},Sm.h,pi/Sm.h,1/pp,dx/sqrt(ce(2)),Sm.nvalid, cs(2)/ce(2)-1, cs(4)/ce(4)-1);
    end
  end
end
