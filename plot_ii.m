load Run_ii_results.mat
dt=1;
fprintf('\n   M      N   '); for c=1:numel(cases), fprintf(' %s(%g) ', cases{c}{1}, cases{c}{2}); end; fprintf('\n');
for k=1:numel(Ms), fprintf('%4d %7d', Ms(k), 2^Ms(k)); fprintf(' %10.2e', Err(k,:)); fprintf('\n'); end
fprintf('h used:\n'); disp(hs);
