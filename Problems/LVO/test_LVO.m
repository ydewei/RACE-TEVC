% Smoke test for LVO1-LVO8 under PlatEMO
for i = 1:8
    name = sprintf('LVO%d',i);
    Problem = feval(name,'M',3,'N',20,'maxFE',100);
    Population = Problem.Initialization(20);
    assert(size(Population.objs,2) == 3);
    assert(size(Population.cons,2) == 3);
    assert(all(isfinite(Population.objs(:))));
    assert(all(isfinite(Population.cons(:))));
    fprintf('%s passed: %d solutions, D=%d.\n',name,length(Population),Problem.D);
end
