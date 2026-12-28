function [cases,sweep,sweepDV] = assemble_cases(L)
% ASSEMBLE_CASES  Collect the six comparison rows and the Case 4 alternative.
% Inputs come from optimize_lambert. Times are absolute seconds from t=0.
% Each row is a node. Position stays continuous across the velocity jump.
[seq,bi,sweep,sweepDV] = classical_transfers();
seq = classicalFields(seq);
bi = classicalFields(bi);
P = L.P;
target = [P.b P.j 1.461 1.618 1.93 P.F];
initial = seq.oeMinus(1,:);
assert(norm(seq.r(1,:)'-P.R)<1e-8 && norm(seq.vminus(1,:)'-P.V)<1e-10)
assert(norm(seq.oeMinus(end,:)-target)<1e-10)
assert(isfield(L,'interno'),'No interior candidate. Use the documented grid.')
arcs = [L.c1 L.c2 L.fisso L.libero L.interno];
tests = {L.test1,L.test2,L.testF,L.testL,L.testI};
names = {'Lambert 1','Lambert 2','Lambert 3','Lambert 4','Lambert 4 interior'};
cases = [seq bi];
for i=1:numel(arcs)
    a = arcs(i);
    err = tests{i};
    X = seq;
    X.name = names{i};
    X.t = [a.td; a.tf];
    X.r = [a.r1 a.r2]';
    X.vminus = [a.v1 a.vL2]';
    X.vplus = [a.vL1 a.v2]';
    orbit = [a.a a.e a.inc a.Om a.om];
    X.oeMinus = [initial(1:5) a.nu1; orbit a.nuL2];
    X.oePlus = [orbit a.nuL1; target(1:5) a.nu2];
    if a.td>0
        X.t = [0;X.t];
        X.r = [P.R';X.r];
        X.vminus = [P.V';X.vminus];
        X.vplus = [P.V';X.vplus];
        X.oeMinus = [initial;X.oeMinus];
        X.oePlus = [initial;X.oePlus];
    end
    if a.tf<P.T
        X.t(end+1,1) = P.T;
        X.r(end+1,:) = seq.r(end,:);
        X.vminus(end+1,:) = seq.vminus(end,:);
        X.vplus(end+1,:) = seq.vplus(end,:);
        X.oeMinus(end+1,:) = target;
        X.oePlus(end+1,:) = target;
    end
    X.dv = vecnorm(X.vplus-X.vminus,2,2);
    X.J = sum(X.dv);
    X.rmin = a.rmin;  % Lambert arc only, independent of other coasts
    X.dr = err(end,5);
    X.dvErr = err(end,6);
    X.rdR = err(end,2); X.rdV = err(end,4);
    X.meet = a.tf; X.wait = a.td;
    X.flight = a.volo; X.coast = P.T-a.tf;
    assert(abs(X.J-a.J)<1e-10 && nnz(X.dv>0)==2)
    assert(abs(X.wait+X.flight+X.coast-X.t(end))<1e-8)
    cases(end+1) = X; %#ok<AGROW>
end
for x=cases
    assert(x.t(1)==0 && all(diff(x.t)>=0))
    assert(norm(x.r(1,:)'-P.R)<1e-7 && norm(x.vminus(1,:)'-P.V)<1e-9)
    assert(norm(x.r(end,:)-seq.r(end,:))<1e-7)
    assert(norm(x.vplus(end,:)-seq.vplus(end,:))<1e-9)
    assert(abs(sum(x.dv)-x.J)<1e-10 && x.rmin>P.re)
    assert(x.dr<1e-5 && x.dvErr<1e-8)
    if isfinite(x.meet)
        assert(x.rdR<1e-6 && x.rdV<1e-9 && abs(x.t(end)-P.T)<1e-8)
    end
end
end

function X = classicalFields(X)
% For state transfers, a rendezvous epoch is not specified.
X = rmfield(X,'nodeError');
X.rdR = NaN; X.rdV = NaN;
X.meet = NaN; X.wait = X.t(2);
X.flight = NaN; X.coast = X.t(end)-X.t(end-1);
end
