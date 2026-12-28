function [result,curve] = optimize_lambert(n,verbose)
% OPTIMIZE_LAMBERT  Common epoch, two impulses, first target period.
% [result,curve] = optimize_lambert(960,false)
% Cases 1 and 2 have prescribed durations. Case 3 fixes the meeting point.
% Case 4 frees the encounter epoch and includes immediate departures.
% Grid refinement provides numerical candidates without a global guarantee.

if nargin < 1, n = 960; end
if nargin < 2, verbose = true; end
validateattributes(n,{'numeric'},{'scalar','integer','>=',80})
P = dati();
T = P.T;
minGiro = 2*pi*sqrt(((P.re + P.b*(1-P.j))/2)^3/P.mu);
assert(T < 2*minGiro)
P.minGiro = minGiro;
nr = 40*n;
t = (0:nr-1)*T/nr;
h = T/n;
[i,j] = find(triu(true(n+1),1));
td = (i'-1)*h;
tf = (j'-1)*h;
tf(j'==n+1) = T;
if verbose
    fprintf('MATLAB %s | n %d | nodi F %d | nodi L %d | Tmin %.9f s\n',version,n,nr,numel(td),minGiro);
end
ref = traiettoria(P.w0,T,-1,0,P);
assert(abs(ref.J-7.48796395133568)<1e-10)
result.ref = ref;
result.P = P;
% Reconstruct the two original prograde legs from identical initial data.
result.c1 = progrado(T,P);
result.c2 = progrado(2*pi/P.n1,P);
result.test1 = verifica(result.c1,P,verbose,'1');
result.test2 = verifica(result.c2,P,verbose,'2');
curve.t = t;
curve.J = nan(6,nr);
curve.verso = zeros(6,nr);
curve.indici = zeros(6,2);
result.F = struct([]);
result.L = struct([]);
result.interni = struct([]);
result.nodi = struct([]);
result.rami = [];
row = 0;
% s=+1 short way, s=-1 long way. m=-1,+1 distinguish one-revolution roots.
for s = [-1 1]
    for m = [0 -1 1]
        row = row+1;
        curve.indici(row,:) = [s m];
        A = traiettoria(t,T+zeros(size(t)),s,m,P);
        ok = isfinite(A.J);
        curve.J(row,ok) = A.J(ok);
        curve.verso(row,ok) = sign(A.hz(ok));
        [bF,nF] = cercaF(t,A.J,T,s,m,P);
        if m==0
            use = true(size(td));
        else
            use = (tf-td)>=minGiro;
        end
        B = traiettoria(td(use),tf(use),s,m,P);
        [bL,nL,interni] = cercaL(B.J,i(use),j(use),n,h,s,m,P,bF);
        % Refine the near-collinear regions independently
        % of the resolution of the main grid.
        nodi = vicinoAiNodi(s,m,P,ref.J);
        if ~isempty(nodi)
            result.nodi = [result.nodi nodi];
            [~,ix] = min([nodi.J]);
            if isempty(bL) || nodi(ix).J<bL.J, bL = nodi(ix); end
            interni = [interni nodi]; %#ok<AGROW>
        end
        if ~isempty(bF), result.F = [result.F bF]; end
        if ~isempty(bL), result.L = [result.L bL]; end
        if ~isempty(interni), result.interni = [result.interni interni]; end
        rec = [s m nnz(A.esiste) nnz(ok) nF minimo(bF) nnz(B.esiste) ...
               nnz(isfinite(B.J)) nL minimo(bL)];
        result.rami = [result.rami; rec];
        if verbose
            fprintf('ramo %+d %+d | F radici %d valide %d semi %d J %.12f | L radici %d valide %d semi %d J %.12f\n',rec);
        end
    end
end
[~,k] = min([result.F.J]); result.fisso = result.F(k);
[~,k] = min([result.L.J]);
% Recheck the exact boundary when departure is numerically at time zero.
b = result.L(k);
if b.td<1e-6 && b.tf>1 && b.tf<T-1
    y = stazionario(@(a) costo(0,a,b.s,b.m,P),b.tf);
    bordo = traiettoria(0,y,b.s,b.m,P);
    if bordo.J<b.J+1e-12, result.L(k) = bordo; end
end
result.libero = result.L(k);
assert(result.fisso.J<=ref.J+1e-9 && result.libero.J<=result.fisso.J+1e-9)
result.testF = verifica(result.fisso,P,verbose,'F');
result.testL = verifica(result.libero,P,verbose,'L');
if ~isempty(result.interni)
    [~,k] = min([result.interni.J]); result.interno = result.interni(k);
    result.testI = verifica(result.interno,P,verbose,'I');
    a = result.interno;
    g = @(x,y) costo(a.td+x,a.tf+y,a.s,a.m,P);
    for d=[1 0.1 0.01]
        dxy = (g(d,d)-g(-d,d)-g(d,-d)+g(-d,-d))/4;
        result.H = [g(-d,0)+g(d,0)-2*a.J dxy;dxy g(0,-d)+g(0,d)-2*a.J]/d^2;
        if verbose, fprintf('Autovalori Hessiana interna passo %g s %.12g %.12g\n',d,eig(result.H)); end
    end
    if verbose
        for r=result.nodi
            fprintf('Nodi s=%+d m=%+d td=%.8f tf=%.8f J=%.12f\n',r.s,r.m,r.td,r.tf,r.J)
        end
    end
end
% Local sensitivity and the departure time giving the reference cost.
f = result.fisso;
fun = @(d) costo(d,T,f.s,f.m,P);
curve.zoom = f.td+(-25:0.1:25);
A = traiettoria(curve.zoom,T+zeros(size(curve.zoom)),f.s,f.m,P);
curve.extra = 1000*(A.J-f.J);
result.pari = fzero(@(d) fun(d)-ref.J,[f.td f.td+60]);
result.curvatura = fun(f.td-1)-2*f.J+fun(f.td+1);
if verbose
    fprintf('Soglia di parita [s] %.9f e %.9f | curvatura locale %.12g\n',P.w0,result.pari,result.curvatura)
    for r=[result.F result.L]
        fprintf('Finalista s=%+d m=%+d hz=%+.6f td=%.6f tf=%.6f rmin=%.6f J=%.12f\n',r.s,r.m,r.hz,r.td,r.tf,r.rmin,r.J)
    end
    fprintf('baseline %.15f km/s | risparmio F %.9f m/s | L %.9f m/s\n', ...
        ref.J,1000*(ref.J-result.fisso.J),1000*(ref.J-result.libero.J));
    delta = [-30 -12 -5 -1 0 1 5 12 30];
    A = traiettoria(result.fisso.td+delta,T+zeros(size(delta)), ...
        result.fisso.s,result.fisso.m,P);
    fprintf('Variazione attesa [s] e sovracosto [m/s] rispetto a F\n')
    fprintf('%+5.0f %.9f\n',[delta;1000*(A.J-result.fisso.J)])
end
end

function a = progrado(tf,P)
[r,~] = stato(P.M2+P.n2*tf,P.b,P.j,P.Q2,P.mu);
h = cross(P.R,r);
a = traiettoria(0,tf,sign(h(3)),0,P);
assert(isfinite(a.J) && a.hz>0 && a.rmin>P.re)
end

function P = dati()
P.mu = 398600;
P.re = 6378.14;
P.R = [-1911.9028; -7939.5588; -4061.291];
P.V = [5.539; -0.3066; -2.98];
P.a = 1/(2/norm(P.R)-dot(P.V,P.V)/P.mu);
H = cross(P.R,P.V);
ecc = cross(P.V,H)/P.mu-P.R/norm(P.R);
P.e = norm(ecc);
p = ecc/P.e;
q = cross(H/norm(H),p);
P.Q1 = [p q];
nu0 = atan2(dot(q,P.R),dot(p,P.R));
P.M1 = media(nu0,P.e);
P.n1 = sqrt(P.mu/P.a^3);
P.w0 = mod(media(3*pi/2,P.e)-P.M1,2*pi)/P.n1;
P.b = 12650;
P.j = 0.2211;
P.F = 1.939;
I = 1.461; O = 1.618; W = 1.93;
rot = @(x) [cos(x) -sin(x) 0;sin(x) cos(x) 0;0 0 1];
Q = rot(O)*[1 0 0;0 cos(I) -sin(I);0 sin(I) cos(I)]*rot(W);
P.Q2 = Q(:,1:2);
P.M2 = media(P.F,P.j);
P.n2 = sqrt(P.mu/P.b^3);
P.T = 2*pi/P.n2;
end

function M = media(nu,e)
E = atan2(sqrt(1-e^2)*sin(nu),e+cos(nu));
M = mod(E-e*sin(E),2*pi);
end

function [r,v,nu] = stato(M,a,e,Q,mu)
E = mod(M+pi,2*pi)-pi;
M = E;
for k=1:7
    E = E-(E-e*sin(E)-M)./(1-e*cos(E));
end
u = cos(E); v0 = sin(E); b = sqrt(1-e^2);
r = a*Q*[u-e;b*v0];
v = sqrt(mu/a)*Q*[-v0;b*u]./(1-e*u);
nu = mod(atan2(b*v0,u-e),2*pi);
end

function A = traiettoria(td,tf,s,m,P)
% Lambert solution in the x, lambda parameterization.
% Each column is independent. The sign of h_z gives the orbital direction.
[r1,v1,n1] = stato(P.M1+P.n1*td,P.a,P.e,P.Q1,P.mu);
[r2,v2,n2] = stato(P.M2+P.n2*tf,P.b,P.j,P.Q2,P.mu);
R = vecnorm(r1); S = vecnorm(r2);
c = vecnorm(r2-r1);
a = (R+S+c)/2;
u1 = r1./R; u2 = r2./S;
h = cross(u1,u2,1); si = vecnorm(h);
h = s*h./max(si,realmin);
ang = atan2(si,sum(u1.*u2,1));
if s<0, ang = 2*pi-ang; end
% Equivalent to s*sqrt(1-c/a), stable near opposition.
lambda = s*sqrt(R.*S).*vecnorm(u1+u2)./(2*a);
time = sqrt(2*P.mu./a.^3).*(tf-td);
[x,ok] = radice(time,lambda,m);
ok = ok & si>1e-11 & tf>td & td>=0 & tf<=P.T+1e-9;
if m~=0, ok = ok & tf-td>=P.minGiro; end
y = sqrt(1-lambda.^2.*(1-x.^2));
g = sqrt(P.mu*a/2);
rho = (R-S)./c;
sigma = sqrt(max(0,1-rho.^2));
d = lambda.*y-x; b = lambda.*y+x;
vr1 = g.*(d-rho.*b)./R;
vr2 = -g.*(d+rho.*b)./S;
H = g.*sigma.*(y+lambda.*x);
vL1 = vr1.*u1 + (H./R).*cross(h,u1,1);
vL2 = vr2.*u2 + (H./S).*cross(h,u2,1);
d1 = vL1-v1; d2 = v2-vL2;
p = H.^2/P.mu;
ec = p./R-1; es = vr1.*H/P.mu;
e = hypot(ec,es);
nu = atan2(es,ec);
rp = p./(1+e);
rmin = min(R,S);
visita = (mod(-nu,2*pi)<=ang) | (m~=0);
rmin(visita) = rp(visita);
J = vecnorm(d1)+vecnorm(d2);
J(~ok | rmin<=P.re | ~isfinite(J)) = inf;
A.J = J; A.esiste = ok; A.hz = h(3,:);
if isscalar(td)
    A.s = s; A.m = m; A.td = td; A.tf = tf; A.volo = tf-td;
    A.nu1 = n1; A.nu2 = n2; A.ang = ang; A.rp = rp; A.rmin = rmin;
    A.r1 = r1; A.r2 = r2; A.v1 = v1; A.v2 = v2;
    A.d1 = d1; A.d2 = d2; A.vL1 = vL1; A.vL2 = vL2;
    A.a = a/(2*(1-x^2)); A.e = e; A.inc = acos(h(3));
    A.Om = mod(atan2(h(1),-h(2)),2*pi);
    node = [cos(A.Om);sin(A.Om);0];
    A.om = mod(atan2(dot(cross(node,u1),h),dot(node,u1))-nu,2*pi);
    A.nuL1 = mod(nu,2*pi); A.nuL2 = mod(nu+ang,2*pi);
    A.x = x; A.lambda = lambda;
end
end

function [x,ok] = radice(t,l,m)
% Time decreases monotonically at zero revolutions. At one revolution
% split the two roots at the time minimum. Positive m chooses the right root.
if m==0
    lo = -ones(size(t)); hi = max(2,4./t);
    ok = t>0 & tempo(hi,l,0)<=t;
else
    lo = zeros(size(t)); hi = ones(size(t));
    for k=1:48
        p = (lo+hi)/2;
        y = sqrt(1-l.^2.*(1-p.^2));
        pos = 3*p.*tempo(p,l,1)-2+2*l.^3.*p./y>0;
        hi(pos) = p(pos); lo(~pos) = p(~pos);
    end
    p = (lo+hi)/2;
    ok = t>=tempo(p,l,1);
    if m<0
        lo = -ones(size(t)); hi = p;
    else
        lo = p; hi = ones(size(t));
    end
end
x = zeros(size(t));
if ~any(ok), return, end
lo = lo(ok); hi = hi(ok); target = t(ok); l = l(ok);
for k=1:56
    p = (lo+hi)/2;
    right = tempo(p,l,abs(m))>target;
    if m>0, right = ~right; end
    lo(right) = p(right); hi(~right) = p(~right);
end
x(ok) = (lo+hi)/2;
end

function T = tempo(x,l,M)
z = 1-x.^2;
y = sqrt(1-l.^2.*z);
w = sqrt(abs(z));
eta = y-l.*x;
psi = atan2(w.*eta,x.*y+l.*z);
hyp = z<0;
if any(hyp), psi(hyp) = asinh(w(hyp).*eta(hyp)); end
vicino = M==0 & abs(x-1)<0.002;
w(vicino) = 1; z(vicino) = 1;
T = ((psi+M*pi)./w-x+l.*y)./z;
% Regular expansion near a parabolic arc.
if any(vicino)
    E = eta(vicino); l = l(vicino);
    u = (1-l-x(vicino).*E)/2;
    Q = ones(size(u));
    for k=8:-1:1, Q = 1+((k+2)/(k+1.5))*u.*Q; end
    T(vicino) = (2/3)*E.^3.*Q+2*l.*E;
end
end

function [best,count] = cercaF(t,J,T,s,m,P)
% Refine all sampled minima and the ends of the feasible intervals.
prev = [inf J(1:end-1)]; succ = [J(2:end) inf];
seed = find(isfinite(J) & ((J<=prev & J<=succ) | isinf(prev) | isinf(succ)));
count = numel(seed); best = [];
for k = seed
    x = t(k);
    lo = max(0,x-t(2)); hi = min(T-1e-6,x+t(2));
    fun = @(d) costo(d,T,s,m,P);
    y = fminbnd(fun,lo,hi,optimset('TolX',1e-9,'Display','off'));
    if fun(y)<fun(x), x = y; end
    if x>1 && x<T-1, x = stazionario(fun,x); end
    if isempty(best) || fun(x)<best.J, best = traiettoria(x,T,s,m,P); end
end
end

function [best,count,interni] = cercaL(J,i,j,n,h,s,m,P,bF)
% Triangular grid minima including the t_d=0 and t_f=T edges.
grid = inf(n+3,n+3);
idx = sub2ind(size(grid),i+1,j+1);
grid(idx) = J;
test = isfinite(grid);
for r=-1:1
    for c=-1:1
        if r~=0 || c~=0, test = test & grid<=circshift(grid,[r c]); end
    end
end
[ii,jj] = find(test);
count = numel(ii);
best = bF;
interni = struct([]);
for k=1:count
    start = ([ii(k),jj(k)]-2)*h; start(2) = min(P.T,start(2));
    z = @(x) start+20*h*(x-1);
    fun = @(x) costo2(z(x),s,m,P);
    opt = optimset('TolX',1e-10,'TolFun',1e-12,'Display','off','MaxFunEvals',600);
    x = fminsearch(fun,[1 1],opt);
    cand = [start;z(x)];
    if ii(k)==2
        y = fminbnd(@(a) costo(0,a,s,m,P),max(1e-6,start(2)-h), ...
            min(P.T,start(2)+h),optimset('TolX',1e-9,'Display','off'));
        if y>1 && y<P.T-1
            y = stazionario(@(a) costo(0,a,s,m,P),y);
        end
        cand = [cand;0 y]; %#ok<AGROW>
    end
    % Classify well-separated interior candidates for reporting only.
    % These extra filters do not constrain the free search.
    v = cand(2,:);
    if min([v(1),v(2)-v(1),P.T-v(2)])>1 && costo2(v,s,m,P)<1e5
        r = traiettoria(v(1),v(2),s,m,P);
        if r.rmin>P.re+1 && abs(sin(r.ang))>1e-5
            interni = [interni r]; %#ok<AGROW>
        end
    end
    for a=1:size(cand,1)
        v = cand(a,:);
        if costo2(v,s,m,P)<1e5 && (isempty(best) || costo2(v,s,m,P)<best.J)
            best = traiettoria(v(1),v(2),s,m,P);
        end
    end
end
end

function lista = vicinoAiNodi(s,m,P,limite)
% Supplement the grid along narrow valleys near aligned or opposite radii.
% The plane intersection determines candidate pairs of node times.
lista = struct([]);
N = cross(cross(P.Q1(:,1),P.Q1(:,2)),cross(P.Q2(:,1),P.Q2(:,2)));
ang = @(Q,u) atan2(dot(Q(:,2),u),dot(Q(:,1),u));
phi = (0:719)*pi/360;
for p=[-1 1]
    d0 = mod(media(ang(P.Q1,p*N),P.e)-P.M1,2*pi)/P.n1;
    for q=[-1 1]
        f0 = mod(media(ang(P.Q2,q*N),P.j)-P.M2,2*pi)/P.n2;
        for t0=d0:2*pi/P.n1:P.T
            for rad=[8 32 128]
                dx = t0+rad*cos(phi); dy = f0+rad*sin(phi);
                ok = dx>0 & dx<dy & dy<P.T;
                if m~=0, ok = ok & dy-dx>=P.minGiro; end
                if ~any(ok), continue, end
                dx = dx(ok); dy = dy(ok);
                J = traiettoria(dx,dy,s,m,P);
                [val,ind] = min(J.J);
                if val>=limite, continue, end
                z = @(x) [dx(ind),dy(ind)]+rad*(x-1);
                fun = @(x) costo2(z(x),s,m,P);
                x = fminsearch(fun,[1 1],optimset('TolX',1e-10,'TolFun',1e-12, ...
                    'Display','off','MaxFunEvals',800));
                v = z(x);
                if min([v(1),v(2)-v(1),P.T-v(2)])>1 && fun(x)<limite
                    r = traiettoria(v(1),v(2),s,m,P);
                    if r.rmin>P.re+1 && abs(sin(r.ang))>1e-5
                        lista = [lista r]; %#ok<AGROW>
                    end
                end
            end
        end
    end
end
end

function x = stazionario(f,x)
% Five-point derivative in a smooth neighborhood.
h = 0.1;
der = @(u) (f(u-2*h)-8*f(u-h)+8*f(u+h)-f(u+2*h))/(12*h);
if der(x-0.25)<0 && der(x+0.25)>0 && max(f(x-0.5),f(x+0.5))<1e5
    y = fzero(der,[x-0.25 x+0.25]);
    if f(y)<=f(x)+1e-12, x = y; end
end
end

function J = costo2(v,s,m,P)
J = costo(v(1),v(2),s,m,P);
end

function J = costo(td,tf,s,m,P)
if td<0 || tf<=td || tf>P.T || (m~=0 && tf-td<P.minGiro)
    J = 1e6;
else
    A = traiettoria(td,tf,s,m,P);
    J = min(A.J,1e6);
end
end

function J = minimo(A)
if isempty(A), J = inf; else, J = A.J; end
end

function tab = verifica(A,P,verbose,label)
% Cartesian integration from epoch zero with both impulses fixed in advance.
[rB,vB] = stato(P.M2,P.b,P.j,P.Q2,P.mu);
dyn = @(~,x) [x(4:6);-P.mu*x(1:3)/norm(x(1:3))^3];
% Independent verification using universal variables.
if A.m==0 && A.a>0
    r = norm(A.r1); s = norm(A.r2);
    B0 = sin(A.ang)*sqrt(r*s/(1-cos(A.ang)));
    C = @(z) (1-cos(sqrt(z)))/z;
    S = @(z) (sqrt(z)-sin(sqrt(z)))/sqrt(z)^3;
    Y0 = @(z) r+s+B0*(z*S(z)-1)/sqrt(C(z));
    G = @(z) (Y0(z)/C(z))^1.5*S(z)+B0*sqrt(Y0(z))-sqrt(P.mu)*A.volo;
    z = fzero(G,[1e-5 39]);
    y = Y0(z); g = B0*sqrt(y/P.mu);
    err = [norm((A.r2-(1-y/r)*A.r1)/g-A.vL1) ...
        norm(((1-y/s)*A.r2-A.r1)/g-A.vL2)];
    assert(max(err)<1e-8)
    if verbose, fprintf('Controllo universale %s z %.12f errori v in km/s %.5g %.5g\n',label,z,err); end
end
if verbose
    fprintf('%s s m td tf L nuChaser nuBersaglio angDeg dv1 dv2 J rp rmin\n',label)
    fprintf('%d %d %.12f %.12f %.12f %.12f %.12f %.12f %.13f %.13f %.14f %.9f %.9f\n', ...
        A.s,A.m,A.td,A.tf,A.volo,A.nu1,A.nu2,rad2deg(A.ang),norm(A.d1),norm(A.d2),A.J,A.rp,A.rmin);
    fprintf('a e inc Om om nuL1 nuL2\n')
    fprintf('%.12f ',[A.a A.e A.inc A.Om A.om A.nuL1 A.nuL2]); fprintf('\n')
    fprintf('r1 v1 d1 vL1 r2 v2 d2 vL2 per righe\n')
    fprintf('%.12f %.12f %.12f\n',[A.r1 A.v1 A.d1 A.vL1 A.r2 A.v2 A.d2 A.vL2]);
    fprintf('RelTol dr dvPrima dvDopo drPunto dvPunto rMinCampionato\n')
end
tab = zeros(3,7);
k = 0;
for tol=[1e-10 1e-12 3e-14]
    opt = odeset('RelTol',tol,'AbsTol',tol*[1;1;1;0.001;0.001;0.001]);
    y = [P.R;P.V];
    if A.td>0
        [~,Y] = ode113(dyn,[0 A.td],y,opt);
        y = Y(end,:)';
    end
    [~,B] = ode113(dyn,[0 A.tf],[rB;vB],opt);
    [~,Y] = ode113(dyn,linspace(0,A.volo,4001),y+[zeros(3,1);A.d1],opt);
    d = Y(end,:)'-B(end,:)';
    yf = Y(end,:)'+[zeros(3,1);A.d2];
    if P.T-A.tf>1e-8
        [~,Z] = ode113(dyn,[0 P.T-A.tf],yf,opt);
        yf = Z(end,:)';
    end
    k = k+1;
    tab(k,:) = [tol norm(d(1:3)) norm(d(4:6)) norm(d(4:6)+A.d2) ...
        norm(yf(1:3)-rB) norm(yf(4:6)-vB) min(vecnorm(Y(:,1:3),2,2))];
    if verbose, fprintf('%.12g %.12g %.12g %.12g %.12g %.12g %.12f\n',tab(k,:)); end
end
assert(max(tab(end,[2 5]))<1e-6 && max(tab(end,[4 6]))<1e-9)
assert(A.rmin>P.re && abs(tab(end,7)-A.rmin)<0.02)
end
