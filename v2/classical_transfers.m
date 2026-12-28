function [seq,bi,sweep,sweepDV] = classical_transfers()
% CLASSICAL_TRANSFERS   Reproduce the two state-to-state designs of the paper.
%   [seq,bi,sweep,sweepDV] = classical_transfers()
%   Units: km, s, rad. Vectors in the inertial geocentric equatorial frame.
%   One row per event. t(4) = t(5) for bi denotes TWO ordered impulses.
%   oeMinus, oePlus columns: a, e, i, RAAN, argument of periapsis, true anomaly.
%   For the circular coast, retain the original periapsis as a reference axis.
%   sweep columns: intermediate apoapsis radius, total delta-v, elapsed time.
%   sweepDV: six impulse magnitudes, in chronological order, for each radius.
%   dr and dvErr measure arrival error after independent Cartesian integration.
%   Neither design constrains the orbital phase of another vehicle in flight.

mu = 398600;
r0 = [-1911.9028 -7939.5588 -4061.291];
v0 = [5.539 -0.3066 -2.98];
goal = [12650 0.2211 1.461 1.618 1.93 1.939];
[rf,vf] = state(goal,mu);

% Recover the original orbital elements from the unrounded state vector.
hi = unit(cross(r0,v0));
ei = cross(v0,cross(r0,v0))/mu - unit(r0);
ni = unit(cross([0 0 1],hi));
inc = acos(hi(3));
Omega = mod(atan2(ni(2),ni(1)),2*pi);
omega = angleTo(ni,ei,hi);
nu = angleTo(ei,r0,hi);
ai = 1/(2/norm(r0)-dot(v0,v0)/mu);
I = [ai norm(ei) inc Omega omega];
F = goal(1:5);
rpi = ai*(1-I(2)); rai = ai*(1+I(2));
rpf = F(1)*(1-F(2)); raf = F(1)*(1+F(2));
hf = unit(cross(rf,vf));
nf = unit(cross([0 0 1],hf));
line = unit(cross(hi,hf));
if dot(ei,line)>0, line = -line; end   % nodal crossing nearest apoapsis
theta = angleTo(ei,line,hi);
wf = mod(angleTo(nf,line,hf)-theta,2*pi);
di = acos(dot(hi,hf));

% Strategy 1. Preserve radial velocity at the mutual node, rotate the
% apsides at the more distant intersection, then transfer periapsis to apoapsis.
plane = [I(1:2) F(3:4) wf];
aligned = [I(1:2) F(3:5)];
half = (F(5)-wf)/2;
transfer = [ellipse(rpi,raf) F(3:5)];
seq = events('Sequential', ...
    [I nu; I theta; plane pi+half; aligned 0; transfer pi; goal], ...
    [I nu; plane theta; aligned pi-half; transfer 0; F pi; goal],mu);
seq = verify(seq,r0,v0,rf,vf,mu);

% Strategy 2. Circularize at apoapsis and depart at the opposite node.
% At the shared transfer apoapsis, first rotate the T1 velocity vector,
% then change speed to enter T2. Combining these vectors would change J.
ra = 50000;
circ = [rai 0 I(3:5)];
dep = angleTo(ei,-line,hi);
wA = angleTo(ni,-line,hi);
wB = angleTo(nf,-line,hf);
A = [ellipse(rai,ra) I(3:4) wA];
Arot = [A(1:2) F(3:4) wB];
B = [ellipse(rpf,ra) F(3:4) wB];
pre = [F(1:4) wB];
half = (F(5)-wB)/2;
bi = events('Bi-elliptic', ...
    [I nu; I pi; circ dep; A pi; Arot pi; B 0; pre half; goal], ...
    [I nu; circ pi; A 0; Arot pi; B pi; pre 0; F 2*pi-half; goal],mu);
bi = verify(bi,r0,v0,rf,vf,mu);
assert(bi.t(4)==bi.t(5) && dot(bi.vplus(6,:)-bi.vminus(6,:),bi.vminus(6,:))<0)

% Reproduce only the paper's radius interval. Independent scalar vis-viva
% calculation includes both the injection at the node and the plane change.
R = (30000:100:100000)';
at1 = (R+rai)/2;
at2 = (R+rpf)/2;
speed = @(r,a) sqrt(mu*(2./r-1./a));
vp1 = speed(rai,at1);
va1 = speed(R,at1);
va2 = speed(R,at2);
vp2 = speed(rpf,at2);
fixed = ones(size(R));
sweepDV = [bi.dv(2)*fixed abs(vp1-sqrt(mu/rai)) 2*va1*sin(di/2) ...
           abs(va2-va1) abs(speed(rpf,F(1))-vp2) bi.dv(7)*fixed];
elapsed = bi.t(3) + pi*(sqrt(at1.^3/mu)+sqrt(at2.^3/mu)) + (bi.t(end)-bi.t(6));
sweep = [R sum(sweepDV,2) elapsed];
assert(norm(sweepDV(R==ra,:)-bi.dv(2:7)')<1e-10)
assert(abs(elapsed(R==ra)-bi.t(end))<1e-8)
end

function X = events(name,before,after,mu)
% Build analytic event states. At a maneuver the position is continuous.
N = size(before,1);
X.name = name;
X.oeMinus = before;
X.oePlus = after;
X.t = zeros(N,1);
X.r = zeros(N,3);
X.vminus = zeros(N,3);
X.vplus = zeros(N,3);
X.rmin = inf;
for k=1:N
    [r,v] = state(before(k,:),mu);
    [s,w] = state(after(k,:),mu);
    assert(norm(r-s)<1e-8,'Position discontinuity at a burn')
    X.r(k,:) = r;
    X.vminus(k,:) = v;
    X.vplus(k,:) = w;
    if k==1, continue, end
    oe = after(k-1,:);
    assert(isequal(oe(1:5),before(k,1:5)),'Inconsistent coast')
    a = oe(1); e = oe(2); n0 = oe(6); n1 = before(k,6);
    dt = mod(meanAnomaly(n1,e)-meanAnomaly(n0,e),2*pi)*sqrt(a^3/mu);
    X.t(k) = X.t(k-1)+dt;
    X.rmin = min([X.rmin norm(X.r(k-1,:)) norm(r)]);
    if mod(-n0,2*pi)<=mod(n1-n0,2*pi)
        X.rmin = min(X.rmin,a*(1-e));
    end
end
X.dv = vecnorm(X.vplus-X.vminus,2,2);
X.J = sum(X.dv);
assert(X.rmin>6378.14 && all(diff(X.t)>=0))
end

function X = verify(X,r0,v0,rf,vf,mu)
% Propagate the original state without resetting it at nodes. Each vector
% impulse is fixed by the analytic construction before the integration.
assert(norm(X.r(1,:)-r0)<1e-8 && norm(X.vminus(1,:)-v0)<1e-10)
f = @(~,z) [z(4:6);-mu*z(1:3)/norm(z(1:3))^3];
opt = odeset('RelTol',3e-14,'AbsTol',3e-14*[1;1;1;0.001;0.001;0.001]);
burn = X.vplus-X.vminus;
z = [r0 v0]';
X.nodeError = zeros(numel(X.t),2);
for k=1:numel(X.t)
    if k>1 && X.t(k)>X.t(k-1)
        [~,Y] = ode113(f,[0 X.t(k)-X.t(k-1)],z,opt);
        z = Y(end,:)';
    end
    X.nodeError(k,:) = [norm(z(1:3)'-X.r(k,:)) norm(z(4:6)'-X.vminus(k,:))];
    z(4:6) = z(4:6)+burn(k,:)';
end
X.dr = norm(z(1:3)'-rf);
X.dvErr = norm(z(4:6)'-vf);
assert(max(X.nodeError(:,1))<1e-5 && max(X.nodeError(:,2))<1e-8)
assert(X.dr<1e-5 && X.dvErr<1e-8)
end

function [r,v] = state(oe,mu)
a = oe(1); e = oe(2); i = oe(3); W = oe(4); w = oe(5); th = oe(6);
n = [cos(W) sin(W) 0];
q = [-sin(W)*cos(i) cos(W)*cos(i) sin(i)];
p = a*(1-e^2);
u = w+th;
r = p/(1+e*cos(th))*(cos(u)*n+sin(u)*q);
v = sqrt(mu/p)*(-(sin(u)+e*sin(w))*n+(cos(u)+e*cos(w))*q);
end

function M = meanAnomaly(th,e)
E = atan2(sqrt(1-e^2)*sin(th),e+cos(th));
M = E-e*sin(E);
end

function x = ellipse(rp,ra)
x = [(ra+rp)/2 (ra-rp)/(ra+rp)];
end

function u = unit(v)
u = v/norm(v);
end

function th = angleTo(u,v,h)
th = mod(atan2(dot(cross(u,v),h),dot(u,v)),2*pi);
end
