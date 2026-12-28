function render_media(cases,sweep,sweepDV,outdir,mode)
% RENDER_MEDIA  Rebuild V2 illustrations or MP4 animations from event states.
% render_media(cases,sweep,sweepDV,'media')           % all six trajectories
% render_media(cases,sweep,sweepDV,'art','figures')  % PNG only
% render_media(cases,sweep,sweepDV,'movies','videos')% MP4 only
% Input order: sequential, bi-elliptic, Lambert 1, 2, 3 and 4. Extra
% sensitivity cases are intentionally excluded. Requires MATLAB with JVM,
% MATLAB's topo.mat, and the VideoWriter MPEG-4 profile for videos.
% All geometry is in the ECI frame. The globe texture is illustrative,
% not a statement about sidereal time or the ground track.
% Java2D is used only to rasterize the orthographic views. No screen
% capture or additional rendering toolbox is needed. Files are not replaced.

if nargin<5, mode='all'; end
mode=validatestring(mode,{'all','figures','videos'});
stills=~strcmp(mode,'videos'); movies=~strcmp(mode,'figures');
assert(numel(cases)>=6 && usejava('jvm'))
names={'sequential','bielliptic','lambert-1','lambert-2','lambert-3','lambert-4'};
list={};
if stills
    list=[strcat(names(3:6),'.png') {'bielliptic-apocenter.png','bielliptic-trend.png'}];
end
if movies
    assert(ismember('MPEG-4',{VideoWriter.getProfiles().Name}),...
        'MATLAB MPEG-4 encoding is unavailable. Use figures mode on this platform.')
    list=[list strcat(names,'.mp4')];
end
if ~isfolder(outdir), mkdir(outdir); end
for k=1:numel(list)
    assert(~isfile(fullfile(outdir,list{k})),'Destination exists: %s. Choose a new folder.',list{k})
end
if stills
    burnDiagram(cases(2),outdir)
    trendPlot(sweep,sweepDV,outdir)
end
for k=1:6
    if ~movies && k<=2, continue, end
    Z=trajectory(cases(k),k);
    if stills && k>2
        [img,g]=canvas(1.5);
        scene(g,Z,false)
        g.dispose()
        png(img,fullfile(outdir,[names{k} '.png']))
    end
    if movies
        video(Z,fullfile(outdir,[names{k} '.mp4']))
    end
end
end

function Z=trajectory(C,k)
Z.id=k;
Z.c=C;
Z.title={'Sequential transfer','Bi-elliptic transfer','Lambert / Case 1',...
    'Lambert / Case 2','Lambert / Case 3','Lambert / Case 4'};
Z.lam=k>=3;
Z.ref1=orbit(C.r(1,:),C.vminus(1,:));
Z.ref2=orbit(C.r(end,:),C.vplus(end,:));
Z.ref3=[];
Z.red='FF343F'; Z.green='24EF50'; Z.blue='4065FF'; Z.gold='FFCF48';
Z.ice='45E5FF';
if k==1
    Z.cols={'7AF0E8','BC6CFF','A4F152','FF763C','48AAFF'};
    Z.labels={'Initial coast','After plane change','After apsidal rotation',...
        'Bitangent transfer','Final coast'};
    Z.red='FFEF3D'; Z.green='E441A4';
elseif k==2
    Z.cols={'FF2890','419BFF','91E92F','57E8EB','FF7838','C65CF2'};
    Z.labels={'Initial coast','Circular coast','First transfer','Second transfer',...
        'Before apsidal rotation','Final coast'};
    Z.red='FF2890'; Z.green='C65CF2';
else
    burns=find(C.dv>1e-7);
    assert(numel(burns)==2)
    Z.leg=burns(1); Z.rv=burns(2);
    Z.ref3=orbit(C.r(Z.leg,:),C.vplus(Z.leg,:));
    Z.cols={}; Z.labels={};
end
rows=find(diff(C.t)>1e-8);
Z.rows=rows(:)';
Z.arcs=cell(1,numel(rows));
Z.arcTimes=Z.arcs;
bounds=[Z.ref1;Z.ref2];
for n=1:numel(rows)
    j=rows(n);
    dt=C.t(j+1)-C.t(j);
    Z.arcTimes{n}=linspace(C.t(j),C.t(j+1),501)';
    X=coast(C.r(j,:),C.vplus(j,:),Z.arcTimes{n}-C.t(j));
    assert(norm(X(end,:)-C.r(j+1,:))<1e-4 && dt>0)
    Z.arcs{n}=X;
    bounds=[bounds;X]; %#ok<AGROW>
    if Z.lam
        if j<Z.leg
            Z.cols{n}=Z.gold; Z.labels{n}='Initial coast';
        elseif j==Z.leg
            Z.cols{n}=Z.blue; Z.labels{n}='Lambert transfer';
        else
            Z.cols{n}=Z.ice; Z.labels{n}='Joint coast';
        end
    end
end
assert(numel(Z.arcs)==numel(Z.cols))
if Z.lam
    check=coast(C.r(end,:),C.vplus(end,:),C.t(Z.rv));
    assert(norm(check-C.r(Z.rv,:))<1e-4)
end
% Same ECI orientation as the original illustrations, with a small
% per-case change of perspective to separate the impulse markers.
az=[15 13 10 -16 -12 -13]; el=[19 14 23 21 19 18];
A=az(k); B=el(k);
Z.Q=[-sind(A) cosd(A) 0; sind(B)*cosd(A) sind(B)*sind(A) -cosd(B); ...
    cosd(B)*cosd(A) cosd(B)*sind(A) sind(B)];
step=5000; if k==2, step=10000; end
Z.step=step;
Z.lo=floor((min(bounds)-350)/step)*step;
Z.hi=ceil((max(bounds)+350)/step)*step;
dots=dec2bin(0:7,3)-'0';
corners=(Z.lo+(Z.hi-Z.lo).*dots)*Z.Q(1:2,:)';
Z.scale=min([667,583]./(max(corners)-min(corners)));
Z.offset=[375 346]-Z.scale*(max(corners)+min(corners))/2;
end

function X=orbit(r,v)
% The conic is drawn only outside the Earth. For a transfer conic its
% dashed continuation is geometric context, not the flown arc.
mu=398600;
h=cross(r,v); f=h/norm(h);
p=r/norm(r); q=cross(f,p);
t=linspace(0,2*pi,1801)';
u=cos(t)*p+sin(t)*q;
e=cross(v,h)/mu-p;
X=(dot(h,h)/mu)*u./(1+u*e');
X(vecnorm(X,2,2)<6378.14,:)=NaN;
end

function X=coast(r,v,t)
% Solve Kepler's equation independently on each positive-duration coast.
% Bisection remains regular for the highly eccentric first Lambert arc.
mu=398600;
h=cross(r,v);
ev=cross(v,h)/mu-r/norm(r);
e=norm(ev);
if e<1e-12
    e=0; p=r/norm(r);
else
    p=ev/e;
end
q=cross(h/norm(h),p);
a=1/(2/norm(r)-dot(v,v)/mu);
assert(a>0 && e<1)
E=atan2(dot(r,q)/sqrt(1-e*e),dot(r,p)+a*e);
M=E-e*sin(E)+sqrt(mu/a^3)*t(:);
lo=M-e; hi=M+e;
for j=1:52
    u=(lo+hi)/2;
    low=u-e*sin(u)<M;
    lo(low)=u(low); hi(~low)=u(~low);
end
X=a*((cos(u)-e)*p+sqrt(1-e*e)*sin(u)*q);
end

function R=project(Z,X)
R=X*Z.Q';
R(:,1:2)=Z.offset+Z.scale*R(:,1:2);
end

function scene(g,Z,moving)
g.setColor(rgb('222222')); g.fillRect(0,0,1280,720);
% Three rear faces of the bounding box, with one metric scale.
for face=1:3
    d=setdiff(1:3,face);
    p=Z.lo;
    if Z.Q(3,face)<0, p(face)=Z.hi(face); end
    V=repmat(p,4,1);
    V([2 3],d(1))=Z.hi(d(1)); V([3 4],d(2))=Z.hi(d(2));
    U=project(Z,V);
    g.setColor(rgb('020304'))
    g.fillPolygon(int32(U(:,1)),int32(U(:,2)),4)
    for i=d
        j=d(d~=i);
        for u=Z.lo(i):Z.step:Z.hi(i)
            a=p; a(i)=u; b=a; b(j)=Z.hi(j);
            path(g,project(Z,[a;b]),'42484D',0.85)
        end
    end
end
globe(g,Z)
for axis=1:3
    a=zeros(1,3);
    a(axis)=max(8500,0.75*Z.hi(axis));
    if Z.lam && axis==2, a(axis)=10300; end
    if Z.lam && axis==3, a(axis)=14300; end
    P=project(Z,[0 0 0;a]);
    d=P(2,1:2)-P(1,1:2);
    if axis==1
        P(1,1:2)=projectTip(Z,6378.14*d/norm(d)*Z.scale*.31);
        P(2,1:2)=projectTip(Z,6378.14*d/norm(d)*Z.scale*.72);
        L=P(2,1:2)+[sign(d(1))*9 -8];
    else
        P(1,1:2)=projectTip(Z,6378.14*d/norm(d)*Z.scale);
        L=P(2,1:2)+[11 -12];
        if Z.lam && axis==2, L=P(2,1:2)+[-6 -15]; end
    end
    arrow(g,P(1,1:2),P(2,1:2),'C3CDDF',1.45,8)
    txt(g,L(1),L(2)+6,char(87+axis),17,'D9DFED',0,1)
end
track(g,Z,Z.ref1,Z.red,2.4,~Z.lam)
track(g,Z,Z.ref2,Z.green,2.4,~Z.lam)
if Z.lam
    track(g,Z,Z.ref3,Z.blue,1.9,true)
end
for n=1:numel(Z.arcs)
    w=4.2;
    if moving, w=2.3; end
    track(g,Z,Z.arcs{n},Z.cols{n},w,false)
end
C=Z.c;
nodes=project(Z,C.r);
if Z.lam
    if Z.leg>1, symbol(g,nodes(Z.leg,:),Z.gold,7,'diamond'); end
    symbol(g,nodes(Z.rv,:),'28CAFF',9,'dot')
end
symbol(g,nodes(1,:),'FFFFFF',8,'ring')
symbol(g,nodes(end,:),'FFFFFF',10,'cross')
txt(g,42,688,sprintf('ECI     /     Grid spacing   %d km',Z.step),19,'D7DADF',0,0)
legendPanel(g,Z,moving)
end

function globe(g,Z)
% Orthographic ray/sphere intersection, with the original MATLAB elevation map.
persistent topo
if isempty(topo), S=load('topo.mat','topo'); topo=double(S.topo); end
r=6378.14*Z.scale;
m=2*ceil(r);
[u,v]=meshgrid(((1:m)-.5-m/2)/r);
w=sqrt(max(0,1-u.^2-v.^2));
P=[u(:) v(:) w(:)]*Z.Q;
lon=mod(atan2d(P(:,2),P(:,1)),360);
lat=asind(min(1,max(-1,P(:,3))));
h=interp2(topo,min(360,lon+1),max(1,min(180,lat+90.5)),'linear',-4000);
C=interp1([-12000 -5500 -1000 -1 0 300 1300 3000 5500 10000],...
    [0 0 61; 7 28 130; 15 50 178; 13 95 213; 0 138 65; 7 166 48; ...
     88 159 50; 158 130 69; 219 195 147; 255 255 255],h);
d=max(0,-.47*u-.51*v+.72*w);
C=C.*(.33+.81*d(:))+153*max(0,-.29*u(:)-.31*v(:)+.905*w(:)).^32;
C=double(uint8(C));
packed=(w(:)>0).*(C*[65536;256;1]-2^24);
E=java.awt.image.BufferedImage(m,m,2);
pixels=int32(reshape(packed,m,m)');
E.setRGB(0,0,m,m,pixels(:),0,m)
g.drawImage(E,int32(Z.offset(1)-m/2),int32(Z.offset(2)-m/2),[]);
end

function xy=projectTip(Z,d)
% Unit-direction arrows are illustrative, not scaled basis vectors.
xy=Z.offset+d;
end

function track(g,Z,X,c,w,dash)
P=project(Z,X);
occulted=P(:,3)<0 & vecnorm(P(:,1:2)-Z.offset,2,2)<6378.14*Z.scale;
P(occulted,:)=NaN;
valid=isfinite(P(:,1));
first=find(diff([0;valid])==1);
last=find(diff([valid;0])==-1);
for k=1:numel(first)
    path(g,P(first(k):last(k),:),c,w,dash)
end
end

function legendPanel(g,Z,moving)
if moving
    y=130;
    txt(g,760,68,Z.title{Z.id},34,'FFFFFF',1,0)
    txt(g,760,103,sprintf('Total  %s  %.5f km/s',[char(916) 'v'],Z.c.J),22,'D9E1E9',0,0)
else
    y=120;
end
entries={Z.red 'line' 'Initial orbit'; Z.green 'line' 'Final orbit'};
if Z.lam
    entries(end+1,:)={Z.blue 'dash' 'Transfer orbit'};
end
for j=1:numel(Z.cols)
    entries(end+1,:)={Z.cols{j} 'line' Z.labels{j}}; %#ok<AGROW>
end
entries(end+1,:)={'FFFFFF' 'ring' 'Initial point'};
if Z.lam
    if Z.leg>1, entries(end+1,:)={Z.gold 'diamond' 'Lambert departure'}; end
    entries(end+1,:)={'28CAFF' 'dot' 'Rendezvous'};
end
entries(end+1,:)={'FFFFFF' 'cross' 'Assigned final point'};
dy=43; sz=26;
if moving, dy=31; sz=21; end
h=dy*size(entries,1)+26;
if ~moving, y=(720-h)/2; end
box(g,758,y,474,h)
for i=1:size(entries,1)
    ym=y+13+(i-.5)*dy;
    if any(strcmp(entries{i,2},{'line','dash'}))
        path(g,[780 ym;840 ym],entries{i,1},3,strcmp(entries{i,2},'dash') || (~Z.lam && i<=2))
    else
        symbol(g,[810 ym],entries{i,1},7,entries{i,2})
    end
    txt(g,862,ym+.35*sz,entries{i,3},sz,'F2F4F7',0,0)
end
if moving
    symbol(g,[777 494],'FFFFFF',7,'dot')
    txt(g,795,501,'Spacecraft',20,'F3F4F4',0,0)
    if Z.lam
        symbol(g,[1003 494],Z.gold,8,'ring')
        txt(g,1022,501,'Target',20,'F3F4F4',0,0)
    end
end
end

function video(Z,file)
[back,g]=canvas(1);
scene(g,Z,true)
g.dispose()
[I,g]=canvas(1);
C=Z.c;
fps=24;
% Samples are uniform in elapsed time, not in true anomaly.
t=linspace(0,C.t(end),12*fps+1);
R=zeros(numel(t),3);
stage=zeros(size(t));
for j=1:numel(Z.rows)
    k=Z.rows(j);
    idx=t>=C.t(k) & t<=C.t(k+1);
    R(idx,:)=coast(C.r(k,:),C.vplus(k,:),t(idx)-C.t(k));
    stage(idx)=j;
end
assert(all(stage>0))
P=project(Z,R);
if Z.lam
    target=project(Z,coast(C.r(end,:),C.vplus(end,:),t));
end
out=VideoWriter(file,'MPEG-4'); out.FrameRate=fps; out.Quality=94;
open(out)
try
    for j=1:numel(t)
        g.drawImage(back,0,0,[]);
        n=stage(j);
        p=P(j,:);
        % Track markers are screen-space overlays also during occultations.
        path(g,P(max(1,j-6):j,:),'FFFFFF',3)
        symbol(g,p,'FFFFFF',7,'dot')
        phase=Z.labels{n};
        if Z.lam
            symbol(g,target(j,:),Z.gold,11,'ring')
            if t(j)>=C.t(Z.rv), phase='Rendezvous complete'; end
        end
        if j==numel(t), phase='Assigned final state'; end
        txt(g,760,569,phase,26,'FFFFFF',1,0)
        txt(g,760,611,sprintf('%7.1f s   /   %.1f s',t(j),t(end)),22,'C2D3E5',0,0)
        path(g,[762 650;1221 650],'545C65',6)
        path(g,[762 650;762+459*t(j)/t(end) 650],Z.cols{n},6)
        for k=find(C.dv(:)'>1e-7)
            x=762+459*C.t(k)/t(end);
            path(g,[x 640;x 660],'FFFFFF',2)
        end
        buf=typecast(I.getRGB(0,0,1280,720,[],0,1280),'uint8');
        frame=permute(reshape(buf,4,1280,720),[3 2 1]);
        frame=frame(:,:,3:-1:1);
        writeVideo(out,frame)
    end
    for k=1:fps-1, writeVideo(out,frame); end
    close(out)
catch ME
    close(out)
    rethrow(ME)
end
g.dispose()
check=VideoReader(file);
assert(check.Width==1280 && check.Height==720 && abs(check.Duration-13)<0.1)
check.CurrentTime=check.Duration/2; sample=readFrame(check);
assert(std(double(sample(:)))>10)
fprintf('Verified %s (%.3f s)\n',file,check.Duration)
end

function burnDiagram(C,outdir)
% Two distinct velocity triangles at the SAME point and time. The second
% uses a magnified view of the velocity tips, preserving collinearity.
assert(C.t(4)==C.t(5) && norm(C.vplus(4,:)-C.vminus(5,:))<1e-8)
u=C.vminus(4,:); v=C.vplus(4,:); z=C.vplus(5,:);
assert(abs(norm(u)-norm(v))<1e-9 && norm(cross(v,z))<1e-8 && norm(z)>norm(v))
theta=acosd(dot(u,v)/(norm(u)*norm(v)));
[img,g]=canvas(1.5);
Z=trajectory(C,2);
Z.scale=.82*Z.scale; Z.offset=.82*Z.offset+[18 53];
scene(g,Z,false);
g.setColor(rgb('222222')); g.fillRect(670,0,610,720);
hot=project(Z,C.r(4,:));
symbol(g,hot,'FFFFFF',10,'ring');
txt(g,hot(1)+16,hot(2)-14,'A',26,'FFFFFF',1,0)
box(g,685,36,560,317); box(g,685,367,560,317)
txt(g,715,81,'1   Plane change at A',29,'FFFFFF',1,0)
txt(g,715,413,'2   Tangential impulse at A',29,'FFFFFF',1,0)
txt(g,715,120,sprintf('%.2f%s    /    %.4f km/s',theta,char(176),C.dv(4)),23,'DDE5E9',0,0)
txt(g,715,452,sprintf('%.4f km/s    /    enlarged tips',C.dv(5)),23,'DDE5E9',0,0)
O=[773 314];
p=O+175*[1 0]; q=O+175*[cosd(theta) -sind(theta)];
arrow(g,O,p,'95EB32',4,15); arrow(g,O,q,'55E7DD',4,15);
arrow(g,p,q,'FF734E',4,15)
txt(g,730,322,'A',24,'FFFFFF',1,0)
txt(g,965,322,'v in',23,'95EB32',0,0)
txt(g,q(1)+24,q(2)+8,'v rotated',23,'55E7DD',0,0)
txt(g,943,237,[char(916) 'v plane'],23,'FF734E',0,0)
arrow(g,[730 529],[914 529],'55E7DD',4,15)
arrow(g,[730 607],[1140 607],'408BFF',4,15)
path(g,[914 503;914 625],'747B82',1.8,true)
path(g,[1140 503;1140 625],'747B82',1.8,true)
arrow(g,[914 529],[1140 529],'FF734E',4,15)
txt(g,730,507,'v rotated',22,'55E7DD',0,0)
txt(g,1028,510,[char(916) 'v tangent'],22,'FF734E',0,1)
txt(g,1154,616,'v out',22,'60A2FF',0,0)
txt(g,742,659,sprintf('%.5f  to  %.5f km/s',norm(v),norm(z)),22,'DDE5E9',0,0)
g.dispose()
png(img,fullfile(outdir,'bielliptic-apocenter.png'))
end

function trendPlot(S,D,outdir)
assert(size(D,2)==6 && max(abs(sum(D,2)-S(:,2)))<1e-8)
[img,g]=canvas(1.5);
g.setColor(rgb('222222')); g.fillRect(0,0,1280,720);
c={'61F9EF','EE57F6','FC4944','98ED45','4A75FE'};
labels={'Total','Plane change','Injection','At apoapsis','Exit'};
for k=1:2
    x0=90+(k-1)*637; y0=600;
    box(g,x0,58,516,542)
    x=x0+(S(:,1)-3e4)/7e4*516;
    for j=3:10
        a=x0+516*(j-3)/7;
        path(g,[a y0-9;a y0],'A4AFBA',1.4)
        txt(g,a,y0+31,sprintf('%d',j*10),18,'DDE1E5',0,1)
    end
    txt(g,x0+258,681,'Apoapsis radius  [1 000 km]',22,'E2E7EF',0,1)
    if k==1
        txt(g,x0,40,[char(916) 'v   [km/s]'],23,'F0F4FA',0,0)
        Y=[S(:,2),D(:,[3 2 4 5])];
        for j=0:7
            y=y0-j*542/7.2;
            path(g,[x0 y;x0+9 y],'A4AFBA',1.4)
            txt(g,x0-24,y+6,sprintf('%d',j),18,'DDE1E5',0,1)
        end
        for j=1:5
            path(g,[x y0-Y(:,j)*542/7.2],c{j},2.8)
        end
        box(g,345,184,235,202)
        for j=1:5
            y=191+35*j-10;
            path(g,[365 y;420 y],c{j},3)
            txt(g,436,y+8,labels{j},20,'F1F4F9',0,0)
        end
    else
        txt(g,x0,40,'Total time   [1 000 s]',23,'F0F4FA',0,0)
        for j=20:20:140
            y=y0-(j-20)*542/125;
            path(g,[x0 y;x0+9 y],'A4AFBA',1.4)
            txt(g,x0-28,y+6,sprintf('%d',j),18,'DDE1E5',0,1)
        end
        path(g,[x y0-(S(:,3)/1000-20)*542/125],'FFF353',2.8)
    end
end
g.dispose()
png(img,fullfile(outdir,'bielliptic-trend.png'))
end


function [img,g]=canvas(scale)
img=java.awt.image.BufferedImage(1280*scale,720*scale,1);
g=img.createGraphics();
g.setRenderingHint(java.awt.RenderingHints.KEY_ANTIALIASING,java.awt.RenderingHints.VALUE_ANTIALIAS_ON);
g.setRenderingHint(java.awt.RenderingHints.KEY_TEXT_ANTIALIASING,java.awt.RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
g.setRenderingHint(java.awt.RenderingHints.KEY_INTERPOLATION,java.awt.RenderingHints.VALUE_INTERPOLATION_BILINEAR);
g.scale(scale,scale)
end

function c=rgb(hex)
c=java.awt.Color(int32(hex2dec(hex)));
end

function txt(g,x,y,s,sz,col,bold,center)
g.setFont(java.awt.Font('Arial',bold,sz))
g.setColor(rgb(col))
if center, x=x-g.getFontMetrics().stringWidth(s)/2; end
g.drawString(char(s),single(x),single(y))
end

function path(g,P,c,w,dash)
if size(P,1)<2, return, end
g.setColor(rgb(c))
if nargin>=5 && dash
    g.setStroke(java.awt.BasicStroke(single(w),0,1,10,single([10 8]),0))
else
    g.setStroke(java.awt.BasicStroke(single(w),1,1))
end
if size(P,1)<8
    g.drawPolyline(int32(P(:,1)),int32(P(:,2)),size(P,1))
else
    poly=java.awt.geom.GeneralPath();
    poly.moveTo(single(P(1,1)),single(P(1,2)));
    for k=2:size(P,1)
        poly.lineTo(single(P(k,1)),single(P(k,2)));
    end
    g.draw(poly)
end
end

function box(g,x,y,w,h)
g.setColor(rgb('000000')); g.fillRect(x,y,w,h)
g.setColor(rgb('D3D7DC')); g.setStroke(java.awt.BasicStroke(2))
g.drawRect(x,y,w,h)
end

function arrow(g,a,b,c,w,l)
d=(b-a)/norm(b-a);
q=l*[-d(2) d(1)]*.35;
path(g,[a;b],c,w)
path(g,[b-l*d+q;b;b-l*d-q],c,w)
end

function symbol(g,p,c,r,style)
x=p(1); y=p(2);
g.setColor(rgb('000000'))
if ~strcmp(style,'cross') && ~strcmp(style,'ring')
g.fillOval(int32(x-r-1),int32(y-r-1),2*r+2,2*r+2)
end
g.setColor(rgb(c)); g.setStroke(java.awt.BasicStroke(2.4))
switch style
    case 'dot'
        g.fillOval(int32(x-r),int32(y-r),2*r,2*r)
    case 'ring'
        g.drawOval(int32(x-r),int32(y-r),2*r,2*r)
    case 'cross'
        path(g,[x-r y-r;x+r y+r],c,3)
        path(g,[x-r y+r;x+r y-r],c,3)
    case 'diamond'
        path(g,[x y-r;x+r y;x y+r;x-r y;x y-r],c,2.4)
end
end

function png(img,file)
ok=javax.imageio.ImageIO.write(img,'png',java.io.File(char(file)));
assert(ok)
fprintf('Rendered %s\n',file)
end
