function bcc_contours(P,out,res)
% Paired crystal and section views, following the composition of Vignal et al.
% Run from plot_e19([],[],[],'literature'). All geometry is computed in
% MATLAB from the periodic trilinear interpolant, in coordinates divided by L.
% Contour paths, including holes, are written as vector paths in the PDF.
if nargin<3, res=416; end
iso=-.30; limits=[-.65 .9];
assert(all(ismember([0 100 250 500],P.times)),'Missing a required bicrystal time.');
fig=cell(size(P.times)); n=numel(P.nodes)-2;
for j=1:numel(P.times)
    fprintf('Computing projected contours at t=%g\n',P.times(j));
    F=griddedInterpolant({P.nodes,P.nodes,P.nodes},P.u{j},'linear','none');
    A=camera(res,[.55 -.79 .26],9);
    B=camera(round(res*.61),[.55 -.68 .53],9);
    big=surfaceView(F,A,n,iso,limits);
    upper=sections(F,B,2/3,limits);
    lower=sections(F,B,1/3,limits);
    fig{j}=[place(big,1,18,199),place(upper,206,117,100),place(lower,206,15,100)];
end
for count=[4 6]
    if count==4
        times=[0 100 250 500];
    else
        times=[0 50 100 175 250 500];
    end
    [found,id]=ismember(times,P.times); if ~all(found), continue; end
    H=221*count/2+37; W=644; data=cell(count+1,1);
    for j=1:count
        x=5+323*mod(j-1,2); y=H-34-221*ceil(j/2);
        s=sprintf('\\(%c\\)   ',96+j);
        tag=[label(99,5,s,15,'F1'),label(131,5,'t',16,'F2'),...
             label(138,5,sprintf('= %g',times(j)),15,'F1')];
        data{j}=[place([fig{id(j)},tag],x,y+3,1)];
    end
    data{end}=scaleBar(W/2-159,H-14,318,limits);
    pdfPaths(fullfile(out,sprintf('bcc_contours_%d.pdf',count)),W,H,[data{:}]);
end
end

function A=camera(m,eye,roll)
e=eye/norm(eye); p=cross([0 0 1],e); p=p/norm(p); q=cross(e,p);
A.U=[cosd(roll) -sind(roll);sind(roll) cosd(roll)]*[p;q];
A.e=e;
% Orthographic rays through the unit cube. The front has larger parameter.
A.box=dec2bin(0:7,3)-'0'-.5;
A.d=max(sum(abs(A.U),2))*1.018;
A.xy=(A.box*A.U')/A.d+.5;
[X,Y]=meshgrid(linspace(-.5,.5,m)*A.d);
A.origin=.5+X(:).*A.U(1,:)+Y(:).*A.U(2,:);
b=-A.origin./e; t=(1-A.origin)./e;
A.front=min(max(b,t),[],2); A.back=max(min(b,t),[],2);
A.valid=A.front>=A.back; A.m=m;
end

function z=sample(F,xyz)
z=F(xyz(:,1),xyz(:,2),xyz(:,3));
end

function s=surfaceView(F,A,n,c,limits)
% First visible contour of the superlevel set. A face cut by the box
% carries its actual density. Lighting encodes the normal on the level set.
ids=find(A.valid); m=A.m;
front=A.front; offset=front; O=A.origin; e=A.e;
val=sample(F,O(ids,:)+front(ids).*e);
cap=false(m*m,1); cap(ids(val>=c))=true;
rho=nan(m*m,1); rho(ids)=val;
hit=false(m*m,1); ids=ids(val<c);
ds=.42/n;
for k=1:ceil(sqrt(3)/ds)+1
    if isempty(ids), break; end
    h=max(front(ids)-k*ds,A.back(ids));
    yes=sample(F,O(ids,:)+h.*e)>=c;
    ii=ids(yes); hit(ii)=true; offset(ii)=h(yes);
    ids=ids(~yes & h>A.back(ids));
end
q=find(hit); lo=offset(q); hi=min(front(q),lo+ds);
for it=1:8
    h=.5*(lo+hi); z=sample(F,O(q,:)+h.*e);
    lo(z>=c)=h(z>=c); hi(z<c)=h(z<c);
end
x=O(q,:)+lo.*e; G=zeros(numel(q),3);
for l=1:3
    d=zeros(1,3); d(l)=.48/n;
    G(:,l)=sample(F,x-d)-sample(F,x+d);
end
G=G./max(eps,vecnorm(G,2,2));
light=e-.46*A.U(1,:)+.62*A.U(2,:); light=light/norm(light);
tint=zeros(m*m,1);
tint(q)=.22+.75*max(0,G*light')+.03*max(0,G*e').^12;
tint(cap)=.80;
shades=[.075 .12 .25]+linspace(0,1,13)'.*[.39 .47 .62];
s=[wire(A,false),band(reshape(tint,m,m),[.05 linspace(.24,.96,12)],shades)];
% Restrict the density colors to the portions of the boundary in the solid.
z=ones(m*m,1)*(c-.03); z(cap)=rho(cap);
v=linspace(c,limits(2),21);
s=[s,band(reshape(z,m,m),v,cmap(v,limits)),wire(A,true)];
end

function s=sections(F,A,pos,limits)
% Two intersecting sections y=c_i and z=c_i through one initial seed.
% Resolve visibility by comparing the two ray parameters, without blending.
m=A.m; t=(pos-A.origin(:,2:3))./A.e(2:3);
t(t>A.front+1e-12 | t<A.back-1e-12)=-Inf;
[t,face]=max(t,[],2); valid=isfinite(t); fg=find(valid);
z=-ones(m*m,1); z(fg)=sample(F,A.origin(fg,:)+t(fg).*A.e);
v=linspace(limits(1),limits(2),29);
z(valid)=max(v(1),z(valid));
s=[wire(A,false),band(reshape(z,m,m),v,cmap(v,limits))];
% The horizontal and vertical sections are lit differently.
a=double(valid & face==1);
s=[s,'/Shade gs ',band(reshape(a,m,m),.5,[.035 .055 .19]),'/Full gs ',wire(A,true)];
end

function rgb=cmap(x,b)
v=[.18 .29 .68;.35 .48 .85;.56 .69 .97;.77 .84 .98;.89 .89 .89;...
   .97 .81 .70;.96 .60 .48;.85 .31 .27;.62 .02 .12];
rgb=interp1(linspace(b(1),b(2),size(v,1)),v,x(:));
end

function s=wire(A,front)
s=''; rgb=[.68 .70 .76]; if front, rgb=[.27 .3 .36]; end
s=[s,sprintf('%.3f %.3f %.3f RG .0024 w ',rgb)];
for i=1:8
    for j=i+1:8
        same=A.box(i,:)==A.box(j,:);
        if sum(same)~=2, continue; end
        isfront=any(A.box(i,same).*A.e(same)>0);
        if isfront~=front, continue; end
        s=[s,sprintf('%.5f %.5f m %.5f %.5f l S ',A.xy(i,:),A.xy(j,:))]; %#ok<AGROW>
    end
end
end

function s=band(Z,v,rgb)
% All contours close strictly inside the padded domain. Even-odd fill
% preserves interior holes and disconnected components at a given level.
n=size(Z,1); B=ones(n+2)*(-2); B(2:end-1,2:end-1)=Z;
C=contourc((-1:n)/(n-1),(-1:n)/(n-1),B,[v v(end)+1e4]);
i=1; p=0; paths=cell(1,500); level=-Inf;
while i<size(C,2)
    nv=C(2,i); w=C(1,i); pts=C(:,i+(1:nv)); i=i+nv+1;
    if nv<3, continue; end
    if w~=level
        p=p+1; [~,k]=min(abs(v-w));
        paths{p}=sprintf('%.4f %.4f %.4f rg ',rgb(k,:));
        if isfinite(level),paths{p}=['f* ',paths{p}];end
        level=w;
    end
    p=p+1;
    paths{p}=[sprintf('%.5f %.5f m ',pts(:,1)),sprintf('%.5f %.5f l ',pts(:,2:end)), 'h '];
end
if p>0, s=[[paths{1:p}],'f* '];else,s='';end
end

function s=place(content,x,y,w)
s=[sprintf('q %.5f 0 0 %.5f %.4f %.4f cm ',w,w,x,y),content,' Q '];
end
function s=label(x,y,msg,pt,font)
s=sprintf('0 0 0 rg BT /%s %d Tf %.3f %.3f Td (%s) Tj ET ',font,pt,x,y,msg);
end
function s=scaleBar(x,y,w,limits)
N=128; v=linspace(limits(1),limits(2),N); colors=cmap(v,limits);
s=label(x-16,y-1,'u',16,'F2');
for j=1:N
    s=[s,sprintf('%.4f %.4f %.4f rg %.4f %.3f %.4f 9 re f ',colors(j,:),x+(j-1)*w/N,y,w/N+.1)]; %#ok<AGROW>
end
for a=[-.6 -.3 0 .3 .6 .9]
    u=x+w*(a-limits(1))/diff(limits);
    s=[s,sprintf('0 G .6 w %.3f %.3f m ',u,y)]; %#ok<AGROW>
    s=[s,sprintf('%.3f %.3f l S ',u,y-3),label(u-8,y-16,sprintf('%g',a),13,'F1')]; %#ok<AGROW>
end
end

function pdfPaths(file,w,h,content)
% Native PDF paths keep vector geometry when importing into LaTeX.
buf=uint8(content);
filter='';
if exist('zlibencode','file') || exist('zlibencode','builtin')
    buf=zlibencode(buf); filter='/Filter /FlateDecode';
end
[f,msg]=fopen(file,'wb'); assert(f>0,msg); guard=onCleanup(@()fclose(f));
fprintf(f,'%%PDF-1.4\n');
obj={'<< /Type /Catalog /Pages 2 0 R >>','<< /Type /Pages /Kids [3 0 R] /Count 1 >>',...
 sprintf(['<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %d %d] /Contents 4 0 R ',...
 '/Resources << /Font << /F1 5 0 R /F2 6 0 R >> /ExtGState ',...
 '<< /Shade << /ca 0.27 >> /Full << /ca 1 >> >> >> >>'],w,h),'',...
 '<< /Type /Font /Subtype /Type1 /BaseFont /Times-Roman >>',...
 '<< /Type /Font /Subtype /Type1 /BaseFont /Times-Italic >>'};
offset=zeros(1,numel(obj));
for i=1:numel(obj)
    offset(i)=ftell(f); fprintf(f,'%d 0 obj\n',i);
    if i==4
        fprintf(f,'<< %s /Length %d >>\nstream\n',filter,numel(buf));
        fwrite(f,buf,'uint8'); fprintf(f,'\nendstream\n');
    else
        fprintf(f,'%s\n',obj{i});
    end
    fprintf(f,'endobj\n');
end
at=ftell(f);
fprintf(f,'xref\n0 %d\n0000000000 65535 f \n',numel(obj)+1);
fprintf(f,'%010d 00000 n \n',offset);
fprintf(f,'trailer\n<< /Root 1 0 R /Size %d >>\nstartxref\n%d\n%%%%EOF\n',numel(obj)+1,at);
fprintf('Saved %s\n',file);
end
