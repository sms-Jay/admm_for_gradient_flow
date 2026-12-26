function plot_e16(folder)
% E16. Read physical snapshots, never run the solvers.
if nargin == 0
    folder = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), ...
        'results','E16','bcc');
end
fid=fopen(fullfile(folder,'fields.bin'),'rb','ieee-le');
assert(fid>0,'No PFC field archive');
finish=onCleanup(@()fclose(fid));
assert(strcmp(fread(fid,7,'*char')','PFC3FD1'),'Unexpected archive format');
n=fread(fid,3,'int32')'; L=fread(fid,3,'double')';
assert(isequal(n,[128 128 128]) && max(abs(L-40*pi))<1e-11);
x=((0:n(1)-1)+.5)*(L(1)/n(1));
assert(max(abs(x-readmatrix(fullfile(folder,'grid_x.csv'))'))<1e-10);
% The early evolution has four distinct frames for the full-box comparison.
% Retain the existing central-window view for the experiment report.
times=[0 10 25 50]; views=cell(size(times)); cuts=views;
whole=views; wholeCut=views;
xp=[x(end)-L(1),x,x(1)+L(1)];
[sw,zw]=meshgrid(linspace(0,sqrt(2)*L(1),2*n(1)+1),linspace(0,L(3),2*n(3)+1));
for axisName=["y","z"]
    assert(max(abs(x-readmatrix(fullfile(folder,"grid_"+axisName+".csv"))'))<1e-10);
end
z=linspace(x(1),x(end),2*n(1));
[S,Z]=meshgrid(sqrt(2)*z,z);
limits=[0 0];
for j=[0 2 10 20 50 100]
    k=fread(fid,1,'int32'); t=fread(fid,1,'double');
    assert(k==j && t==j/2,'Missing or mislabelled time %g.',j/2);
    ix=find(times==t);
    raw=fread(fid,prod(n),'double');
    assert(numel(raw)==prod(n));
    if isempty(ix), continue; end
    % C++ offset ((i*Ny)+j)*Nz+k. MATLAB meshgrid dimensions are (y,x,z).
    u=permute(reshape(raw,fliplr(n)),[2 3 1]);
    up=u([end 1:end 1],[end 1:end 1],[end 1:end 1]);
    whole{ix}=isosurface(xp,xp,xp,up,0);
    wholeCut{ix}=interp3(xp,xp,xp,up,sw/sqrt(2),sw/sqrt(2),zw,'linear');
    assert(all(isfinite(wholeCut{ix}),'all'));
    if t==25, continue; end
    views{ix}=isosurface(x,x,x,u,0);
    cuts{ix}=interp3(x,x,x,u,S/sqrt(2),S/sqrt(2),Z,'linear');
    limits=[min(limits(1),min(cuts{ix},[],'all')) max(limits(2),max(cuts{ix},[],'all'))];
end
assert(isempty(fread(fid,1)));
fullBox(folder,times,whole,wholeCut,sw,zw,L(1))
sel=times~=25;
times=times(sel); views=views(sel); cuts=cuts(sel);
fig=figure('Visible','off','Color','white','Units','pixels','Position',[20 20 1300 710]);
clean=onCleanup(@()close(fig));
layout=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
levels=linspace(limits(1)-.01,limits(2)+.01,49);
% Increase contrast near the liquid density without clipping the initial peaks.
palette=interp1([levels(1) -.7 -.35 0 .55 levels(end)], ...
    [.06 .15 .44; .13 .47 .71; .95 .96 .97; .99 .78 .45; .9 .33 .12; .48 .03 .1], ...
    (levels(1:end-1)+levels(2:end))/2);
for i=1:3
    ax=nexttile(layout,i);
    s=views{i}; assert(~isempty(s.faces),'The zero-density level is absent.');
    % Flat, orientation-dependent triangle colors keep the exported mesh vectorial.
    v=s.vertices; f=s.faces;
    normal=cross(v(f(:,2),:)-v(f(:,1),:),v(f(:,3),:)-v(f(:,1),:),2);
    light=[-.35;-.5;1];
    lambert=abs(normal*light)./max(eps,vecnorm(normal,2,2)*norm(light));
    rgb=(.36+.64*lambert).*[.10 .55 .76];
    patch(ax,'Vertices',v,'Faces',f,'FaceVertexCData',rgb, ...
        'FaceColor','flat','EdgeColor','none');
    view(ax,24,21); box(ax,'on'); axis(ax,'equal'); grid(ax,'on');
    window=[.16 .84]*L(1); ticks=[30 60 90];
    set(ax,'XLim',window,'YLim',window,'ZLim',window,'XTick',ticks,'YTick',ticks, ...
        'ZTick',ticks,'TickLabelInterpreter','latex','FontSize',13,'LineWidth',.9);
    xlabel(ax,'$x$','Interpreter','latex'); ylabel(ax,'$y$','Interpreter','latex');
    zlabel(ax,'$z$','Interpreter','latex');
    title(ax,sprintf('$t=%g$',times(i)),'Interpreter','latex','FontSize',17);
    ax=nexttile(layout,i+3);
    contourf(ax,S,Z,cuts{i},levels,'LineStyle','none');
    colormap(ax,palette); clim(ax,levels([1 end]));
    axis(ax,'equal'); xlim(ax,sqrt(2)*window); ylim(ax,window);
    set(ax,'TickLabelInterpreter','latex','FontSize',14,'Box','on', ...
        'Layer','top','LineWidth',1,'XTick',40:20:140,'YTick',ticks);
    xlabel(ax,'$s=\sqrt{2}x$','Interpreter','latex','FontSize',15);
    if i==1, ylabel(ax,'$z$','Interpreter','latex','FontSize',15); end
end
cb=colorbar(ax); cb.Layout.Tile='south'; cb.TickLabelInterpreter='latex'; cb.FontSize=14;
cb.Label.String='Density $u$ on $x=y$'; cb.Label.Interpreter='latex'; cb.Label.FontSize=15;
exportgraphics(fig,fullfile(folder,'bcc.pdf'),'ContentType','vector','BackgroundColor','white');
end

function fullBox(folder,times,surfaces,sections,s,z,L)
% Same physical bounds, view and bone palette as the long growth study.
% Vector polygons replace interpolated lighting and rasterized pcolor.
fig=figure('Visible','off','Color','w','Units','pixels','Position',[20 20 1510 728]);
cleanup=onCleanup(@()close(fig));
t=tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');
az=-38; el=24;
light=[sind(az)*cosd(el);-cosd(az)*cosd(el);sind(el)];
vals=cat(3,sections{:});
levels=linspace(min(vals,[],'all')-1e-10,max(vals,[],'all')+1e-10,129);
for j=1:numel(times)
    ax=nexttile(t,j);
    f=surfaces{j}.faces; v=surfaces{j}.vertices;
    assert(~isempty(f),'Missing zero-density surface at t=%g.',times(j));
    normal=cross(v(f(:,2),:)-v(f(:,1),:),v(f(:,3),:)-v(f(:,1),:),2);
    shade=abs(normal*light)./max(eps,vecnorm(normal,2,2));
    rgb=(.27+.73*shade).*[.27 .51 .65];
    patch(ax,'Vertices',v,'Faces',f,'FaceVertexCData',rgb,...
        'FaceColor','flat','EdgeColor','none');
    axis(ax,[0 L 0 L 0 L]); daspect(ax,[1 1 1]); view(ax,az,el);
    set(ax,'Box','on','BoxStyle','full','FontSize',15,...
        'TickLabelInterpreter','latex','XTick',0:40:120,'YTick',0:40:120,'ZTick',0:40:120);
    title(ax,sprintf('$t=%g$',times(j)),'Interpreter','latex','FontSize',20,'FontWeight','normal');
    ax=nexttile(t,j+4);
    contourf(ax,s,z,sections{j},levels,'LineStyle','none');
    colormap(ax,bone(128)); clim(ax,levels([1 end]));
    axis(ax,[0 sqrt(2)*L 0 L]); daspect(ax,[1 1 1]);
    set(ax,'FontSize',15,'TickLabelInterpreter','latex','Box','on','Layer','top',...
        'XTick',0:40:160,'YTick',0:40:120);
    xlabel(ax,'$s=\sqrt{2}\,x$','Interpreter','latex','FontSize',18);
    if j==1, ylabel(ax,'$z$','Interpreter','latex','FontSize',18); end
end
cb=colorbar(ax); cb.Layout.Tile='east'; cb.TickLabelInterpreter='latex'; cb.FontSize=16;
cb.Label.String='$u$'; cb.Label.Interpreter='latex'; cb.Label.FontSize=19;
exportgraphics(fig,fullfile(folder,'bcc_full.pdf'),'ContentType','vector','BackgroundColor','white');
end
