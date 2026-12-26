function stats = plot_e19(folder,out,times,selection)
% Vector figures for the two differently oriented BCC seeds.
% From the project root:
%   addpath('experiment/secadmm/three_d'); plot_e19('normalized')
%   plot_e19('absolute')  % Separate earlier run
% Running check_growth.py first adds an independent mean drift check to
% the diagnostics and supplies the contrasts in the main statistics. The field archive may
% contain extra frames or just the requested frames, in time order.
% Use explicit times for separate short tests, e.g.
%   plot_e19('experiment/results/E16/bcc','experiment/build/e19_plot_test',[0 10 25 50])
if nargin<1 || isempty(folder), folder='normalized'; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
if strcmp(folder,'normalized')
    folder = fullfile(root,'results','E19','normalized','bcc');
elseif strcmp(folder,'absolute')
    folder = fullfile(root,'results','E19','bcc');
end
if nargin<2 || isempty(out), out=folder; end
if nargin<3 || isempty(times), times=[0 50 100 175 250 500]; end
if nargin<4, selection='all'; end
selection=validatestring(selection,{'all','main','statistics','surfaces','diagnostics','literature'});
times=times(:)';
assert(numel(times)>=2 && times(1)==0 && all(diff(times)>0),'Expected ordered times starting at 0.');
tau=.5;
file=fullfile(folder,'diagnostics.csv');
D=readtable(file);
assert(isequal(D.step,(0:times(end)/tau)') && all(D.time==tau*D.step), ...
    'Expected consecutive levels from 0 through t=%g in %s.',times(end),file);
A=D(2:end,:);
cfg=readlines(fullfile(folder,'results.txt'));
atol=str2double(extractAfter(cfg(startsWith(cfg,"opt_atol=")),"="));
rtol=str2double(extractAfter(cfg(startsWith(cfg,"opt_rtol=")),"="));
normalized=isequal(atol,0) && isequal(rtol,1e-8);
assert(normalized || (isequal(atol,1e-6) && isequal(rtol,0)),'Unknown PFC stopping test.');
if normalized
    B=readtable(fullfile(folder,'shift_stats.csv'));
    scale=max(1,B.r0);
    assert(isequal(B.step,A.step) && all(A.R_h<=rtol) && ...
        all(abs(A.R_h-A.opt_norm./scale)<=1e-20) && ...
        all(abs(A.opt_tolerance-rtol*scale)<=1e-13*A.opt_tolerance));
else
    assert(all(A.opt_tolerance==atol));
end
assert(all(A.accepted==1) && ...
    all(A.opt_norm>=0 & A.opt_norm<=A.opt_tolerance),'Unexpected acceptance data in %s.',file);
assert(A.startup_step(1)==1 && all(A.time_order(2:end)==2),'Unexpected time scheme.');
assert(all(isfinite(A{:,{'energy','modified_energy','mass_error','phys_norm','iterations'}}),'all'));
if ~isfolder(out), mkdir(out); end
stats=table;
draw3D=ismember(selection,{'all','surfaces'});
if draw3D || strcmp(selection,'literature')
    [panels,stats]=readFrames(folder,D,times,draw3D);
    if ismember(selection,{'all','literature'})
        bcc_contours(panels,out);
    end
    if draw3D
        surfaceFigure(panels,out);
        writetable(stats,fullfile(out,'surface_rendering.csv'));
    end
end
if ismember(selection,{'all','main','statistics'}), statisticsFigure(D,folder,out); end
if ismember(selection,{'all','diagnostics'})
    saved=table;
    name=fullfile(fileparts(folder),'analysis','frames.csv');
    if isfile(name)
        saved=readtable(name);
        assert(all(ismember({'step','time','energy','mean_drift_fsum'},saved.Properties.VariableNames)));
        assert(all(diff(saved.step)>0) && saved.step(1)==0 && saved.step(end)==A.step(end));
        assert(all(saved.time==D.time(saved.step+1)) && all(isfinite(saved.mean_drift_fsum)) && ...
            all(abs(saved.energy-D.energy(saved.step+1))<1e-6),'Unmatched snapshots in %s.',name);
    end
    diagnosticFigure(A,out,saved);
end
end

function [P,stats]=readFrames(folder,D,times,draw3D)
name=fullfile(folder,'fields.bin');
fid=fopen(name,'rb','ieee-le');
assert(fid>0,'Missing field archive: %s',name);
closeFile=onCleanup(@()fclose(fid));
assert(strcmp(fread(fid,7,'*char')','PFC3FD1'),'Unexpected format in %s.',name);
n=fread(fid,3,'int32')'; box=fread(fid,3,'double')';
assert(isequal(n,[128 128 128]) && all(abs(box-40*pi)<1e-11),'Unexpected grid.');
L=box(1); h=L/n(1);
x=((0:n(1)-1)+.5)*h;
for a=["x","y","z"]
    source=fullfile(folder,"grid_"+a+".csv");
    if isfile(source)
        assert(max(abs(readmatrix(source)-x'))<1e-10,'Grid disagrees with %s.',source);
    end
end
P.L=L; P.times=times;
xp=[x(end)-L,x,x(1)+L];
P.nodes=xp/L;
[P.s,P.z]=meshgrid(linspace(0,sqrt(2)*L,2*n(1)+1),linspace(0,L,2*n(3)+1));
stats=table(times(:),nan(numel(times),1),nan(numel(times),1),nan(numel(times),1),nan(numel(times),1), ...
    'VariableNames',{'time','energy','mean_density','original_faces','display_faces'});
P.cut=cell(1,numel(times)); P.surface=cell(1,numel(times));
last=-1;
while true
    k=fread(fid,1,'int32');
    if isempty(k), break; end
    t=fread(fid,1,'double');
    assert(k>last && k<height(D) && isequal(t,D.time(k+1)),'Invalid frame header in %s.',name);
    last=k;
    raw=fread(fid,prod(n),'double');
    assert(numel(raw)==prod(n),'Incomplete frame at t=%g in %s.',t,name);
    idx=find(times==t,1);
    if isempty(idx), continue; end
    % C++: (ix*Ny+iy)*Nz+iz. meshgrid and interp3: (iy,ix,iz).
    u=permute(reshape(raw,fliplr(n)),[2 3 1]);
    assert(all(isfinite(u),'all'),'Nonfinite values at t=%g.',t);
    % Verify the physical energy against the matching diagnostic, including
    % the initial state. The mean and the time stamp alone cannot detect
    % all mismatches between a field archive and a diagnostic history.
    ku=zeros(size(u));
    for d=1:3
        ku=ku+(2*u-circshift(u,1,d)-circshift(u,-1,d))/h^2;
    end
    stats.energy(idx)=h^3*sum(.5*(u-ku).^2+.25*u.^4-.175*u.^2,'all');
    assert(abs(stats.energy(idx)-D.energy(k+1))<1e-6,'Energy mismatch at t=%g.',t);
    stats.mean_density(idx)=mean(u,'all');
    up=u([end 1:end 1],[end 1:end 1],[end 1:end 1]);
    P.u{idx}=permute(up,[2 1 3]);
    P.cut{idx}=interp3(xp,xp,xp,up,P.s/sqrt(2),P.s/sqrt(2),P.z,'linear');
    assert(all(isfinite(P.cut{idx}),'all'));
    if draw3D
        surface=isosurface(xp,xp,xp,up,0);
        stats.original_faces(idx)=size(surface.faces,1);
        % Only simplify the displayed surface. Neither the isovalue, the
        % slices nor the reported diagnostics depend on this display cap.
        if size(surface.faces,1)>240000
            surface=reducepatch(surface,240000,'fast');
        end
        stats.display_faces(idx)=size(surface.faces,1);
        P.surface{idx}=surface;
    end
end
missing=times(cellfun(@isempty,P.cut));
assert(isempty(missing),'Missing snapshot time(s) %s in %s.',mat2str(missing),name);
v=cat(3,P.cut{:});
% Center a color band on the background density. Minuscule fluctuations
% around -0.35 should not create contour lines throughout the liquid.
du=(max(v,[],'all')-min(v,[],'all'))/64;
lo=floor((min(v,[],'all')+.35)/du-.5);
hi=ceil((max(v,[],'all')+.35)/du+.5);
P.levels=-.35+((lo:hi)+.5)*du;
P.palette=bone(numel(P.levels)-1);
end

function f=canvas(w,h)
f=figure('Visible','off','Color','white','Units','pixels','Position',[30 30 w h]);
end

function formatAxes(ax,sz)
set(ax,'Box','on','Layer','top','TickDir','in','FontSize',sz,...
    'TickLabelInterpreter','latex','LineWidth',1,'XMinorTick','off','YMinorTick','off');
end

function density(ax,P,j,sz)
% Cover the background to avoid white seams between vector polygons.
bg=P.palette(find(P.levels<-.35,1,'last'),:);
rectangle(ax,'Position',[0 0 sqrt(2)*P.L P.L],'FaceColor',bg,'EdgeColor','none');
hold(ax,'on');
contourf(ax,P.s,P.z,P.cut{j},P.levels,'LineStyle','none');
colormap(ax,P.palette); clim(ax,P.levels([1 end]));
axis(ax,[0 sqrt(2)*P.L 0 P.L]); daspect(ax,[1 1 1]);
formatAxes(ax,sz);
set(ax,'XTick',0:80:160,'YTick',0:60:120);
xlabel(ax,'$s=\sqrt{2}\,x$','Interpreter','latex','FontSize',sz+2);
if j==1
    ylabel(ax,'$z$','Interpreter','latex','FontSize',sz+2);
else
    ax.YTickLabel={};
end
end

function heading(ax,s,sz)
title(ax,s,'FontWeight','normal','Interpreter','latex','FontSize',sz);
end

function statisticsFigure(D,folder,out)
A=D(2:end,:);
B=readtable(fullfile(folder,'shift_stats.csv'));
F=readtable(fullfile(fileparts(folder),'analysis','frames.csv'));
assert(isequal(B.step,A.step) && all(B.r_final==A.opt_norm) && all(B.internal_spectrum==1));
assert(isequal(D.time(1+F.step),F.time) && all(abs(D.energy(1+F.step)-F.energy)<1e-6));
f=canvas(1140,595);
finish=onCleanup(@()close(f));
t=tiledlayout(f,2,3,'Padding','compact','TileSpacing','compact');
blue=[0 .36 .61]; orange=[.81 .31 .05]; green=[0 .48 .37];
for j=1:6
    ax=nexttile(t); hold(ax,'on'); formatAxes(ax,18); ax.LineWidth=2.3;
    switch j
        case 1
            plot(ax,D.time,D.energy/1e4,'Color',blue,'LineWidth',2.3);
            label='Physical energy ($\times 10^4$)';
        case 2
            dec=-diff(A.modified_energy);
            assert(all(dec>0),'Do not take the log of a nonpositive decrease.');
            plot(ax,A.time(2:end),dec,'Color',orange,'LineWidth',2.3);
            ax.YScale='log'; ax.YMinorTick='off';
            ylim(ax,[.8*min(dec) 1.25*max(dec)]);
            yticks(ax,10.^(ceil(log10(.8*min(dec))):floor(log10(1.25*max(dec)))));
            label='Modified energy drop (log scale)';
        case 3
            plot(ax,F.time,F.rms_density_contrast,'o-','Color',green,...
                'LineWidth',2.3,'MarkerSize',5,'MarkerFaceColor','w');
            ylim(ax,[0 1.1*max(F.rms_density_contrast)]);
            label='Density contrast $W(t)$';
        case 4
            stairs(ax,A.time,A.iterations,'Color',blue,'LineWidth',2.3);
            stairs(ax,A.time,cummax(A.iterations),'--','Color',orange,'LineWidth',2.3);
            ylim(ax,[0 max(A.iterations)+1.5]);
            lg=legend(ax,{'$k_j$','$K_j$'},'Box','off','Location','east',...
                'Interpreter','latex','FontSize',16);
            lg.ItemTokenSize=[23 10];
            label='Iteration counts';
        case 5
            plot(ax,F.time,F.rms_density_gradient,'o-','Color',blue,...
                'LineWidth',2.3,'MarkerSize',5,'MarkerFaceColor','w');
            ylim(ax,[0 1.1*max(F.rms_density_gradient)]);
            label='RMS density gradient $S(t)$';
        case 6
            % Check the integrated mass independently at each saved time.
            cfg=readlines(fullfile(folder,'results.txt'));
            L=str2double(extractAfter(cfg(startsWith(cfg,"lx=")),"="));
            raw=abs(A.mass_drift)*1e9;
            saved=abs(F.mean_drift_fsum)*L^3*1e9;
            plot(ax,A.time,raw,'Color',blue,'LineWidth',2.3);
            plot(ax,F.time,saved,'o','Color',orange,'LineWidth',2.3,'MarkerSize',5);
            ylim(ax,[-.08 1.12]*max([1;raw;saved]));
            lg=legend(ax,{'Logged','Saved fields'},'Interpreter','latex',...
                'FontSize',17,'Box','off','Location','best');
            lg.ItemTokenSize=[18 10];
            label='Mass drift ($\times 10^{-9}$)';
    end
    xlim(ax,[-.016 1.016]*A.time(end)); xticks(ax,linspace(0,A.time(end),5)); xtickangle(ax,0);
    xlabel(ax,'$t$','Interpreter','latex','FontSize',18);
    heading(ax,label,18);
end
saveFigure(f,fullfile(out,'bcc_statistics.pdf'));
end

function surfaceFigure(P,out)
% Three times per row. Keep both views of a field in the same column.
cols=min(3,numel(P.times));
rows=ceil(numel(P.times)/cols);
gap=36;
w=335*cols+116; h=rows*585+(rows-1)*gap+10;
f=canvas(w,h);
finish=onCleanup(@()close(f));
az=-38; el=24;
light=[sind(az)*cosd(el);-cosd(az)*cosd(el);sind(el)];
for j=1:numel(P.times)
    col=mod(j-1,cols);
    left=55+col*335;
    low=h-585*ceil(j/cols)-gap*floor((j-1)/cols);
    ax=axes(f,'Units','pixels','Position',[left+7 low+263 278 278]);
    S=P.surface{j}; v=S.vertices; faces=S.faces;
    if isempty(faces)
        text(ax,.5,.5,'No $u=0$ isosurface','Units','normalized',...
            'Interpreter','latex','HorizontalAlignment','center');
    else
        n=cross(v(faces(:,2),:)-v(faces(:,1),:),v(faces(:,3),:)-v(faces(:,1),:),2);
        shade=abs(n*light)./max(eps,vecnorm(n,2,2));
        rgb=(.22+.78*shade).*[.30 .56 .71];
        patch(ax,'Vertices',v,'Faces',faces,'FaceVertexCData',rgb,...
            'FaceColor','flat','EdgeColor','none');
    end
    axis(ax,[0 P.L 0 P.L 0 P.L]); daspect(ax,[1 1 1]); view(ax,az,el);
    set(ax,'Box','on','BoxStyle','full','FontSize',15,'TickLabelInterpreter','latex',...
        'XTick',0:60:120,'YTick',0:60:120,'ZTick',0:60:120,...
        'XTickLabelRotation',0,'YTickLabelRotation',0,'YTickLabel',{'','60','120'});
    heading(ax,sprintf('$t=%g$',P.times(j)),21);
    ax=axes(f,'Units','pixels','Position',[left low+40 294 294/sqrt(2)]);
    density(ax,P,j,15);
    if col==0
        ax.YTickLabelMode='auto'; ylabel(ax,'$z$','Interpreter','latex','FontSize',17);
    end
end
pos=ax.Position;
cb=colorbar(ax,'Units','pixels','Position',[w-66 57 16 h-110]);
cb.TickLabelInterpreter='latex'; cb.FontSize=16;
cb.Ticks=ceil(2*P.levels(1))/2:.5:floor(2*P.levels(end))/2;
title(cb,'$u$','Interpreter','latex','FontSize',19);
ax.Position=pos;
saveFigure(f,fullfile(out,'bcc_surfaces.pdf'));
end

function diagnosticFigure(A,out,saved)
f=canvas(1180,315);
finish=onCleanup(@()close(f));
t=tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
dec=A.modified_energy-A.energy;
for j=1:3
    ax=nexttile(t); hold(ax,'on'); formatAxes(ax,17);
    switch j
        case 1
            plot(ax,A.time,dec,'Color',[0 .36 .61],'LineWidth',1.8);
            label='Energy correction (log scale)';
            if all(dec>0)
                ax.YScale='log'; ax.YMinorTick='off';
                powers=floor(log10(min(dec))):ceil(log10(max(dec)));
                yticks(ax,10.^powers(1:ceil(numel(powers)/5):end));
                ylim(ax,[.8*min(dec) 1.25*max(dec)]);
            end
        case 2
            plot(ax,A.time,A.mass_error/1e-15,'Color',[.81 .31 .05],'LineWidth',1.65);
            top=max(A.mass_error)/1e-15;
            if ~isempty(saved)
                drift=abs(saved.mean_drift_fsum)/1e-15;
                plot(ax,saved.time,drift,'o','Color',[0 .36 .61],...
                    'MarkerSize',6,'LineWidth',1.2);
                top=max(top,max(drift));
                legend(ax,{'Logged','Saved fields'},'Box','off','Location','best',...
                    'Interpreter','latex','FontSize',15);
            end
            ylim(ax,[-.08 1.12]*max(1,top));
            label='Mean-density drift ($\times 10^{-15}$)';
        case 3
            plot(ax,A.time,cumsum(A.iterations)./A.step,'Color',[0 .48 .37],'LineWidth',1.8);
            label='Cumulative mean iterations';
    end
    xlim(ax,[-.016 1.016]*A.time(end)); xticks(ax,linspace(0,A.time(end),5)); xtickangle(ax,0);
    xlabel(ax,'$t$','Interpreter','latex','FontSize',19);
    heading(ax,label,18);
end
saveFigure(f,fullfile(out,'bcc_diagnostics.pdf'));
end

function saveFigure(f,file)
drawnow;
exportgraphics(f,file,'ContentType','vector','BackgroundColor','white');
fprintf('Saved %s\n',file);
end
