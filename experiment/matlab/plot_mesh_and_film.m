function plot_mesh_and_film(out, selection, archive)
% Rebuild the first BDF2 residuals and the long SS trajectory from the archive.
% The SS figure also writes ss_frames.csv, including the spectral length.
% From the project root: addpath('experiment/matlab'); plot_mesh_and_film
% Only the two-method comparison: plot_mesh_and_film([],'pair')
% To regenerate the companion iteration table without running any solver:
% python experiment/secadmm/mesh/mesh.py build/mesh
root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 3 || isempty(archive), archive = fullfile(root,'results','normalized'); end
if nargin < 1 || isempty(out), out = fullfile(archive,'figures'); end
if nargin < 2, selection = 'all'; end
selection = validatestring(selection,{'all','mesh','film','pair'});
if ~isfolder(out), mkdir(out); end
if strcmp(selection,'pair')
    meshFigure(fullfile(archive,'mesh'),out,true);
    return;
end
if ~strcmp(selection,'film')
    meshFigure(fullfile(archive,'mesh'),out,false);
end
if ~strcmp(selection,'mesh')
    filmFigure(fullfile(archive,'E15'),out);
end
end

function f = canvas(w,h)
f = figure('Visible','off','Color','w','Units','pixels','Position',[50 50 w h]);
end

function style(ax)
hold(ax,'on');
set(ax,'Color','white','TickLabelInterpreter','latex','FontSize',16,...
    'Layer','top','LineWidth',1.1,'Box','on','TickDir','in',...
    'XMinorTick','off','YMinorTick','off');
end

function saveFigure(f, path)
drawnow;
exportgraphics(f,path,'ContentType','vector','BackgroundColor','white');
fprintf('Saved %s\n',path);
end

function meshFigure(folder,out,paired)
tmp = tempname;
mkdir(tmp);
cleanTmp = onCleanup(@()rmdir(tmp,'s'));
files = gunzip(fullfile(folder,'bdf2.csv.gz'),tmp);
D = readtable(files{1},'TextType','string');
assert(all(D.tolerance==1e-8) && all(isfinite(D.R_h)) && all(D.R_h>=0),...
    'Expected normalized residual histories at tolerance 1e-8.');
names = ["SS","NSS1","NSS2","PFC"];
headings = {'SS','NSS ($\beta=1$)','NSS ($\beta=2$)','PFC'};
grids = [32 64 128 256 512];
colors = [0 .36 .61; .81 .31 .05; 0 .48 .37; .55 .26 .59; .68 .10 .18];
if paired
    meshPair(D,names,headings,grids,colors,out);
    return;
end
markers = {'o','s','^','d','o'};
styles = {'-','--','-.',':','-'};
f = canvas(940,555);
cleanFig = onCleanup(@()close(f));
t = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
curves = gobjects(1,5);
for i=1:4
    ax = nexttile(t); style(ax);
    ax.YScale = 'log';
    yline(ax,1e-8,'--','Color',[.25 .25 .25],'LineWidth',1.3);
    last = 0;
    for p=1:5
        R = D(D.model==names(i) & D.N==grids(p) & D.method=="SecADMM",:);
        A = checkedHistory(R);
        % Show one complete run. Stagger the markers, never the coordinates.
        last = max(last,A.k(end));
        idx = (mod(p-1,height(A))+1):5:height(A);
        if i==4 && p==5, idx=height(A); end
        curves(p) = plot(ax,A.k,A.R_h,'LineStyle',styles{p},...
            'Marker',markers{p},'MarkerIndices',idx,'LineWidth',1.7,...
            'MarkerSize',10-1.35*(p-1),'Color',colors(p,:),...
            'MarkerFaceColor',colors(p,:),'DisplayName',sprintf('$N=%d$',grids(p)));
    end
    set(ax,'XLim',[-.03*last 1.03*last],'XTick',0:last);
    meshScale(ax,D);
    if mod(i,2)==0, ax.YTickLabel={}; end
    title(ax,headings{i},'Interpreter','latex','FontWeight','normal','FontSize',18);
end
xlabel(t,'Iteration $k$','Interpreter','latex','FontSize',18);
ylabel(t,'Residual $R_h^{(k)}$ (log scale)','Interpreter','latex','FontSize',18);
lg = legend(curves,'NumColumns',5,'Orientation','horizontal','Box','off',...
    'Interpreter','latex','FontSize',17);
lg.Layout.Tile = 'north';
saveFigure(f,fullfile(out,'mesh_history.pdf'));
end

function A = checkedHistory(A)
assert(~isempty(A) && all(A.repeat==1) && isequal(A.k,(0:height(A)-1)'));
assert(A.R_h(1)<=1+1e-12 && isequal(A.R_h<=1e-8,A.k==height(A)-1));
% A true zero is a hit but has no ordinate on a logarithmic scale.
A.R_h(A.R_h==0)=NaN;
end

function meshScale(ax,D)
lo = min(-8,2*floor(log10(min(D.R_h(D.R_h>0)))/2));
set(ax,'YLim',[.75*10^lo 1.45],'YTick',10.^(lo:2:0));
end

function meshPair(D,names,headings,grids,colors,out)
% Stagger marker positions on coincident histories, never the data.
methods = ["ADMM","SecADMM"];
styles = {'--','-'};
markers = {'o','s','^','d','v'};
ticks = [5 4 5 2];
f = canvas(990,580);
cleanFig = onCleanup(@()close(f));
t = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
key = gobjects(1,7);
for i=1:4
    ax = nexttile(t); style(ax);
    set(ax,'FontSize',18,'LineWidth',2.2,'YScale','log',...
        'YMinorTick','off','XTickLabelRotation',0);
    yline(ax,1e-8,':','Color',[.25 .25 .25],'LineWidth',2.2);
    last = 0;
    points = gobjects(5,2);
    for p=1:5
        for m=1:2
            A = D(D.model==names(i) & D.N==grids(p) & D.method==methods(m),:);
            R = checkedHistory(A);
            if m==1
                initial = R.R_h(1);
            else
                assert(abs(R.R_h(1)-initial)<1e-11*max(1,initial));
            end
            last = max(last,R.k(end));
            if m==1
                idx = p+1:10:height(R);
                face = 'white';
            else
                idx = min(p+1,height(R)):5:height(R);
                face = colors(p,:);
            end
            plot(ax,R.k,R.R_h,'LineStyle',styles{m},...
                'Color',colors(p,:),'LineWidth',2.2);
            points(p,m) = plot(ax,R.k(idx),R.R_h(idx),'LineStyle','none',...
                'Color',colors(p,:),'LineWidth',2.2,'Marker',markers{p},...
                'MarkerSize',9.5-.6*(p-1),'MarkerFaceColor',face);
        end
    end
    % Keep the open markers visible when finer grids coincide.
    uistack(points(:),'top');
    set(ax,'XLim',[-.025*last 1.03*last],'XTick',0:ticks(i):last);
    meshScale(ax,D);
    if mod(i,2)==0, ax.YTickLabel={}; end
    title(ax,headings{i},'Interpreter','latex','FontWeight','normal','FontSize',18);
end
for m=1:2
    key(m) = plot(ax,nan,nan,styles{m},'LineWidth',2.2,'Color',[.13 .13 .13],...
        'DisplayName',methods(m));
end
for p=1:5
    key(p+2) = plot(ax,nan,nan,'Marker',markers{p},'MarkerSize',8,'LineWidth',2.2,'LineStyle','none',...
        'Color',colors(p,:),'MarkerFaceColor',colors(p,:),'DisplayName',sprintf('$N=%d$',grids(p)));
end
xlabel(t,'Iteration $k$','Interpreter','latex','FontSize',18);
ylabel(t,'Residual $R_h^{(k)}$ (log scale)','Interpreter','latex','FontSize',18);
lg = legend(key,'NumColumns',7,'Orientation','horizontal','Box','off',...
    'Interpreter','latex','FontSize',17);
lg.Layout.Tile = 'north';
saveFigure(f,fullfile(out,'mesh_pair.pdf'));
end

function filmFigure(root,out)
base = fullfile(root,'analysis');
id = "SS_N256_S1000";
data = fullfile(root,id,'data');
R = readtable(fullfile(base,'statistics.csv'),'TextType','string');
R = R(R.run==id,:);
F = readtable(fullfile(base,'frames.csv'),'TextType','string');
F = F(F.run==id,:);
D = readtable(fullfile(base,'levels',id+".csv"));
assert(height(R)==1 && R.steps==1000 && R.N==256 && R.Ny==256 && R.delta==1e-8);
assert(isequal(D.step,(1:R.steps)') && all(D.R_h<=R.delta));
assert(all(D.certificate<=D.bound) && all(cummax(D.K)==D.K_running_max));
assert(isequal(F.step,[0;1;100;250;500;1000]) && all(abs(F.time-F.step*R.tau)<1e-12));
src = fopen(fullfile(data,'fields.bin'),'rb','ieee-le');
assert(src>=0,'Missing SS snapshot file.');
closer = onCleanup(@()fclose(src));
assert(strcmp(char(fread(src,7,'*char')'),'PFFLD01'));
assert(isequal(fread(src,2,'int32'),[R.N;R.Ny]));
U = cell(height(F),1);
% Physical angular frequencies in MATLAB's unshifted FFT ordering.
assert(mod(R.N,2)==0 && mod(R.Ny,2)==0);
qx = (2*pi/R.lx)*[0:R.N/2-1, -R.N/2:-1];
qy = (2*pi/R.ly)*[0:R.Ny/2-1, -R.Ny/2:-1]';
xi = sqrt(qx.^2 + qy.^2);
F.roughness = zeros(height(F),1);
F.spectral_length = zeros(height(F),1);
for j=1:height(F)
    assert(ftell(src)+12==F.offset(j) && fread(src,1,'int32')==F.step(j));
    assert(abs(fread(src,1,'double')-F.time(j))<1e-12);
    % C++ uses i*Ny+j. MATLAB's first index is y.
    u = fread(src,[R.Ny R.N],'double');
    assert(all(isfinite(u),'all') && abs(mean(u,'all')-F.mean(j))<1e-11);
    w = u-mean(u,'all');
    W = sqrt(mean(w.^2,'all'));
    % Parseval with FFT coefficients divided by the number of cells.
    P = abs(fft2(w)/numel(w)).^2;
    P(1,1) = 0;
    assert(abs(sum(P,'all')-W^2)<1e-12 && sum(xi.*P,'all')>0);
    F.roughness(j) = W;
    F.spectral_length(j) = 2*pi*sum(P,'all')/sum(xi.*P,'all');
    if j==1
        W0 = W;
    else
        assert(abs(W-D.roughness(F.step(j)))<1e-11);
        assert(abs(D.energy(F.step(j))-F.energy(j))<1e-10);
    end
    U{j} = u;
end
writetable(F,fullfile(out,'ss_frames.csv'));
f = canvas(1000,485);
cleanFig = onCleanup(@()close(f));
map = parula(256);
colormap(f,map);
cl = max(abs([F.minimum; F.maximum]));
cl = ceil(10*cl)/10;
for j=1:4
    m = j+2;
    ax = axes(f,'Units','pixels','Position',[15+(j-1)*224 236 212 212]);
    u = U{m};
    % A neutral underlay avoids bright seams between adjacent vector cells
    % in antialiased PDF viewers. It does not change the cell values.
    rectangle(ax,'Position',[0 0 R.lx R.ly],'FaceColor',map(129,:),'EdgeColor','none');
    hold(ax,'on');
    cellplot = pcolor(ax,linspace(0,R.lx,R.N+1),linspace(0,R.ly,R.Ny+1),...
        u([1:end end],[1:end end]));
    set(cellplot,'FaceColor','flat','EdgeColor','none');
    axis(ax,'image'); axis(ax,'off'); clim(ax,[-cl cl]);
    title(ax,sprintf('$t=%g$',F.time(m)),'Interpreter','latex',...
        'FontSize',19,'FontWeight','normal','Visible','on');
end
pos = ax.Position;
cb = colorbar(ax,'Units','pixels','Position',[913 236 16 212]);
cb.TickLabelInterpreter = 'latex'; cb.FontSize=16;
cb.Ticks = [-.6 -.3 0 .3 .6];
ax.Position = pos;
t = [0;D.time];
blue = [0 .36 .61]; green=[0 .48 .37]; orange=[.81 .31 .05];
for j=1:4
    ax = axes(f,'Units','pixels','Position',[54+(j-1)*247 62 182 121]);
    style(ax);
    switch j
        case 1
            E = [F.energy(1); D.energy];
            plot(ax,t,E,'Color',blue,'LineWidth',2);
            scatter(ax,t(1),E(1),36,blue,'filled');
            set(ax,'YScale','log','YLim',[3.5 330],'YTick',[5 10 25 100 250]);
            titleText = '$E_h$ (log scale)';
        case 2
            plot(ax,t,[W0; D.roughness],'Color',green,'LineWidth',2);
            set(ax,'YLim',[0 .23],'YTick',[0 .1 .2]);
            titleText = 'Roughness $W(t)$';
        case 3
            stairs(ax,D.time,D.K,'Color',blue,'LineWidth',1.75);
            stairs(ax,D.time,D.K_running_max,'--','Color',orange,'LineWidth',2);
            top = max(5,5*ceil(1.1*max(D.K)/5));
            set(ax,'YLim',[0 top]);
            legend(ax,{'$k_j$','$K_j$'},'Box','off','Orientation','horizontal',...
                'Location','east','Interpreter','latex','FontSize',14);
            titleText = 'Iteration counts';
        case 4
            drift = [0; D.mass_drift];
            assert(all(isfinite(drift) & drift>=0));
            if max(drift)>0
                exponent = floor(log10(max(drift)));
                titleText = sprintf('Mass drift ($\\times 10^{%d}$)',exponent);
                drift = drift/10^exponent;
            else
                titleText = 'Mass drift';
            end
            plot(ax,t,drift,'Color',green,'LineWidth',1.3);
            ylim(ax,[0 1.08*max(1,max(drift))]);
    end
    set(ax,'XLim',[-.16 10.16],'XTick',[0 2 4 6 8 10]);
    title(ax,titleText,'Interpreter','latex','FontSize',17,'FontWeight','normal');
    xlabel(ax,'$t$','Interpreter','latex','FontSize',17);
end
saveFigure(f,fullfile(out,'ss_evolution.pdf'));
end
