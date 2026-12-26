function plot_secadmm(dataDir, outputDir, selection)
% Rebuild the continuation and timing figures from measured values, with no solver calls.
%   addpath('experiment/matlab'); plot_secadmm
%   plot_secadmm('build/rebuilt','build/figures','all')
% Selection is 'continuation', 'trajectories', or 'all'.
root = fileparts(fileparts(mfilename('fullpath')));
figures = fullfile(root,'results','normalized','figures');
if nargin < 1 || isempty(dataDir)
    dataDir = figures;
end
if nargin < 2 || isempty(outputDir), outputDir = figures; end
if nargin < 3, selection = 'all'; end
selection = validatestring(selection,{'all','continuation','trajectories'});
if ~isfolder(outputDir), mkdir(outputDir); end
colors = [0 .36 .61; .81 .31 .05; 0 .48 .37];
if ismember(string(selection),["all","continuation"])
    frozen = fullfile(dataDir,'frozen');
    if ~isfolder(frozen), frozen = fullfile(root,'results','normalized','frozen'); end
    plotResiduals(frozen,colors,outputDir);
end
if ismember(string(selection),["all","trajectories"])
    plotSteps(fullfile(dataDir,'sweeps.csv'),colors,outputDir);
end
end

function [fig,t] = canvas(n,m,height)
fig = figure('Visible','off','Color','w','Units','pixels','Position',[50 50 950 height]);
t = tiledlayout(fig,n,m,'TileSpacing','compact','Padding','compact');
end

function ax = panel(t)
ax = nexttile(t);
hold(ax,'on');
set(ax,'Color','white','TickLabelInterpreter','latex','FontSize',14,...
    'Layer','top','LineWidth',1,'Box','on','TickDir','in','XMinorTick','off','YMinorTick','off');
end

function h = trace(ax,x,y,k,color,idx,name)
styles = {'-','--','-.'}; marks = {'o','s','^'};
h = plot(ax,x,y,'LineStyle',styles{k},'Marker',marks{k},'MarkerIndices',idx,...
    'LineWidth',1.5,'MarkerSize',8.5-1.55*(k-1),'MarkerFaceColor','none',...
    'Color',color,'DisplayName',name);
end

function finish(fig,handles,path)
lg = legend(handles,'Orientation','horizontal','Interpreter','latex',...
    'FontSize',15,'Box','off','NumColumns',numel(handles));
lg.Layout.Tile = 'north';
drawnow;
exportgraphics(fig,path,'ContentType','vector','BackgroundColor','white');
fprintf('Saved %s\n',path);
end

function plotResiduals(folder,colors,out)
models = ["SS" "NSS1" "NSS2" "PFC"];
labels = {'SS','NSS ($\beta=1$)','NSS ($\beta=2$)','PFC'};
meshes = [64 128 256]; levels = [2 50 100];
dat = cell(1,3);
for k=1:3
    file = fullfile(folder,sprintf('N%d',meshes(k)),'continuation.csv');
    dat{k} = readtable(file,'TextType','string');
    assert(height(dat{k})==396 && all(dat{k}.N==meshes(k)),'Wrong data in %s',file);
end
[fig,t] = canvas(4,3,767);
closeFig = onCleanup(@()close(fig));
handles = gobjects(1,3);
for i=1:4
    for j=1:3
        ax = panel(t);
        ax.YScale='log';
        patch(ax,[27 32 32 27],[1e-19 1e-19 2 2],[.929 .942 .957],...
            'EdgeColor','none','HandleVisibility','off');
        for k=1:3
            D = dat{k};
            R = D(D.model==models(i) & D.step==levels(j),:);
            assert(isequal(R.k,(0:32)') && all(R.R_h>0 & isfinite(R.R_h)));
            h = trace(ax,R.k,R.R_h,k,colors(k,:),1:4:33,sprintf('$N=%d$',meshes(k)));
            if i==1 && j==1, handles(k)=h; end
        end
        yline(ax,1e-8,'k:','HandleVisibility','off');
        set(ax,'XLim',[-1 33],'XTick',0:8:32,'YLim',[1e-19 2],'YTick',10.^(-16:4:0));
        if i==1
            title(ax,sprintf('Time step $j=%d$',levels(j)),'Interpreter','latex','FontWeight','normal');
        end
        if j==1
            ylabel(ax,labels{i},'Interpreter','latex','FontSize',14);
        else
            ax.YTickLabel = {};
        end
        if i~=4, ax.XTickLabel={}; end
    end
end
xlabel(t,'Iteration $k$','Interpreter','latex','FontSize',16);
ylabel(t,'Normalized residual $R_h^{(k)}$ (log scale)','Interpreter','latex','FontSize',16);
finish(fig,handles,fullfile(out,'continuation.pdf'));
end

function plotSteps(file,colors,out)
D=readtable(file,'TextType','string');
assert(height(D)==600,'Expected six 100-step histories.');
models=["SS" "NSS" "PFC"]; schemes=["BE" "BDF2"];
solvers = {'ADMM','SecADMM','PSD'};
[fig,t]=canvas(3,2,687);
closeFig = onCleanup(@()close(fig));
handles=gobjects(1,3);
for i=1:3
    for j=1:2
        ax=panel(t); set(ax,'FontSize',16,'LineWidth',1.9);
        R=D(D.model==models(i) & D.scheme==schemes(j),:);
        assert(isequal(R.step,(1:100)') && all(isfinite(R{:,solvers}),'all'));
        for k=1:3
            h=trace(ax,R.step,R.(solvers{k}),k,colors(k,:),1:10:100,solvers{k});
            h.LineWidth=2;
            if i==1 && j==1, handles(k)=h; end
        end
        cap=max(D{D.model==models(i),solvers},[],'all');
        set(ax,'XLim',[-1 102],'XTick',[1 25 50 75 100],'YLim',[0 5*ceil((cap+1)/5)]);
        if i~=3, ax.XTickLabel={}; end
        title(ax,sprintf('(%c) %s, %s','a'+2*(i-1)+j-1,models(i),schemes(j)),...
            'Interpreter','latex','FontSize',16,'FontWeight','normal');
    end
end
xlabel(t,'Time step $j$','Interpreter','latex','FontSize',16);
ylabel(t,'Iteration count $k_j$','Interpreter','latex','FontSize',16);
finish(fig,handles,fullfile(out,'trajectories.pdf'));
end
