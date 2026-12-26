function plot_tolerances(dataDir, outputDir)
% E14. Rebuild vector plots from verified normalized stopping histories.
% Run python experiment/secadmm/tolerance/analyze.py before calling this file.
if nargin < 1 || isempty(dataDir)
    dataDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'results','normalized','E14');
end
if nargin < 2 || isempty(outputDir), outputDir = fullfile(dataDir,'figures'); end
if ~isfolder(outputDir), mkdir(outputDir); end
hits = readtable(fullfile(dataDir,'summary','first_hits.csv'),'TextType','string');
histories = readtable(fullfile(dataDir,'summary','histories.csv'),'TextType','string');
assert(height(hits)==4*4*3*3*9 && all(ismember(hits.status,["reached","failure"])));
assert(all(isnan(hits.k)==(hits.status=="failure")));
models = ["SS","NSS1","NSS2","PFC"];
labels = {'SS','NSS ($\beta=1$)','NSS ($\beta=2$)','PFC'};
grids = [64,128,256,512];
levels = [2,50,100];
methods = ["ADMM","SecADMM","PSD"];
% The paper uses the common range for all 144 histories. The full version
% below keeps every attained threshold, including those outside this range.
common = min([11; hits.exponent(hits.status=="failure")])-1;
assert(common>=2 && all(hits.status(hits.exponent<=common)=="reached"));
for commonOnly=[true false]
if commonOnly
    maxExponent=common;
    [fig,t]=canvas(2,2,820,468);
    filename='tolerances_common.pdf';
else
    maxExponent=10;
    [fig,t]=canvas(2,2,950,660);
    filename='tolerances.pdf';
end
handles=gobjects(1,4);
for m=1:4
    ax=panel(t);
    if commonOnly, set(ax,'FontSize',17,'LineWidth',2.1,'XTickLabelRotation',0); end
    D=hits(hits.solver=="SecADMM" & hits.step==2 & hits.model==models(m) & ...
        hits.exponent<=maxExponent,:);
    for g=1:4
        R=D(D.N==grids(g),:);
        assert(isequal(R.exponent,(2:maxExponent)'));
        h=trace(ax,R.exponent,R.k,g,1:height(R),sprintf('$N=%d$',grids(g)));
        if commonOnly
            sizes=[13 9 6 3];
            set(h,'LineWidth',2.1,'MarkerSize',sizes(g));
        end
        if m==1, handles(g)=h; end
    end
    countAxes(ax,D.k,false);
    set(ax,'XLim',[1.75 maxExponent+.25],'XTick',2:maxExponent);
    title(ax,sprintf('(%c) %s','a'+m-1,labels{m}),'Interpreter','latex',...
        'FontWeight','normal','FontSize',16);
end
countLabels(t);
finish(fig,handles,fullfile(outputDir,filename),false);
end

% The same horizontal scale across grids makes early decay visible even
% when a fine-grid trajectory continues all the way to the iteration cap.
[fig,t]=canvas(4,3,1110,860);
handles=gobjects(1,4);
sec=histories(histories.solver=="SecADMM" & histories.k<=20,:);
positive=sec.R_h(sec.R_h>0 & isfinite(sec.R_h));
emin=floor(log10(min(positive))); emax=ceil(log10(max(positive)));
for m=1:4
    for j=1:3
        ax=panel(t);
        ax.YScale='log';
        for g=1:4
            R=sec(sec.model==models(m) & sec.step==levels(j) & sec.N==grids(g),:);
            R.R_h(R.R_h<=0 | ~isfinite(R.R_h))=NaN;
            idx=unique([1:3:height(R),height(R)]);
            h=trace(ax,R.k,R.R_h,g,idx,sprintf('$N=%d$',grids(g)));
            if m==1 && j==1, handles(g)=h; end
        end
        set(ax,'XLim',[-.6 20.6],'XTick',0:5:20,'YLim',10.^[emin,emax],...
            'YTick',10.^(4*ceil(emin/4):4:emax));
        if m==1
            title(ax,sprintf('$j=%d$',levels(j)),'Interpreter','latex','FontWeight','normal');
        end
        if j==1
            ylabel(ax,labels{m},'Interpreter','latex','FontSize',14);
        else
            ax.YTickLabel={};
        end
        if m<4, ax.XTickLabel={}; end
    end
end
xlabel(t,'Iteration $k$','Interpreter','latex','FontSize',16);
ylabel(t,'Normalized residual $R_h^{(k)}$ (log scale)',...
    'Interpreter','latex','FontSize',16);
finish(fig,handles,fullfile(outputDir,'residuals_mesh.pdf'),false);

% Supplementary plots compare solvers on exactly the same problems. Each
% page has four grids (rows) and three frozen time levels (columns).
for m=1:4
    [fig,t]=canvas(4,3,1110,860);
    handles=gobjects(1,3);
    for g=1:4
        for j=1:3
            ax=panel(t);
            D=hits(hits.model==models(m) & hits.N==grids(g) & hits.step==levels(j),:);
            failureRow=countAxes(ax,D.k,true);
            for a=1:3
                R=D(D.solver==methods(a),:);
                assert(isequal(R.exponent,(2:10)'));
                h=trace(ax,R.exponent,R.k,a,1:9,methods(a));
                if g==1 && j==1, handles(a)=h; end
                bad=R.status=="failure";
                if any(bad)
                    plot(ax,R.exponent(bad),failureRow*ones(nnz(bad),1),...
                        'LineStyle','none','Marker',h.Marker,'MarkerSize',h.MarkerSize,...
                        'Color',h.Color,'LineWidth',h.LineWidth,'HandleVisibility','off');
                end
            end
            axesLabels(ax,g,j,grids(g),levels(j));
        end
    end
    title(t,labels{m},'Interpreter','latex','FontSize',18,'FontWeight','normal');
    countLabels(t);
    finish(fig,handles,fullfile(outputDir,'tolerances_all.pdf'),m>1);

    [fig,t]=canvas(4,3,1110,860);
    D=histories(histories.model==models(m),:);
    positive=D.R_h(D.R_h>0 & isfinite(D.R_h));
    emin=floor(log10(min(positive))); emax=ceil(log10(max(positive)));
    for g=1:4
        for j=1:3
            ax=panel(t);
            group=D(D.N==grids(g) & D.step==levels(j),:);
            last=max(1,max(group.k));
            ax.YScale='log';
            for a=1:3
                R=group(group.solver==methods(a),:);
                assert(isequal(R.k,(0:height(R)-1)'));
                H=hits(hits.model==models(m) & hits.N==grids(g) & ...
                    hits.step==levels(j) & hits.solver==methods(a),:);
                for p=1:9
                    first=find(isfinite(R.R_h) & R.R_h<=H.delta(p),1);
                    assert((isempty(first) && isnan(H.k(p))) || isequal(first-1,H.k(p)));
                end
                R.R_h(R.R_h<=0 | ~isfinite(R.R_h))=NaN;
                idx=unique(round(linspace(1,height(R),min(7,height(R)))));
                h=trace(ax,R.k,R.R_h,a,idx,methods(a));
                if g==1 && j==1, handles(a)=h; end
            end
            set(ax,'YLim',10.^[emin,emax],'YTick',10.^(4*ceil(emin/4):4:emax),...
                'XLim',[-.02*last,1.03*last]);
            if j>1, ax.YTickLabel={}; end
            axesLabels(ax,g,j,grids(g),levels(j));
        end
    end
    title(t,labels{m},'Interpreter','latex','FontSize',18,'FontWeight','normal');
    xlabel(t,'Iteration $k$','Interpreter','latex','FontSize',16);
    ylabel(t,'Normalized residual $R_h^{(k)}$ (log scale)',...
        'Interpreter','latex','FontSize',16);
    finish(fig,handles,fullfile(outputDir,'residuals_all.pdf'),m>1);
end
end

function [fig,t]=canvas(n,m,width,height)
fig=figure('Visible','off','Color','w','Units','pixels','Position',[50 50 width height]);
t=tiledlayout(fig,n,m,'TileSpacing','compact','Padding','compact');
end

function ax=panel(t)
ax=nexttile(t);
hold(ax,'on');
set(ax,'Color','white','TickLabelInterpreter','latex','FontSize',14,...
    'Layer','top','LineWidth',1,'Box','on','TickDir','in','XMinorTick','off','YMinorTick','off');
end

function h=trace(ax,x,y,i,idx,name)
colors=[0 .36 .61; .81 .31 .05; 0 .48 .37; .44 .19 .64];
styles={'-','--','-.',':'};
markers={'o','s','^','d'};
sizes=[10,6.5,5,3];
h=plot(ax,x,y,'LineStyle',styles{i},'Marker',markers{i},'MarkerIndices',idx,...
    'LineWidth',1.4,'MarkerSize',sizes(i),'MarkerFaceColor','none',...
    'Color',colors(i,:),'DisplayName',name);
end

function failureRow=countAxes(ax,k,showFailures)
top=max([1;k(isfinite(k))]); spacing=max(1,ceil(top/5));
pad=.4*spacing;
failureRow=-spacing;
ticks=0:spacing:top;
lower=-pad;
if showFailures && any(isnan(k))
    lower=failureRow-pad;
    ticks=[failureRow,ticks];
    set(ax,'YTickLabel',[{'$\mathrm{F}$'},cellstr(string(ticks(2:end)))]);
    yline(ax,-.5*spacing,':','Color',[.4 .4 .4],'HandleVisibility','off');
end
set(ax,'XLim',[1.65,10.35],'XTick',2:10,'YLim',[lower,top+pad],'YTick',ticks);
end

function axesLabels(ax,g,j,n,step)
if g==1
    title(ax,sprintf('$j=%d$',step),'Interpreter','latex','FontSize',15,'FontWeight','normal');
end
if j==1
    ylabel(ax,sprintf('$N=%d$',n),'Interpreter','latex','FontSize',15);
end
end

function countLabels(t)
xlabel(t,'$\log_{10}(1/\delta)$','Interpreter','latex','FontSize',16);
ylabel(t,'Iterations to tolerance','Interpreter','latex','FontSize',16);
end

function finish(fig,handles,path,append)
lg=legend(handles,'Orientation','horizontal','Interpreter','latex',...
    'FontSize',15,'Box','off','NumColumns',numel(handles));
lg.Layout.Tile='north';
drawnow;
exportgraphics(fig,path,'ContentType','vector','BackgroundColor','white','Append',append);
close(fig);
fprintf('Saved %s\n',path);
end
