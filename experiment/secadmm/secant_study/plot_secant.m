function plot_secant(dataDir,outputDir)
% Same-output comparison. Only iterations taken before acceptance are shown.
if nargin<1 || isempty(dataDir)
    dataDir=fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'results','normalized','E17');
end
if nargin<2 || isempty(outputDir), outputDir=fullfile(dataDir,'analysis'); end
if ~isfolder(outputDir), mkdir(outputDir); end
a=readtable(fullfile(dataDir,'oracle.csv'),'TextType','string');
a=a(a.active==1,:);
assert(all(a.reliable==1) && all(a.N==64));
r=a(a.model=="SS" & a.j==2,:);
assert(all(r.opt_error>r.cutoff) && isequal(r.k,(0:height(r)-1)'));
[fig,t]=canvas(1,2,890,286);
labels={'$s_{k-1}$','$s_k$','$s_{\rm opt}$'};
for q=1:2
    ax=panel(t,16);
    values=[r.old,r.secant,r.opt];
    if q==1
        ytext='Parameter $s$';
    else
        values=[r.old_ratio,r.sec_ratio,ones(height(r),1)];
        ytext='$\|E(s)\|_h/\|E(s_{\rm opt})\|_h$';
    end
    h=curves(ax,r.k,values,labels);
    ylabel(ax,ytext,'Interpreter','latex','FontSize',17);
    pad=.08*(max(values(:))-min(values(:)));
    set(ax,'XLim',[-.23,max(r.k)+.23],'XTick',0:max(r.k),...
        'YLim',[min(values(:))-pad,max(values(:))+pad]);
    xlabel(ax,'Iteration $k$','Interpreter','latex','FontSize',17);
end
saveVector(fig,h,fullfile(outputDir,'secant_compare.pdf'),17);
[fig,t]=canvas(4,3,950,840);
models=["SS","NSS1","NSS2","PFC"];
modelnames={'SS','NSS ($\beta=1$)','NSS ($\beta=2$)','PFC'};
levels=[2,50,100];
for m=1:4
    b=a(a.model==models(m),:);
    vals=[b.old;b.secant;b.opt];
    pad=.08*(max(vals)-min(vals));
    for i=1:3
        ax=panel(t,14);
        r=b(b.j==levels(i),:);
        if ~isempty(r)
            h=curves(ax,r.k,[r.old,r.secant,r.opt],labels);
            set(ax,'XLim',[-.25,max(r.k)+.25],'XTick',0:max(r.k),...
                   'YLim',[min(vals)-pad,max(vals)+pad]);
            if i==1
                ylabel(ax,modelnames{m},'Interpreter','latex','FontSize',15);
            else
                ax.YTickLabel={};
            end
        else
            set(ax,'XTick',[],'YTick',[]);
            text(ax,.5,.5,'Accepted at $k=0$','Units','normalized',...
                'Interpreter','latex','HorizontalAlignment','center','FontSize',14);
        end
        if m==1
            title(ax,sprintf('$j=%d$',levels(i)),...
                'Interpreter','latex','FontSize',16,'FontWeight','normal');
        end
    end
end
xlabel(t,'Iteration $k$','Interpreter','latex','FontSize',16);
ylabel(t,'Parameter $s$','Interpreter','latex','FontSize',16);
saveVector(fig,h,fullfile(outputDir,'secant_paths.pdf'),16);
end

function [fig,t]=canvas(n,m,w,h)
fig=figure('Visible','off','Units','pixels','Position',[50,50,w,h],'Color','white');
t=tiledlayout(fig,n,m,'Padding','compact','TileSpacing','compact');
end

function ax=panel(t,pt)
ax=nexttile(t);
hold(ax,'on');
set(ax,'Color','w','Box','on','TickLabelInterpreter','latex','FontSize',pt,...
    'TickDir','in','LineWidth',1,'Layer','top');
end

function h=curves(ax,x,A,names)
colors=[0 .36 .61;.81 .31 .05;0 .48 .37];
styles={'--','-','-.'};
markers={'o','s','^'};
sizes=[9,7,5];
h=gobjects(1,3);
for j=1:3
    h(j)=plot(ax,x,A(:,j),'Color',colors(j,:),'LineStyle',styles{j},...
        'Marker',markers{j},'MarkerSize',sizes(j),'MarkerFaceColor','none',...
        'LineWidth',1.4,'DisplayName',names{j});
end
end

function saveVector(fig,h,file,pt)
lg=legend(h,'Interpreter','latex','Orientation','horizontal',...
    'NumColumns',3,'Box','off','FontSize',pt);
lg.Layout.Tile='north';
drawnow;
exportgraphics(fig,file,'ContentType','vector','BackgroundColor','white');
close(fig);
fprintf('Saved %s\n',file);
end
