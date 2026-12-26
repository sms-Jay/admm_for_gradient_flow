function plot_stopping(folder)
% Normalized threshold study on the original 100-step smooth problems.
% Run experiment/secadmm/stopping/audit.py first.
if nargin<1 || isempty(folder)
    folder=fullfile(fileparts(fileparts(mfilename('fullpath'))),'results','normalized','stopping','analysis');
end
D=readtable(fullfile(folder,'statistics.csv'),'TextType','string','VariableNamingRule','preserve');
A=readtable(fullfile(folder,'levels.csv'),'TextType','string','VariableNamingRule','preserve');
assert(height(D)==90 && height(A)==9000);
assert(all(D.steps==100 & D.max_R_h<=D.delta) && all(A.R_h<=A.delta));
C=[0 .36 .61; .81 .31 .05; 0 .48 .37; .55 .26 .59];
histories(D,C,folder);
counts(A,C,folder);
end

function histories(D,C,folder)
grids=[64 128 256];
models=["SS" "NSS1" "NSS2" "PFC" "PFC" "PFC"];
tau=[.01 .004 .004 1/8 1/16 1/32];
labels={'SS','NSS ($\beta=1$)','NSS ($\beta=2$)',...
    'PFC ($\tau=1/8$)','PFC ($\tau=1/16$)','PFC ($\tau=1/32$)'};
f=figure('Visible','off','Color','w','Units','pixels','Position',[60 60 950 554]);
cleanup=onCleanup(@()close(f));
t=tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
handles=gobjects(1,3);
styles={'-o','--s','-.^'};
for i=1:6
    ax=nexttile(t); setup(ax);
    for g=1:3
        R=D(D.model==models(i) & D.N==grids(g) & D.tau==tau(i) & ismember(D.p,[4 6 8]),:);
        R=sortrows(R,'p');
        assert(isequal(R.p,[4;6;8]));
        h=plot(ax,R.p,R.K_max,styles{g},'Color',C(g,:),'LineWidth',1.7,...
            'MarkerSize',14-3.5*g,'DisplayName',sprintf('$N=%d$',grids(g)));
        if i==1, handles(g)=h; end
    end
    set(ax,'XTick',[4 6 8],'XLim',[3.55 8.45]);
    if i<=3
        top=max(D.K_max(D.model~="PFC" & ismember(D.p,[4 6 8])));
        spacing=max(1,ceil(top/4));
    else
        top=max(D.K_max(D.model=="PFC" & ismember(D.p,[4 6 8])));
        spacing=max(1,ceil(top/5));
    end
    set(ax,'YTick',0:spacing:top,'YLim',[0 top+.5*spacing]);
    if mod(i,3)~=1, ax.YTickLabel={}; end
    title(ax,labels{i},'Interpreter','latex','FontSize',16,'FontWeight','normal');
end
xlabel(t,'$\log_{10}(1/\delta)$','Interpreter','latex','FontSize',16);
ylabel(t,'Maximum iteration count $\max_j k_j$','Interpreter','latex','FontSize',16);
lg=legend(handles,'Orientation','horizontal','Interpreter','latex','Box','off','FontSize',16);
lg.Layout.Tile='north';
savepdf(f,folder,'histories.pdf');
end

function counts(A,C,folder)
f=figure('Visible','off','Color','w','Units','pixels','Position',[60 60 1000 325]);
cleanup=onCleanup(@()close(f));
t=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(t); setup(ax)
models=["SS","NSS1","NSS2","PFC"];
labels={'SS','NSS ($\beta=1$)','NSS ($\beta=2$)','PFC'};
styles={'-o','--s','-.^',':d'};
top=0;
for i=1:4
    K=zeros(1,6);
    for p=3:8
        B=A(A.("case")==models(i)+"_N64_p"+p,:);
        assert(isequal(B.step,(1:100)'));
        K(p-2)=mean(B.K);
    end
    top=max(top,max(K));
    plot(ax,3:8,K,styles{i},'Color',C(i,:),'MarkerFaceColor','w',...
        'LineWidth',1.9,'MarkerSize',8,'DisplayName',labels{i});
end
xlim(ax,[2.85 8.15]); xticks(ax,3:8); ylim(ax,[0 ceil(top)+.25]);
xlabel(ax,'$\log_{10}(1/\delta)$','Interpreter','latex');
ylabel(ax,'Mean iterations','Interpreter','latex');
legend(ax,'Interpreter','latex','Location','northwest','Box','off','FontSize',16);
ax=nexttile(t); setup(ax);
ax.YScale='log';
pvals=[3 6 8];
for i=1:3
    p=pvals(i);
    B=A(A.("case")=="PFC_N64_p"+p,:);
    first=find(B.K==0,1);
    z=B.initial_R_h;
    z(z<=0)=NaN;
    plot(ax,B.step,z,'LineStyle',styles{i}(1:end-1),'Color',C(i,:),'LineWidth',1.9);
    if ~isempty(first) && isfinite(z(first))
        plot(ax,B.step(first),z(first),'o','MarkerFaceColor','w','MarkerSize',9,...
            'Color',C(i,:),'LineWidth',1.8);
    end
    if isfinite(z(end))
        text(ax,97,1.6*z(end),sprintf('$\\delta=10^{-%d}$',p),...
            'Color',C(i,:),'HorizontalAlignment','right','VerticalAlignment','bottom',...
            'FontSize',16,'Interpreter','latex');
    end
end
xlim(ax,[0 100]); xticks(ax,0:20:100);
ylim(ax,[1e-9 1]); yticks(ax,10.^(-8:2:0));
xlabel(ax,'Time level $j$','Interpreter','latex');
ylabel(ax,'PFC initial $R_h^{(0)}$ (log scale)','Interpreter','latex');
savepdf(f,folder,'stopping.pdf');
end

function savepdf(f,folder,name)
drawnow
exportgraphics(f,fullfile(folder,name),'ContentType','vector','BackgroundColor','white');
fprintf('Saved %s\n',fullfile(folder,name));
end

function setup(ax)
hold(ax,'on');
set(ax,'Box','on','LineWidth',1.1,'FontSize',16,'TickLabelInterpreter','latex',...
    'XMinorTick','off','YMinorTick','off');
end
