function plot_evolution_studies(root, selection, criterion)
% E15 figures from the audited CSV files and original cell-centered values.
% Run python experiment/secadmm/evolution/summarize.py --suite E15 first.
% Archived runs require an explicit 'absolute' third argument.
if nargin < 3, criterion = 'normalized'; end
criterion = validatestring(criterion,{'normalized','absolute'});
normalized = strcmp(criterion,'normalized');
if nargin < 1 || isempty(root)
    base = fullfile(fileparts(fileparts(mfilename('fullpath'))),'results');
    if normalized, base = fullfile(base,'normalized'); end
    root = fullfile(base,'E15');
end
if nargin < 2, selection = 'all'; end
selection = validatestring(selection,{'all','iterations','diagnostics','fields'});
out = fullfile(root,'analysis');
cases = readtable(fullfile(out,'statistics.csv'),'TextType','string');
blocks = readtable(fullfile(out,'blocks.csv'),'TextType','string');
frames = readtable(fullfile(out,'frames.csv'),'TextType','string');
if normalized
    delta = 1e-8;
    assert(ismember('max_R_h',cases.Properties.VariableNames) && all(cases.max_R_h<=delta),...
        'Expected the normalized E15 analysis.');
else
    delta = 1e-6;
    assert(~ismember('max_R_h',cases.Properties.VariableNames),'Expected the legacy grid test.');
end
assert(all(cases.delta==delta),'Unexpected stopping tolerance in the main trajectories.');
models = ["SS","NSS2","PFC"];
labels = ["SS","NSS ($\beta=2$)","PFC"];
traces = cell(1,3); periods = traces;
for m=1:3
    ix = find(cases.model==models(m) & cases.steps>=1000);
    assert(~isempty(ix),'Missing complete trajectory for %s',models(m));
    [~,longest] = max(cases.steps(ix));
    row = cases(ix(longest),:);
    D = readtable(fullfile(out,'levels',row.run+".csv"));
    B = blocks(blocks.run==row.run,:);
    assert(isequal(D.step,(1:row.steps)') && height(B)==ceil(row.steps/100));
    if normalized
        stopping = D.R_h;
    else
        stopping = D.grid_residual;
    end
    assert(all(stopping>=0 & stopping<=delta) && all(D.certificate<=D.bound));
    assert(all(isfinite(D.mass_drift) & D.mass_drift>=0) && ...
        all(abs(D.mass_drift-row.lx*row.ly*D.mean_drift)<=16*eps(D.mass_drift)),...
        'Inconsistent integrated mass drift.');
    traces{m} = D;
    periods{m} = B;
end
if ismember(string(selection),["all","iterations"])
    iterationPlot(traces,periods,labels,out);
end
if ismember(string(selection),["all","diagnostics"])
    diagnostics(traces,labels,out);
end
if ismember(string(selection),["all","fields"])
    % Compare physical fields over the same 1000-step window. The iteration
    % and diagnostic plots above include the extended NSS trajectory.
    for m = 1:3
        row = cases(cases.model==models(m) & cases.steps==1000,:);
        assert(height(row)==1,'Expected one 1000-step field record per model.');
        F = frames(frames.run==row.run,:);
        fields(root,out,row,F,labels(m));
    end
end
end

function [fig,t] = canvas(n,m,width,height)
fig = figure('Visible','off','Color','w','Units','pixels','Position',[50 50 width height]);
t = tiledlayout(fig,n,m,'TileSpacing','compact','Padding','compact');
end

function ax = panel(t)
ax = nexttile(t);
hold(ax,'on');
set(ax,'TickLabelInterpreter','latex','FontSize',14,'Layer','top','LineWidth',1,...
    'Color','white','Box','on','TickDir','in','XMinorTick','off','YMinorTick','off');
end

function writePDF(fig,out,name)
file = fullfile(out,name+".pdf");
drawnow;
exportgraphics(fig,file,'ContentType','vector','BackgroundColor','white');
fprintf('Saved %s\n',file);
end

function iterationPlot(traces,periods,labels,out)
[fig,t] = canvas(3,1,950,630);
cleanup = onCleanup(@() close(fig));
for m = 1:3
    D = traces{m}; B = periods{m};
    ax = panel(t);
    h1 = stairs(ax,D.step,D.K,'-','Color',[.16 .46 .66],'LineWidth',1.2);
    h2 = stairs(ax,D.step,D.K_running_max,'--','Color',[.81 .31 .05],'LineWidth',1.45);
    h3 = plot(ax,.5*(B.step_first+B.step_last),B.K_avg,'o','Color',[.02 .36 .23],...
        'MarkerFaceColor','w','LineWidth',1.5,'MarkerSize',7);
    % Separate the first few peaks from the vertical axis.
    L = height(D);
    top = max(D.K);
    dy = max(2,2*ceil(top/8));
    yt = [0:dy:top-.6*dy, top];
    set(ax,'XLim',[-.01*L 1.005*L],'XTick',[1,round((1:5)*L/5)],...
        'YLim',[-.45 top+max(.9,.28*dy)],'YTick',yt);
    ylabel(ax,labels(m),'Interpreter','latex','FontSize',15);
    if m==1
        lg = legend([h1 h2 h3],{'Iterations','Running maximum','Mean over 100 steps'},...
            'Interpreter','latex','FontSize',15,'Orientation','horizontal','Box','off');
        lg.Layout.Tile = 'north';
    end
end
xlabel(t,'Time level $j$','Interpreter','latex','FontSize',16);
ylabel(t,'Iteration count $k_j$','Interpreter','latex','FontSize',16);
writePDF(fig,out,"iterations");
end

function diagnostics(traces,labels,out)
[fig,t] = canvas(3,2,990,735);
cleanup = onCleanup(@() close(fig));
colors = [0 .36 .61; .81 .31 .05; 0 .48 .37];
for m = 1:3
    D = traces{m};
    for j = 1:2
        ax = panel(t);
        switch j
            case 1
                % Both values at level 1 are recorded. The modified energy at
                % level 1 provides the starting value for the BDF2 comparison.
                h(1) = plot(ax,D.time,D.energy,'-','LineWidth',1.7,'Color',colors(1,:));
                h(2) = plot(ax,D.time,D.modified_energy,'--','LineWidth',1.25,'Color',colors(2,:));
                ylabel(ax,labels(m),'Interpreter','latex','FontSize',14);
                heading = 'Free energy';
            case 2
                plot(ax,D.time,D.mass_drift,'-','LineWidth',1,'Color',colors(3,:));
                peak = max(D.mass_drift);
                if peak>0, ylim(ax,[0 1.08*peak]); end
                heading = 'Mass drift $|\langle u_j-u_0,1\rangle_h|$';
        end
        if m==1
            title(ax,heading,'Interpreter','latex','FontSize',15,'FontWeight','normal');
        end
        set(ax,'XLim',[0 max(D.time)]);
    end
end
lg = legend(h(1:2),{'Physical energy $E_h$','Modified energy $\widetilde E_h$'},...
    'Interpreter','latex','FontSize',15,'Orientation','horizontal','Box','off');
lg.Layout.Tile = 'north';
xlabel(t,'Physical time $t$','Interpreter','latex','FontSize',16);
writePDF(fig,out,"diagnostics");
end

function fields(root,out,row,F,label)
% The C++ offset i*Ny+j maps directly to the MATLAB [Ny,Nx] orientation.
path = fullfile(root,row.run,'data');
fid = fopen(fullfile(path,'fields.bin'),'rb','ieee-le');
assert(fid>=0,'Missing fields in %s',path);
closeFile = onCleanup(@() fclose(fid));
assert(strcmp(char(fread(fid,7,'*char')'),'PFFLD01'));
assert(isequal(fread(fid,2,'int32'),[row.N; row.Ny]));
assert(height(F)==6 && isequal(F.step,[0;1;floor(row.steps./[10;4;2]);row.steps]));
x = readmatrix(fullfile(path,'grid_x.csv'),'NumHeaderLines',1);
y = readmatrix(fullfile(path,'grid_y.csv'),'NumHeaderLines',1);
assert(max(abs(x-((1:row.N)'-.5)*row.lx/row.N))<1e-12);
assert(max(abs(y-((1:row.Ny)'-.5)*row.ly/row.Ny))<1e-12);
limits = [min(F.minimum) max(F.maximum)];
[fig,t] = canvas(2,3,1110,715);
cleanup = onCleanup(@() close(fig));
for j=1:height(F)
    assert(ftell(fid)+12==F.offset(j));
    assert(fread(fid,1,'int32')==F.step(j));
    assert(abs(fread(fid,1,'double')-F.time(j))<1e-12);
    u = fread(fid,[row.Ny,row.N],'double');
    assert(all(isfinite(u),'all') && abs(mean(u,'all')-F.mean(j))<1e-11);
    ax = panel(t);
    if row.model=="PFC"
        % Extend periodically by one cell before drawing filled contours.
        xv = [x(end)-row.lx;x;x(1)+row.lx];
        yv = [y(end)-row.ly;y;y(1)+row.ly];
        u = u([end 1:end 1],[end 1:end 1]);
        contourf(ax,xv,yv,u,linspace(limits(1),limits(2),65),'LineStyle','none');
        axis(ax,[0 row.lx 0 row.ly]); daspect(ax,[1 1 1]);
    else
        % Plot random data cell by cell, with no interpolation.
        face = pcolor(ax,linspace(0,row.lx,row.N+1),linspace(0,row.ly,row.Ny+1),...
            u([1:end end],[1:end end]));
        set(face,'FaceColor','flat','EdgeColor','none');
        axis(ax,'image');
    end
    clim(ax,limits); axis(ax,'off');
    title(ax,sprintf('$t=%g$',F.time(j)),'Interpreter','latex','FontSize',16,...
        'FontWeight','normal');
end
colormap(fig,parula(256));
scale = colorbar(ax); scale.Layout.Tile = 'east';
scale.TickLabelInterpreter='latex'; scale.FontSize=15;
fieldName = 'film height';
if row.model=="PFC", fieldName='density'; end
title(t,label+", "+fieldName+" $u_h$",'FontSize',16,'Interpreter','latex','FontWeight','normal');
writePDF(fig,out,"fields_"+row.model);
end
