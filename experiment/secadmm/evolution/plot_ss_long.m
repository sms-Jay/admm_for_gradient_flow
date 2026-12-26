function plot_ss_long(dataDir,times,out,selection)
% Rebuild the SS evolution, statistics and diagnostics from saved data only.
% From the project root:
%   addpath('experiment/secadmm/evolution'); plot_ss_long() % 512 x 512, T=1000
%   plot_ss_long('normalized256') % Earlier normalized run, T=500
%   plot_ss_long('absolute')   % Earlier absolute grid test
% Example on the short archive:
%   plot_ss_long('experiment/results/E15/SS_N256_S1000/data', ...
%                [0 .01 1 2.5 5 10],'experiment/build/ss_figures')
base=fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'results','E20');
if nargin<1 || isempty(dataDir), dataDir='normalized'; end
if strcmp(dataDir,'normalized') || strcmp(dataDir,'normalized512')
    dataDir=fullfile(base,'SS_N512_S100000_normalized','data');
elseif strcmp(dataDir,'normalized256')
    dataDir=fullfile(base,'SS_N256_S50000_normalized','data');
elseif strcmp(dataDir,'absolute')
    dataDir=fullfile(base,'SS_N256_S50000','data');
end
if nargin<4, selection='all'; end
selection=validatestring(selection,{'all','fields','statistics','diagnostics'});
cfg=readlines(fullfile(dataDir,'results.txt'));
assert(all(ismember(["model=SS","method=SECADMM","order=2","boundary=periodic",...
    "status=complete"],cfg)), 'Expected a complete SS trajectory.');
normalized=~any(startsWith(cfg,"absolute_tolerance="));
if normalized
    assert(any(cfg=="residual_representation=canonical_fourier_original_gradient") && ...
        ~any(startsWith(cfg,"stopping_residual=")) && value(cfg,"tolerance")==1e-8);
    delta=1e-8; subdir='analysis_normalized';
else
    assert(any(cfg=="stopping_residual=unscaled_projected_grid_gradient") && ...
        value(cfg,"absolute_tolerance")==1e-6);
    delta=1e-6; subdir='analysis';
end
n=value(cfg,"nx"); L=value(cfg,"lx");
steps=value(cfg,"steps"); dt=value(cfg,"final_time")/steps;
assert(ismember(n,[256 512]) && n==value(cfg,"ny") && value(cfg,"ly")==L && L==12.8 && dt==.01);
if n==512
    assert(normalized && steps==100000 && value(cfg,"max_iterations")==20000 && ...
        value(cfg,"seed")==2026 && value(cfg,"epsilon")==.03 && value(cfg,"amplitude")==.05 ...
        && value(cfg,"sigma")==.125 && value(cfg,"mobility")==1 && ...
        all(ismember(["initial=literature_random","regularity_safe=true","startup=backward_euler"],cfg)),...
        'Expected the 512 x 512 normalized SS run with T=1000.');
    subdir='analysis_N512';
    defaultTimes=[0 10 50 100 400 1000];
else
    defaultTimes=[0 10 50 100 250 500];
end
if nargin<2 || isempty(times), times=defaultTimes; end
assert(isvector(times) && numel(times)==6 && all(isfinite(times)) && all(diff(times)>0),...
    'Select six increasing times.');
if nargin<3 || isempty(out), out=fullfile(fileparts(fileparts(dataDir)),subdir); end
assert(mod(steps,100)==0 && steps>=200,'Expected whole blocks of 100 time steps.');
for name=["x","y"]
    x=readmatrix(fullfile(dataDir,"grid_"+name+".csv"));
    assert(numel(x)==n && max(abs(x(:)-((1:n)'-.5)*(L/n)))<1e-11,'Grid axis mismatch.');
end
D=readtable(fullfile(dataDir,'time_history.csv'),'TextType','string');
assert(isequal(D.step,(1:steps)') && all(D.accepted==1) && max(abs(D.time-dt*D.step))<1e-10);
if normalized
    A=readtable(fullfile(dataDir,'e11_steps.csv'),'TextType','string');
    assert(isequal(A.first_below,D.iterations) && isequal(D.common_iterations,D.iterations));
    r=D.R_h;
else
    A=readtable(fullfile(dataDir,'absolute_summary.csv'),'TextType','string');
    assert(all(A.absolute_tolerance==delta) && isequal(A.first_below_tolerance,D.iterations) ...
        && isequal(A.final_k,D.iterations));
    r=A.grid_residual;
end
assert(isequal(D.step,A.step) && all(A.accepted==1) && all(r>=0 & r<=delta));
clear A r
assert(all(isfinite([D.S D.W D.mass_error D.energy D.modified_energy D.iterations]),'all') ...
    && all(D.energy>0 & D.modified_energy>0 & D.mass_error>=0) && all(D.iterations>=0));
if ~isfolder(out), mkdir(out); end
if any(strcmp(selection,{'all','fields'}))
    U=readFields(dataDir,cfg,D,times,n,L,dt);
    evolution(U,times,L,out);
    clear U
end
if any(strcmp(selection,{'all','diagnostics'}))
    diagnostics(D,L,out);
end
if any(strcmp(selection,{'all','statistics'}))
    statistics(D,L,out);
end
end

function x=value(cfg,key)
s=cfg(startsWith(cfg,key+"="));
assert(isscalar(s),'Missing or nonunique parameter %s.',key);
x=str2double(extractAfter(s,'='));
assert(isfinite(x),'Invalid parameter %s.',key);
end

function U=readFields(folder,cfg,D,times,n,L,dt)
% C++ uses i*Ny+j. fread into [Ny,Nx] gives physical y along rows.
src=fopen(fullfile(folder,'fields.bin'),'rb','ieee-le');
assert(src>=0,'Missing SS fields.bin');
cleanup=onCleanup(@() fclose(src));
assert(strcmp(char(fread(src,7,'*char')'),'PFFLD01') && isequal(fread(src,2,'int32'),[n;n]));
schedule=str2double(split(extractAfter(cfg(startsWith(cfg,"snapshots=")),'='),','));
assert(all(isfinite(schedule)) && all(diff(schedule)>0),'Invalid requested snapshot times.');
U=cell(1,numel(times)); last=-1; frame=0;
h=L/n; epsm=value(cfg,"epsilon"); mu=value(cfg,"actual_initial_mean");
while true
    j=fread(src,1,'int32');
    if isempty(j), break; end
    t=fread(src,1,'double');
    frame=frame+1;
    assert(j>last && j<=height(D) && isscalar(t) && abs(j*dt-t)<1e-10 && ...
           frame<=numel(schedule) && abs(t-schedule(frame))<1e-10,...
           'Unexpected time in %s at frame %d.',fullfile(folder,'fields.bin'),frame);
    u=fread(src,[n n],'double');
    assert(numel(u)==n*n && all(isfinite(u),'all'),'Incomplete field at step %d.',j);
    last=j;
    if j>0
        % Check the periodic lifted slope, roughness and the physical energy.
        dx=(circshift(u,[0 -1])-u)/h; dy=(circshift(u,[-1 0])-u)/h;
        bx=circshift(dx,[0 1]); by=circshift(dy,[1 0]);
        g2=.5*(dx.^2+dy.^2+bx.^2+by.^2);
        W=sqrt(mean((u-mean(u,'all')).^2,'all'));
        S=sqrt(mean(g2,'all'));
        E=h^2*sum(.5*(epsm*(dx-bx+dy-by)/h).^2+.25*(g2-1).^2,'all');
        assert(abs(E-D.energy(j))<1e-9 && abs(W-D.W(j))<1e-10 && abs(S-D.S(j))<1e-10);
        assert(abs(abs(mean(u,'all')-mu)-D.mass_error(j))<1e-11);
    end
    ix=find(abs(t-times)<1e-10);
    if ~isempty(ix), U{ix}=u; end
end
for i=1:numel(times)
    assert(~isempty(U{i}),'Missing t=%g in %s. No nearest-frame substitution.',...
        times(i),fullfile(folder,'fields.bin'));
end
assert(last==height(D) && frame==numel(schedule),'Incomplete field sequence.');
end

function style(ax,pt)
hold(ax,'on');
set(ax,'TickLabelInterpreter','latex','FontSize',pt,'Color','w','Box','on',...
    'TickDir','in','LineWidth',1.05,'XMinorTick','off','YMinorTick','off','Layer','top');
end

function timeAxis(ax,first,last,logx,pt)
if logx
    set(ax,'XScale','log','XLim',[.92*first last*1.05]);
    powers=ceil(log10(first)):floor(log10(last));
    set(ax,'XTick',10.^powers,'XTickLabelRotation',0);
    xlabel(ax,'$t$ (log scale)','Interpreter','latex','FontSize',pt);
else
    set(ax,'XLim',[0 last]);
    xlabel(ax,'$t$','Interpreter','latex','FontSize',pt);
end
end

function evolution(U,times,L,out)
fig=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1060 740]);
cleanup=onCleanup(@() close(fig));
layout=tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
map=bone(256); colormap(fig,map);
% One symmetric range for all six fields. The vector polygons are the
% actual grid cells. Neither their values nor their positions are resampled.
cl=max(cellfun(@(u) max(abs(u),[],'all'),U));
assert(cl>0);
edges=linspace(0,L,size(U{1},1)+1);
for i=1:6
    ax=nexttile(layout);
    % The neutral underlay avoids white seams between vector quadrilaterals.
    rectangle(ax,'Position',[0 0 L L],'FaceColor',map(129,:),'EdgeColor','none');
    hold(ax,'on');
    q=pcolor(ax,edges,edges,U{i}([1:end end],[1:end end]));
    set(q,'FaceColor','flat','EdgeColor','none');
    axis(ax,'image'); axis(ax,'off'); clim(ax,[-cl cl]);
    title(ax,sprintf('$t=%g$',times(i)),'Interpreter','latex','Visible','on',...
        'FontSize',18,'FontWeight','normal');
end
cb=colorbar(ax); cb.Layout.Tile='east';
cb.TickLabelInterpreter='latex'; cb.FontSize=15;
savePDF(fig,out,'ss_long.pdf');
end

function statistics(D,L,out)
% Give each accepted level in the fitting interval equal weight in log space.
t=D.time;
if t(end)==1000
    fitMask=t>=10 & t<=400;
    assert(nnz(fitMask)==39001 && t(find(fitMask,1))==10 && t(find(fitMask,1,'last'))==400);
else
    % Preserve the fitting convention for the earlier 256-cell studies.
    fitMask=t>=t(end)/2;
end
assert(all(t>0 & D.W>0));
E=powerFit(t(fitMask),D.energy(fitMask),'physical_energy');
W=powerFit(t(fitMask),D.W(fitMask),'roughness');
fits=[E;W];
writetable(fits,fullfile(out,'ss_power_laws.csv'));
disp(fits);

fig=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1140 610]);
cleanup=onCleanup(@() close(fig));
layout=tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
blue=[0 .36 .61]; green=[0 .48 .37]; orange=[.81 .31 .05];
for i=1:6
    ax=nexttile(layout);
    style(ax,18); ax.LineWidth=2.3;
    switch i
        case 1
            plot(ax,t,D.energy,'Color',blue,'LineWidth',2.3);
            plot(ax,t,D.modified_energy,'--','Color',orange,'LineWidth',2.3);
            ax.YScale='log';
            ylim(ax,[.85*min(D.energy) 1.2*max(D.modified_energy)]);
            yticks(ax,[1 10 100]);
            shortLegend(ax,{'Physical','Modified'});
            label='Energy (log scale)';
        case 2
            plot(ax,t,D.W,'Color',green,'LineWidth',2.3);
            plot(ax,t,D.S,'--','Color',blue,'LineWidth',2.3);
            ylim(ax,[0 1.10*max([D.W;D.S])]);
            % Direct labels keep the early transient of the slope visible.
            text(ax,.50,.30,'$W$','Units','normalized','Interpreter','latex',...
                'FontSize',17,'Color',green,'HorizontalAlignment','center');
            text(ax,.50,.74,'$S$','Units','normalized','Interpreter','latex',...
                'FontSize',17,'Color',blue,'HorizontalAlignment','center');
            label='Roughness and RMS slope';
        case 3
            % mass_error in this driver denotes a difference of means.
            drift=L^2*D.mass_error;
            plot(ax,t,drift*1e13,'Color',blue,'LineWidth',2.3);
            ylim(ax,[0 1.08*max([drift*1e13;1])]);
            label='Mass drift ($\times 10^{-13}$)';
        case 4
            fitPanel(ax,t(fitMask),D.energy(fitMask),E,blue,-1/3);
            label='Physical energy (log scale)';
        case 5
            fitPanel(ax,t(fitMask),D.W(fitMask),W,green,1/3);
            label='Roughness $W$ (log scale)';
        case 6
            % One point per completed block, located at its last level.
            counts=reshape(D.iterations,100,[]);
            tb=t(100:100:end);
            if numel(tb)<=20, marker='o'; else, marker='none'; end
            plot(ax,tb,mean(counts,1),'-','Color',blue,'LineWidth',2.3,...
                'Marker',marker,'MarkerSize',4);
            plot(ax,tb,max(counts,[],1),'--','Color',orange,'LineWidth',2.3,...
                'Marker',marker,'MarkerSize',4);
            ylim(ax,[-.035 1.08]*max(1,max(counts,[],'all')));
            shortLegend(ax,{'Mean','Maximum'});
            label='Iterations per step';
    end
    if i<=2
        timeAxis(ax,t(1),t(end),true,17);
        if t(end)<1000
            xticks(ax,10.^(ceil(log10(t(1))):2:floor(log10(t(end)))));
        end
    elseif i==3
        timeAxis(ax,0,t(end),false,16);
    elseif i==6
        timeAxis(ax,tb(1),tb(end),true,16);
    end
    title(ax,label,'Interpreter','latex','FontSize',18,'FontWeight','normal');
end
savePDF(fig,out,'ss_statistics.pdf');
end

function fit=powerFit(t,y,name)
x=log(t); z=log(y);
p=polyfit(x,z,1);
r2=1-sum((z-polyval(p,x)).^2)/sum((z-mean(z)).^2);
fit=table(string(name),t(1),t(end),numel(t),exp(p(2)),p(1),r2,...
    'VariableNames',{'quantity','t_start','t_end','n','prefactor','exponent','R2_log'});
end

function fitPanel(ax,t,y,fit,color,pref)
% Only the dashed line is a regression. The reference is shifted vertically
% below the data so that two nearly equal exponents remain distinguishable.
ax.XScale='log'; ax.YScale='log';
plot(ax,t,y,'Color',color,'LineWidth',2.3);
ends=t([1,end]); trend=fit.prefactor*ends.^fit.exponent;
guide=.95*min(y./t.^pref)*ends.^pref;
reg=plot(ax,ends,trend,'--','Color',[.81 .31 .05],'LineWidth',2.3);
ref=plot(ax,ends,guide,'-.','Color',[.24 .26 .29],'LineWidth',2.3);
xlim(ax,[.985*ends(1) 1.015*ends(2)]);
ylim(ax,[.97*min(guide) 1.06*max([y(:);trend(:)])]);
if ends(1)==10 && ends(2)==400
    xticks(ax,[10 20 50 100 200 400]);
else
    xticks(ax,ends(2)*[.5 .6 .8 1]);
end
xticklabels(ax,compose('%g',xticks(ax))); xtickangle(ax,0);
xlabel(ax,'$t$ (log scale)','Interpreter','latex','FontSize',16);
if pref<0
    corner='northeast'; law='$t^{-1/3}$';
else
    corner='northwest'; law='$t^{1/3}$';
end
if ends(2)==500
    if pref<0, yticks(ax,1.2:.2:1.8); else, yticks(ax,.5:.1:.8); end
elseif ends(2)==400
    if pref<0, yticks(ax,[1.5 2 3 4 5]); else, yticks(ax,[.2 .3 .4 .5 .7]); end
end
yticklabels(ax,compose('%g',yticks(ax)));
lg=legend(ax,[reg ref],{sprintf('Fit $t^{%.3f}$',fit.exponent),law},...
    'Interpreter','latex','FontSize',17,'Box','off','Location',corner);
lg.ItemTokenSize=[24 11];
end

function shortLegend(ax,labels)
lg=legend(ax,labels,'Interpreter','latex','FontSize',17,'Box','off','Location','northeast');
lg.ItemTokenSize=[21 12];
end

function diagnostics(D,L,out)
fig=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1030 620]);
cleanup=onCleanup(@() close(fig));
tiled=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
blue=[0 .36 .61]; green=[0 .48 .37];
t=D.time;
for i=1:4
    ax=nexttile(tiled); style(ax,18); ax.LineWidth=2.3;
    switch i
        case 1
            plot(ax,t,D.modified_energy,'Color',blue,'LineWidth',2.3);
            ax.YScale='log';
            ylim(ax,[.85*min(D.modified_energy) 1.2*max(D.modified_energy)]);
            yticks(ax,10.^(ceil(log10(ax.YLim(1))):floor(log10(ax.YLim(2)))));
            label='Modified energy $\widetilde E_h$ (log scale)';
        case 2
            % The same absolute drift in two units. Both scales include zero.
            upper=max(D.mass_error)*1.05;
            if upper==0, upper=eps; end
            yyaxis(ax,'left');
            plot(ax,t,D.mass_error,'Color',green,'LineWidth',2.3);
            ylim(ax,[0 upper]); ax.YAxis(1).Color=green;
            ylabel(ax,'Mean','Interpreter','latex','FontSize',16);
            yyaxis(ax,'right');
            ylim(ax,[0 L^2*upper]); ax.YAxis(2).Color=green;
            ylabel(ax,'Mass','Interpreter','latex','FontSize',16);
            label='Absolute drift';
        case 3
            plot(ax,t,D.ell,'Color',blue,'LineWidth',2.3);
            ylabel(ax,'$W/S$','Interpreter','latex','FontSize',16);
            label='Roughness to slope ratio';
        case 4
            stairs(ax,t,D.iterations,'Color',blue,'LineWidth',2.3);
            plot(ax,t(1),D.iterations(1),'o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',5,'LineWidth',2.3);
            ylim(ax,[-.03 1.07]*max(1,max(D.iterations)));
            label='Iterations $k_j$';
    end
    timeAxis(ax,t(1),t(end),i==1,17);
    if i~=1, xticks(ax,linspace(0,t(end),6)); end
    if i==4, xlim(ax,[-.016 1.01]*t(end)); end
    title(ax,label,'Interpreter','latex','FontSize',18,'FontWeight','normal');
end
savePDF(fig,out,'ss_long_diagnostics.pdf');
end

function savePDF(fig,out,name)
drawnow;
exportgraphics(fig,fullfile(out,name),'ContentType','vector','BackgroundColor','white');
fprintf('Saved %s\n',fullfile(out,name));
end
