function plot_jcp_revision(target)
% Rebuild only the compact JCP panels and error table from archived runs.
% From experiment/: addpath('matlab'); plot_jcp_revision()
% Export only the seven iteration plots: plot_jcp_revision('iterations')
% Rebuild just the three-dimensional PFC diagnostics: plot_jcp_revision('pfc')
% Rebuild just the two-dimensional MBE diagnostics: plot_jcp_revision('mbe2d')
% Rebuild the 2D and 3D MBE diagnostic panels: plot_jcp_revision('mbe')
if nargin == 0, target = 'all'; end
target = validatestring(target,{'all','pfc','mbe','mbe2d','iterations'});
root = fileparts(fileparts(mfilename('fullpath')));
paper = fullfile(fileparts(root),'paper');
out = fullfile(paper,'figures','diagnostics');
if ~isfolder(out), mkdir(out); end
data = fullfile(root,'results');
if strcmp(target,'pfc')
    pfcDiagnostics(fullfile(data,'E7','3d_dual_bcc'),out);
    return
elseif strcmp(target,'mbe') || strcmp(target,'mbe2d')
    mbeDiagnostics(fullfile(data,'E3'),out);
    if strcmp(target,'mbe')
        nssDiagnostics(fullfile(data,'E4','E4_3d_NSS_results'),out);
    end
    return
end
increments(fullfile(data,'NSS_mesh','E9b_NSS_beta1_contraction'),out);
if strcmp(target,'iterations')
    plot_nss_mesh([],data,'jcp');
    plot_e10_relaxation_ablation(data,fullfile(paper,'figures','E10'));
else
    accuracy(root,fullfile(paper,'tables','accuracy_compact.tex'),out);
    coarsening(fullfile(data,'E3'),out);
end
mbeDiagnostics(fullfile(data,'E3'),out);
nssDiagnostics(fullfile(data,'E4','E4_3d_NSS_results'),out);
pfcDiagnostics(fullfile(data,'E7','3d_dual_bcc'),out);
end

function [fig,tiles] = canvas(rows,cols,width,height)
fig = figure('Visible','off','Color','white','Position',[100 100 width height]);
tiles = tiledlayout(fig,rows,cols,'Padding','compact','TileSpacing','compact');
end

function ax = panel(tiles,id,name,xtext,ytext)
ax = nexttile(tiles,id);
hold(ax,'on');
set(ax,'Color','white','TickLabelInterpreter','latex','FontSize',14, ...
    'Box','on','LineWidth',.95,'XLimitMethod','padded','YLimitMethod','padded');
title(ax,sprintf('(%c) %s','a'+id-1,name),'Interpreter','latex','FontWeight','normal');
xlabel(ax,xtext,'Interpreter','latex');
ylabel(ax,ytext,'Interpreter','latex');
end

function saveFigure(fig,out,name)
exportgraphics(fig,fullfile(out,name),'ContentType','vector','BackgroundColor','white');
fprintf('Saved %s\n',fullfile(out,name));
end

function increments(folder,out)
dr = readtable(fullfile(folder,'dr_history.csv'));
summary = readtable(fullfile(folder,'dr_summary.csv'));
n = [32,64,128,256,512];
assert(all(dr.beta==1 & dr.rho==1 & dr.dt==.004 & dr.epsilon_m==.02 & ...
    dr.sigma==1/8 & dr.L_F==9/8) && ~any(dr.roundoff_flag));
rho = dr.rho(1);
tau = dr.dt(1);
kappa = sqrt(tau/(6*(dr.epsilon_m(1)^2+dr.sigma(1)*tau)));
a = rho*kappa;
b = dr.L_F(1)/rho;
G = a+b+a*b;
assert(G>max([1,a^2,b^2]),'The interior DR branch is required here.');
q = [(a+b)/(1+a+b),(a+b)/(2*sqrt(G))];
[fig,tiles] = canvas(1,2,1000,350);
cleanup = onCleanup(@() close(fig));
ad = panel(tiles,1,'DR state increments','Iteration $k$','$D_k$ (log scale)');
aq = panel(tiles,2,'Successive increment ratios','Iteration $k$','$D_{k+1}/D_k$');
ad.YScale = 'log';
colors = [0 .36 .61; .81 .31 .05; 0 .48 .37; .50 .29 .61; .20 .20 .20];
markers = 'os^d+';
keys = gobjects(1,numel(n));
for i = 1:numel(n)
    p = dr(dr.N==n(i),:);
    K = summary.sweeps(summary.N==n(i));
    assert(isscalar(K) && isequal(p.iteration,(1:K-1)') && all(p.D_k>0));
    ratios = p.D_k(2:end)./p.D_k(1:end-1);
    assert(isnan(p.q_step(end)) && all(abs(ratios-p.q_step(1:end-1))<1e-14));
    opts = {'LineStyle','none','Marker',markers(i),'Color',colors(i,:), ...
        'MarkerSize',8-.65*(i-1),'LineWidth',1.05};
    keys(i) = plot(ad,p.iteration,p.D_k,opts{:},'DisplayName',sprintf('$N=%d$',n(i)));
    plot(aq,p.iteration(1:end-1),p.q_step(1:end-1),opts{:});
end
yticks(ad,10.^(-8:2:0));
lg = legend(keys,'Orientation','horizontal','NumColumns',numel(n), ...
    'Interpreter','latex','FontSize',13,'Box','off');
lg.Layout.Tile = 'south';
lines = [yline(aq,q(1),'--','LineWidth',1.4,'Color',[.15 .15 .15]), ...
    yline(aq,q(2),'-.','LineWidth',1.4,'Color',[.48 .48 .48])];
legend(aq,lines,{'Basic bound $q_1$','Refined bound $q_{\rm pw}$'}, ...
    'Interpreter','latex','FontSize',12,'Box','off','Location','southeast');
fprintf('NSS: %d increment ratios, q1=%.10g, qpw=%.10g\n',nnz(isfinite(dr.q_step)),q);
saveFigure(fig,out,'nss_increments.pdf');
end

function accuracy(root,tex,out)
folder = fullfile(root,'results','E1');
mbe = readtable(fullfile(folder,'E1_MBE_time_accuracy.csv'),'TextType','string');
pfc = readtable(fullfile(folder,'E1_accuracy.csv'),'TextType','string');
names = ["SS","NSS","PFC, $\epsilon=0.05$","PFC, $\epsilon=0.5$"];
models = ["SS","NSS","PFC"];
schemes = ["BE","BDF2"];
epsPfc = [.05,.5];
colors = [0 .447 .741;.85 .325 .098];
markers = 'os';
[fig,tiles] = canvas(2,2,965,570);
cleanup = onCleanup(@() close(fig));
keys = gobjects(1,4);
rows = strings(11,1);
for i = 1:4
    ax = panel(tiles,i,names(i),'Time step $\tau$ (log scale)','$L_h^2$ error (log scale)');
    ax.XScale = 'log';
    ax.YScale = 'log';
    for order = 1:2
        if i<=2
            t = sortrows(mbe(mbe.model==names(i) & mbe.order==order,:),'steps');
            assert(isequal(t.steps,[40;80;160;320]) && all(t.reference_tau==1/1280));
            err = [t.difference_l2,t.difference_linf];
            guide = abs(t.tau.^order-t.reference_tau.^order);
        else
            t = sortrows(pfc(pfc.model=="PFC" & pfc.order==order & ...
                pfc.epsilon==epsPfc(i-2),:),'steps');
            assert(isequal(t.steps,[32;64;128;256]));
            err = [t.error_l2,t.error_linf];
            guide = t.tau.^order;
        end
        assert(all(t.nx==512 & t.ny==512) && all(t.tau(1:end-1)==2*t.tau(2:end)));
        rates = log2(err(1:end-1,:)./err(2:end,:));
        assert(all(abs(rates-[t.p_l2(2:end),t.p_linf(2:end)])<1e-10,'all'));
        guide = guide*(err(end,1)/guide(end));
        color = colors(order,:);
        g = plot(ax,t.tau,guide,'Color',.72*color+.28,'LineWidth',1.25);
        p = plot(ax,t.tau,err(:,1),'LineStyle','none','Marker',markers(order), ...
            'MarkerFaceColor','w','MarkerSize',7,'LineWidth',1.4,'Color',color);
        if i==1, keys(2*order-1:2*order) = [p,g]; end
        rows(2*i-2+order) = tableRow(names(i),schemes(order),err);
    end
    ticks = flipud(t.tau);
    assert(all(round(1./ticks).*ticks==1));
    xticks(ax,ticks);
    xticklabels(ax,compose('$1/%d$',round(1./ticks)));
    xlim(ax,[min(t.tau)/1.2,max(t.tau)*1.2]);
    scales = ylim(ax);
    yticks(ax,10.^(ceil(log10(scales(1))):floor(log10(scales(2)))));
end
lg = legend(keys,{'BE','First-order guide','BDF2','Second-order guide'}, ...
    'Orientation','horizontal','Interpreter','latex','FontSize',13,'Box','off');
lg.Layout.Tile = 'south';
saveFigure(fig,out,'time_errors.pdf');
% These are the archived 200-step solutions used by plot_e1_spatial_accuracy.
grids = [32 64 128 256];
for i = 1:3
    err = nan(4,2);
    for g = 1:4
        if i==3 && grids(g)==256
            run = fullfile(root,'build','pfc_residual_probe','full_200_4e-8');
        else
            id = sprintf('E1_space_%s_%d_200',models(i),grids(g));
            run = fullfile(root,'archive','legacy_results_20261118','runs',id,'repeat_1');
        end
        s = phaseplot.read_history(fullfile(run,'time_history.csv'));
        assert(isequal(s.step,(1:200)') && all(s.accepted==1) && abs(s.time(end)-.01)<1e-14);
        err(g,:) = [s.error_l2(end),s.error_linf(end)];
    end
    rows(8+i) = tableRow(models(i),'BDF2',err);
end
rows(1) = "\multirow{8}{*}{Time}"+rows(1);
rows(9) = "\multirow{3}{*}{Space}"+rows(9);
fid = fopen(tex,'w');
assert(fid>0,'Cannot write the error table.');
closeFile = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n','% Generated by experiment/matlab/plot_jcp_revision.m', ...
    '\begin{tabular}{|c|l|c|r|r|r|r|}\hline', ...
    'Test & Model & Scheme & \(L_h^2\) error & Order & \(L_h^\infty\) error & Order \\ \hline');
for i = 1:numel(rows)
    if i==8 || i==11
        rule = "\hline";
    else
        rule = "\cline{2-7}";
    end
    fprintf(fid,'%s %s\n',rows(i),rule);
end
fprintf(fid,'%s\n','\end{tabular}');
end

function row = tableRow(model,scheme,errors)
assert(isequal(size(errors),[4,2]) && all(isfinite(errors) & errors>0,'all'));
rates = log2(errors(end-1,:)./errors(end,:));
row = " & "+model+" & "+scheme;
for m = 1:2
    v = errors(end,m);
    exponent = floor(log10(v));
    row = row + sprintf(' & \\(%.2f\\times10^{%d}\\) & %.3f',v/10^exponent,exponent,rates(m));
end
row = row+" \\";
end

function coarsening(folder,out)
models = ["SS","NSS"];
times = [10 50 100 1000];
[fig,tiles] = canvas(2,4,1160,580);
cleanup = onCleanup(@() close(fig));
colormap(fig,bone(256));
for i = 1:2
    file = dir(fullfile(folder,'E3_'+models(i)+'_results','**','fields.bin'));
    assert(isscalar(file),'Expected a unique snapshot file per model.');
    fields = readSnapshots(fullfile(file.folder,file.name));
    % Use the same symmetric limits as the six-frame plots, including t=0 and 400.
    radius = max(abs(fields.u),[],'all');
    for j = 1:numel(times)
        index = find(fields.time==times(j));
        assert(isscalar(index),'Missing or duplicate field.');
        ax = nexttile(tiles);
        imagesc(ax,fields.u(:,:,index),[-radius radius]);
        axis(ax,'image');
        set(ax,'YDir','normal','XTick',[],'YTick',[],'FontSize',17,'Box','off');
        if i==1
            title(ax,sprintf('$t=%d$',times(j)),'Interpreter','latex','FontWeight','normal');
        end
        if j==1, ylabel(ax,models(i),'Interpreter','latex'); end
        if j==4
            cb = colorbar(ax);
            cb.TickLabelInterpreter = 'latex';
            cb.FontSize = 15;
        end
    end
end
saveFigure(fig,out,'coarsening_2d.pdf');
end

function fields = readSnapshots(file)
fid = fopen(file,'r','ieee-le');
cleanup = onCleanup(@() fclose(fid));
assert(strcmp(char(fread(fid,7,'*char')'),'PFFLD01'));
dims = fread(fid,2,'int32');
assert(isequal(dims,[512;512]));
fields.time = zeros(1,6);
fields.u = zeros(dims(2),dims(1),6);
for i = 1:6
    step = fread(fid,1,'int32');
    fields.time(i) = fread(fid,1,'double');
    assert(abs(step*.01-fields.time(i))<1e-10);
    fields.u(:,:,i) = fread(fid,[dims(2) dims(1)],'double');
end
assert(isempty(fread(fid,1,'uint8')) && all(isfinite(fields.u),'all'));
end

function sweepPanel(tiles,id,name,j,k,color)
% Every plateau has its exact starting step. Only redundant vertices are removed.
assert(isequal(j,(1:numel(j))') && all(isfinite(k) & k>=0 & k==fix(k)));
keep = unique([1;find(diff(k)~=0)+1;numel(k)]);
assert(isequal(interp1(j(keep),k(keep),j,'previous'),k));
ax = panel(tiles,id,name,'Time step $j$ (log scale)','Iterations $k_j$');
ax.XScale = 'log';
stairs(ax,j(keep),k(keep),'Color',color,'LineWidth',1.45);
xlim(ax,[1 j(end)]); xticks(ax,10.^(0:floor(log10(j(end)))));
if numel(j)==30000
    % The isolated BE startup uses standard ADMM.
    plot(ax,1,k(1),'o','MarkerSize',5,'MarkerFaceColor','white', ...
        'Color',color,'LineWidth',1.3,'Clipping','off');
    xlim(ax,[.8 j(end)]);
    text(ax,2.7,k(1),'BE','Interpreter','latex','FontSize',13);
    ylim(ax,[3 26]); yticks(ax,[4 6 8 10 16 20 24]);
elseif max(k)<15
    ylim(ax,[8.7 11.3]); yticks(ax,9:11);
else
    ylim(ax,[12 30]); yticks(ax,13:4:29);
end
fprintf('%s: %d steps, %d sweeps, mean %.5f, range %d-%d\n', ...
    name,numel(k),sum(k),mean(k),min(k),max(k));
end

function mbeDiagnostics(folder,out)
models = ["SS","NSS"];
[fig,tiles] = canvas(2,3,1260,680);
cleanup = onCleanup(@() close(fig));
color = [0,.35,.67];
for i = 1:2
    model = models(i);
    file = dir(fullfile(folder,'E3_'+model+'_results','**','time_history.csv'));
    assert(isscalar(file),'Expected one complete time history for %s.',model);
    d = phaseplot.read_history(fullfile(file.folder,file.name));
    assert(isequal(d.step,(1:100000)') && all(d.accepted==1 & d.R_h<=1e-8) ...
        && all(abs(d.time-.01*d.step)<1e-10) && all(d.iterations==d.common_iterations));
    t = d.time;
    use = t>=10 & t<=400;
    late = d.iterations(t>=300);
    assert((i==1 && min(late)==20 && max(late)==22) || (i==2 && all(late==10)));
    assert(all(diff(d.modified_energy(2:end))<=0) && max(abs(d.mass_error))<2.1e-14);
    energy = d.energy;
    label = '$E_h$';
    if i==1
        assert(all(energy>0));
        energy = log(energy);
        label = '$E_h^{\rm phys}$ (log scale)';
    end
    e = polyfit(log(t(use)),energy(use),1);
    w = polyfit(log(t(use)),log(d.W(use)),1);
    fprintf('%s: raw energy slope %.9g, roughness exponent %.9g\n',model,e(1),w(1));
    for m = 1:2
        if m==1
            ax = panel(tiles,3*i-2,model+" energy",'Time $t$ (log scale)',label);
            values = d.energy;
            estimate = polyval(e,log(t(use)));
            key = sprintf('$a_E%+.2f\\log t$',e(1));
            if i==1
                ax.YScale = 'log';
                estimate = exp(estimate);
                key = sprintf('$C_E t^{%.3f}$',e(1));
            end
        else
            ax = panel(tiles,3*i-1,model+" roughness",'Time $t$ (log scale)','$W_h$ (log scale)');
            ax.YScale = 'log';
            values = d.W;
            estimate = exp(polyval(w,log(t(use))));
            key = sprintf('$C_W t^{%.3f}$',w(1));
        end
        ax.XScale = 'log';
        plot(ax,t,values,'Color',color,'LineWidth',1.6,'HandleVisibility','off');
        plot(ax,t(use),estimate,'--','Color',[.85 .25 .02], ...
            'LineWidth',2.25,'DisplayName',key);
        xlim(ax,[t(1) t(end)]); xticks(ax,10.^(-2:3));
        legend(ax,'Interpreter','latex','Location','northeast','Box','off','FontSize',13);
        if m==2, legend(ax,'Location','northwest'); end
    end
    sweepPanel(tiles,3*i,model+" iterations",d.step,d.iterations,color);
end
saveFigure(fig,out,'mbe_2d_diagnostics.pdf');
end

function nssDiagnostics(folder,out)
d = readtable(fullfile(folder,'diagnostics.csv'));
assert(isequal(d.step,(0:30000)') && all(d.accepted==1) && ...
    all(abs(d.time-.002*d.step)<1e-10) && d.iterations(2)==24 && ...
    all(d.iterations(d.time>=15)==4));
fit = d.time>=6 & d.time<=60;
t = d.time(fit);
e = polyfit(log(t),d.energy(fit),1);
w = polyfit(log(t),log(d.W(fit)),1);
fprintf('NSS: maximum mean drift %.10g, log energy slope %.10g, W exponent %.10g\n', ...
    max(abs(d.mean_drift)),e(1),w(1));
[fig,tiles] = canvas(1,3,1260,345);
cleanup = onCleanup(@() close(fig));
color = [0,.35,.67];
ax = panel(tiles,1,'Energy','Time $t$','Energy');
plot(ax,d.time,d.energy,'Color',color,'LineWidth',1.6,'DisplayName','$E_h$');
plot(ax,d.time,d.modified_energy,':','Color',[.63,.29,.11],'LineWidth',1.1, ...
    'DisplayName','$\widetilde E_h$');
plot(ax,t,polyval(e,log(t)),'k--','LineWidth',1.25, ...
    'DisplayName',sprintf('$a_E%+.2f\\log t$',e(1)));
legend(ax,'Interpreter','latex','Location','northeast','Box','off');
ax = panel(tiles,2,'Roughness','Time $t$ (log scale)','$W_h$ (log scale)');
ax.XScale = 'log'; ax.YScale = 'log';
use = d.time>0;
plot(ax,d.time(use),d.W(use),'Color',color,'LineWidth',1.6,'HandleVisibility','off');
plot(ax,t,exp(polyval(w,log(t))),'k--','LineWidth',1.25, ...
    'DisplayName',sprintf('$C_W t^{%.3f}$',w(1)));
xticks(ax,10.^(-3:2));
yticks(ax,10.^(-4:1));
legend(ax,'Interpreter','latex','Location','northwest','Box','off');
sweepPanel(tiles,3,'Iterations per time step',d.step(2:end),d.iterations(2:end),color);
saveFigure(fig,out,'nss_diagnostics.pdf');
end

function pfcDiagnostics(folder,out)
d = readtable(fullfile(folder,'diagnostics.csv'));
h = readtable(fullfile(folder,'inner_history.csv'));
assert(isequal(d.step,(0:1000)') && all(d.accepted==1));
assert(all(h.step==500 & h.time==250) && isequal(h.k,(0:17)') && h.accepted(end)==1);
use = d.step>=1;
j = d.step(use);
sweeps = d.iterations(use);
assert(all(isfinite(sweeps) & sweeps>=0 & sweeps==fix(sweeps)));
assert(sweeps(h.step(end))==h.k(end) && all(d.R_h(use)<=h.tolerance(end)));
% Check the reported range against every accepted step, excluding the initial field.
early = j<12;
assert(sweeps(11)>17 && min(sweeps(~early))==15 && max(sweeps(~early))==17, ...
    'Check the sweep range and the inset limits against the archived PFC run.');
fprintf('PFC: %d steps, %d sweeps, mean %.3f. Steps 12-1000: %d to %d sweeps.\n', ...
    numel(j),sum(sweeps),mean(sweeps),min(sweeps(~early)),max(sweeps(~early)));
fit = phaseplot.fit_residual_contraction(h.k,h.R_h);
fprintf('PFC: maximum mean drift %.10g, fitted q %.10g\n',max(abs(d.mass_drift)),fit.q);
[fig,tiles] = canvas(1,3,1260,345);
cleanup = onCleanup(@() close(fig));
color = [0,.35,.56];
ax = panel(tiles,1,'Modified energy','Time $t$','$\widetilde{E}_h$');
plot(ax,d.time(use),d.modified_energy(use),'Color',color,'LineWidth',1.6);
ax = panel(tiles,2,'ADMM-Search at $t=250$','Iteration $k$','$R_h^{(k)}$ (log scale)');
ax.YScale = 'log';
plot(ax,h.k,h.R_h,'o','MarkerSize',5,'Color',color,'MarkerFaceColor',color, ...
    'HandleVisibility','off');
plot(ax,h.k(fit.indices),fit.values,'k--','LineWidth',1.3, ...
    'DisplayName',sprintf('$q_{\\mathrm{obs}}=%.3f$',fit.q));
yline(ax,h.tolerance(end),':','Color',[.42 .42 .42],'LineWidth',1.15, ...
    'DisplayName','Tolerance');
legend(ax,'Interpreter','latex','Location','northeast','Box','off');
xticks(ax,0:4:16);
yticks(ax,10.^(-8:2:0));
ax = panel(tiles,3,'Iterations per time step','Time step $j$','Iterations $k_j$');
stairs(ax,j(~early),sweeps(~early),'Color',color,'LineWidth',1.5);
xlim(ax,[12 1000]); xticks(ax,[12 250 500 750 1000]);
ylim(ax,[14.7 17.45]); yticks(ax,15:17);
% The first eleven counts need a different vertical scale. Keep the inset
% over the empty upper right corner of the later history.
drawnow;
pos = getpixelposition(ax,true);
inset = axes('Parent',fig,'Units','pixels','Position', ...
    [pos(1)+.65*pos(3),pos(2)+.64*pos(4),.32*pos(3),.32*pos(4)]);
plot(inset,j(early),sweeps(early),'o-','Color',color,'LineWidth',1, ...
    'MarkerSize',3.5,'MarkerFaceColor','white');
set(inset,'Box','on','LineWidth',.8,'FontSize',15,'TickLabelInterpreter','latex', ...
    'XLim',[.5 11.5],'XTick',[1 6 11],'YLim',[14 57],'YTick',[18 35 53]);
saveFigure(fig,out,'pfc_diagnostics.pdf');
end
