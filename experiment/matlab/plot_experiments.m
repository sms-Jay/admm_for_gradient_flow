function plot_experiments(root, group, e3Model)
% Saved literature benchmarks. MATLAB R2026b. No solver is launched here.
% For group E3, optionally plot one model, SS or NSS.
root=char(root);
if nargin<2,group="";end
group=string(group);
assert(isscalar(group) && any(group==["","E3"]),'Plot group must be E3 or omitted.');
onlyE3=group=="E3";
if nargin<3,e3Model="";end
e3Model=string(e3Model);
assert(isscalar(e3Model) && (e3Model=="" || (onlyE3 && ismember(e3Model,["SS","NSS"]))), ...
    'A model selection is available for E3: SS or NSS.');
plottedGrowth=false;plottedCoarsening=false;
if ~onlyE3
    plottedGrowth=plot_completed_pfc_growth(root);
    plottedCoarsening=plot_completed_mbe_coarsening(root);
end
planFile=fullfile(root,'_shared','plan.csv');
if ~isfile(planFile),planFile=fullfile(root,'plan.csv');end
if ~isfile(planFile)
    if onlyE3,error('No experiment plan for E3 in %s.',root);end
    if ~plottedGrowth && ~plottedCoarsening
        error('No experiment plan or completed E4/E7 run in %s.',root);
    end
    return;
end
plan=readtable(planFile,'Delimiter',',','ReadVariableNames',true,'TextType','string');
if ~ismember('role',plan.Properties.VariableNames)
    if onlyE3,error('The E3 plotting task requires the current experiment plan: %s.',planFile);end
    plot_legacy_experiments(root); return;
end
textColumns=["id","study","role","benchmark","notes","model","method", ...
    "initial","source","mode","restart","rho_policy","cold","full_state", ...
    "capture","snapshots","replay_times","replay","reference","reference_scheme"];
for name=textColumns
    values=plan.(name);empty=ismissing(values);
    values=string(values);values(empty)="";plan.(name)=values;
end
for name=string(plan.Properties.VariableNames)
    if isstring(plan.(name)),plan.(name)(ismissing(plan.(name)))="";end
end
if onlyE3
    % E4 and E4extend are the historical plan tags for the 2-D trajectories.
    plan=plan(ismember(plan.study,["E4","E4extend"]),:);
    if e3Model~="",plan=plan(plan.model==e3Model,:);end
end
configurationColumns=plan.Properties.VariableNames;
fid=1;
if ~onlyE3
    fid=fopen(group_file(root,'_shared','results.txt'),'w','n','UTF-8');
    if fid<0, error('Cannot create result report.'); end
    cleanup=onCleanup(@()fclose(fid));
end
fprintf(fid,'Literature-based MBE/PFC report\nOriginal objective gradient, common FFT representation.\n');
fprintf(fid,'The CSV column R_h stores the normalized common optimality residual.\n');
fprintf(fid,'Wall time and process CPU time are separate. Search and residual FFTs are included.\n');
records=cell(height(plan),1);
plan.wall_seconds=nan(height(plan),1); plan.cpu_seconds=plan.wall_seconds;
plan.fft_count=plan.wall_seconds;plan.mean_iterations=plan.wall_seconds;
plan.total_iterations=plan.wall_seconds;
plan.completed_repeats=zeros(height(plan),1);
plan.error_l2=plan.wall_seconds;plan.error_linf=plan.wall_seconds;
plan.source_sha256=strings(height(plan),1);
for i=1:height(plan)
    wall=[];cpu=[];ffts=[];iterations=[];
    for r=1:plan.repeat(i)
        path=run_path(root,plan.id(i),r);
        info=read_report(fullfile(path,'results.txt'));
        if ~isfield(info,'status') || info.status~="complete", continue; end
        file=fullfile(path,'time_history.csv');if ~isfile(file),continue;end
        d=phaseplot.read_history(file,'TextType','string');
        expected=1;if plan.mode(i)=="evolution" || plan.mode(i)=="window",expected=plan.steps(i);end
        if isempty(d) || d.step(end)~=expected || ~all(d.accepted) || ~all(isfinite(d.R_h)) || any(d.R_h>plan.tolerance(i)*(1+1e-9))
            fprintf(fid,'Invalid/incomplete saved run %s repeat %d\n',plan.id(i),r);continue;
        end
        if plan.source_sha256(i)~="" && plan.source_sha256(i)~=info.source_sha256
            error('Different source fingerprints within repeated case %s',plan.id(i));
        end
        plan.source_sha256(i)=info.source_sha256;
        wall(end+1)=sum(d.solve_seconds); %#ok<AGROW>
        cpu(end+1)=sum(d.solve_cpu_seconds); %#ok<AGROW>
        ffts(end+1)=sum(d.forward_fft+d.inverse_fft); %#ok<AGROW>
        iterations(end+1)=sum(d.iterations); %#ok<AGROW>
        if isempty(records{i}),records{i}=d;end
    end
    plan.completed_repeats(i)=numel(wall);
    if isempty(wall),continue;end
    plan.wall_seconds(i)=median(wall);plan.cpu_seconds(i)=median(cpu);
    plan.fft_count(i)=median(ffts);plan.total_iterations(i)=median(iterations);
    plan.mean_iterations(i)=plan.total_iterations(i)/expected;
    d=records{i};
    fprintf(fid,'\n%s\nbenchmark=%s\nnotes=%s\n',plan.id(i),plan.benchmark(i),plan.notes(i));
    fprintf(fid,'N=%dx%d L=(%.12g,%.12g) order=%d tau=%.12g time=[%.12g,%.12g] epsilon=%.12g tolerance=%.3g rho=%.12g policy=%s\n', ...
        plan.nx(i),plan.ny(i),plan.lx(i),plan.ly(i),plan.order(i),plan.final_time(i)/plan.steps(i), ...
        plan.start_time(i),plan.start_time(i)+plan.final_time(i),plan.epsilon(i),plan.tolerance(i),plan.rho(i),plan.rho_policy(i));
    fprintf(fid,'completed_repeats=%d/%d median_wall_seconds=%.9g median_process_cpu_seconds=%.9g scalar_fft=%g mean_iterations=%.6g\n', ...
        numel(wall),plan.repeat(i),plan.wall_seconds(i),plan.cpu_seconds(i),plan.fft_count(i),plan.mean_iterations(i));
    fprintf(fid,'max_R_h=%.9e max_reconstruction_R_h=%.9e max_absolute_mass_drift=%.9e stop_reason=%s\n', ...
        max(d.R_h),max(d.reconstruction_R_h),max(d.mass_error)*plan.lx(i)*plan.ly(i),d.stop_reason(end));
    plan.error_l2(i)=d.error_l2(end);plan.error_linf(i)=d.error_linf(end);
    if plan.model(i)=="PFC" && plan.reference(i)~="" && ready_reference(plan,root,i)
        u=read_field_array(run_path(root,plan.id(i)),'final.bin',plan.nx(i)*plan.ny(i));
        v=read_field_array(run_path(root,plan.reference(i)),'final.bin',numel(u));
        plan.error_l2(i)=norm(u-v)*sqrt(plan.lx(i)*plan.ly(i)/numel(u));
        plan.error_linf(i)=max(abs(u-v));
    end
end
if onlyE3
    if ~any(isfinite(plan.wall_seconds))
        error('No completed E3 trajectory found in %s.',fullfile(root,'E3'));
    end
    physics(plan,records,root,fid);
    fprintf('Saved E3 figures: %s\n',fullfile(root,'E3'));
    return;
end
plot_smoke(plan,records,root,fid);
checks=[];
if any(startsWith(plan.study,"E1"))
    checks=accuracy(plan,root,fid);
    plot_e1_diagnostics(plan,root,fid);
end
inner_convergence(plan,root,fid);
plot_e6(plan,records,root,fid);
costs(plan,root,fid);
plot_ss_energy(plan,records,root,fid);
physics(plan,records,root,fid);
required=ismember(plan.study,["E1","E1reference","E1check"]) & plan.role~="reference_check";
validation=struct('required_cases',nnz(required), ...
    'completed_cases',nnz(required & isfinite(plan.wall_seconds)), ...
    'checks',checks,'status',"pending");
validation.source_fingerprints=cellstr(unique(plan.source_sha256(required & isfinite(plan.wall_seconds))));
validation.configuration=table2struct(plan(required,configurationColumns));
if validation.required_cases>0 && validation.completed_cases==validation.required_cases && ~isempty(checks)
    if all([checks.pass]) && numel(validation.source_fingerprints)==1,validation.status="passed";else,validation.status="needs_review";end
end
if any(required)
    f=fopen(group_file(root,'E1','E1_validation.json'),'w');
    fprintf(f,'%s\n',jsonencode(validation,PrettyPrint=true));fclose(f);
end
fprintf(fid,'\nE1 validation status=%s completed=%d/%d\n',validation.status,validation.completed_cases,validation.required_cases);
optional=plan.study=="E1solver_optional";
if any(optional)
    fprintf(fid,'Optional E1 PFC solver checks completed=%d/%d\n', ...
        nnz(optional & isfinite(plan.wall_seconds)),nnz(optional));
end
fprintf('Saved figures and results.txt: %s\n',root);
end

function plotted=plot_completed_mbe_coarsening(root)
groupDir=fullfile(root,'E4');
runDir=phaseplot.find_e4_run(groupDir);
plotted=runDir~="";
if plotted,plot_mbe_coarsening(runDir);end
smokeDir=fullfile(groupDir,'3d_nss_smoke');
info=read_report(fullfile(smokeDir,'results.txt'));
if isfield(info,'status') && info.status=="complete"
    plot_mbe_coarsening(smokeDir);
    plotted=true;
end
end

function plotted=plot_completed_pfc_growth(root)
cases=["3d","3d_dt025","3d_smoke"];
folders=["3d_dual_bcc","3d_dual_bcc_dt025","3d_smoke"];
plotted=false;
for i=1:numel(cases)
    if cases(i)=="3d_smoke" && plotted,continue;end
    runDir=fullfile(root,'E7',folders(i));
    info=read_report(fullfile(runDir,'results.txt'));
    if isfield(info,'status') && info.status=="complete"
        plot_pfc_growth(cases(i),runDir);
        plotted=true;
    end
end
end

function path=run_path(root,id,repeat)
if nargin<3,repeat=1;end
fallback=fullfile(root,'runs',id,"repeat_"+repeat);
imported="";
if repeat==1 && ismember(id,["E3_SS_T1000","E3_NSS_T1000"])
    returned=fullfile(root,'E3',erase(id,"_T1000")+"_results");
    for candidate=[returned,fullfile(returned,id,"repeat_"+repeat)]
        info=read_report(fullfile(candidate,'results.txt'));
        if isfield(info,'id') && info.id==id && isfield(info,'status') && info.status=="complete"
            imported=candidate;
            break;
        end
    end
end
roots=[fullfile(string(root),["E1","E2","E3","E4","E5","E6","E7","smoke"]),string(root)];
for runRoot=roots
    path=fullfile(runRoot,'runs',id,"repeat_"+repeat);
    if startsWith(id,"E1_")
        captured=path+"_fields";
        info=read_report(fullfile(captured,'results.txt'));
        if ~isempty(fieldnames(info)) && ( ...
                (isfield(info,'status') && info.status=="complete") || ~isfile(fullfile(path,'results.txt')))
            path=captured;
        end
    end
    if isfolder(path)
        if imported=="",return;end
        info=read_report(fullfile(path,'results.txt'));
        if isfield(info,'status') && info.status=="complete",return;end
    end
end
if imported~="",path=imported;else,path=fallback;end
end
function file=group_file(root,group,name)
directory=fullfile(root,group);
if ~isfolder(directory),mkdir(directory);end
file=fullfile(directory,name);
end
function info=read_report(file)
info=struct;if ~isfile(file),return;end
lines=splitlines(string(fileread(file)));
for line=lines'
    parts=regexp(char(line),'^([^=]+)=(.*)$','tokens','once');
    if ~isempty(parts),info.(matlab.lang.makeValidName(parts{1}))=string(parts{2});end
end
if isfield(info,'source_sha256')
    persistent aliases
    if isempty(aliases)
        file=fullfile(fileparts(fileparts(mfilename('fullpath'))),'source_fingerprint_aliases.json');
        aliases=jsondecode(fileread(file));
    end
    i=find(string({aliases.source_sha256})==info.source_sha256,1);
    if ~isempty(i),info.source_sha256=string(aliases(i).compatible_sha256);end
end
end
function yes=ready_reference(p,root,i)
file=fullfile(run_path(root,p.reference(i)),'results.txt');info=read_report(file);
yes=isfield(info,'status') && info.status=="complete" && isfile(fullfile(run_path(root,p.reference(i)),'final.bin'));
if yes
    if info.source_sha256~=p.source_sha256(i),error('Reference source fingerprint differs for %s',p.id(i));end
    names={'nx','ny','lx','ly','epsilon'};
    for k=1:numel(names)
        key=names{k};value=str2double(info.(key));expected=p.(key)(i);
        if abs(value-expected)>1e-12*max(1,abs(expected)),error('Reference discretization mismatch for %s',p.id(i));end
    end
end
end
function u=read_field_array(path,name,count)
file=fullfile(path,name);
f=fopen(file,'rb');if f<0,error('Missing field: %s',file);end
cleanup=onCleanup(@()fclose(f));u=fread(f,inf,'double');
if numel(u)~=count,error('Field size mismatch: %s',file);end
end
function [fig,t]=new_figure(rows,cols,caption)
fig=figure('Visible','off','Color','w','Position',[100 100 1200 max(420,400*rows)]);
t=tiledlayout(fig,rows,cols,'TileSpacing','compact','Padding','compact');
if nargin>=3,fig.UserData=caption;end
end
function style(ax)
set(ax,'FontSize',16,'LineWidth',1,'Box','on','Color','w', ...
    'XGrid','off','YGrid','off','XMinorGrid','off','YMinorGrid','off');
end
function [label,color,marker]=method_appearance(method)
names=["ADMM","ADMM_J","PSD"];
labels=["ADMM","ADMM-S","PSD"];
colors=[0 .447 .741; .85 .325 .098; .466 .674 .188];
markers='os^';
i=find(names==method,1);
label=labels(i);color=colors(i,:);marker=markers(i);
end
function properties=method_style(method,count)
[label,color,marker]=method_appearance(method);
indices=unique(round(linspace(1,count,min(count,32))));
properties={'DisplayName',label,'Color',color,'Marker',marker, ...
    'MarkerIndices',indices,'MarkerSize',5,'LineWidth',1.25};
end
function accuracy_axes(ax,heading,linf)
style(ax);
set(ax,'XScale','log','YScale','log','TickLabelInterpreter','latex');
hold(ax,'on');
title(ax,heading,'Interpreter','latex','FontSize',16,'FontWeight','normal');
xlabel(ax,'Time step $\tau$','Interpreter','latex','FontSize',16);
if linf, normLabel='$L_h^\infty$ error'; else, normLabel='$L_h^2$ error'; end
ylabel(ax,[normLabel ' (log scale)'],'Interpreter','latex','FontSize',16);
end
function accuracy_series(ax,tau,values,order,guide,guideLabel,dataLabel)
colors=[0 .447 .741; .85 .325 .098];
markers='os';
color=colors(order,:);
if ~isempty(guide)
    loglog(ax,tau,guide,'-','Color',.66*color+.34,'LineWidth',1.05, ...
        'DisplayName',guideLabel);
end
loglog(ax,tau,values,'LineStyle','none','Marker',markers(order), ...
    'Color',color,'MarkerFaceColor','w','LineWidth',1.35,'MarkerSize',7,'DisplayName',dataLabel);
ticks=union(ax.UserData,tau);
ax.UserData=ticks;
xticks(ax,ticks);xticklabels(ax,compose('%.7g',ticks));
xlim(ax,[ticks(1)/1.12,ticks(end)*1.12]);
end
function accuracy_legend(ax)
if ~isempty(ax.Children)
    ylim(ax,ylim(ax).*[1/1.12,1.12]);
    legend(ax,'Location','best','Interpreter','latex','FontSize',12,'Color','w','Box','on');
end
end
function save_pdf(fig,path,fid,append,raster)
if nargin<4,append=false;end
if nargin>=5 && raster
    exportgraphics(fig,path,'ContentType','image','Resolution',280,'Append',append);
else
    exportgraphics(fig,path,'ContentType','vector','Append',append);
end
if ~isempty(fig.UserData)
    [~,name,ext]=fileparts(path);
    fprintf(fid,'\nFigure %s%s: %s\n',name,ext,fig.UserData);
end
close(fig);
end
function checks=add_check(checks,name,value,threshold,fid)
item=struct('name',char(name),'value',value,'threshold',threshold,'pass',isfinite(value)&&isfinite(threshold)&&value<=threshold);
checks(end+1)=item;
fprintf(fid,'CHECK %s: value=%.10e threshold=%.10e pass=%d\n',name,value,threshold,item.pass);
end
function checks=accuracy(p,root,fid)
checks=struct('name',{},'value',{},'threshold',{},'pass',{});
rows=find(p.role=="temporal" & isfinite(p.error_l2) & isfinite(p.error_linf));
data=p(rows,{'id','model','epsilon','nx','ny','order','steps','final_time','error_l2','error_linf'});
data.tau=data.final_time./data.steps;
data.p_l2=nan(height(data),1);data.p_linf=data.p_l2;
groups=findgroups(data.model,data.epsilon,data.order);
for group=unique(groups).'
    ix=find(groups==group);
    [tau,sorter]=sort(data.tau(ix),'descend');ix=ix(sorter);
    e2=data.error_l2(ix);ei=data.error_linf(ix);
    for j=2:numel(ix)
        data.p_l2(ix(j))=log(e2(j-1)/e2(j))/log(tau(j-1)/tau(j));
        data.p_linf(ix(j))=log(ei(j-1)/ei(j))/log(tau(j-1)/tau(j));
    end
    if numel(ix)>=3
        last=ix(end);rate=data.p_l2(last);
        if data.model(last)=="PFC",rate=data.p_linf(last);end
        checks=add_check(checks,data.id(last)+" temporal-order deviation",abs(rate-data.order(last)),.25,fid);
    end
end
writetable(data,group_file(root,'E1','E1_accuracy.csv'));
plot_pfc_accuracy(data,root,fid);
plot_grid_reference_accuracy(p,root,fid);
for i=find(p.role=="inner_check" & isfinite(p.wall_seconds))'
    candidates=find(p.role=="temporal" & p.model==p.model(i) & p.order==p.order(i) & p.steps==p.steps(i) & p.nx==p.nx(i) & isfinite(p.wall_seconds),1);
    if isempty(candidates),continue;end
    j=candidates;value=field_difference(p,root,i,j);threshold=.05*p.error_l2(j);
    checks=add_check(checks,p.id(i)+" inner tolerance",value,threshold,fid);
end
for i=find(p.role=="spatial_check" & isfinite(p.wall_seconds))'
    j=find(p.role=="temporal" & p.model==p.model(i) & p.order==p.order(i) & p.steps==p.steps(i) & p.nx==p.nx(i)/2 & isfinite(p.wall_seconds),1);
    if isempty(j),continue;end
    value=field_difference(p,root,i,j);checks=add_check(checks,p.id(i)+" spatial influence",value,.1*p.error_l2(j),fid);
end
for i=find(p.role=="reference_check" & isfinite(p.wall_seconds))'
    mask=p.role=="temporal" & p.model=="PFC" & abs(p.epsilon-p.epsilon(i))<1e-12 & isfinite(p.error_linf);
    if ~any(mask)||~ready_reference(p,root,i),continue;end
    u=read_field_array(run_path(root,p.id(i)),'final.bin',p.nx(i)*p.ny(i));
    v=read_field_array(run_path(root,p.reference(i)),'final.bin',numel(u));
    checks=add_check(checks,p.id(i)+" reference refinement Linf",max(abs(u-v)),.01*min(p.error_linf(mask)),fid);
end
for i=find(p.role=="solver_check" & isfinite(p.wall_seconds))'
    j=find(p.role=="temporal" & p.model==p.model(i) & p.order==p.order(i) & p.steps==p.steps(i) & abs(p.epsilon-p.epsilon(i))<1e-12 & isfinite(p.wall_seconds),1);
    if isempty(j),continue;end
    value=field_difference(p,root,i,j);checks=add_check(checks,p.id(i)+" solver agreement",value,.05*p.error_l2(j),fid);
end
end
function plot_pfc_accuracy(data,root,fid)
pfc=data(data.model=="PFC",:);
if isempty(pfc),return;end
caption='Li-Qiao (2024) section 4.1. Published unforced initial state. Present CCFD/convex splitting differs from ETD. Same-grid BDF2 reference with BE startup and step-halving check, rather than published IFRK4 reference.';
[fig,t]=new_figure(2,2,caption);
for metric=1:2
    for epsilon=[.05,.5]
        ax=nexttile(t);
        accuracy_axes(ax,sprintf('PFC, $\\varepsilon=%g$, $T=2$',epsilon),metric==1);
        for order=1:2
            ix=find(abs(pfc.epsilon-epsilon)<1e-12 & pfc.order==order);
            if isempty(ix),continue;end
            [tau,sorter]=sort(pfc.tau(ix),'descend');ix=ix(sorter);
            values=pfc.error_l2(ix);
            if metric==1,values=pfc.error_linf(ix);end
            accuracy_series(ax,tau,values,order,values(end)*(tau/tau(end)).^order, ...
                sprintf('$\\mathcal{O}(\\tau^{%d})$',order),sprintf('Order %d',order));
        end
        accuracy_legend(ax);
    end
end
save_pdf(fig,group_file(root,'E1','E1_PFC_accuracy.pdf'),fid);
end
function plot_grid_reference_accuracy(p,root,fid)
orders=[1,2];
refMask=p.study=="E1time_plot" & p.role=="plot_reference" & isfinite(p.wall_seconds);
models=["SS","NSS"];
for model=models
    if ~all(ismember(orders,p.order(refMask & p.model==model))),return;end
end
caption=['Zhao-Zhang-Sun (2023), Example 4.1, and Liao-Song-Tang-Zhou (2021), section 5.1. ' ...
    'Fixed spatial grid with continuous forcing. Order 1 uses its own BE reference and order 2 uses its own BDF2 reference. ' ...
    'Solid guides show the expected finite-reference differences |tau^p - tau_ref^p|. Observed slopes are listed in the CSV.'];
[fig,t]=new_figure(2,2,caption);
out=table;
for model=models
    ax=[nexttile(t),nexttile(t)];
    for j=1:2
        accuracy_axes(ax(j),model,j==2);
    end
    for order=orders
        ref=find(refMask & p.model==model & p.order==order,1);
        cases=find(p.study=="E1" & p.role=="temporal" & p.model==model & p.order==order);
        if isempty(ref) || numel(cases)~=4 || any(~isfinite(p.wall_seconds(cases))),continue;end
        for name=["nx","ny","lx","ly","epsilon","mobility","beta","sigma","start_time","final_time", ...
                "order","initial","source","restart","source_sha256"]
            if ~isscalar(unique(p.(name)([cases;ref])))
                error('Inconsistent E1 grid reference for %s order %d: %s.',model,order,name);
            end
        end
        [tau,sorter]=sort(p.final_time(cases)./p.steps(cases),'descend');cases=cases(sorter);
        tauRef=p.final_time(ref)/p.steps(ref);
        if tauRef>=tau(end),error('E1 reference time step must be finer than all four plotted levels.');end
        n=p.nx(ref)*p.ny(ref);weight=sqrt(p.lx(ref)*p.ly(ref)/n);
        reference=read_field_array(run_path(root,p.id(ref)),'final.bin',n);
        errors=zeros(4,2);
        for k=1:4
            d=read_field_array(run_path(root,p.id(cases(k))),'final.bin',n)-reference;
            errors(k,:)=[weight*norm(d),max(abs(d))];
        end
        rates=[NaN,NaN;log(errors(1:3,:)./errors(2:4,:))./log(tau(1:3)./tau(2:4))];
        guide=tau.^order-tauRef^order;
        guideLabel=sprintf('$|\\tau^{%d}-\\tau_{\\mathrm{ref}}^{%d}|$',order,order);
        for j=1:2
            accuracy_series(ax(j),tau,errors(:,j),order,errors(1,j)*guide/guide(1),guideLabel, ...
                sprintf('Order %d, $N_{\\mathrm{ref}}=%d$',order,p.steps(ref)));
        end
        rows=p(cases,{'id','model','order','nx','ny','steps'});
        rows.tau=tau;rows.reference_id=repmat(p.id(ref),4,1);rows.reference_tau=repmat(tauRef,4,1);
        rows.difference_l2=errors(:,1);rows.difference_linf=errors(:,2);rows.p_l2=rates(:,1);rows.p_linf=rates(:,2);
        out=[out;rows]; %#ok<AGROW>
        fprintf(fid,'E1 %s order %d: %d-step grid reference, tau_ref=%.9g, last adjacent slopes L2=%.6f Linf=%.6f.\n', ...
            model,order,p.steps(ref),tauRef,rates(end,1),rates(end,2));
    end
    for j=1:2
        if isempty(ax(j).Children),set(ax(j),'Visible','off');else,accuracy_legend(ax(j));end
    end
end
if isempty(out),close(fig);return;end
save_pdf(fig,group_file(root,'E1','E1_MBE_time_accuracy.pdf'),fid);
writetable(out,group_file(root,'E1','E1_MBE_time_accuracy.csv'));
end
function value=field_difference(p,root,i,j)
u=reshape(read_field_array(run_path(root,p.id(i)),'final.bin',p.nx(i)*p.ny(i)),p.ny(i),p.nx(i));
v=reshape(read_field_array(run_path(root,p.id(j)),'final.bin',p.nx(j)*p.ny(j)),p.ny(j),p.nx(j));
if ~isequal(size(u),size(v))
    if p.nx(i)~=2*p.nx(j) || p.ny(i)~=2*p.ny(j),error('Unsupported spatial comparison.');end
    kx=[0:ceil(p.nx(i)/2)-1,-floor(p.nx(i)/2):-1];
    ky=[0:ceil(p.ny(i)/2)-1,-floor(p.ny(i)/2):-1]';
    phase=exp(1i*pi*(kx*(1/p.nx(j)-1/p.nx(i))+ky*(1/p.ny(j)-1/p.ny(i))));
    shifted=real(ifft2(fft2(u).*phase));u=shifted(1:2:end,1:2:end);
end
value=norm(u(:)-v(:))*sqrt(p.lx(j)*p.ly(j)/numel(v));
end
function fit=fit_rate(k,e)
fit=struct('q',NaN,'indices',[],'values',[]);
valid=isfinite(e)&e>0&isfinite(k);if nnz(valid)<12,return;end
first=find(valid,1);band=valid&e<=.1*e(first)&e>=max(1e-12,1e-6*e(first));
best=[];current=[];
for j=1:numel(e)
    if ~band(j),current=[];continue;end
    if isempty(current)||e(j)<=e(current(end)),current(end+1)=j;else,current=j;end %#ok<AGROW>
    if numel(current)>numel(best),best=current;end
end
if numel(best)<12||log10(e(best(1))/e(best(end)))<2,return;end
c=polyfit(k(best),log(e(best)),1);fit.q=exp(c(1));fit.indices=best;fit.values=exp(polyval(c,k(best)));
end
function inner_convergence(p,root,fid)
rows=find(p.role=="algebra" & isfinite(p.wall_seconds));
if ~isempty(rows)
    levels=unique(p.nx(rows));[fig,t]=new_figure(2,numel(levels),'Feng-Salgado-Wang-Wise (2017), section 6.1.1, p=4. Published target and initial guess. RHS from the present discrete operator. Observed rates are fitted separately for each method.');
    for metric=1:2
        for n=levels'
            ax=nexttile(t);hold(ax,'on');
            for i=rows(p.nx(rows)==n)'
                d=phaseplot.read_history(fullfile(run_path(root,p.id(i)),'iteration_history.csv'));
                x=d.k;y=d.error_linf;if metric==2,x=d.forward_fft+d.inverse_fft;y=d.R_h;end
                valid=isfinite(y)&y>0;
                props=method_style(p.method(i),nnz(valid));
                curve=semilogy(ax,x(valid),y(valid),props{:});
                if metric==2,curve.LineStyle='none';curve.MarkerIndices=1:nnz(valid);end
                if metric==1
                    fit=fit_rate(d.k,d.error_linf);
                    fprintf(fid,'FIT %s Linf q=%.10g; fixed relative band and longest monotone run, >=12 points, >=2 decades\n',p.id(i),fit.q);
                    if ~isempty(fit.indices)
                        semilogy(ax,d.k(fit.indices),fit.values,'-','LineWidth',1.25,'Color',curve.Color,'HandleVisibility','off');
                    end
                end
            end
            set(ax,'YScale','log');style(ax);title(ax,sprintf('SS, $p=4$, $N=%d$',n),'Interpreter','latex','FontWeight','normal');
            if metric==1
                xlabel(ax,'Iteration $k$','Interpreter','latex');ylabel(ax,'$L_h^\infty$ error (log scale)','Interpreter','latex');
            else
                xlabel(ax,'Cumulative scalar FFT');ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');
            end
            legend(ax,'Location','best','Interpreter','none');
        end
    end
    save_pdf(fig,group_file(root,'E2','E2_convergence.pdf'),fid);
    [fig,t]=new_figure(1,2,'Original objective gap evaluated on u. Weighted split-state error is a diagnostic. Theoretical factors require the metric specified in the applicable theorem. Raw signed objective gaps remain in the CSV.');
    gridStyles={'-','--',':'};
    for metric=1:2
        ax=nexttile(t);hold(ax,'on');
        for i=rows'
            d=phaseplot.read_history(fullfile(run_path(root,p.id(i)),'iteration_history.csv'));
            y=d.objective_gap;if metric==2,y=d.joint_error;end
            valid=isfinite(y)&y>0;
            props=method_style(p.method(i),nnz(valid));
            props{2}=sprintf('N=%d %s',p.nx(i),props{2});
            gridStyle=gridStyles{mod(find(levels==p.nx(i),1)-1,numel(gridStyles))+1};
            semilogy(ax,d.k(valid),y(valid),props{:},'LineStyle',gridStyle);
        end
        set(ax,'YScale','log');style(ax);xlabel(ax,'Iteration');
        if metric==1,ylabel(ax,'$J(u)-J(u^\ast)$ (log scale)','Interpreter','latex');else,ylabel(ax,'Weighted split-state error (log scale)');end
        legend(ax,'Location','best','Interpreter','none','FontSize',8);
    end
    save_pdf(fig,group_file(root,'E2','E2_state_diagnostics.pdf'),fid);
end
summarize_rho_scans(p,root,fid);
end
function plot_e6(p,records,root,fid)
selected=p.study=="E6" & p.role=="epsilon_evolution";
if ~any(selected),return;end
summary=sortrows(p(selected,{'id','epsilon','method','rho','steps','history_step','tolerance'}),{'epsilon','method'});
summary=renamevars(summary,'epsilon','epsilon_m');
count=height(summary);
summary.failed_step=nan(count,1);
summary.stop_reason=repmat("not_run",count,1);
metrics={'total_iterations','forward_fft','inverse_fft','fft_total','solve_seconds','max_R_h','final_R_h','observed_q'};
for name=metrics,summary.(name{1})=nan(count,1);end

for i=1:count
    path=run_path(root,summary.id(i));
    report=read_report(fullfile(path,'results.txt'));
    d=records{p.id==summary.id(i)};
    complete=~isempty(d);
    if ~complete
        timeFile=fullfile(path,'time_history.csv');
        if ~isfile(timeFile) && isempty(fieldnames(report)),continue;end
        summary.stop_reason(i)="incomplete";
        if isfield(report,'failed_step'),summary.failed_step(i)=str2double(report.failed_step);end
        if isfield(report,'stop_reason'),summary.stop_reason(i)=report.stop_reason;end
        if isfile(timeFile),d=phaseplot.read_history(timeFile,'TextType','string');end
    end
    if isempty(d),continue;end
    accepted=d.accepted==1;
    summary.final_R_h(i)=d.R_h(end);
    if any(accepted),summary.max_R_h(i)=max(d.R_h(accepted));end
    if ~complete,continue;end
    expected=summary.steps(i);
    values=[d.iterations,d.forward_fft,d.inverse_fft,d.solve_seconds];
    if ~isequal(d.step,(1:expected).') || ~all(isfinite(values) & values>=0,'all')
        summary.stop_reason(i)="invalid_history";
        continue;
    end
    summary.stop_reason(i)=d.stop_reason(end);
    totals=sum(values,1);
    summary.total_iterations(i)=totals(1);
    summary.forward_fft(i)=totals(2);
    summary.inverse_fft(i)=totals(3);
    summary.fft_total(i)=totals(2)+totals(3);
    summary.solve_seconds(i)=totals(4);

    file=fullfile(path,'iteration_history.csv');
    if isfile(file)
        h=phaseplot.read_history(file);
        h=h(h.step==summary.history_step(i),:);
        fit=phaseplot.fit_residual_contraction(h.k,h.R_h);
        summary.observed_q(i)=fit.q;
    end
end

output=removevars(summary,'steps');
output.method=replace(output.method,"ADMM_J","ADMM-S");
output.rho(output.method=="PSD")=NaN;
writetable(output,group_file(root,'E6','E6_summary.csv'));
caption=['Totals over the full SS trajectory. Solve time and scalar FFT counts include time-step assembly ' ...
    'and the inner solve. Partial and failed runs have no full-trajectory cost. ' ...
    'The observed factor q is exp(slope) from a least-squares fit of log(R_h) to k, using all finite positive ' ...
    'residuals with k >= 1 at the recorded midpoint.'];
body=repmat("--",count,6);
for i=1:count
    body(i,1:2)=[compose("%.2g",summary.epsilon_m(i)),output.method(i)];
    if isfinite(summary.total_iterations(i))
        body(i,3:5)=[compose("%d",summary.total_iterations(i)),compose("%d",summary.fft_total(i)), ...
            compose("%.4g",summary.solve_seconds(i))];
    end
    if isfinite(summary.observed_q(i)),body(i,6)=compose("$%.4f$",summary.observed_q(i));end
end
qLabel="$q$";
step=unique(summary.history_step);
if isscalar(step),qLabel=compose("$q$ (step $%d$)",step);end
labels=["$\varepsilon_m$","Solver","Iterations","Scalar FFTs","Wall time (s)",qLabel];
dividers=count-find(diff(summary.epsilon_m)~=0);
heading='SS sensitivity to $\varepsilon_m$';
steps=unique(summary.steps);
if isscalar(steps),heading=sprintf('SS sensitivity to $\\varepsilon_m$ over $%d$ time steps',steps);end
save_report_table(body,labels,[.07 .23 .40 .56 .73 .90],dividers, ...
    heading,caption,group_file(root,'E6','E6_summary.pdf'),fid);
end
function summarize_rho_scans(p,root,fid)
selected=p.role=="rho_scan" & p.model=="NSS" & p.mode=="evolution";
rows=find(selected & p.completed_repeats==p.repeat);
if isempty(rows),return;end
summary=p(rows,{'id','model','method','steps','final_time','history_step','rho','rho_reference','rho_ratio', ...
    'rho_policy','tolerance','completed_repeats','repeat','total_iterations','mean_iterations','fft_count','wall_seconds'});
summary=sortrows(summary,{'rho','method'});
count=height(summary);
summary.j=log2(summary.rho_ratio);
summary.observed_q=nan(count,1);
summary.valid_q_fits=zeros(count,1);
summary.q_fit_start_k=ones(count,1);
histories=cell(count,1);
body=strings(count,7);
for i=1:count
    factors=nan(summary.repeat(i),1);
    for repeat=1:summary.repeat(i)
        file=fullfile(run_path(root,summary.id(i),repeat),'iteration_history.csv');
        if ~isfile(file),continue;end
        d=phaseplot.read_history(file);
        d=d(d.step==summary.history_step(i),{'k','R_h'});
        fit=phaseplot.fit_residual_contraction(d.k,d.R_h);
        if isempty(histories{i}),histories{i}=d(fit.plot_indices,:);end
        factors(repeat)=fit.q;
    end
    summary.valid_q_fits(i)=nnz(isfinite(factors));
    summary.observed_q(i)=median(factors,'omitnan');
    qLabel="--";
    if isfinite(summary.observed_q(i)),qLabel=compose('$%.4f$',summary.observed_q(i));end
    method=method_appearance(summary.method(i));
    body(i,:)=[method,compose('$%.3g$',summary.j(i)),compose('$%.5g$',summary.rho(i)), ...
        compose('%.0f',summary.total_iterations(i)),compose('%.0f',summary.fft_count(i)), ...
        compose('%.4g',summary.wall_seconds(i)),qLabel];
end
output=summary;
output.method=replace(output.method,"ADMM_J","ADMM-S");
writetable(output,group_file(root,'E2','E2_rho.csv'));
labels=["Solver","$j$","$\rho$","Iterations","Scalar FFTs","Wall time (s)","$q$ ($k\geq1$)"];
columns=[.09,.24,.36,.50,.64,.79,.94];
dividers=count-find(summary.rho(1:end-1)~=summary.rho(2:end));
caption=['NSS uses one fixed rho=2^j rho_hat throughout each BDF2 trajectory. The table reports medians of ' ...
    'whole-trajectory totals. For each repetition, q is exp(slope) from a least-squares fit of log(R_h) ' ...
    'to k using all finite positive normalized residuals with k >= 1 at the recorded midpoint. ' ...
    'The q column reports the median of those fits.'];
heading='NSS penalty parameter comparison';
steps=unique(summary.steps);
if isscalar(steps),heading=sprintf('NSS penalty parameter comparison over $%d$ steps',steps);end
save_report_table(body,labels,columns,dividers,heading,caption,group_file(root,'E2','E2_rho.pdf'),fid);
plot_rho_residuals(summary,histories,root,fid);
for method=["ADMM","ADMM_J"]
    ix=rows(p.method(rows)==method);
    if isempty(ix),continue;end
    planned=nnz(selected & p.method==method);
    best=min(p.fft_count(ix));
    for i=ix(p.fft_count(ix)==best)'
        fprintf(fid,'RHO %s completed=%d/%d theoretical rho_hat=%.12g; lowest FFT among completed candidates: rho=%.12g ratio=%.6g FFT=%g\n', ...
            method_appearance(method),numel(ix),planned,p.rho_reference(i),p.rho(i),p.rho_ratio(i),best);
    end
end
end
function plot_rho_residuals(summary,histories,root,fid)
available=~cellfun(@isempty,histories);
if ~any(available),return;end
caption=['Normalized original-objective residual at the recorded midpoint of each full NSS trajectory. ' ...
    'Markers show all finite positive residuals, including k = 0, from the first available completed repetition.'];
[fig,t]=new_figure(1,2,caption);
methods=["ADMM","ADMM_J"];
[~,~,colorIndex]=unique(summary.rho);
palette=lines(max(colorIndex));
markers='os^dv';
panels=gobjects(1,2);
for m=1:numel(methods)
    ax=nexttile(t);panels(m)=ax;hold(ax,'on');
    ix=find(available & summary.method==methods(m));
    for i=ix'
        d=histories{i};
        label=sprintf('$j=%g$, $\\rho=%.4g$',summary.j(i),summary.rho(i));
        color=palette(colorIndex(i),:);
        marker=markers(1+mod(colorIndex(i)-1,numel(markers)));
        semilogy(ax,d.k,d.R_h,'Color',color,'DisplayName',label,'LineStyle','none', ...
            'Marker',marker,'MarkerSize',3.5,'MarkerFaceColor',color);
    end
    tol=unique(summary.tolerance(ix));
    if isscalar(tol),yline(ax,tol,':','Color',[.5 .5 .5],'HandleVisibility','off');end
    set(ax,'YScale','log','TickLabelInterpreter','latex');style(ax);
    xlabel(ax,'Iteration $k$','Interpreter','latex');
    ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');
    title(ax,method_appearance(methods(m)),'Interpreter','latex','FontWeight','normal');
    if ~isempty(ix),legend(ax,'Location','northeast','Interpreter','latex');end
end
limits=vertcat(panels.YLim);
linkaxes(panels,'y');
ylim(panels(1),[min(limits(:,1)),max(limits(:,2))]);
step=unique(summary.history_step(available));
if isscalar(step)
    title(t,sprintf('NSS residual convergence at step $%d$',step), ...
        'Interpreter','latex','FontWeight','normal');
end
save_pdf(fig,group_file(root,'E2','E2_rho_residuals_discrete.pdf'),fid);
end
function costs(p,root,fid)
rows=find(ismember(p.role,["window","replay"]) & isfinite(p.wall_seconds));if isempty(rows),return;end
columns={'id','model','order','method','steps','tolerance','completed_repeats','repeat', ...
    'total_iterations','mean_iterations','fft_count','wall_seconds','cpu_seconds'};
windows=rows(p.role(rows)=="window");
if ~isempty(windows)
    output=p(windows,columns);
    output.method=replace(output.method,"ADMM_J","ADMM-S");
    writetable(output,group_file(root,'E2','E2_cost.csv'));
    write_cost_table_pdf(p,windows,root,fid);
end
for i=rows'
    fprintf(fid,'COST %s repeats=%d/%d iterations=%g FFT=%g wall=%.9g CPU=%.9g\n', ...
        p.id(i),p.completed_repeats(i),p.repeat(i),p.total_iterations(i),p.fft_count(i),p.wall_seconds(i),p.cpu_seconds(i));
    if p.completed_repeats(i)<3,fprintf(fid,'Timing comparison incomplete: fewer than three repetitions.\n');end
    if ~isfile(fullfile(run_path(root,p.id(i)),'final.bin')),continue;end
    peers=rows(p.model(rows)==p.model(i) & p.order(rows)==p.order(i) & p.role(rows)==p.role(i));
    for j=peers(peers>i)'
        if isfile(fullfile(run_path(root,p.id(j)),'final.bin'))
            value=field_difference(p,root,i,j);
            fprintf(fid,'ENDPOINT %s / %s L2 difference=%.10e\n',p.id(i),p.id(j),value);
        end
    end
    if p.role(i)=="window"
        j=find(p.role=="cost_accuracy_check" & p.model==p.model(i) & p.order==p.order(i) & p.method=="ADMM" & isfinite(p.wall_seconds),1);
        if ~isempty(j),fprintf(fid,'COST tolerance refinement %s / %s L2 difference=%.10e\n',p.id(i),p.id(j),field_difference(p,root,i,j));end
    end
end
replays=rows(p.role(rows)=="replay");
if isempty(replays),return;end
writetable(p(replays,[{'role'},columns]),group_file(root,'E3','E3_cost.csv'));
[fig,t]=new_figure(1,3,'Common original-objective residual versus measured cumulative scalar FFT on frozen intermediate histories.');
found=false;
for model=["SS","NSS","PFC"]
    ax=nexttile(t);hold(ax,'on');
    ix=replays(p.model(replays)==model);
    for i=ix'
        file=fullfile(run_path(root,p.id(i)),'iteration_history.csv');if ~isfile(file),continue;end
        d=phaseplot.read_history(file);valid=isfinite(d.R_h)&d.R_h>0;
        props=method_style(p.method(i),nnz(valid));
        curve=semilogy(ax,d.forward_fft(valid)+d.inverse_fft(valid),d.R_h(valid),props{:});
        curve.LineStyle='none';curve.MarkerIndices=1:nnz(valid);found=true;
    end
    set(ax,'YScale','log');style(ax);title(ax,model);xlabel(ax,'Cumulative scalar FFT');ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');
    if ~isempty(ax.Children),legend(ax,'Location','best','Interpreter','none');end
end
if found,save_pdf(fig,group_file(root,'E3','E3_residual_fft.pdf'),fid);else,close(fig);end
end
function write_cost_table_pdf(p,rows,root,fid)
methods=["ADMM","ADMM_J","PSD"];
settings=unique(p(rows,{'model','order'}),'rows','stable');
selected=zeros(0,numel(methods));
for g=1:height(settings)
    ix=rows(p.model(rows)==settings.model(g) & p.order(rows)==settings.order(g));
    [present,indices]=ismember(methods,p.method(ix));
    if ~all(present),continue;end
    ix=ix(indices);
    if any(p.completed_repeats(ix)~=p.repeat(ix)),continue;end
    selected(end+1,:)=ix(:).'; %#ok<AGROW>
end
if isempty(selected),return;end
selected=reshape(selected.',[],1);
count=numel(selected);
steps=unique(p.steps(selected));
heading='Solver cost comparison';
if isscalar(steps),heading=sprintf('Solver cost over %d steps',steps);end
columns=[.055,.16,.31,.57,.76,.935];
labels=["Model","Order","Solver","Iterations","Scalar FFTs","Wall time (s)"];
body=strings(count,numel(labels));
for r=1:count
    i=selected(r);
    method=method_appearance(p.method(i));
    body(r,:)=[p.model(i),string(p.order(i)),method, ...
        compose('%.0f',p.total_iterations(i)),compose('%.0f',p.fft_count(i)),compose('%.4g',p.wall_seconds(i))];
end
caption=['Physical initial states are shared across solvers. The table reports the median of total inner ' ...
    'iterations, scalar FFTs and solve wall time across the completed repetitions.'];
save_report_table(body,labels,columns,3:3:count-1,heading,caption,group_file(root,'E2','E2_cost.pdf'),fid);
end
function save_report_table(body,labels,columns,dividers,heading,caption,pdf,fid)
count=size(body,1);
fig=figure('Visible','off','Color','w','Position',[100 100 1100 175+35*count]);
fig.UserData=caption;
ax=axes('Parent',fig,'Position',[.06 .07 .88 .84]);
xlim(ax,[0,1]);ylim(ax,[0,count+2.8]);axis(ax,'off');
text(ax,.5,count+2.65,heading,'HorizontalAlignment','center','Interpreter','latex','FontSize',19);
for j=1:numel(columns)
    text(ax,columns(j),count+1.4,labels(j),'HorizontalAlignment','center','Interpreter','latex','FontSize',14);
end
for r=1:count
    for j=1:numel(columns)
        text(ax,columns(j),count-r+.5,body(r,j), ...
            'HorizontalAlignment','center','Interpreter','latex','FontSize',14);
    end
end
rules=[0,count+.95,count+1.85];
for y=rules
    line(ax,[0,1],[y,y],'Color',[.2,.2,.2],'LineWidth',1);
end
for y=dividers(:)'
    line(ax,[0,1],[y,y],'Color',[.75,.75,.75],'LineWidth',.6);
end
save_pdf(fig,pdf,fid);
end
function plot_e1_diagnostics(p,root,fid)
temporal=find(p.study=="E1" & p.role=="temporal");
groups=findgroups(p.model(temporal),p.epsilon(temporal),p.order(temporal));
finestRuns=false(height(p),1);
for group=unique(groups).'
    candidates=temporal(groups==group);
    [~,finest]=max(p.steps(candidates));
    finestRuns(candidates(finest))=true;
end
rows=find(finestRuns & p.capture=="true" & isfinite(p.wall_seconds));
fieldsRoot=group_file(root,'E1','E1_fields');
convergenceRoot=group_file(root,'E1','E1_ADMM_convergence');
for i=rows'
    path=run_path(root,p.id(i));
    tau=p.final_time(i)/p.steps(i);
    if isfile(fullfile(path,'fields.bin'))
        fields=read_fields(path);
        times=str2double(split(p.snapshots(i),','))';
        if numel(fields.time)==6 && numel(times)==6 && all(abs(fields.time-times)<1e-6*tau)
            if p.model(i)=="PFC"
                limit=[min(fields.u(:)),max(fields.u(:))];
                if limit(1)==limit(2),limit=limit+[-1,1]*eps(max(1,abs(limit(1))));end
            else
                radius=max(eps,max(abs(fields.u(:))));limit=[-radius,radius];
            end
            heading=sprintf('%s, order %d, $\\tau=%g$',p.model(i),p.order(i),tau);
            caption=sprintf('Six saved numerical fields from %s.',p.id(i));
            if ~isfolder(fieldsRoot),mkdir(fieldsRoot);end
            pdf=fullfile(fieldsRoot,p.id(i)+".pdf");
            save_field_page(pdf,fid,false,fields,[p.lx(i),p.ly(i)],limit,heading,caption);
        else
            fprintf(fid,'E1 snapshots pending or incompatible for %s\n',p.id(i));
        end
    end
    file=fullfile(path,'iteration_history.csv');
    if p.method(i)~="ADMM" || p.history_step(i)<1 || ~isfile(file),continue;end
    d=phaseplot.read_history(file);
    d=d(d.step==p.history_step(i),:);
    fit=phaseplot.fit_residual_contraction(d.k,d.R_h);
    if isempty(fit.plot_indices),continue;end
    time=p.start_time(i)+p.history_step(i)*tau;
    caption=sprintf(['Normalized original-objective residual for %s at step %d (t=%g). ' ...
        'The markers include k = 0. The fit uses all finite positive residuals with k >= 1.'], ...
        p.id(i),p.history_step(i),time);
    [fig,t]=new_figure(1,1,caption);
    ax=nexttile(t);
    [label,color,marker]=method_appearance("ADMM");
    semilogy(ax,d.k(fit.plot_indices),d.R_h(fit.plot_indices),'DisplayName',label,'Color',color, ...
        'LineStyle','none','Marker',marker,'MarkerFaceColor',color,'MarkerSize',4);
    hold(ax,'on');
    yline(ax,p.tolerance(i),':','Color',[.5 .5 .5],'HandleVisibility','off');
    if ~isempty(fit.values)
        semilogy(ax,d.k(fit.indices),fit.values,'k--','DisplayName',sprintf('$q=%.4f$',fit.q));
        legend(ax,'Location','best','Interpreter','latex');
    end
    set(ax,'TickLabelInterpreter','latex');style(ax);
    xlabel(ax,'ADMM iteration $k$','Interpreter','latex');
    ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');
    title(ax,sprintf('%s, step $%d$, $t=%g$',p.model(i),p.history_step(i),time), ...
        'Interpreter','latex','FontWeight','normal');
    if ~isfolder(convergenceRoot),mkdir(convergenceRoot);end
    save_pdf(fig,fullfile(convergenceRoot,p.id(i)+".pdf"),fid);
    fprintf(fid,'E1 ADMM %s step=%d t=%.10g q_fit_start_k=1 fitted_residual_q=%.10g\n', ...
        p.id(i),p.history_step(i),time,fit.q);
end
end
function fields=read_fields(path)
f=fopen(fullfile(path,'fields.bin'),'rb');if f<0,error('Missing snapshots.');end
cleanup=onCleanup(@()fclose(f));magic=char(fread(f,7,'*char')');if ~strcmp(magic,'PFFLD01'),error('Invalid field header.');end
fields.nx=fread(f,1,'int32');fields.ny=fread(f,1,'int32');fields.time=[];fields.u=zeros(fields.ny,fields.nx,0);
while true
    step=fread(f,1,'int32');if isempty(step),break;end
    time=fread(f,1,'double');u=fread(f,fields.nx*fields.ny,'double');if numel(u)~=fields.nx*fields.ny,error('Truncated snapshot.');end
    fields.time(end+1)=time;fields.u(:,:,end+1)=reshape(u,fields.ny,fields.nx); %#ok<AGROW>
end
end
function save_field_page(pdf,fid,append,fields,domain,limit,heading,caption)
layoutRows=ceil(numel(fields.time)/3);layoutCols=ceil(numel(fields.time)/layoutRows);
[fig,t]=new_figure(layoutRows,layoutCols,caption);
x=((0:fields.nx-1)+.5)*domain(1)/fields.nx;
y=((0:fields.ny-1)+.5)*domain(2)/fields.ny;
for j=1:numel(fields.time)
    ax=nexttile(t);phaseplot.field_panel(ax,x,y,fields.u(:,:,j),limit);
    title(ax,sprintf('$t=%g$',fields.time(j)),'Interpreter','latex','FontSize',14);
end
scale=colorbar(ax);scale.Layout.Tile='east';scale.TickLabelInterpreter='latex';
title(t,heading,'Interpreter','latex','FontWeight','normal');
colormap(fig,bone(256));
save_pdf(fig,pdf,fid,append,true);
end
function plot_ss_energy(p,records,root,fid)
rows=find(p.role=="window" & p.model=="SS" & p.method=="ADMM_J" & isfinite(p.wall_seconds));
[orders,permutation]=sort(p.order(rows));
if ~isequal(orders,[1;2]),return;end
runs=records(rows(permutation));
if ~isequal(runs{1}.time,runs{2}.time)
    fprintf(fid,'SS energy and roughness comparison requires matching saved time grids.\n');
    return;
end

columns={'energy','W','modified_energy'};
files={'E2_SS_energy.pdf','E2_SS_roughness.pdf','E2_SS_modified_energy.pdf'};
titles={'SS discrete energy','SS roughness','SS BDF2 modified energy'};
labels={'Discrete energy $E_h$ (log scale)','Roughness $W_h$ (log scale)', ...
    'Modified energy $\widetilde{E}_h$ (log scale)'};
captions={'Original discrete energy from the first completed E2 SS ADMM-S run of each order. The t^(-1/3) reference is anchored to the BDF2 endpoint.', ...
    'Roughness W_h from the first completed E2 SS ADMM-S run of each order. The t^(1/3) reference is anchored to the BDF2 endpoint.', ...
    'Saved BDF2 modified energy from the first completed E2 SS ADMM-S run, including its backward Euler startup step.'};
schemes={'First order (BE)','Second order (BDF2)'};
colors=[0 .447 .741; .85 .325 .098];
markers='os';
powers=[-1/3,1/3];
guides={'$t^{-1/3}$ reference','$t^{1/3}$ reference'};
for metric=1:numel(columns)
    [fig,tiles]=new_figure(1,1,captions{metric});
    fig.Position(3:4)=[800 520];
    ax=nexttile(tiles);hold(ax,'on');style(ax);
    set(ax,'YScale','log','TickLabelInterpreter','latex');
    selectedOrders=2;
    if metric<=numel(powers)
        set(ax,'XScale','log');
        selectedOrders=1:2;
    end
    for order=selectedOrders
        d=runs{order};
        y=d.(columns{metric});
        plot(ax,d.time,y,'Color',colors(order,:),'LineWidth',1.6, ...
            'Marker',markers(order),'MarkerIndices',1:8:height(d),'MarkerSize',5, ...
            'MarkerFaceColor','w','DisplayName',schemes{order});
    end
    if metric<=numel(powers)
        bdf2=runs{2};
        time=bdf2.time;
        guideTime=time(time>=time(end)/10);
        endpoint=bdf2.(columns{metric})(end);
        plot(ax,guideTime,endpoint*(guideTime/time(end)).^powers(metric), ...
            'k--','LineWidth',1.3,'DisplayName',guides{metric});
        legend(ax,'Location','best','Interpreter','latex','FontSize',13);
    end
    title(ax,titles{metric},'Interpreter','latex','FontWeight','normal');
    xlabel(ax,'Time $t$','Interpreter','latex');
    ylabel(ax,labels{metric},'Interpreter','latex');
    save_pdf(fig,group_file(root,'E2',files{metric}),fid);
end
end
function physics(p,records,root,fid)
rows=find(ismember(p.study,["E4","E4extend","E5"]) & isfinite(p.wall_seconds));
for model=["SS","NSS","PFC"]
    peers=rows(p.model(rows)==model);
    isPfc=model=="PFC";
    if isPfc
        pdf=group_file(root,'E5','E5_fields.pdf');
    else
        pdf=group_file(root,'E3',"E3_"+model+"_fields.pdf");
    end
    append=false;
    for i=peers'
        path=run_path(root,p.id(i));if ~isfile(fullfile(path,'fields.bin')),continue;end
        f=read_fields(path);limit=[min(f.u(:)),max(f.u(:))];
        hx=p.lx(i)/f.nx;hy=p.ly(i)/f.ny;
        if isPfc
            for j=peers'
                other=read_fields(run_path(root,p.id(j)));limit=[min(limit(1),min(other.u(:))),max(limit(2),max(other.u(:)))];
            end
            caption='Vignal et al. (2015) section 4.2. Exact rectangle, global lattice coordinates and actual initial mass. Periodic CCFD/BDF2 with BE startup differs from the published finite-element scheme. Shared color limits for both step sizes.';
        else
            caption='SS: Feng et al. (2017) section 6.1.2. NSS: Cheng et al. (2019) section 4.2 with explicitly adapted initial field from the published SS uniform random rule. CCFD/convex splitting, project seed 2026. Step-size changes restart with BE.';
            radius=max(eps,max(abs(f.u(:))));limit=[-radius,radius];
        end
        heading=model+" $u_h$";
        if isPfc
            heading=sprintf('$\\mathrm{PFC}\\quad u_h,\\quad \\tau=%g$',p.final_time(i)/p.steps(i));
        end
        domain=[p.lx(i),p.ly(i)];
        save_field_page(pdf,fid,append,f,domain,limit,heading,caption);
        append=true;
        if ~isPfc
            lap=(circshift(f.u,-1,2)-2*f.u+circshift(f.u,1,2))/hx^2 ...
                +(circshift(f.u,-1,1)-2*f.u+circshift(f.u,1,1))/hy^2;
            radius=max(eps,max(abs(lap(:))));
            f.u=lap;
            save_field_page(pdf,fid,true,f,domain,[-radius,radius],p.model(i)+" $\Delta_h u$",caption);
        end
    end
end
for model=["SS","NSS","PFC"]
    ix=rows(p.model(rows)==model);if isempty(ix),continue;end
    combined=vertcat(records{ix});[~,sorter]=sort(combined.time);combined=combined(sorter,:);
    [~,uniqueRows]=unique(combined.time);combined=combined(uniqueRows,:);
    window=[10,400];
    [fig,t]=new_figure(2,3,'Saved physical energy, actual mass drift, roughness and lifted RMS slope. SS raw energy includes the area/4 constant. Physical and BDF2 modified energies are separate. Fixed-window fits exclude the initial transient and the selected late-time range.');
    for metric=1:6
        ax=nexttile(t);hold(ax,'on');
        logEnergy=model=="NSS" && metric==1;
        logY=(model=="SS" && metric==1) || (model~="PFC" && metric>=4);
        logX=logEnergy || logY;
        if logX,ax.XScale='log';end
        if logY,ax.YScale='log';end
        for i=ix'
            d=records{i};values={d.energy,d.modified_energy,d.mass_error*p.lx(i)*p.ly(i),d.W,d.S,d.ell};
            y=values{metric};valid=isfinite(y);
            if logX,valid=valid & d.time>0;end
            if logY,valid=valid & y>0;end
            if model=="PFC"
                label=sprintf('$\\tau=%g$',p.final_time(i)/p.steps(i));
            elseif numel(ix)>1
                label=sprintf('$t\\in[%g,%g]$',p.start_time(i),p.start_time(i)+p.final_time(i));
            else
                label='$\mathrm{BDF2}$';
            end
            plot(ax,d.time(valid),y(valid),'LineWidth',1.3,'DisplayName',label);
        end
        labels={'Energy $E_h$','Modified energy $\widetilde{E}_h$', ...
            'Mass drift $|M_h(t)-M_h(0)|$','Roughness $W_h$','RMS slope $S_h$','Length $\ell_h=W_h/S_h$'};
        label=labels{metric};
        if logY,label=[label ' (log scale)'];end
        timeLabel='Time $t$';
        if logX,timeLabel=[timeLabel ' (log scale)'];end
        set(ax,'TickLabelInterpreter','latex');
        style(ax);xlabel(ax,timeLabel,'Interpreter','latex');ylabel(ax,label,'Interpreter','latex');
        if logX
            logLimits=log10(xlim(ax));
            decades=ceil(logLimits(1)):floor(logLimits(2));
            if numel(decades)>=2
                decades=decades(1:max(1,ceil(numel(decades)/6)):end);
                xticks(ax,10.^decades);
                xticklabels(ax,compose('$10^{%d}$',decades));
            end
        end
        if metric==1
            legend(ax,'Location','best','Interpreter','latex','FontSize',12);
        end
        if logX
            if metric==1,y=combined.energy;else,keys=["W","S","ell"];y=combined.(keys(metric-3));end
            valid=combined.time>=window(1)&combined.time<=window(2)&isfinite(y);
            if logY,valid=valid&y>0;end
            if nnz(valid)>=10 && max(combined.time(valid))/min(combined.time(valid))>=10
                x=log(combined.time(valid));response=y(valid);
                if logY,response=log(response);end
                fit=polyfit(x,response,1);fitTime=exp(linspace(min(x),max(x),100));
                fitted=polyval(fit,log(fitTime));if logY,fitted=exp(fitted);end
                if logEnergy
                    fitLabel=sprintf('$a+b\\log t,\\ b=%.3g$',fit(1));
                else
                    fitLabel=sprintf('$C t^{%.3f}$ fit',fit(1));
                end
                plot(ax,fitTime,fitted,'k--','LineWidth',1.5,'DisplayName',fitLabel);
                if model=="SS" && metric==1
                    guide=1.3*fitted(1)*(fitTime/fitTime(1)).^(-1/3);
                    plot(ax,fitTime,guide,':','Color',[.5 .5 .5],'LineWidth',1.3, ...
                        'DisplayName','$t^{-1/3}$ reference');
                elseif model=="NSS" && any(metric==[4,5])
                    denominator=2;if metric==5,denominator=4;end
                    guide=1.3*fitted(1)*(fitTime/fitTime(1)).^(1/denominator);
                    plot(ax,fitTime,guide,':','Color',[.5 .5 .5],'LineWidth',1.3, ...
                        'DisplayName',sprintf('$t^{1/%d}$ reference',denominator));
                end
                legend(ax,'Location','best','Interpreter','latex','FontSize',12);
                if logEnergy
                    fprintf(fid,'NSS energy fixed window [%g,%g]: E=%.10g log(t)+%.10g\n',window(1),window(2),fit(1),fit(2));
                elseif metric==1
                    fprintf(fid,'SS energy fixed window [%g,%g]: E=%.10g t^(%.10g), %d points\n', ...
                        window(1),window(2),exp(fit(2)),fit(1),nnz(valid));
                end
            end
        end
        if model~="PFC" && any(metric==[1,4])
            suffix="energy";if metric==4,suffix="roughness";end
            pdf=group_file(root,'E3',"E3_"+model+"_"+suffix+".pdf");
            exportgraphics(ax,pdf,'ContentType','vector');
        end
    end
    group='E3';
    if model=="PFC",group='E5';end
    save_pdf(fig,group_file(root,group,"physics_"+model+".pdf"),fid);
    if model~="PFC"
        d=combined;
        for metric=["W","S","ell"]
            y=d.(metric);valid=d.time>=window(1)&d.time<=window(2)&y>0;
            if nnz(valid)>=10 && max(d.time(valid))/min(d.time(valid))>=10
                fit=polyfit(log(d.time(valid)),log(y(valid)),1);
                fprintf(fid,'COARSENING %s %s fixed window [%g,%g] observed exponent=%.9g; correlated-time samples, not ensemble statistics\n',model,metric,window(1),window(2),fit(1));
            else,fprintf(fid,'COARSENING %s %s: insufficient data in fixed window [%g,%g]\n',model,metric,window(1),window(2));end
        end
    end
end
ix=find(p.study=="E5" & p.role=="crystal" & isfinite(p.wall_seconds),1);
j=find(p.study=="E5" & p.role=="time_check" & isfinite(p.wall_seconds),1);
if ~isempty(ix)&&~isempty(j),fprintf(fid,'E5 tau=1 versus tau=.5 final raw L2 difference=%.10e. Interpret alongside shared-color density snapshots.\n',field_difference(p,root,ix,j));end
end
function plot_smoke(p,records,root,fid)
rows=find(p.study=="smoke" & isfinite(p.wall_seconds));if isempty(rows),return;end
[fig,t]=new_figure(2,3,'Development smoke: two steps on a 12x12 grid. Continuous cosine manufactured source for MBE and the published smooth unforced initial state for PFC.');
for metric=1:2
    for model=["SS","NSS","PFC"]
        ax=nexttile(t);hold(ax,'on');
        for i=rows(p.model(rows)==model)'
            d=records{i};y=d.R_h;if metric==2,y=d.iterations;end
            props=method_style(p.method(i),height(d));
            plot(ax,d.step,y,props{:});
        end
        if metric==1,set(ax,'YScale','log');ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');else,ylabel(ax,'Iterations');end
        style(ax);title(ax,model);xlabel(ax,'Time step');legend(ax,'Location','best','Interpreter','none');
    end
end
save_pdf(fig,group_file(root,'smoke','smoke_summary.pdf'),fid);
end
