function plot_legacy_experiments(root)
%PLOT_EXPERIMENTS Plot existing E1-E7 data. Never launches a C++ experiment.
% MATLAB R2026b. All reported timings are wall time, not aggregate CPU time.
root = char(root);
plan = readtable(fullfile(root,'plan.csv'),'TextType','string');
plan.seconds = nan(height(plan),1);
plan.iterations = nan(height(plan),1);
plan.max_iterations = nan(height(plan),1);
plan.forward_fft = nan(height(plan),1);
plan.inverse_fft = nan(height(plan),1);
records = cell(height(plan),1);
fid = fopen(fullfile(root,'results.txt'),'w','n','UTF-8');
if fid < 0, error('Cannot create report.'); end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'MBE-PFC E1-E7 experiment report\n');
fprintf(fid,'No data are inferred for missing or failed runs. Times are wall seconds.\n');
fprintf(fid,'FFT costs exclude diagnostic replay; stopping verification is included.\n');
for i = 1:height(plan)
    durations = []; iterations = []; maxima = []; forwards = []; inverses = [];
    for r = 1:plan.repeat(i)
        path = fullfile(root,'runs',plan.id(i),"repeat_"+r);
        file = fullfile(path,'time_history.csv');
        if ~isfile(file), continue; end
        reportFile=fullfile(path,'results.txt');
        if ~isfile(reportFile) || ~contains(fileread(reportFile),'status=complete'), continue; end
        data = phaseplot.read_history(file);
        expected = plan.steps(i);
        if plan.mode(i) ~= "evolution", expected = 1; end
        if isempty(data) || data.step(end) ~= expected || ~all(data.accepted)
            fprintf(fid,'FAILED/INCOMPLETE: %s repeat %d\n',plan.id(i),r);
            continue;
        end
        durations(end+1) = sum(data.solve_seconds); %#ok<AGROW>
        iterations(end+1) = mean(data.iterations); %#ok<AGROW>
        maxima(end+1) = max(data.iterations); %#ok<AGROW>
        forwards(end+1) = sum(data.forward_fft); %#ok<AGROW>
        inverses(end+1) = sum(data.inverse_fft); %#ok<AGROW>
        if isempty(records{i}), records{i} = data; end
    end
    if isempty(durations), continue; end
    plan.seconds(i) = median(durations);
    plan.iterations(i) = median(iterations);
    plan.max_iterations(i) = max(maxima);
    plan.forward_fft(i) = median(forwards);
    plan.inverse_fft(i) = median(inverses);
    fprintf(fid,'\n%s\n%s model=%s order=%d N=%dx%d Nt=%d rho=%.8g beta=%.8g tol=%.3g\n', ...
        repmat('-',1,90),plan.id(i),plan.model(i),plan.order(i),plan.nx(i),plan.ny(i), ...
        plan.steps(i),plan.rho(i),plan.beta(i),plan.tolerance(i));
    fprintf(fid,'completed_repeats=%d/%d median_seconds=%.8g mean_iterations=%.6g maximum_iterations=%d forward_fft=%g inverse_fft=%g\n', ...
        numel(durations),plan.repeat(i),plan.seconds(i),plan.iterations(i),plan.max_iterations(i),plan.forward_fft(i),plan.inverse_fft(i));
    d = records{i};
    fprintf(fid,'full_state=%s common_mean_iterations=%.6g common_seconds_sum=%.8g\n', ...
        string(plan.full_state(i)),mean(d.common_iterations),sum(d.common_seconds));
    fprintf(fid,'max_mass_error=%.8e final_R_h=%.8e final_split=(%.8e,%.8e)\n', ...
        max(d.mass_error),d.R_h(end),d.primal(end),d.dual(end));
    if numel(durations)<3 && plan.repeat(i)>=3
        fprintf(fid,'Timing comparison incomplete: fewer than three completed repeats.\n');
    end
end
plot_smoke(plan,records,root);
plot_accuracy(plan,records,root,fid);
plot_inner(plan,root,fid);
plot_scaling(plan,root);
plot_cost(plan,records,root,fid);
plot_physics(plan,records,root,fid);
plot_equal_accuracy(plan,records,root,fid);
report_resolution(plan,records,root,fid);
fprintf('Saved figures and results.txt: %s\n',root);
end

function fig = figure_white(position)
fig = figure('Visible','off','Color','w','Position',position);
end
function style(ax)
set(ax,'FontSize',14,'LineWidth',1,'Box','on','XGrid','off','YGrid','off');
end
function save_pdf(fig,file,append)
if nargin<3, append=false; end
exportgraphics(fig,file,'ContentType','vector','Append',append);
close(fig);
end
function path = run_path(root,id)
path = fullfile(root,'runs',id,'repeat_1');
end

function plot_smoke(plan,records,root)
rows=find(plan.study=="smoke" & isfinite(plan.seconds));
if isempty(rows), return; end
fig=figure_white([40 40 1450 850]);
layout=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for metric=1:2
    for model=["SS","NSS","PFC"]
        ax=nexttile(layout);hold(ax,'on');
        for i=rows(plan.model(rows)==model)'
            d=records{i};
            if metric==1
                semilogy(ax,d.step,max(d.R_h,realmin),'o','LineWidth',1.5,'DisplayName',display_method(plan.method(i)));
            else
                plot(ax,d.step,d.iterations,'o-','LineWidth',1.5,'DisplayName',display_method(plan.method(i)));
            end
        end
        if metric==1, set(ax,'YScale','log');ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');
        else, ylabel(ax,'Nonlinear iterations');end
        style(ax);title(ax,model);xlabel(ax,'Time step');
        if ~isempty(ax.Children),legend(ax,'Location','best','Interpreter','none');end
    end
end
save_pdf(fig,fullfile(root,'smoke_summary.pdf'));
end

function plot_accuracy(plan,records,root,fid)
models = ["SS","NSS","PFC"];
fig = figure_white([40 40 1450 850]);
layout = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
found = false;
for metric = 1:2
    for m = 1:3
        ax = nexttile(layout); hold(ax,'on');
        for order = 1:2
            ix = find(plan.study=="E1" & startsWith(plan.id,"E1_time_") & plan.model==models(m) & plan.order==order & isfinite(plan.seconds));
            if isempty(ix), continue; end
            found = true;
            h = plan.final_time(ix)./plan.steps(ix);
            error2 = cellfun(@(d) d.error_l2(end),records(ix));
            errorinf = cellfun(@(d) d.error_linf(end),records(ix));
            errors = error2;
            if metric==2, errors=errorinf; end
            [h,sorter] = sort(h,'descend'); errors=errors(sorter);
            loglog(ax,h,errors,'o-','LineWidth',1.5,'DisplayName',sprintf('Order %d',order));
            loglog(ax,h,errors(end)*(h/h(end)).^order,':','HandleVisibility','off','LineWidth',1.2);
            if metric==1
                error2=error2(sorter); errorinf=errorinf(sorter);
                fprintf(fid,'\nE1 temporal accuracy %s order %d\n tau L2 p2 Linf pinf\n',models(m),order);
                for j=1:numel(h)
                    p2=NaN; pinf=NaN;
                    if j>1
                        p2=log(error2(j-1)/error2(j))/log(h(j-1)/h(j));
                        pinf=log(errorinf(j-1)/errorinf(j))/log(h(j-1)/h(j));
                    end
                    fprintf(fid,'%.8g %.10e %.5f %.10e %.5f\n',h(j),error2(j),p2,errorinf(j),pinf);
                end
            end
        end
        set(ax,'XScale','log','YScale','log'); style(ax);
        modelRow=find(plan.study=="E1" & startsWith(plan.id,"E1_time_") & plan.model==models(m),1);
        if isempty(modelRow)
            title(ax,models(m));
        else
            title(ax,sprintf('%s, T=%g',models(m),plan.final_time(modelRow)));
        end
        xlabel(ax,'$\tau$','Interpreter','latex');
        if metric==1, ylabel(ax,'$L_h^2$ error','Interpreter','latex'); else, ylabel(ax,'$L_h^\infty$ error','Interpreter','latex'); end
        if ~isempty(ax.Children), legend(ax,'Location','best'); end
    end
end
if found, save_pdf(fig,fullfile(root,'E1_accuracy.pdf')); else, close(fig); end
fprintf(fid,'\n%s\nE1 spatial error and time-refinement check\n',repmat('=',1,90));
for m=1:3
    for n=[32 64 128 256]
        ix=find(plan.study=="E1" & startsWith(plan.id,"E1_space_") & plan.model==models(m) & plan.nx==n & isfinite(plan.seconds));
        if isempty(ix), continue; end
        coarse=ix(plan.steps(ix)==100); fine=ix(plan.steps(ix)==200);
        for index=ix'
            fprintf(fid,'%s Nt=%d L2=%.10e Linf=%.10e\n',plan.id(index),plan.steps(index),records{index}.error_l2(end),records{index}.error_linf(end));
        end
        if ~isempty(coarse) && ~isempty(fine)
            a=read_final(run_path(root,plan.id(coarse)),n*n);
            b=read_final(run_path(root,plan.id(fine)),n*n);
            discrepancy=norm(a-b)*(plan.lx(coarse)/n);
            threshold=.1*records{fine}.error_l2(end);
            fprintf(fid,'Time refinement solution difference=%.8e; 10%% spatial error=%.8e; pass=%d\n',discrepancy,threshold,discrepancy<threshold);
        end
    end
    ix=find(plan.study=="E1" & startsWith(plan.id,"E1_space_") & plan.model==models(m) & plan.steps==200 & isfinite(plan.seconds));
    [n,sorter]=sort(plan.nx(ix)); ix=ix(sorter);
    for j=2:numel(ix)
        rate=log(records{ix(j-1)}.error_l2(end)/records{ix(j)}.error_l2(end))/log(n(j)/n(j-1));
        fprintf(fid,'%s spatial observed order N=%d -> %d: %.6f\n',models(m),n(j-1),n(j),rate);
    end
end
cross_check(plan,root,fid,"E1_cross_");
for i=find(plan.study=="E1check" & isfinite(plan.seconds))'
    original=extractBefore(plan.id(i),strlength(plan.id(i))-5);
    j=find(plan.id==original & isfinite(plan.seconds),1);
    if isempty(j),continue;end
    u=read_final(run_path(root,plan.id(i)),plan.nx(i)*plan.ny(i));
    v=read_final(run_path(root,plan.id(j)),numel(u));
    difference=norm(u-v)*plan.lx(i)/plan.nx(i);
    threshold=.05*records{j}.error_l2(end);
    fprintf(fid,'Inner tolerance check %s / %s: solution difference %.8e; 5%% discretization error %.8e; pass=%d\n',plan.id(j),plan.id(i),difference,threshold,difference<threshold);
end
end

function cross_check(plan,root,fid,prefix)
rows=find(startsWith(plan.id,prefix) & isfinite(plan.seconds));
for a=1:numel(rows)
    i=rows(a);
    for b=a+1:numel(rows)
        j=rows(b);
        if plan.model(i)~=plan.model(j) || plan.nx(i)~=plan.nx(j) || plan.ny(i)~=plan.ny(j) || plan.order(i)~=plan.order(j) || plan.steps(i)~=plan.steps(j), continue; end
        u=read_final(run_path(root,plan.id(i)),plan.nx(i)*plan.ny(i));
        v=read_final(run_path(root,plan.id(j)),numel(u));
        fprintf(fid,'Solution difference %s / %s: L2=%.8e Linf=%.8e\n',plan.id(i),plan.id(j),norm(u-v)*plan.lx(i)/plan.nx(i),max(abs(u-v)));
    end
end
end

function fit = fit_window(k,e)
% Predefined relative error band and longest monotone run; never maximize R^2.
fit=struct('q',NaN,'r2',NaN,'indices',[],'predicted',[]);
valid=isfinite(e)&e>0&isfinite(k);
if nnz(valid)<12, return; end
initial=e(find(valid,1));
valid=valid & e<=.1*initial & e>=max(1e-12,1e-6*initial);
indices=find(valid); best=[]; active=[];
for j=indices'
    if isempty(active) || (j==active(end)+1 && e(j)<e(active(end)))
        active(end+1)=j; %#ok<AGROW>
    else
        if numel(active)>numel(best), best=active; end
        active=j;
    end
end
if numel(active)>numel(best), best=active; end
if numel(best)<12 || log10(e(best(1))/e(best(end)))<2, return; end
coefficients=polyfit(k(best),log(e(best)),1);
predicted=polyval(coefficients,k(best));
spread=sum((log(e(best))-mean(log(e(best)))).^2);
fit.q=exp(coefficients(1)); fit.r2=1-sum((log(e(best))-predicted).^2)/spread;
fit.indices=best;fit.predicted=exp(predicted);
end

function plot_inner(plan,root,fid)
methods=["ADMM","ADMM_J","PSD"]; colors=lines(3);
fig=figure_white([40 40 1450 850]); layout=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
found=false;
for metric=1:2
    for model=["SS","NSS","PFC"]
        ax=nexttile(layout); hold(ax,'on');
        for m=1:3
            ix=find(startsWith(plan.id,"E2_base_") & plan.model==model & plan.order==1 & plan.method==methods(m) & isfinite(plan.seconds),1);
            if isempty(ix), continue; end
            file=fullfile(run_path(root,plan.id(ix)),'iteration_history.csv');
            if ~isfile(file), continue; end
            data=phaseplot.read_history(file); found=true; values=data.error_u;
            if metric==2, values=data.R_h; end
            valid=isfinite(values)&values>0;
            plotStyle='-';
            if metric==2,plotStyle='o';end
            semilogy(ax,data.k(valid),values(valid),plotStyle,'Color',colors(m,:),'LineWidth',1.5,'DisplayName',display_method(methods(m)));
            fit=fit_window(data.k,values);
            if ~isempty(fit.indices)
                semilogy(ax,data.k(fit.indices),fit.predicted,'--','Color',colors(m,:),'HandleVisibility','off');
                fprintf(fid,'FIT %s metric=%d k=%d:%d q=%.8g R2=%.8g; band [max(1e-12,1e-6*e0),.1*e0], >=12 monotone points, >=2 decades\n',plan.id(ix),metric,data.k(fit.indices(1)),data.k(fit.indices(end)),fit.q,fit.r2);
            else
                fprintf(fid,'FIT %s metric=%d: insufficient eligible linear interval; q=NaN\n',plan.id(ix),metric);
            end
        end
        set(ax,'YScale','log');style(ax);title(ax,model);xlabel(ax,'Iteration $k$','Interpreter','latex');
        if metric==1, ylabel(ax,'$\|u^k-u_*\|_h$','Interpreter','latex'); else, ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex'); end
        if ~isempty(ax.Children), legend(ax,'Location','best'); end
    end
end
if found, save_pdf(fig,fullfile(root,'E2_convergence.pdf')); else, close(fig); end
% Every frozen history also receives its own objective-gap/joint/error cost page.
rows=find((plan.study=="E2"|plan.study=="E3"|plan.study=="E2c") & isfinite(plan.seconds));
pdf=fullfile(root,'inner_details.pdf');append=false;
for i=rows'
    file=fullfile(run_path(root,plan.id(i)),'iteration_history.csv');if ~isfile(file),continue;end
    d=phaseplot.read_history(file);fig=figure_white([80 80 1100 650]);layout=tiledlayout(fig,2,2,'TileSpacing','compact');
    for metric=1:4
        ax=nexttile(layout);
        if metric==1, x=d.k;y=d.objective_gap;xlabel(ax,'Iteration');ylabel(ax,'Original objective gap');
        elseif metric==2, x=d.k;y=d.joint_error;xlabel(ax,'Iteration');ylabel(ax,'Diagnostic joint error (not a theorem claim)');
        elseif metric==3, x=d.forward_fft+d.inverse_fft;y=d.R_h;xlabel(ax,'Cumulative scalar FFT');ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');
        else, x=d.seconds;y=d.R_h;xlabel(ax,'Cumulative solve time (s)');ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');end
        valid=isfinite(y)&y>0;semilogy(ax,x(valid),y(valid),'-','LineWidth',1.5);style(ax);
    end
    sgtitle(layout,plan.id(i),'Interpreter','none');save_pdf(fig,pdf,append);append=true;
end
end

function plot_scaling(plan,root)
for study=["E2","E3"]
    if study=="E2", prefixes=["E2_grid_","E2_tau_","E2_epsilon_"]; else, prefixes="E3_"; end
    pdf=fullfile(root,study+"_scans.pdf");append=false;
    for prefix=prefixes
        for model=["SS","NSS","PFC"]
            rows=plan(startsWith(plan.id,prefix)&plan.model==model&isfinite(plan.seconds),:);
            if isempty(rows),continue;end
            if study=="E3", levels=unique(rows.nx);else,levels=0;end
            for level=levels'
                group=rows;if level>0,group=group(group.nx==level,:);end
                fig=figure_white([80 80 1200 650]);layout=tiledlayout(fig,1,3,'TileSpacing','compact');
                for metric=1:3
                    ax=nexttile(layout);hold(ax,'on');
                    for method=["ADMM","ADMM_J","PSD"]
                        data=group(group.method==method,:);if isempty(data),continue;end
                        if study=="E3",x=data.rho;label='rho / numerical baseline rho_0=1';
                        elseif contains(prefix,'grid'),x=data.nx;label='N';
                        elseif contains(prefix,'epsilon'),x=data.epsilon;label='epsilon';
                        else,x=data.final_time./data.steps;label='tau';end
                        y=data.seconds;if metric==2,y=data.iterations;end
                        if metric==3
                            y=nan(height(data),1);
                            for j=1:height(data)
                                h=phaseplot.read_history(fullfile(run_path(root,data.id(j)),'iteration_history.csv'));
                                fit=fit_window(h.k,h.error_u);y(j)=fit.q;
                            end
                        end
                        [x,order]=sort(x);
                        if study=="E3" && method=="PSD" && numel(y)==1
                            semilogx(ax,[min(group.rho),max(group.rho)],[y,y],':','LineWidth',1.5,'DisplayName',display_method(method));
                        else
                            semilogx(ax,x,y(order),'o-','LineWidth',1.5,'DisplayName',display_method(method));
                        end
                    end
                    xlabel(ax,label);if metric==1,ylabel(ax,'Median solve time (s)');elseif metric==2,ylabel(ax,'Iterations');else,ylabel(ax,'Observed q (u error)');end
                    style(ax);legend(ax,'Location','best');
                end
                sgtitle(layout,sprintf('%s %s N-policy fixed rho; N=%g',prefix,model,level),'Interpreter','none');
                save_pdf(fig,pdf,append);append=true;
            end
        end
    end
end
end

function plot_cost(plan,records,root,fid)
ix=find(plan.study=="E4" & isfinite(plan.seconds));
if isempty(ix), return; end
cross_check(plan,root,fid,"E4_");
fig=figure_white([40 40 1450 850]);layout=tiledlayout(fig,2,3,'TileSpacing','compact');
for metric=1:2
    for model=["SS","NSS","PFC"]
        ax=nexttile(layout);hold(ax,'on');
        rows=ix(plan.model(ix)==model & plan.order(ix)==2 & plan.nx(ix)==256);
        for i=rows'
            d=records{i};y=d.iterations;if metric==2,y=cumsum(d.solve_seconds);end
            plot(ax,d.time,y,'-o','MarkerIndices',1:10:height(d),'LineWidth',1.5,'DisplayName',display_method(plan.method(i)));
        end
        style(ax);xlabel(ax,'Time');title(ax,model);
        if metric==1,ylabel(ax,'Nonlinear iterations');else,ylabel(ax,'Cumulative solve time (s)');end
        if ~isempty(ax.Children),legend(ax,'Location','best');end
    end
end
save_pdf(fig,fullfile(root,'E4_cost.pdf'));
end

function fields=read_fields(path)
f=fopen(fullfile(path,'fields.bin'),'rb');if f<0,error('Missing field file: %s',path);end
cleanup=onCleanup(@()fclose(f));
magic=char(fread(f,7,'*char')');if ~strcmp(magic,'PFFLD01'),error('Invalid field header.');end
fields.nx=fread(f,1,'int32');fields.ny=fread(f,1,'int32');
fields.time=[];fields.u=zeros(fields.ny,fields.nx,0);
while true
    step=fread(f,1,'int32');if isempty(step),break;end
    time=fread(f,1,'double');u=fread(f,fields.nx*fields.ny,'double');
    if numel(u)~=fields.nx*fields.ny,error('Incomplete snapshot.');end
    fields.time(end+1)=time;fields.u(:,:,end+1)=reshape(u,fields.ny,fields.nx);
end
end
function u=read_final(path,count)
f=fopen(fullfile(path,'final.bin'),'rb');if f<0,error('Missing final field: %s',path);end
cleanup=onCleanup(@()fclose(f));u=fread(f,count,'double');
if numel(u)~=count,error('Final field size mismatch.');end
end

function plot_physics(plan,records,root,fid)
for name=["E5_SS_fields.pdf","E5_NSS_fields.pdf","E5_statistics.pdf","E5_details.pdf","E6_fields.pdf","E6_statistics.pdf","E6_detail.pdf"]
    file=fullfile(root,name);if isfile(file),delete(file);end
end
for i=find((plan.study=="E5"|plan.study=="E6") & isfinite(plan.seconds))'
    if contains(plan.id(i),"_verify_"),continue;end
    path=run_path(root,plan.id(i));if ~isfile(fullfile(path,'fields.bin')),continue;end
    f=read_fields(path);d=records{i};row=plan(i,:);h=row.lx/row.nx;
    fig=figure_white([40 40 1450 800]);layout=tiledlayout(fig,2,ceil(numel(f.time)/2),'TileSpacing','compact');
    limits=[min(f.u(:)),max(f.u(:))];
    for j=1:numel(f.time)
        ax=nexttile(layout);imagesc(ax,((0:f.nx-1)+.5)*h,((0:f.ny-1)+.5)*h,f.u(:,:,j));
        axis(ax,'xy');axis(ax,'image');axis(ax,'off');colorbar(ax);
        if row.study=="E6",clim(ax,limits);end
        title(ax,sprintf('$t=%g$',f.time(j)),'Interpreter','latex');
    end
    colormap(fig,bone(256));sgtitle(layout,row.id,'Interpreter','none');
    name="E6_fields.pdf";if row.study=="E5",name="E5_"+row.model+"_fields.pdf";end
    file=fullfile(root,name);save_pdf(fig,file,isfile(file));
    fig=figure_white([40 40 1250 800]);layout=tiledlayout(fig,2,3,'TileSpacing','compact');
    values={d.energy,d.W,d.S,d.ell,d.mass_error,d.modified_energy};
    labels={'Physical energy','W','S','ell','Mean error','Modified energy'};
    for metric=1:6
        ax=nexttile(layout);
        if row.study=="E5" && any(metric==[2 3 4])
            valid=d.time>0 & values{metric}>0;loglog(ax,d.time(valid),values{metric}(valid),'LineWidth',1.5);
        elseif row.study=="E5" && row.model=="NSS" && metric==1
            semilogx(ax,d.time,d.energy,'LineWidth',1.5);
        else
            plot(ax,d.time,values{metric},'LineWidth',1.5);
        end
        style(ax);xlabel(ax,'Time');ylabel(ax,labels{metric});
    end
    file=fullfile(root,row.study+"_statistics.pdf");save_pdf(fig,file,isfile(file));
    if row.study=="E6"
        fig=figure_white([50 50 1200 650]); layout=tiledlayout(fig,1,2,'TileSpacing','compact');
        ax=nexttile(layout); imagesc(ax,((0:f.nx-1)+.5)*h,((0:f.ny-1)+.5)*h,f.u(:,:,end));
        axis(ax,'xy');axis(ax,'image');clim(ax,limits);colorbar(ax);
        xlim(ax,[.3 .7]*row.lx);ylim(ax,[.3 .7]*row.ly);title(ax,'Central grain / boundary detail');
        ax=nexttile(layout);plot(ax,d.time,d.forward_fft+d.inverse_fft,'LineWidth',1.5);style(ax);
        xlabel(ax,'Physical time');ylabel(ax,'Scalar FFT per time step');
        file=fullfile(root,'E6_detail.pdf');save_pdf(fig,file,isfile(file));
    end
    if row.study=="E5"
        fig=figure_white([50 50 1200 650]);layout=tiledlayout(fig,1,2,'TileSpacing','compact');
        ax=nexttile(layout);hold(ax,'on');
        for j=unique([1,ceil(numel(f.time)/2),numel(f.time)])
            u=f.u(:,:,j);xp=(circshift(u,[0 -1])-u)/h;xm=(u-circshift(u,[0 1]))/h;
            yp=(circshift(u,[-1 0])-u)/h;ym=(u-circshift(u,[1 0]))/h;
            slope=sqrt((xp.^2+xm.^2+yp.^2+ym.^2)/2);
            histogram(ax,slope(:),60,'Normalization','pdf','DisplayStyle','stairs','DisplayName',sprintf('t=%g',f.time(j)));
        end
        style(ax);xlabel(ax,'Lifted slope magnitude');ylabel(ax,'Density');legend(ax,'Location','best');
        ax=nexttile(layout);u=f.u(:,:,end);delta=(circshift(u,[0 -1])+circshift(u,[0 1])+circshift(u,[-1 0])+circshift(u,[1 0])-4*u)/h^2;
        imagesc(ax,delta);axis(ax,'xy');axis(ax,'image');colorbar(ax);title(ax,'Final Laplacian');
        file=fullfile(root,'E5_details.pdf');save_pdf(fig,file,isfile(file));
        fig=figure_white([50 50 1200 700]); layout=tiledlayout(fig,2,3,'TileSpacing','compact');
        frames=unique(round(linspace(2,numel(f.time),3)));
        for metric=1:2
            for j=frames
                u=f.u(:,:,j);xp=(circshift(u,[0 -1])-u)/h;xm=(u-circshift(u,[0 1]))/h;
                yp=(circshift(u,[-1 0])-u)/h;ym=(u-circshift(u,[1 0]))/h;
                slope2=(xp.^2+xm.^2+yp.^2+ym.^2)/2;
                delta=(circshift(u,[0 -1])+circshift(u,[0 1])+circshift(u,[-1 0])+circshift(u,[1 0])-4*u)/h^2;
                field=delta;
                if metric==2
                    potential=(slope2-1).^2/4;
                    if row.model=="NSS",potential=-.5*log1p(slope2);end
                    field=.5*row.epsilon^2*delta.^2+potential;
                end
                ax=nexttile(layout);imagesc(ax,field);axis(ax,'xy');axis(ax,'image');colorbar(ax);
                title(ax,sprintf('metric=%d, t=%g',metric,f.time(j)));
            end
        end
        file=fullfile(root,'E5_details.pdf');save_pdf(fig,file,isfile(file));
        % Fixed physical fit interval; report uncertainty, never pick for a target exponent.
        valid=d.time>=10 & d.time<=1000 & d.W>0;
        if nnz(valid)>=10
            x=log(d.time(valid));y=log(d.W(valid));design=[ones(size(x)),x];b=design\y;
            variance=sum((y-design*b).^2)/(numel(y)-2);covariance=variance*inv(design'*design);
            fprintf(fid,'E5 %s W exponent on fixed t=[10,1000]: %.8g; OLS SE=%.8g (time-correlated samples; not ensemble uncertainty)\n',row.id,b(2),sqrt(covariance(2,2)));
        end
    end
end
end

function plot_equal_accuracy(plan,records,root,fid)
ix=find((plan.study=="E7"|plan.study=="E7solver") & isfinite(plan.seconds));if isempty(ix),return;end
fig=figure_white([50 50 1200 650]);layout=tiledlayout(fig,1,2,'TileSpacing','compact');
for metric=1:2
    ax=nexttile(layout);hold(ax,'on');
    for order=1:2
      for method=["ADMM","ADMM_J","PSD"]
        rows=ix(plan.order(ix)==order & plan.method(ix)==method);cost=[];errors=[];
        for i=rows'
            ref=run_path(root,plan.reference(i));
            if ~isfile(fullfile(ref,'final.bin')),continue;end
            u=read_final(run_path(root,plan.id(i)),plan.nx(i)*plan.ny(i));v=read_final(ref,numel(u));
            error=norm(u-v)/max(norm(v),eps);errors(end+1)=error; %#ok<AGROW>
            if metric==1,cost(end+1)=plan.seconds(i);else,cost(end+1)=plan.forward_fft(i)+plan.inverse_fft(i);end %#ok<AGROW>
            if metric==1
                fprintf(fid,'E7 %s reference=%s raw relative L2=%.8e Linf=%.8e\n',plan.id(i),plan.reference(i),error,max(abs(u-v)));
                refIndex=find(plan.id==plan.reference(i),1);
                if ~isempty(refIndex)&&~isempty(records{refIndex})
                    reference=records{refIndex};at=interp1(reference.time,reference.energy,records{i}.time,'linear');
                    fprintf(fid,'Energy trajectory maximum absolute discrepancy=%.8e\n',max(abs(records{i}.energy-at)));
                end
            end
        end
        loglog(ax,cost,errors,'o-','LineWidth',1.5,'DisplayName',sprintf('Order %d, %s',order,display_method(method)));
      end
    end
    set(ax,'XScale','log','YScale','log');style(ax);ylabel(ax,'Raw relative L2 error');
    if metric==1,xlabel(ax,'Solve wall time (s)');else,xlabel(ax,'Scalar FFT count');end
    legend(ax,'Location','best');
end
save_pdf(fig,fullfile(root,'E7_equal_accuracy.pdf'));
fig=figure_white([50 50 1300 700]); layout=tiledlayout(fig,2,2,'TileSpacing','compact');
for order=1:2
    rows=ix(plan.order(ix)==order);if isempty(rows),continue;end
    [~,j]=max(plan.steps(rows));i=rows(j);count=plan.nx(i)*plan.ny(i);
    ref=run_path(root,plan.reference(i));if ~isfile(fullfile(ref,'final.bin')),continue;end
    u=reshape(read_final(run_path(root,plan.id(i)),count),plan.ny(i),plan.nx(i));
    v=reshape(read_final(ref,count),plan.ny(i),plan.nx(i));
    ax=nexttile(layout,order);plot(ax,((0:plan.nx(i)-1)+.5)*plan.lx(i)/plan.nx(i), ...
        [u(round(end/2),:);v(round(end/2),:)]','LineWidth',1.4);style(ax);
    title(ax,sprintf('Order %d, Nt=%d, middle y profile',order,plan.steps(i)));legend(ax,'Computed','Reference');
    ax=nexttile(layout,order+2);imagesc(ax,u-v);axis(ax,'xy');axis(ax,'image');colorbar(ax);title(ax,'Raw final error field');
end
save_pdf(fig,fullfile(root,'E7_profiles.pdf'));
fprintf(fid,'E7 reference accuracy must be established with E6 time refinement; reference labels alone are not a validation.\n');
end

function report_resolution(plan,records,root,fid)
fprintf(fid,'\n%s\nResolution and late-window checks (raw or explicitly restricted fields)\n',repmat('=',1,90));
for model=["SS","NSS"]
    for n=[512 1024]
        a=find(plan.id=="E5_"+model+"_verify_"+n+"_1" & isfinite(plan.seconds),1);
        b=find(plan.id=="E5_"+model+"_verify_"+n+"_2" & isfinite(plan.seconds),1);
        if ~isempty(a)&&~isempty(b),field_comparison(plan,root,fid,a,b);end
    end
    for factor=1:2
        a=find(plan.id=="E5_"+model+"_verify_512_"+factor & isfinite(plan.seconds),1);
        b=find(plan.id=="E5_"+model+"_verify_1024_"+factor & isfinite(plan.seconds),1);
        if ~isempty(a)&&~isempty(b),field_comparison(plan,root,fid,a,b);end
    end
    for time=[100 1000 5000]
        a=find(plan.id=="E5_window_"+model+"_t"+time+"_1" & isfinite(plan.seconds),1);
        b=find(plan.id=="E5_window_"+model+"_t"+time+"_2" & isfinite(plan.seconds),1);
        if ~isempty(a)&&~isempty(b)
            field_comparison(plan,root,fid,a,b);
            fprintf(fid,'Window comparison uses an explicitly new BE startup; it does not replace a full fine-step trajectory.\n');
        end
    end
end
pairs={"E6_single_1500","E6_single_3000";"E6_multi_512","E6_multi_1024"};
for j=1:size(pairs,1)
    a=find(plan.id==pairs{j,1} & isfinite(plan.seconds),1);b=find(plan.id==pairs{j,2} & isfinite(plan.seconds),1);
    if ~isempty(a)&&~isempty(b),field_comparison(plan,root,fid,a,b);end
end
for i=find(plan.study=="E5" & isfinite(plan.seconds))'
    d=records{i};valid=d.time>=10 & d.time<=1000;
    if nnz(valid)<10,continue;end
    for metric=["S","ell"]
        values=d.(metric);select=valid&values>0;x=log(d.time(select));y=log(values(select));
        design=[ones(size(x)),x];b=design\y;
        variance=sum((y-design*b).^2)/max(1,numel(y)-2);covariance=variance*pinv(design'*design);
        fprintf(fid,'%s %s power exponent on fixed t=[10,1000]: %.8g, time-correlated OLS SE %.8g\n',plan.id(i),metric,b(2),sqrt(covariance(2,2)));
    end
    if plan.model(i)=="NSS"
        x=log(d.time(valid));y=d.energy(valid);design=[ones(size(x)),x];b=design\y;
        fprintf(fid,'%s energy on fixed t=[10,1000]: E=%.8g log(t)+%.8g\n',plan.id(i),b(2),b(1));
    end
end
end
function field_comparison(plan,root,fid,a,b)
u=reshape(read_final(run_path(root,plan.id(a)),plan.nx(a)*plan.ny(a)),plan.ny(a),plan.nx(a));
v=reshape(read_final(run_path(root,plan.id(b)),plan.nx(b)*plan.ny(b)),plan.ny(b),plan.nx(b));
restriction='same-grid raw fields';
if plan.nx(b)==2*plan.nx(a) && plan.ny(b)==2*plan.ny(a)
    v=(v(1:2:end,1:2:end)+v(2:2:end,1:2:end)+v(1:2:end,2:2:end)+v(2:2:end,2:2:end))/4;
    restriction='fine field restricted by conservative 2x2 cell averaging';
end
if ~isequal(size(u),size(v)),return;end
fprintf(fid,'%s vs %s: relative L2 %.8e Linf %.8e (%s)\n',plan.id(a),plan.id(b),norm(u(:)-v(:))/max(norm(v(:)),eps),max(abs(u(:)-v(:))),restriction);
end
function label=display_method(method)
label=replace(method,"ADMM_J","ADMM-S");
end

