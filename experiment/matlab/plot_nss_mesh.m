function files = plot_nss_mesh(newRoot, oldRoot, study)
% Plot NSS mesh studies. The default reconstructs the first BDF2 figures.
% From experiment: addpath('matlab'); plot_nss_mesh([], [], 'E9b')
% For the 100-step trajectories: plot_nss_mesh([], [], 'E9c')
% Export only the two manuscript PDFs: plot_nss_mesh([], [], 'jcp')
% newRoot contains the single-step NSS studies. oldRoot is the results root.
if nargin < 3
    study = "all";
end
study = string(validatestring(study, {'all','E9b','E9c','jcp'}));
if nargin < 2 || isempty(oldRoot)
    oldRoot = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
end
if nargin < 1 || isempty(newRoot)
    newRoot = fullfile(oldRoot, 'NSS_mesh');
end
c.N = [32 64 128 256 512];
c.methods = ["ADMM" "ADMM-Search" "PSD"];
c.colors = [0 .36 .61; .81 .31 .05; 0 .48 .37; .50 .29 .61; .20 .20 .20];
c.markers = {'o','s','^','d','+'};
c.styles = {'-','--',':'};
c.tau = .004;
c.rel = 1e-8;
c.abs = 1e-6;

if study == "E9c"
    files = trajectory_figure(fullfile(oldRoot, 'E9c'), c);
    return
elseif study == "jcp"
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    out = fullfile(root,'paper','figures','mesh_refinement');
    if ~isfolder(out), mkdir(out); end
    ss = archived_data(oldRoot, "SS", .01, false, c);
    mid = nss_data(fullfile(newRoot,'E9_NSS_absolute_residual'), 2, false, c);
    pfc = archived_data(oldRoot, "PFC", .125, false, c);
    files = [mesh_figure([ss mid pfc], false, fullfile(out,'E9_combined_SS_NSS_PFC.pdf'), c); ...
             trajectory_figure(fullfile(oldRoot,'E9c'), c, fullfile(out,'E9c_NSS_trajectories.pdf'))];
    return
end

names = ["E8_NSS_mesh_uniform", "E9_NSS_absolute_residual", ...
         "E9b_NSS_beta1_contraction"];
dirs = fullfile(string(newRoot), names);
stems = fullfile(dirs, names);
% Keep the archived chart with the two original basic bounds intact.
stems(3) = stems(3) + "_refined";
d = nss_data(dirs(3), 1, false, c);
dr = readtable(fullfile(dirs(3), 'dr_history.csv'));
if study == "E9b"
    files = contraction_figure(d, dr, stems(3), c);
    return
end
a = nss_data(dirs(1), 2, true, c);
b = nss_data(dirs(2), 2, false, c);
files = [mesh_figure(a, true, stems(1), c); ...
         mesh_figure(b, false, stems(2), c); ...
         contraction_figure(d, dr, stems(3), c)];

for rel = [true false]
    if rel
        mid = a;
        name = 'E8_combined_SS_NSS_PFC';
    else
        mid = b;
        name = 'E9_combined_SS_NSS_PFC';
    end
    % A missing archive must never result in synthetic or digitized curves.
    try
        ss = archived_data(oldRoot, "SS", .01, rel, c);
        pfc = archived_data(oldRoot, "PFC", .125, rel, c);
    catch problem
        warning('phaseplot:MissingArchive', 'Cannot generate %s. %s', name, problem.message);
        continue
    end
    pair = mesh_figure([ss mid pfc], rel, fullfile(newRoot, name), c);
    files = [files; pair]; %#ok<AGROW>
end
end

function data = nss_data(folder, beta, rel, c)
path = fullfile(folder, 'history.csv');
t = readtable(path, 'TextType', 'string');
data.model = "NSS";
data.tau = c.tau;
for m = 1:(3-rel)
    for i = 1:numel(c.N)
        p = t(t.dt == c.tau & t.N == c.N(i) & t.solver == c.methods(m), :);
        assert(~isempty(p) && all(p.beta == beta), ...
            'Missing or incorrect beta in %s for N=%d, %s.', path, c.N(i), c.methods(m));
        ok = p.convergence_status(end) == "converged";
        if rel
            v = p.normalized_residual;
            tol = c.rel;
        else
            v = p.absolute_residual; % Recomputed from grid values, including sweep 0.
            tol = c.abs;
        end
        data.trace{i,m} = checked_trace(p.iteration, v, tol, ok, path);
    end
end
end

function data = archived_data(root, model, tau, rel, c)
if rel
    experiment = 'E8';
    file = 'iteration_history.csv';
else
    experiment = 'E9';
    file = 'absolute_history.csv';
end
folder = fullfile(root, experiment);
summary = readtable(fullfile(folder, [experiment '_summary.csv']), 'TextType', 'string');
ids = ["ADMM" "ADMM_J" "PSD"];
data.model = model;
data.tau = tau;
for m = 1:(3-rel)
    for i = 1:numel(c.N)
        row = summary(summary.model == model & summary.tau == tau & ...
            summary.method == ids(m) & summary.N == c.N(i), :);
        assert(height(row)==1, 'Expected one %s %s case for N=%d, %s.', ...
            experiment, model, c.N(i), ids(m));
        path = fullfile(folder, 'runs', row.case_id, 'repeat_1', file);
        p = readtable(path);
        p = p(p.step == 1,:); % Local step 1 is physical step 2.
        if rel
            assert(row.tolerance == c.rel, 'Unexpected threshold in %s.', path);
            h = checked_trace(p.k, p.R_h, c.rel, row.accepted, path);
            expected = row.common_iterations;
        else
            assert(all(p.absolute_tolerance==c.abs), 'Unexpected threshold in %s.', path);
            h = checked_trace(p.k, p.grid_residual, c.abs, row.accepted, path);
            expected = row.first_below_tolerance;
        end
        assert(~row.accepted || h.sweeps == expected, 'Inconsistent count in %s.', path);
        data.trace{i,m} = h;
    end
end
end

function h = checked_trace(k, v, tol, accepted, path)
assert(~isempty(k) && isequal(k, (0:numel(k)-1)'), 'Incomplete sweep indices in %s.', path);
h.k = k;
h.v = v;
h.sweeps = nan; % A failed run has a history but no successful count.
if accepted
    hit = find(v <= tol, 1);
    assert(~isempty(hit) && hit == numel(k) && all(isfinite(v) & v>=0), ...
        'Inconsistent stopping history in %s.', path);
    h.sweeps = k(hit);
end
end

function paths = mesh_figure(data, rel, stem, c)
nr = numel(data);
[fig, tiles] = canvas(nr);
cleanup = onCleanup(@() close(fig));
key = gobjects(1, 7-rel); % Line and ConstantLine objects share this legend.
for row = 1:nr
    a = data(row);
    tag = sprintf('%s, $\\tau=%g$', a.model, a.tau);
    if rel
        for m = 1:2
            ax = panel(tiles, 2*row-2+m, ...
                sprintf('%s / %s, $\\tau=%g$', a.model, c.methods(m), a.tau));
            ax.YScale = 'log';
            for i = 1:numel(c.N)
                h = a.trace{i,m};
                key(i) = grid_points(ax, h.k, h.v, i, c);
            end
            key(6) = tolerance_line(ax, c.rel);
            xlabel(ax, 'Iteration $k$', 'Interpreter','latex');
            ylabel(ax, 'Normalized residual $R_h^{(k)}$ (log scale)', 'Interpreter','latex');
        end
    else
        left = 'Absolute residual histories';
        right = 'Iterations versus grid size';
        if nr > 1
            left = tag;
            right = sprintf('%s, all grids', a.model);
        end
        ax = panel(tiles, 2*row-1, left);
        ax.YScale = 'log';
        shown = [1 3 5];
        for m = 1:3
            for j = 1:3
                h = a.trace{shown(j),m};
                % Stagger marker locations only. Every line uses every raw value.
                plot(ax, h.k, h.v, 'Color', c.colors(m,:), 'LineWidth', 1.1, ...
                    'LineStyle', c.styles{j}, 'Marker', c.markers{j}, ...
                    'MarkerIndices', j:3:numel(h.k), 'MarkerSize', 5);
            end
        end
        xlabel(ax, 'Iteration $k$', 'Interpreter','latex');
        ylabel(ax, 'Absolute residual $\|r_h^{(k)}\|_h$ (log scale)', 'Interpreter','latex');
        for i = 1:3
            key(i) = plot(ax, nan, nan, '-', 'Color', c.colors(i,:), ...
                'LineWidth', 1.4, 'DisplayName', c.methods(i));
            key(i+3) = plot(ax, nan, nan, 'Color', [.22 .22 .22], ...
                'LineStyle', c.styles{i}, 'Marker', c.markers{i}, ...
                'DisplayName', sprintf('$N=%d$', c.N(shown(i))));
        end
        key(7) = tolerance_line(ax, c.abs);
        sweep_panel(panel(tiles, 2*row, right), a, c);
    end
end
footer(key, numel(key));
paths = save_pair(fig, stem);
end

function paths = contraction_figure(a, dr, stem, c)
[fig, tiles] = canvas(2);
cleanup = onCleanup(@() close(fig));
ar = panel(tiles, 1, 'Absolute residual histories');
as = panel(tiles, 2, 'Iterations versus grid size');
ad = panel(tiles, 3, 'DR state increments');
aq = panel(tiles, 4, 'DR increment ratios and uniform bounds');
ar.YScale = 'log';
ad.YScale = 'log';
key = gobjects(1,10);
sweep_panel(as, a, c);
assert(~isempty(dr) && all(dr.beta==1 & dr.rho==1 & dr.dt==c.tau) && ...
    all(dr.epsilon_m==dr.epsilon_m(1) & dr.sigma==dr.sigma(1)), ...
    'Inconsistent ADMM contraction parameters.');
% Use the fixed-step, grid-independent bound, not the per-grid maximum.
tau = dr.dt(1);
rho = dr.rho(1);
kappa = sqrt(tau / (6*(dr.epsilon_m(1)^2 + dr.sigma(1)*tau)));
aa = rho*kappa;
bb = (9/8)/rho;
G = aa + bb + aa*bb;
assert(G > max([1 aa^2 bb^2]), 'The interior q_pw = q_2 branch does not apply.');
q = [(aa+bb)/(1+aa+bb), (aa+bb)/(2*sqrt(G))];
fprintf('Fixed-step NSS bounds: kappa = %.12g, q_1 = %.12g, q_pw = %.12g\n', ...
    kappa, q(1), q(2));
for i = 1:numel(c.N)
    h = a.trace{i,1}; % Standard ADMM only.
    p = dr(dr.N == c.N(i),:);
    assert(isequal(p.iteration,(1:h.k(end)-1)'), 'Missing DR increments for N=%d.', c.N(i));
    ratios = p.D_k(2:end)./p.D_k(1:end-1);
    assert(isnan(p.q_step(end)) && all(isfinite(ratios)) && ...
        all(abs(p.q_step(1:end-1)-ratios) <= 32*eps(max(1,abs(ratios)))), ...
        'Inconsistent DR increment ratios for N=%d.', c.N(i));
    key(i) = grid_points(ar, h.k, h.v, i, c);
    grid_points(ad, p.iteration, p.D_k, i, c);
    grid_points(aq, p.iteration, p.q_step, i, c);
    flag = logical(p.roundoff_flag);
    mark_roundoff(ad, p.iteration, p.D_k, flag);
    mark_roundoff(aq, p.iteration, p.q_step, flag);
end
tolerance_line(ar, c.abs);
for i = 1:3
    key(5+i) = plot(ar, nan, nan, '-', 'Marker', c.markers{i}, ...
        'Color', c.colors(i,:), 'LineWidth', 1.15, 'DisplayName', c.methods(i));
end
labels = {'Basic bound $q_1$','Refined bound $q_{\mathrm{pw}}$'};
styles = {'--','-.'};
for j = 1:2
    color = [.14 .14 .14] + .33*(j-1);
    yline(aq, q(j), styles{j}, 'Color', color, 'LineWidth', 1.3);
    key(8+j) = plot(ar, nan, nan, styles{j}, 'Color', color, ...
        'LineWidth', 1.3, 'DisplayName', labels{j});
end
for ax = [ar ad aq]
    xlabel(ax, 'Iteration $k$', 'Interpreter','latex');
end
ylabel(ar, 'Absolute residual $\|r_h^{(k)}\|_h$ (log scale)', 'Interpreter','latex');
ylabel(ad, 'Increment $D_k$ (log scale)', 'Interpreter','latex');
ylabel(aq, 'Ratio $D_{k+1}/D_k$', 'Interpreter','latex');
footer(key, 5);
paths = save_pair(fig, stem);
end

function mark_roundoff(ax, k, v, flag)
use = flag & isfinite(v);
if any(use)
    plot(ax, k(use), v(use), 'rx', 'LineWidth', 1.4, 'MarkerSize', 10);
    subtitle(ax, 'Crosses mark roundoff-limited values', 'Interpreter','latex');
end
end

function paths = trajectory_figure(folder, c, stem)
% No interpolation or smoothing. The maximum and mean include BE and
% any zero-sweep acceptances. Never replace a failed solve by the cap.
if nargin < 3, stem = fullfile(folder,'E9c_NSS_trajectories'); end
t = readtable(fullfile(folder, 'E9c_steps.csv'), 'TextType','string');
s = readtable(fullfile(folder, 'E9c_summary.csv'), 'TextType','string');
j = (1:100)';
policy = ["Reset" "Reuse"];
ns = numel(c.N);
assert(height(t)==4*ns*numel(j) && height(s)==4*ns && ...
    all(t.model=="NSS" & t.convergence_status=="converged") && ...
    all(s.model=="NSS" & s.convergence_status=="converged"), ...
    'E9c requires 20 complete NSS trajectories.');
counts = zeros(numel(j),ns,2,2);
for m = 1:2
    for r = 1:2
        for i = 1:ns
            sel = @(v) v.solver==c.methods(m) & v.restart_strategy==policy(r) & v.N==c.N(i);
            rows = sortrows(t(sel(t),:), 'time_step');
            stats = s(sel(s),:);
            h = rows.inner_iterations;
            f = rows.final_absolute_residual;
            assert(isequal(rows.time_step,j) && all(abs(rows.physical_time-c.tau*j)<1e-13) && ...
                all(h==floor(h) & h>=0 & h<=500 & rows.zero_sweep==(h==0)) && ...
                all(isfinite(f) & f>=0 & f<=c.abs) && isequal(cumsum(h),rows.cumulative_iterations), ...
                'Invalid E9c trajectory for N=%d, %s, %s.', c.N(i), c.methods(m), policy(r));
            assert(height(stats)==1 && stats.successful_steps==numel(j) && ...
                max(h)==stats.max_iterations && abs(mean(h)-stats.mean_iterations)<1e-12 && ...
                sum(h)==stats.total_iterations && median(h)==stats.median_iterations && ...
                nnz(h==0)==stats.zero_sweep_count, ...
                'E9c summary disagrees with steps for N=%d, %s, %s.', c.N(i), c.methods(m), policy(r));
            counts(:,i,m,r) = h;
        end
    end
end

[fig, tiles] = canvas(2);
cleanup = onCleanup(@() close(fig));
key = gobjects(1,ns+4);
for m = 1:2
    ax = panel(tiles, m, sprintf('%s / Reuse', c.methods(m)));
    if m==1
        first = ax;
    end
    for i = 1:ns
        % Stagger only the markers so that coincident curves are visible.
        h = plot(ax, j, counts(:,i,m,2), '-', 'Color',c.colors(i,:), ...
            'LineWidth',1.1, 'Marker',c.markers{i}, 'MarkerSize',5.5, ...
            'MarkerIndices',2*i-1:10:numel(j), 'DisplayName',sprintf('$N=%d$',c.N(i)));
        if m==1
            key(i) = h;
        end
    end
    xlim(ax,[0 101]);
    xticks(ax,[1 25 50 75 100]);
    xlabel(ax,'Time step $j$', 'Interpreter','latex');
    ylabel(ax,'Inner iterations $k_j$', 'Interpreter','latex');
end

titles = {'Maximum iteration count','Mean iteration count'};
ylabs = {'$\max_j k_j$', '$\overline{k}$'};
styles = {'--','-'};
for p = 1:2
    ax = panel(tiles, 2+p, titles{p});
    for m = 1:2
        for r = 1:2
            if p==1
                y = max(counts(:,:,m,r),[],1);
            else
                y = mean(counts(:,:,m,r),1);
            end
            idx = 2*(m-1)+r;
            options = {'LineStyle',styles{r},'LineWidth',1.15, ...
                'Color',c.colors(m,:), 'Marker',c.markers{idx}, 'MarkerSize',6, ...
                'DisplayName',sprintf('%s / %s',c.methods(m),policy(r))};
            plot(ax,c.N,y,options{:});
            if p==1
                key(ns+idx) = plot(first,nan,nan,options{:});
            end
        end
    end
    ax.XScale = 'log';
    xlim(ax,[min(c.N)/1.12 max(c.N)*1.12]);
    xticks(ax,c.N);
    xticklabels(ax,compose('$%d$',c.N));
    xlabel(ax,'Grid size $N$', 'Interpreter','latex');
    ylabel(ax,ylabs{p}, 'Interpreter','latex');
end
footer(key,ns);
paths = save_pair(fig,stem);
end

function sweep_panel(ax, a, c)
counts = cellfun(@(h) h.sweeps, a.trace);
largest = max([1; counts(isfinite(counts))]);
step = max(1,ceil(largest/5));
upper = ceil(largest/step)*step;
for m = 1:3
    plot(ax, c.N, counts(:,m), '-', 'Marker', c.markers{m}, ...
        'Color', c.colors(m,:), 'LineWidth', 1.15, 'MarkerSize', 6);
    miss = isnan(counts(:,m));
    if any(miss)
        plot(ax, c.N(miss), -step*ones(1,nnz(miss)), 'x', ...
            'Color', c.colors(m,:), 'LineWidth', 1.3, 'MarkerSize', 8);
    end
end
ax.XScale = 'log';
xlim(ax, [min(c.N)/1.12 max(c.N)*1.12]);
xticks(ax, c.N);
xticklabels(ax, compose('$%d$',c.N));
if any(isnan(counts),'all')
    ylim(ax, [-1.5*step upper+.45*step]);
    yticks(ax, [-step 0:step:upper]);
    yticklabels(ax, ["NR" compose('$%d$',0:step:upper)]);
    subtitle(ax, 'NR denotes a missed tolerance', 'Interpreter','latex');
else
    ylim(ax, [0 upper+.45*step]);
    yticks(ax, 0:step:upper);
end
xlabel(ax, 'Grid size $N$', 'Interpreter','latex');
ylabel(ax, 'Iterations to $10^{-6}$', 'Interpreter','latex');
end

function h = grid_points(ax, k, v, i, c)
h = plot(ax, k, v, 'LineStyle','none', 'Marker', c.markers{i}, ...
    'Color', c.colors(i,:), 'MarkerSize', 8-.65*(i-1), 'LineWidth', 1.05, ...
    'DisplayName', sprintf('$N=%d$', c.N(i)));
end

function h = tolerance_line(ax, value)
h = yline(ax, value, '--', 'Color', [.42 .42 .42], 'LineWidth', 1, ...
    'DisplayName', sprintf('$10^{%d}$ tolerance', round(log10(value))));
end

function [fig, tiles] = canvas(rows)
fig = figure('Visible','off', 'Color','w', 'Position',[100 100 985 312*rows+58]);
tiles = tiledlayout(fig, rows, 2, 'TileSpacing','compact', 'Padding','compact');
end

function ax = panel(tiles, id, text)
ax = nexttile(tiles, id);
hold(ax,'on');
set(ax, 'TickLabelInterpreter','latex', 'FontSize',13, ...
    'LineWidth',.9, 'Box','on', 'Color','w', ...
    'XLimitMethod','padded', 'YLimitMethod','padded');
title(ax, sprintf('(%c) %s', 'a'+id-1, text), ...
    'Interpreter','latex', 'FontWeight','normal');
end

function footer(handles, cols)
lg = legend(handles, 'Interpreter','latex', 'FontSize',12, ...
    'Orientation','horizontal', 'NumColumns',cols, 'Box','off');
lg.Layout.Tile = 'south';
end

function paths = save_pair(fig, stem)
if endsWith(stem,'.pdf')
    paths = string(stem);
    exportgraphics(fig, paths, 'ContentType','vector', 'BackgroundColor','white');
    fprintf('Saved %s\n', paths);
    return
end
paths = string(stem) + [".pdf" ".png"];
exportgraphics(fig, paths(1), 'ContentType','vector', 'BackgroundColor','white');
exportgraphics(fig, paths(2), 'Resolution',300, 'BackgroundColor','white');
fprintf('Saved %s and %s\n', paths(1), paths(2));
end
