function plot_order2_experiments(resultsRoot)
%PLOT_ORDER2_EXPERIMENTS Plot completed BDF2 runs in the order-one style.
resultsRoot = char(resultsRoot);
addpath(fullfile(fileparts(mfilename('fullpath')), '..','..','..','..','experiment','matlab'));
planFile = fullfile(resultsRoot, 'plan.csv');
if ~isfile(planFile)
    error('Missing experiment plan: %s', planFile);
end
plan = readtable(planFile, 'TextType', 'string');
for model = ["SS", "NSS"]
    selected = plan(plan.model == model, :);
    if isempty(selected)
        continue;
    end
    output = fullfile(resultsRoot, char(model));
    if ~isfolder(output)
        mkdir(output);
    end
    reportFile = fullfile(output, 'results.txt');
    fid = fopen(reportFile, 'w', 'n', 'UTF-8');
    if fid < 0
        error('Cannot write %s', reportFile);
    end
    cleanup = onCleanup(@() fclose(fid));
    rule = repmat('=', 1, 78);
    fprintf(fid, '%s\n%s: stabilized BDF2 MBE experiments\n%s\n', rule, model, rule);
    fprintf(fid, 'sigma=0.125, startup=BE convex splitting, beta=2 for NSS.\n');
    fprintf(fid, 'Selected ADMM rho=%g. PSD ignores rho.\n', selected.rho(1));
    fprintf(fid, 'Only completed runs are plotted. Timings sum C++ step_seconds.\n');
    plot_accuracy(selected, resultsRoot, output, fid, model);
    plot_coarsening(selected, resultsRoot, output, fid, model);
    plot_efficiency(selected, resultsRoot, output, fid, model);
    clear cleanup
    fprintf('Saved %s summary to %s\n', model, output);
end
end

function record = completed_run(root, row)
record = [];
file = fullfile(root, 'runs', char(row.id), 'diagnostics.csv');
if ~isfile(file)
    return;
end
data = readtable(file);
if isempty(data)
    return;
end
expected = round(row.T / row.tau);
if data.step(end) == expected && data.accepted(end) == 1
    record = data;
end
end

function plot_accuracy(plan, root, output, fid, model)
fprintf(fid, '\n%s\nACCURACY\n%s\n', repmat('-', 1, 78), repmat('-', 1, 78));
fig = new_figure(char(model + " smooth-data accuracy"), [80 80 1300 560]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
hasData = false;
color = [0 0.447 0.741];
for study = ["time", "space"]
    ax = nexttile(layout);
    hold(ax, 'on');
    rows = plan(plan.study == study, :);
    x = []; e2 = []; einf = [];
    for i = 1:height(rows)
        data = completed_run(root, rows(i, :));
        if isempty(data)
            fprintf(fid, '%s pending\n', rows.id(i));
            continue;
        end
        coordinate = rows.tau(i);
        if study == "space"
            coordinate = rows.length(i) / rows.n(i);
        end
        x(end+1) = coordinate; %#ok<AGROW>
        e2(end+1) = data.error_l2(end); %#ok<AGROW>
        einf(end+1) = data.error_linf(end); %#ok<AGROW>
        fprintf(fid, '%s  x=%.10g  L2=%.10e  Linf=%.10e  steps=%d\n', ...
            rows.id(i), coordinate, e2(end), einf(end), data.step(end));
    end
    valid = isfinite(x) & x > 0 & isfinite(e2) & e2 > 0 & ...
        isfinite(einf) & einf > 0;
    x = x(valid); e2 = e2(valid); einf = einf(valid);
    if isempty(x)
        pending_panel(ax, 'Pending: no completed accuracy series');
        continue;
    end
    hasData = true;
    [x, order] = sort(x);
    e2 = e2(order); einf = einf(order);
    loglog(ax, x, e2, 'o-', 'LineWidth', 1.5, 'MarkerSize', 6, ...
        'Color', color, 'DisplayName', '$L^2$');
    loglog(ax, x, einf, 's--', 'LineWidth', 1.5, 'MarkerSize', 6, ...
        'Color', color, 'DisplayName', '$L^\infty$');
    if numel(x) >= 2
        p2 = polyfit(log(x), log(e2), 1);
        pinf = polyfit(log(x), log(einf), 1);
        fprintf(fid, '%s all-point log-log slope: L2=%.6f, Linf=%.6f\n', ...
            study, p2(1), pinf(1));
    end
    xlabel(ax, '$\tau$', 'Interpreter', 'latex');
    if study == "space"
        xlabel(ax, '$h$', 'Interpreter', 'latex');
    end
    ylabel(ax, 'Discrete error', 'Interpreter', 'latex');
    title(ax, char(study + " refinement"), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
    set(ax, 'XScale', 'log', 'YScale', 'log');
    apply_curve_style(ax);
    axis(ax, 'padded');
    legend(ax, 'Interpreter', 'latex', 'Location', 'best', 'FontSize', 12);
end
sgtitle(layout, char(model + ": smooth manufactured-solution accuracy"), ...
    'Interpreter', 'latex', 'FontWeight', 'normal');
if hasData
    exportgraphics(fig, fullfile(output, 'accuracy.pdf'), 'ContentType', 'vector');
end
close(fig);
end

function plot_coarsening(plan, root, output, fid, model)
rows = plan(plan.study == "coarsening", :);
if isempty(rows)
    return;
end
fprintf(fid, '\n%s\nRANDOM-INITIAL-DATA COARSENING\n%s\n', ...
    repmat('-', 1, 78), repmat('-', 1, 78));
available = false(height(rows), 1);
radius = 0;
for i = 1:height(rows)
    data = completed_run(root, rows(i, :));
    available(i) = ~isempty(data);
    if ~available(i)
        fprintf(fid, '%s pending\n', rows.id(i));
        continue;
    end
    fprintf(fid, '%s  epsilon=%.5g  total_step_seconds=%.8g  mean_iterations=%.4g\n', ...
        rows.id(i), rows.epsilon(i), sum(data.step_seconds(2:end)), ...
        mean(data.iterations(2:end)));
    fields = read_order2_fields(fullfile(root, 'runs', char(rows.id(i)), 'fields.bin'));
    for frame = 1:numel(fields.u)
        radius = max(radius, max(abs(fields.u{frame}(:))));
    end
end
if ~any(available)
    return;
end
radius = max(radius, eps);
times = unique([0 1 10 max(rows.T)]);
times = times(times <= max(rows.T));
fig = new_figure(char(model + " coarsening snapshots"), [60 60 1400 1000]);
layout = tiledlayout(fig, height(rows), numel(times), ...
    'TileSpacing', 'compact', 'Padding', 'compact');
colormap(fig, bone(256));
volumePDF = fullfile(output, 'coarsening_3d.pdf');
appendVolume = false;
for i = 1:height(rows)
    fields = [];
    if available(i)
        fields = read_order2_fields(fullfile(root, 'runs', char(rows.id(i)), 'fields.bin'));
        if fields.dimension == 3
            frames = find(ismembertol(fields.time,times,1e-12,'DataScale',max(1,max(times))));
            if ~isempty(frames)
                x = ((0:fields.nx-1)+.5)*rows.length(i)/fields.nx;
                y = ((0:fields.ny-1)+.5)*rows.length(i)/fields.ny;
                z = ((0:fields.nz-1)+.5)*rows.length(i)/fields.nz;
                heading = sprintf('%s, $\\varepsilon=%g$, $\\tau=%g$',model,rows.epsilon(i),rows.tau(i));
                phaseplot.isosurface_page(volumePDF,fields.time(frames),@(k) permute(fields.u{frames(k)},[2 1 3]), ...
                    x,y,z,heading,appendVolume);
                appendVolume = true;
            end
        end
    end
    for frame = 1:numel(times)
        ax = nexttile(layout);
        height_panel(ax, fields, times(frame), rows.length(i), radius);
        title(ax, sprintf('$\\epsilon=%.3g,\\ t=%.4g$', rows.epsilon(i), times(frame)), ...
            'Interpreter', 'latex', 'FontWeight', 'normal', 'FontSize', 11);
    end
end
if appendVolume
    fprintf(fid, 'coarsening_3d.pdf: height isosurfaces at the mean of the first saved frame of each run.\n');
end
sgtitle(layout, sprintf('%s: shared random initial field, $\\tau=%.4g$; common color limits', ...
    model, rows.tau(1)), 'Interpreter', 'latex', 'FontWeight', 'normal');
pdf = fullfile(output, 'coarsening.pdf');
exportgraphics(fig, pdf, 'ContentType', 'image', 'Resolution', 220);
close(fig);

fig = new_figure(char(model + " coarsening energy"), [60 60 1200 560]);
ax = axes(fig);
hold(ax, 'on');
colors = lines(height(rows));
for i = 1:height(rows)
    if ~available(i)
        continue;
    end
    data = completed_run(root, rows(i, :));
    indices = unique(round(linspace(1, height(data), min(height(data), 2000))));
    plot(ax, data.time(indices), data.energy(indices), '-', 'LineWidth', 1.5, ...
        'Color', colors(i,:), ...
        'DisplayName', sprintf('$\\epsilon=%.3g$', rows.epsilon(i)));
end
xlim(ax, [0 max(rows.T)]);
xlabel(ax, 'Time $t$', 'Interpreter', 'latex');
ylabel(ax, 'Energy $E_h$', 'Interpreter', 'latex');
title(ax, char(model + ": energy (raw accepted samples)"), ...
    'Interpreter', 'latex', 'FontWeight', 'normal');
apply_curve_style(ax);
legend(ax, 'Interpreter', 'latex', 'Location', 'best', 'FontSize', 12);
exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', true);
close(fig);
end

function height_panel(ax, fields, time, length, radius)
if isempty(fields)
    pending_panel(ax, 'Pending');
    return;
end
index = find(abs(fields.time - time) <= 128 * eps(max(1, time)), 1);
if isempty(index)
    pending_panel(ax, 'Snapshot not saved');
    return;
end
x = ((0:fields.nx-1) + 0.5) * length / fields.nx;
y = ((0:fields.ny-1) + 0.5) * length / fields.ny;
values = fields.u{index};
if fields.dimension == 3
    lower = floor((fields.nz + 1) / 2);
    upper = ceil((fields.nz + 1) / 2);
    values = mean(values(:,:,lower:upper), 3).';
end
hx = x(2) - x(1);
hy = y(2) - y(1);
[X, Y] = meshgrid([x(1)-hx, x, x(end)+hx], ...
    [y(1)-hy, y, y(end)+hy]);
values = values([end, 1:end, 1], [end, 1:end, 1]);
surface = pcolor(ax, X, Y, values);
set(surface, 'LineStyle', 'none', 'EdgeColor', 'none', 'FaceColor', 'interp');
clim(ax, [-radius, radius]);
axis(ax, [x(1)-hx/2, x(end)+hx/2, y(1)-hy/2, y(end)+hy/2]);
daspect(ax, [1 1 1]);
axis(ax, 'off');
end

function plot_efficiency(plan, root, output, fid, model)
rows = plan(plan.study == "efficiency" | plan.study == "smoke", :);
if isempty(rows)
    return;
end
fprintf(fid, '\n%s\nSOLVER EFFICIENCY\n%s\n', ...
    repmat('-', 1, 78), repmat('-', 1, 78));
rows.wall_s = nan(height(rows), 1);
rows.mean_iterations = nan(height(rows), 1);
rows.completed = false(height(rows), 1);
for i = 1:height(rows)
    data = completed_run(root, rows(i, :));
    if isempty(data)
        fprintf(fid, '%s pending\n', rows.id(i));
        continue;
    end
    rows.completed(i) = true;
    rows.wall_s(i) = sum(data.step_seconds(2:end));
    rows.mean_iterations(i) = mean(data.iterations(2:end));
    fprintf(fid, '%s  N=%d  tau=%.8g  method=%s  total_step_seconds=%.8g  mean_iter=%.5g  max_iter=%d\n', ...
        rows.id(i), rows.n(i), rows.tau(i), rows.method(i), ...
        rows.wall_s(i), rows.mean_iterations(i), max(data.iterations(2:end)));
end
if ~any(rows.completed)
    return;
end
methods = ["ADMM", "ADMM_J", "PSD"];
colors = [0 0.447 0.741; 0.466 0.674 0.188; 0.85 0.325 0.098];
steps = unique(rows.tau);
grids = unique(rows.n);
pdf = fullfile(output, 'efficiency.pdf');
for scaling = ["grid", "time"]
    levels = steps;
    position = [60 60 1250 950];
    if scaling == "time"
        levels = grids;
        position = [60 60 1250 1200];
    end
    fig = new_figure(char(model + " " + scaling + " scaling"), position);
    layout = tiledlayout(fig, numel(levels), 2, ...
        'TileSpacing', 'compact', 'Padding', 'compact');
    for group = 1:numel(levels)
        for metric = 1:2
            ax = nexttile(layout);
            if scaling == "grid"
                subset = rows(rows.tau == levels(group), :);
                heading = sprintf('$\\tau=%.4g$', levels(group));
            else
                subset = rows(rows.n == levels(group), :);
                heading = sprintf('$N=%g$', levels(group));
            end
            cost_panel(ax, subset, methods, colors, metric, scaling);
            title(ax, heading, 'Interpreter', 'latex', 'FontWeight', 'normal');
        end
    end
    if scaling == "grid"
        heading = sprintf('%s: grid dependence, fixed ADMM $\\rho=%.4g$', ...
            model, rows.rho(1));
    else
        heading = sprintf('%s: time-step dependence, fixed ADMM $\\rho=%.4g$', ...
            model, rows.rho(1));
    end
    sgtitle(layout, heading, 'Interpreter', 'latex', 'FontWeight', 'normal');
    exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', scaling == "time");
    close(fig);
end
fig = new_figure(char(model + " second-step residuals"), [60 60 1300 560]);
layout = tiledlayout(fig, 1, numel(steps), ...
    'TileSpacing', 'compact', 'Padding', 'compact');
for group = 1:numel(steps)
    ax = nexttile(layout);
    subset = rows(rows.n == max(grids) & rows.tau == steps(group), :);
    residual_panel(ax, subset, root, fid, methods, colors);
    title(ax, sprintf('$N=%g,\\ \\tau=%.4g$', max(grids), steps(group)), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
end
sgtitle(layout, char(model + ": all positive physical-step-2 residual samples"), ...
    'Interpreter', 'latex', 'FontWeight', 'normal');
exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', true);
close(fig);
end

function cost_panel(ax, rows, methods, colors, metric, scaling)
hold(ax, 'on');
for m = 1:numel(methods)
    subset = rows(rows.method == methods(m), :);
    x = subset.n;
    if scaling == "time"
        x = subset.tau;
    end
    y = subset.wall_s;
    if metric == 2
        y = subset.mean_iterations;
    end
    valid = subset.completed & isfinite(x) & x > 0 & isfinite(y) & y > 0;
    [x, order] = sort(x);
    y = y(order);
    y(~valid(order)) = NaN;
    if isempty(x)
        continue;
    end
    loglog(ax, x, y, 'o-', 'Color', colors(m,:), 'LineWidth', 1.5, ...
        'MarkerSize', 6, 'DisplayName', char(solver_label(methods(m))));
end
xlabel(ax, '$N$', 'Interpreter', 'latex');
if scaling == "time"
    xlabel(ax, '$\tau$', 'Interpreter', 'latex');
    xticks(ax, unique(rows.tau));
else
    xticks(ax, unique(rows.n));
end
ylabel(ax, 'Wall time (s)', 'Interpreter', 'latex');
if metric == 2
    ylabel(ax, 'Mean nonlinear iterations', 'Interpreter', 'latex');
end
set(ax, 'XScale', 'log', 'YScale', 'log');
apply_curve_style(ax);
if ~isempty(findobj(ax, 'Type', 'Line'))
    legend(ax, 'Interpreter', 'latex', 'Location', 'best', 'FontSize', 10);
end
pending = sum(~rows.completed);
if pending > 0
    text(ax, 0.03, 0.04, sprintf('%d solver configurations pending', pending), ...
        'Units', 'normalized', 'FontSize', 10, 'BackgroundColor', 'white');
end
end

function residual_panel(ax, rows, root, fid, methods, colors)
hold(ax, 'on');
fitText = strings(0, 1);
for m = 1:numel(methods)
    selected = rows(rows.method == methods(m) & rows.completed, :);
    if height(selected) ~= 1
        continue;
    end
    file = fullfile(root, 'runs', char(selected.id), 'inner_history.csv');
    if ~isfile(file)
        continue;
    end
    history = readtable(file);
    valid = history.step == 2 & isfinite(history.k) & ...
        isfinite(history.pde_scaled_norm) & history.pde_scaled_norm > 0;
    k = history.k(valid);
    residual = history.pde_scaled_norm(valid);
    if isempty(k)
        continue;
    end
    label = solver_label(methods(m));
    semilogy(ax, k, residual, 'o', 'LineWidth', 1, 'MarkerSize', 5, ...
        'Color', colors(m,:), 'DisplayName', char(label));
    if numel(k) >= 2
        coefficients = polyfit(k, log(residual), 1);
        fitted = polyval(coefficients, k);
        spread = sum((log(residual) - mean(log(residual))).^2);
        r2 = NaN;
        if spread > 0
            r2 = 1 - sum((log(residual) - fitted).^2) / spread;
        end
        q = exp(coefficients(1));
        fprintf(fid, '%s physical-step-2 residual fit: q=%.8g  R2=%.6g  points=%d\n', ...
            selected.id, q, r2, numel(k));
        semilogy(ax, k, exp(fitted), '-', 'LineWidth', 1.5, ...
            'Color', colors(m,:), 'HandleVisibility', 'off');
        fitText(end+1, 1) = sprintf('%s: $q=%.6f,\\ R^2=%.6f$', ...
            label, q, r2); %#ok<AGROW>
    end
end
xlabel(ax, 'Nonlinear iteration $k$', 'Interpreter', 'latex');
ylabel(ax, 'Scaled residual $\|\mathcal{R}(u^{(k)})\|_h$', ...
    'Interpreter', 'latex');
set(ax, 'YScale', 'log');
apply_curve_style(ax);
if ~isempty(findobj(ax, 'Type', 'Line'))
    legend(ax, 'Location', 'northeast', 'Interpreter', 'latex', 'FontSize', 13);
end
if ~isempty(fitText)
    text(ax, 0.04, 0.07, cellstr(fitText), 'Units', 'normalized', ...
        'Interpreter', 'latex', 'FontSize', 11, 'VerticalAlignment', 'bottom', ...
        'BackgroundColor', 'white', 'EdgeColor', 'black', 'Margin', 6);
end
end

function label = solver_label(method)
label = string(method);
label(label == "ADMM_J") = "ADMM-S";
end

function pending_panel(ax, message)
axis(ax, 'off');
text(ax, 0.5, 0.5, message, 'Units', 'normalized', ...
    'HorizontalAlignment', 'center', 'FontSize', 12, ...
    'Color', [0.45 0.45 0.45]);
end

function fig = new_figure(label, position)
fig = figure('Visible', 'off', 'Color', 'w', 'Name', char(label), ...
    'Position', position);
end

function apply_curve_style(ax)
set(ax, 'FontSize', 16, 'LineWidth', 1, 'Box', 'on', ...
    'XGrid', 'off', 'YGrid', 'off', 'ZGrid', 'off', ...
    'XMinorGrid', 'off', 'YMinorGrid', 'off', 'ZMinorGrid', 'off');
end
