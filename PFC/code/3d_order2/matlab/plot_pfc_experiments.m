function plot_pfc_experiments(root)
%PLOT_PFC_EXPERIMENTS Read saved three-dimensional second-order stabilized BDF2 PFC experiments.
root = char(root);
addpath(fullfile(fileparts(mfilename('fullpath')), '..','..','..','..','experiment','matlab'));
plan = readtable(fullfile(root, 'plan.csv'), 'TextType', 'string');
records = cell(height(plan), 1);
plan.seconds = nan(height(plan), 1);
plan.mean_iterations = nan(height(plan), 1);
fid = fopen(fullfile(root, 'results.txt'), 'w', 'n', 'UTF-8');
if fid < 0
    error('Cannot create PFC results report.');
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'Three-dimensional standard PFC: second-order stabilized BDF2 convex splitting\n');
fprintf(fid, 'Efficiency timings include assembly and final independent verification.\n');
fprintf(fid, 'Efficiency uses identical ADMM-generated history; only step 2 is compared.\n');
for i = 1:height(plan)
    file = fullfile(root, 'runs', plan.id(i), 'diagnostics.csv');
    if ~isfile(file)
        continue;
    end
    data = readtable(file);
    if isempty(data) || data.step(end) ~= round(plan.T(i) / plan.tau(i)) || ~data.accepted(end)
        continue;
    end
    records{i} = data;
    selected = data.step > 0;
    if plan.study(i) == "efficiency"
        selected = data.step == 2;
    end
    plan.seconds(i) = sum(data.step_seconds(selected));
    plan.mean_iterations(i) = mean(data.iterations(selected));
    fprintf(fid, '\n%s\n%s  N=%d  tau=%g  epsilon=%g  method=%s\n', ...
        repmat('-', 1, 72), plan.id(i), plan.n(i), plan.tau(i), ...
        plan.pfc_epsilon(i), plan.method(i));
    fprintf(fid, 'seconds=%.8g  mean_iterations=%.6g  max_iterations=%d\n', ...
        plan.seconds(i), plan.mean_iterations(i), max(data.iterations(selected)));
    fprintf(fid, 'Full trajectory solve seconds (BE startup included)=%.8g\n', ...
        sum(data.step_seconds(data.step > 0)));
end
plot_accuracy(plan, records, root, fid);
plot_efficiency(plan, root, fid);
plot_residual_time(plan, root);
plot_coarsening(plan, records, root, fid);
fprintf('Saved PFC figures and results.txt to %s\n', root);
end

function plot_accuracy(plan, records, root, fid)
indices = find(plan.study == "accuracy" & isfinite(plan.seconds));
if isempty(indices)
    return;
end
tau = plan.tau(indices);
e2 = cellfun(@(d) d.error_l2(end), records(indices));
einf = cellfun(@(d) d.error_linf(end), records(indices));
[tau, order] = sort(tau, 'descend');
e2 = e2(order);
einf = einf(order);
fig = new_figure([80 80 900 600]);
ax = axes(fig);
hold(ax, 'on');
color = [0 .447 .741];
loglog(ax, tau, e2, 'o-', 'Color', color, 'LineWidth', 1.5, 'DisplayName', '$L^2$');
loglog(ax, tau, einf, 's--', 'Color', color, 'LineWidth', 1.5, 'DisplayName', '$L^\infty$');
loglog(ax, tau, e2(end) * (tau / tau(end)).^2, 'k:', 'LineWidth', 1.2, 'DisplayName', '$O(\tau^2)$');
set(ax, 'XScale', 'log', 'YScale', 'log');
xlabel(ax, '$\tau$', 'Interpreter', 'latex');
ylabel(ax, 'Discrete error', 'Interpreter', 'latex');
apply_style(ax);
legend(ax, 'Interpreter', 'latex', 'Location', 'best');
fprintf(fid, '\n%s\nTemporal accuracy\n tau          L2             order       Linf           order\n', ...
    repmat('=', 1, 72));
for i = 1:numel(tau)
    p2 = NaN;
    pinf = NaN;
    if i > 1
        p2 = log(e2(i-1) / e2(i)) / log(tau(i-1) / tau(i));
        pinf = log(einf(i-1) / einf(i)) / log(tau(i-1) / tau(i));
    end
    fprintf(fid, '%.6e  %.8e  %.4f  %.8e  %.4f\n', tau(i), e2(i), p2, einf(i), pinf);
end
exportgraphics(fig, fullfile(root, 'accuracy.pdf'), 'ContentType', 'vector');
close(fig);
end

function plot_efficiency(plan, root, fid)
rows = plan((plan.study == "efficiency" | plan.study == "smoke") & isfinite(plan.seconds), :);
if isempty(rows)
    return;
end
methods = ["ADMM", "ADMM_J", "PSD"];
labels = ["ADMM", "ADMM-S", "PSD"];
colors = [0 .447 .741; .466 .674 .188; .85 .325 .098];
steps = unique(rows.tau);
grids = unique(rows.n);
pdf = fullfile(root, 'efficiency.pdf');
for scaling = ["grid", "time"]
    levels = steps;
    if scaling == "time"
        levels = grids;
    end
    fig = new_figure([60 60 1250 max(560, 320 * numel(levels))]);
    layout = tiledlayout(fig, numel(levels), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for t = 1:numel(levels)
        for metric = 1:2
            ax = nexttile(layout);
            hold(ax, 'on');
            for m = 1:3
                if scaling == "grid"
                    group = rows(rows.tau == levels(t) & rows.method == methods(m), :);
                    coordinate = group.n;
                else
                    group = rows(rows.n == levels(t) & rows.method == methods(m), :);
                    coordinate = group.tau;
                end
                [x, order] = sort(coordinate);
                y = group.seconds;
                if metric == 2
                    y = group.mean_iterations;
                end
                loglog(ax, x, y(order), 'o-', 'Color', colors(m,:), ...
                    'LineWidth', 1.5, 'DisplayName', labels(m));
            end
            set(ax, 'XScale', 'log', 'YScale', 'log');
            if scaling == "grid"
                xlabel(ax, '$N$', 'Interpreter', 'latex');
                title(ax, sprintf('$\\tau=%g$', levels(t)), ...
                    'Interpreter', 'latex', 'FontWeight', 'normal');
            else
                xlabel(ax, '$\tau$', 'Interpreter', 'latex');
                title(ax, sprintf('$N=%g$', levels(t)), ...
                    'Interpreter', 'latex', 'FontWeight', 'normal');
            end
            if metric == 1
                ylabel(ax, 'Solve time (s)');
            else
                ylabel(ax, 'Nonlinear iterations');
            end
            apply_style(ax);
            legend(ax, 'Location', 'best');
        end
    end
    exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', scaling == "time");
    close(fig);
end
fig = new_figure([60 60 1400 560]);
layout = tiledlayout(fig, 1, numel(steps), 'TileSpacing', 'compact', 'Padding', 'compact');
for t = 1:numel(steps)
    ax = nexttile(layout);
    hold(ax, 'on');
    fits = strings(0, 1);
    for m = 1:3
        row = rows(rows.n == max(grids) & rows.tau == steps(t) & rows.method == methods(m), :);
        if isempty(row)
            continue;
        end
        history = readtable(fullfile(root, 'runs', row.id(1), 'inner_history.csv'));
        valid = history.step == 2 & isfinite(history.opt_norm) & ...
            history.opt_norm > 0 & isfinite(history.k);
        k = history.k(valid);
        residual = history.opt_norm(valid);
        if isempty(k)
            continue;
        end
        semilogy(ax, k, residual, 'o', 'Color', colors(m,:), ...
            'MarkerSize', 5, 'DisplayName', labels(m));
        if numel(k) >= 2
            coefficients = polyfit(k, log(residual), 1);
            predicted = polyval(coefficients, k);
            spread = sum((log(residual) - mean(log(residual))).^2);
            r2 = NaN;
            if spread > 0
                r2 = 1 - sum((log(residual) - predicted).^2) / spread;
            end
            semilogy(ax, k, exp(predicted), '-', 'Color', colors(m,:), ...
                'LineWidth', 1.5, 'HandleVisibility', 'off');
            fits(end+1) = sprintf('%s: $q=%.5f,\\ R^2=%.5f$', labels(m), exp(coefficients(1)), r2); %#ok<AGROW>
            fprintf(fid, '%s: all-positive-point opt-residual fit, q=%.8g, R2=%.6g, samples=%d\n', ...
                row.id(1), exp(coefficients(1)), r2, numel(k));
        end
    end
    set(ax, 'YScale', 'log');
    apply_style(ax);
    xlabel(ax, 'Nonlinear iteration $k$', 'Interpreter', 'latex');
    ylabel(ax, '$\|r_{\mathrm{opt}}\|_h$', 'Interpreter', 'latex');
    title(ax, sprintf('$N=%d,\\ \\tau=%g$', max(grids), steps(t)), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
    legend(ax, 'Location', 'northeast');
    if ~isempty(fits)
        text(ax, .04, .07, cellstr(fits), 'Units', 'normalized', 'Interpreter', 'latex', ...
            'FontSize', 10, 'BackgroundColor', 'white', 'EdgeColor', 'black', 'Margin', 5);
    end
end
exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', true);
close(fig);
end

function plot_residual_time(plan, root)
rows = plan((plan.study == "efficiency" | plan.study == "smoke") & isfinite(plan.seconds), :);
if isempty(rows)
    return;
end
methods = ["ADMM", "ADMM_J", "PSD"];
labels = ["ADMM", "ADMM-S", "PSD"];
colors = [0 .447 .741; .466 .674 .188; .85 .325 .098];
steps = unique(rows.tau);
fig = new_figure([60 60 1400 560]);
layout = tiledlayout(fig, 1, numel(steps), 'TileSpacing', 'compact', 'Padding', 'compact');
for t = 1:numel(steps)
    ax = nexttile(layout);
    hold(ax, 'on');
    for m = 1:3
        row = rows(rows.n == max(rows.n) & rows.tau == steps(t) & rows.method == methods(m), :);
        if isempty(row)
            continue;
        end
        history = readtable(fullfile(root, 'runs', row.id(1), 'inner_history.csv'));
        valid = history.step == 2 & isfinite(history.opt_norm) & history.opt_norm > 0 ...
            & isfinite(history.seconds) & history.seconds >= 0;
        semilogy(ax, history.seconds(valid), history.opt_norm(valid), 'o-', ...
            'Color', colors(m,:), 'LineWidth', 1.5, 'DisplayName', labels(m));
    end
    set(ax, 'YScale', 'log');
    apply_style(ax);
    xlabel(ax, 'Inner solve elapsed time (s)');
    ylabel(ax, '$\|r_{\mathrm{opt}}\|_h$', 'Interpreter', 'latex');
    title(ax, sprintf('$\\tau=%g$', steps(t)), 'Interpreter', 'latex');
    legend(ax, 'Location', 'best');
end
exportgraphics(fig, fullfile(root, 'efficiency.pdf'), 'ContentType', 'vector', 'Append', true);
close(fig);
end

function plot_coarsening(plan, records, root, fid)
indices = find(plan.study == "coarsening" & isfinite(plan.seconds));
if isempty(indices)
    return;
end
saved = cell(numel(indices), 1);
radius = 0;
for i = 1:numel(indices)
    requested = unique([0 1 10 plan.T(indices(i))]);
    saved{i} = read_fields(fullfile(root, 'runs', plan.id(indices(i)), 'fields.bin'), requested);
    radius = max(radius, max(abs(saved{i}.u(:) - plan.mean(indices(i)))));
end
times = unique([0 1 10 max(plan.T(indices))]);
times = times(times <= max(plan.T(indices)));
fig = new_figure([60 60 1400 900]);
layout = tiledlayout(fig, numel(indices), numel(times), 'TileSpacing', 'compact', 'Padding', 'compact');
colormap(fig, bone(256));
volumePDF = fullfile(root, 'coarsening_3d.pdf');
appendVolume = false;
for i = 1:numel(indices)
    fields = saved{i};
    row = plan(indices(i), :);
    if ~isempty(fields.time)
        x = ((0:fields.nx-1)+.5)*fields.lx/fields.nx;
        y = ((0:fields.ny-1)+.5)*fields.ly/fields.ny;
        z = ((0:fields.nz-1)+.5)*fields.lz/fields.nz;
        heading = sprintf('PFC, $\\varepsilon=%g$, $\\tau=%g$',row.pfc_epsilon,row.tau);
        phaseplot.isosurface_page(volumePDF,fields.time,@(k) read_volume(fields,k),x,y,z,heading,appendVolume);
        appendVolume = true;
    end
    for t = 1:numel(times)
        ax = nexttile(layout);
        frame = find(abs(fields.time - times(t)) < 1e-9, 1);
        if isempty(frame)
            axis(ax, 'off');
            continue;
        end
        x = ((0:fields.nx-1) + .5) * fields.lx / fields.nx;
        y = ((0:fields.ny-1) + .5) * fields.ly / fields.ny;
        hx = fields.lx / fields.nx;
        hy = fields.ly / fields.ny;
        [X, Y] = meshgrid([x(1)-hx, x, x(end)+hx], [y(1)-hy, y, y(end)+hy]);
        % Interpolate to the physical middle plane on even cell-centered grids.
        values = fields.u(:,:,frame);
        values = values([end, 1:end, 1], [end, 1:end, 1]);
        surface = pcolor(ax, X, Y, values);
        set(surface, 'EdgeColor', 'none', 'FaceColor', 'interp');
        clim(ax, row.mean + [-1 1] * max(radius, eps));
        axis(ax, [0 fields.lx 0 fields.ly]);
        daspect(ax, [1 1 1]);
        axis(ax, 'off');
        title(ax, sprintf('$\\epsilon=%g,\\ t=%g$', row.pfc_epsilon, times(t)), ...
            'Interpreter', 'latex', 'FontWeight', 'normal');
    end
end
if appendVolume
    fprintf(fid, 'coarsening_3d.pdf: density isosurfaces at the mean of the first saved frame of each run.\n');
end
sgtitle(layout, 'PFC: $z=L_z/2$ slices; common color limits', ...
    'Interpreter', 'latex', 'FontWeight', 'normal');
pdf = fullfile(root, 'coarsening.pdf');
exportgraphics(fig, pdf, 'ContentType', 'image', 'Resolution', 220);
close(fig);
fig = new_figure([60 60 1200 650]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for metric = 1:4
    ax = nexttile(layout);
    hold(ax, 'on');
    for i = indices'
        data = records{i};
        values = data.energy;
        if metric == 2
            values = data.modified_energy;
        elseif metric == 3
            values = data.certificate;
        elseif metric == 4
            values = data.mass_error;
        end
        plot(ax, data.time, values, 'LineWidth', 1.5, ...
            'DisplayName', sprintf('$\\epsilon=%g$', plan.pfc_epsilon(i)));
    end
    xlabel(ax, 'Time $t$', 'Interpreter', 'latex');
    if metric == 1
        ylabel(ax, 'Energy $E_h$', 'Interpreter', 'latex');
    elseif metric == 2
        ylabel(ax, 'Modified energy');
    elseif metric == 3
        ylabel(ax, 'Energy certificate defect');
    else
        ylabel(ax, 'Mean error');
    end
    apply_style(ax);
    legend(ax, 'Interpreter', 'latex', 'Location', 'best');
end
exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', true);
close(fig);
end

function fields = read_fields(file, requested)
fid = fopen(file, 'rb');
if fid < 0
    error('Cannot open snapshots: %s', file);
end
cleanup = onCleanup(@() fclose(fid));
magic = char(fread(fid, 7, '*char')');
if ~strcmp(magic, 'PFC3FD1')
    error('Invalid PFC snapshots.');
end
fields.nx = fread(fid, 1, 'int32');
fields.ny = fread(fid, 1, 'int32');
fields.nz = fread(fid, 1, 'int32');
fields.lx = fread(fid, 1, 'double');
fields.ly = fread(fid, 1, 'double');
fields.lz = fread(fid, 1, 'double');
info = dir(file);
fields.file = file;
fields.time = [];
fields.offsets = [];
fields.u = zeros(fields.ny, fields.nx, 0);
while true
    step = fread(fid, 1, 'int32');
    if isempty(step)
        break;
    end
    time = fread(fid, 1, 'double');
    if isempty(time)
        error('Incomplete snapshot time.');
    end
    offset = ftell(fid);
    next_record = offset + 8 * fields.nx * fields.ny * fields.nz;
    if next_record > info.bytes
        error('Incomplete snapshot.');
    end
    if any(abs(requested - time) < 1e-9)
        % Read the z-center plane(s) directly from interleaved C++ storage.
        % Memory scales with Nx*Ny rather than Nx*Ny*Nz*number_of_frames.
        lower = floor((fields.nz + 1) / 2);
        upper = ceil((fields.nz + 1) / 2);
        fseek(fid, offset + 8 * (lower - 1), 'bof');
        values = fread(fid, fields.nx * fields.ny, 'double', 8 * (fields.nz - 1));
        if numel(values) ~= fields.nx * fields.ny
            error('Incomplete snapshot.');
        end
        if upper ~= lower
            fseek(fid, offset + 8 * (upper - 1), 'bof');
            other = fread(fid, fields.nx * fields.ny, 'double', 8 * (fields.nz - 1));
            if numel(other) ~= numel(values)
                error('Incomplete snapshot.');
            end
            values = (values + other) / 2;
        end
        fields.u(:,:,end+1) = reshape(values, fields.ny, fields.nx);
        fields.time(end+1) = time;
        fields.offsets(end+1) = offset;
    end
    if fseek(fid, next_record, 'bof') ~= 0
        error('Cannot seek to the next snapshot.');
    end
end
end

function volume = read_volume(fields, frame)
fid = fopen(fields.file, 'rb');
if fid < 0,error('Cannot open snapshots: %s',fields.file);end
cleanup = onCleanup(@() fclose(fid));
if fseek(fid, fields.offsets(frame), 'bof') ~= 0,error('Cannot seek to saved volume.');end
count=fields.nx*fields.ny*fields.nz;
values=fread(fid,count,'double');
if numel(values)~=count,error('Incomplete saved volume.');end
volume=permute(reshape(values,fields.nz,fields.ny,fields.nx),[2 3 1]);
end

function fig = new_figure(position)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', position);
end

function apply_style(ax)
set(ax, 'FontSize', 16, 'LineWidth', 1, 'Box', 'on', 'XGrid', 'off', 'YGrid', 'off', ...
    'XMinorGrid', 'off', 'YMinorGrid', 'off');
end
