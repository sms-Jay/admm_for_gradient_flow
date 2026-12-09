function pdf = plot_e9_absolute_residuals(resultsRoot, outputDirectory)
% Plot E9's independently recomputed, unnormalized grid residuals.
experimentDirectory = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(resultsRoot)
    resultsRoot = fullfile(experimentDirectory, 'results');
end
e9Directory = fullfile(resultsRoot, 'E9');
if nargin < 2 || isempty(outputDirectory)
    outputDirectory = e9Directory;
end

models = ["SS", "PFC"];
timeSteps = [0.01, 0.125];
grids = [32, 64, 128, 256, 512];
shownGrids = [1, 3, 5];
methods = ["ADMM", "ADMM_J", "PSD"];
methodLabels = ["ADMM", "ADMM-Search", "PSD"];
colors = [0.00 0.36 0.61; 0.81 0.31 0.05; 0.00 0.48 0.37];
meshMarkers = {'o', 's', '^'};
meshLineStyles = {'-', '--', ':'};
methodMarkers = {'o', 's', '^'};
history = cell(numel(models), numel(grids), numel(methods));
reachedSweep = nan(size(history));
absoluteTolerance = nan;

for model = 1:numel(models)
    for grid = 1:numel(grids)
        for method = 1:numel(methods)
            id = sprintf('E9_%s_N%04d_%s', models(model), grids(grid), methods(method));
            run = fullfile(e9Directory, 'runs', id, 'repeat_1');
            s = readtable(fullfile(run, 'absolute_summary.csv'));
            d = readtable(fullfile(run, 'absolute_history.csv'));
            assert(height(s) == 1 && ~isempty(d) && all(d.step == s.step) && ...
                isequal(d.k, (0:s.final_k)'), 'Invalid absolute history in %s.', run);
            tol = s.absolute_tolerance;
            assert(isfinite(tol) && tol > 0 && all(d.absolute_tolerance == tol), ...
                'Invalid absolute tolerance in %s.', run);
            if isnan(absoluteTolerance)
                absoluteTolerance = tol;
            end
            assert(absoluteTolerance == tol, 'E9 runs use different absolute tolerances.');
            if s.accepted == 1
                hit = find(isfinite(d.grid_residual) & d.grid_residual <= tol, 1, 'first');
                assert(~isempty(hit) && d.k(hit) == s.first_below_tolerance && ...
                    s.grid_residual <= tol, 'Invalid accepted threshold crossing in %s.', run);
                reachedSweep(model, grid, method) = d.k(hit);
            end
            history{model, grid, method} = d;
        end
    end
end

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 960 620]);
closeFigure = onCleanup(@() close(fig)); %#ok<NASGU>
tiles = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
key = gobjects(1, numel(methods) + numel(shownGrids) + 1);
tolLabel = tolerance_label(absoluteTolerance);
for model = 1:numel(models)
    ax = nexttile(tiles, 2*model - 1);
    hold(ax, 'on');
    ax.YScale = 'log';
    for method = 1:numel(methods)
        for index = 1:numel(shownGrids)
            d = history{model, shownGrids(index), method};
            residual = d.grid_residual;
            residual(~isfinite(residual) | residual <= 0) = nan;
            markerIndices = unique([1:max(1, floor(height(d)/8)):height(d), height(d)]);
            plot(ax, d.k, residual, 'LineStyle', meshLineStyles{index}, ...
                'Marker', meshMarkers{index}, 'MarkerIndices', markerIndices, ...
                'MarkerSize', 5, 'Color', colors(method, :), 'LineWidth', 1.05, ...
                'HandleVisibility', 'off');
        end
    end
    threshold = yline(ax, absoluteTolerance, '--', 'Color', [.45 .45 .45], ...
        'LineWidth', 1, 'DisplayName', [tolLabel ' tolerance']);
    if model == 1
        for method = 1:numel(methods)
            key(method) = plot(ax, nan, nan, '-', 'LineWidth', 1.35, ...
                'Color', colors(method, :), 'DisplayName', methodLabels(method));
        end
        for index = 1:numel(shownGrids)
            key(numel(methods) + index) = plot(ax, nan, nan, ...
                'LineStyle', meshLineStyles{index}, 'Marker', meshMarkers{index}, ...
                'Color', [.25 .25 .25], 'DisplayName', ...
                sprintf('$N=%d$', grids(shownGrids(index))));
        end
        key(end) = threshold;
    end
    style_axes(ax);
    xlabel(ax, 'Sweep $k$', 'Interpreter', 'latex');
    ylabel(ax, 'Grid residual $\|r_h\|_h$ (log scale)', 'Interpreter', 'latex');
    title(ax, sprintf('(%c) %s, $\\tau=%g$', 'a' + 2*model - 2, ...
        models(model), timeSteps(model)), 'Interpreter', 'latex', 'FontWeight', 'normal');

    ax = nexttile(tiles, 2*model);
    hold(ax, 'on');
    values = reshape(reachedSweep(model, :, :), numel(grids), numel(methods));
    hasFailure = any(isnan(values), 'all');
    largest = max([values(isfinite(values)); 1]);
    step = max(1, ceil(largest/5));
    upper = ceil(largest/step)*step;
    for method = 1:numel(methods)
        plot(ax, grids, values(:, method), '-', 'Color', colors(method, :), ...
            'Marker', methodMarkers{method}, 'MarkerSize', 6, 'LineWidth', 1.1);
        if hasFailure
            failed = isnan(values(:, method));
            % The reserved NR row is a status marker, never an iteration count.
            xOffset = 2^(.035*(method - 2));
            plot(ax, grids(failed)*xOffset, -step*ones(1, nnz(failed)), 'x', ...
                'Color', colors(method, :), 'MarkerSize', 8, 'LineWidth', 1.3);
        end
    end
    style_axes(ax);
    ax.XScale = 'log';
    xticks(ax, grids);
    xticklabels(ax, compose('$%d$', grids));
    xlim(ax, [grids(1)/1.12, grids(end)*1.12]);
    if hasFailure
        ylim(ax, [-1.45*step, upper + .45*step]);
        yticks(ax, [-step, 0:step:upper]);
        yticklabels(ax, ["NR", compose('$%d$', 0:step:upper)]);
    else
        ylim(ax, [0, upper + .45*step]);
        yticks(ax, 0:step:upper);
    end
    xlabel(ax, 'Grid size $N$', 'Interpreter', 'latex');
    ylabel(ax, ['Sweeps to ' tolLabel], 'Interpreter', 'latex');
    title(ax, sprintf('(%c) %s, all grids', 'a' + 2*model - 1, models(model)), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
end
legendHandle = legend(key, 'Interpreter', 'latex', 'FontSize', 12, ...
    'Orientation', 'horizontal', 'Box', 'off');
legendHandle.Layout.Tile = 'south';
if any(isnan(reachedSweep), 'all')
    subtitle(tiles, 'NR denotes a solve without an accepted threshold crossing.', ...
        'Interpreter', 'latex', 'FontSize', 11);
end
if ~isfolder(outputDirectory)
    mkdir(outputDirectory);
end
pdf = fullfile(outputDirectory, 'E9_absolute_residuals.pdf');
exportgraphics(fig, pdf, 'ContentType', 'vector');
fprintf('Saved %s\n', pdf);
end

function style_axes(ax)
set(ax, 'TickLabelInterpreter', 'latex', 'FontSize', 13, ...
    'LineWidth', .9, 'Box', 'on', 'Color', 'w');
end

function label = tolerance_label(tol)
exponent = floor(log10(tol));
mantissa = tol/10^exponent;
if abs(mantissa - 1) < 1e-12
    label = sprintf('$10^{%d}$', exponent);
else
    label = sprintf('$%.3g\\times 10^{%d}$', mantissa, exponent);
end
end
