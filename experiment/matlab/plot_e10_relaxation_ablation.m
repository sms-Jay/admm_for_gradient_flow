function pdf = plot_e10_relaxation_ablation(resultsRoot, outputDirectory)
% Plot median E10 inner iteration counts at each time step across complete trajectories.
experimentDirectory = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(resultsRoot)
    resultsRoot = fullfile(experimentDirectory, 'results');
end
e10Directory = fullfile(resultsRoot, 'E10');
if nargin < 2 || isempty(outputDirectory)
    outputDirectory = e10Directory;
end

models = ["SS", "PFC"];
strategies = ["A10", "A15", "A18", "SEARCH"];
labels = ["Fixed $\alpha=1$", "Fixed $\alpha=1.5$", ...
    "Fixed $\alpha=1.8$", "ADMM-Search"];
colors = [0.00 0.36 0.61; 0.00 0.48 0.37; 0.50 0.29 0.61; 0.81 0.31 0.05];
linestyles = {'-', '--', '-.', ':'};
markers = {'o', 's', '^', 'd'};
steps = (1:100)';
nRepeats = 3;
sweepCounts = nan(numel(steps), nRepeats, numel(strategies), numel(models));

for model = 1:numel(models)
    for policy = 1:numel(strategies)
        id = sprintf('E10_%s_%s', models(model), strategies(policy));
        for rep = 1:nRepeats
            run = fullfile(e10Directory, 'runs', id, sprintf('repeat_%d', rep));
            timeFile = fullfile(run, 'time_history.csv');
            if ~isfile(timeFile)
                warning('phaseplot:E10Incomplete', 'Missing trajectory %s.', run);
                continue;
            end
            d = phaseplot.read_history(timeFile);
            if ~isequal(d.step, steps) || any(d.accepted ~= 1)
                warning('phaseplot:E10Incomplete', 'Ignoring incomplete trajectory %s.', run);
                continue;
            end
            assert(all(isfinite(d.iterations) & d.iterations >= 0 & ...
                d.iterations == floor(d.iterations)), 'Invalid sweep counts in %s.', run);
            sweepCounts(:, rep, policy, model) = d.iterations;
        end
    end
end

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 960 340]);
closeFigure = onCleanup(@() close(fig)); %#ok<NASGU>
tiles = tiledlayout(fig, 1, numel(models), 'TileSpacing', 'compact', 'Padding', 'compact');
key = gobjects(1, numel(strategies));
counts = reshape(sum(isfinite(sweepCounts(1, :, :, :)), 2), numel(strategies), numel(models));
recordedSweeps = sweepCounts(isfinite(sweepCounts));
yLimits = [0, 1];
if ~isempty(recordedSweeps)
    yLimits = [max(0, 5*floor((min(recordedSweeps) - 1)/5)), ...
        5*ceil((max(recordedSweeps) + 1)/5)];
end

for model = 1:numel(models)
    ax = nexttile(tiles, model);
    hold(ax, 'on');
    medians = reshape(median(sweepCounts(:, :, :, model), 2, 'omitmissing'), ...
        numel(steps), numel(strategies));
    for method = 1:numel(strategies)
        handle = plot(ax, steps, medians(:, method), 'LineStyle', linestyles{method}, ...
            'LineWidth', 1.1, 'Color', colors(method, :), 'Marker', markers{method}, ...
            'MarkerIndices', unique([1, 5:10:100, 100]), 'MarkerSize', 4.5, ...
            'DisplayName', labels(method));
        if model == 1
            key(method) = handle;
        end
    end
    style_axes(ax);
    xlim(ax, [1, 100]);
    ylim(ax, yLimits);
    xticks(ax, [1, 25, 50, 75, 100]);
    xlabel(ax, 'Time step $n$', 'Interpreter', 'latex');
    ylabel(ax, 'Inner iterations', 'Interpreter', 'latex');
    title(ax, sprintf('(%c) %s', 'a' + model - 1, models(model)), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
    if any(counts(:, model) < nRepeats)
        subtitle(ax, sprintf('Complete repeats: %d, %d, %d, %d', counts(:, model)), ...
            'Interpreter', 'latex', 'FontSize', 10);
    end

end
legendHandle = legend(key, 'Interpreter', 'latex', 'FontSize', 12, ...
    'Orientation', 'horizontal', 'Box', 'off');
legendHandle.Layout.Tile = 'south';
if ~isfolder(outputDirectory)
    mkdir(outputDirectory);
end
pdf = fullfile(outputDirectory, 'E10_relaxation_ablation.pdf');
exportgraphics(fig, pdf, 'ContentType', 'vector');
fprintf('Saved %s\n', pdf);
end

function style_axes(ax)
set(ax, 'TickLabelInterpreter', 'latex', 'FontSize', 13, ...
    'LineWidth', .9, 'Box', 'on', 'Color', 'w');
end
