function pdf = plot_e8_mesh_residuals(resultsRoot, outputDirectory)
% Plot recorded E8 residuals at one fixed time step per model.
experimentDirectory = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(resultsRoot)
    resultsRoot = fullfile(experimentDirectory, 'results');
end
e8Directory = fullfile(resultsRoot, 'E8');
if nargin < 2 || isempty(outputDirectory)
    outputDirectory = e8Directory;
end
summary = readtable(fullfile(e8Directory, 'E8_summary.csv'), 'TextType', 'string');
grids = [32, 64, 128, 256, 512];
models = ["SS", "PFC"];
taus = [0.01, 0.125];
tags = ["0p01", "0p125"];
methods = ["ADMM", "ADMM_J"];
methodLabels = ["ADMM", "ADMM-Search"];
colors = [0.00 0.36 0.61; 0.81 0.31 0.05; 0.00 0.48 0.37; ...
          0.50 0.29 0.61; 0.20 0.20 0.20];
markers = {'o', 's', '^', 'd', '+'};
figureHandle = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 604]);
closeFigure = onCleanup(@() close(figureHandle));
tiles = tiledlayout(figureHandle, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
legendHandles = gobjects(1, numel(grids) + 1);

for model = 1:numel(models)
    for method = 1:numel(methods)
        panel = (model - 1) * numel(methods) + method;
        ax = nexttile(tiles);
        hold(ax, 'on');
        ax.YScale = 'log';
        for grid = 1:numel(grids)
            id = sprintf('E8_%s_N%04d_tau%s_%s', models(model), grids(grid), ...
                         tags(model), methods(method));
            row = summary(summary.case_id == id, :);
            assert(height(row) == 1 && row.accepted == 1, 'Missing accepted E8 case %s.', id);
            historyPath = fullfile(e8Directory, 'runs', id, 'repeat_1', 'iteration_history.csv');
            history = readtable(historyPath);
            history = history(history.step == 1, :); % Local step 1 is physical step 2.
            assert(isequal(history.k, (0:row.common_iterations)') ...
                && all(isfinite(history.R_h) & history.R_h > 0), ...
                'Invalid iteration history in %s.', historyPath);
            trace = plot(ax, history.k, history.R_h, 'LineStyle', 'none', ...
                'Marker', markers{grid}, 'MarkerSize', 8 - 0.65 * (grid - 1), ...
                'Color', colors(grid, :), 'LineWidth', 1.05, ...
                'DisplayName', sprintf('$N=%d$', grids(grid)));
            if panel == 1
                legendHandles(grid) = trace;
            end
        end
        threshold = yline(ax, 1e-8, '--', 'Color', [0.42 0.42 0.42], ...
            'LineWidth', 1, 'DisplayName', '$10^{-8}$ tolerance');
        if panel == 1
            legendHandles(end) = threshold;
        end
        ylim(ax, [1e-10, 1.5]);
        yticks(ax, 10.^(-10:2:0));
        ax.TickLabelInterpreter = 'latex';
        ax.FontSize = 13;
        ax.LineWidth = 0.9;
        ax.Box = 'on';
        xlabel(ax, 'Iteration $k$', 'Interpreter', 'latex');
        if method == 1
            ylabel(ax, 'Residual $R_h$ (log scale)', 'Interpreter', 'latex');
        end
        title(ax, sprintf('(%c) %s, %s, $\\tau=%g$', 'a' + panel - 1, ...
            models(model), methodLabels(method), taus(model)), ...
            'Interpreter', 'latex', 'FontWeight', 'normal');
    end
end
key = legend(legendHandles, 'Interpreter', 'latex', 'FontSize', 12, ...
    'Orientation', 'horizontal', 'Box', 'off');
key.Layout.Tile = 'south';
if ~isfolder(outputDirectory)
    mkdir(outputDirectory);
end
pdf = fullfile(outputDirectory, 'E8_mesh_residuals.pdf');
exportgraphics(figureHandle, pdf, 'ContentType', 'vector');
end
