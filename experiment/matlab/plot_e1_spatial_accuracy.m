function pdfPath = plot_e1_spatial_accuracy()
% Plot the saved E1 manufactured-solution errors at T = 0.01.
experimentRoot = fileparts(fileparts(mfilename('fullpath')));
archiveRuns = fullfile(experimentRoot, 'archive', 'legacy_results_20261118', 'runs');
models = ["SS", "NSS", "PFC"];
meshSizes = [32, 64, 128, 256];
steps = 200;
finalTime = 0.01;
h = 2*pi ./ meshSizes;
errors = nan(numel(meshSizes), 2, numel(models));

for modelIndex = 1:numel(models)
    model = models(modelIndex);
    for meshIndex = 1:numel(meshSizes)
        meshSize = meshSizes(meshIndex);
        if model == "PFC" && meshSize == 256
            % The completed finest-grid run uses the verified tolerance 4e-8.
            runFolder = fullfile(experimentRoot, 'build', 'pfc_residual_probe', 'full_200_4e-8');
        else
            runId = sprintf('E1_space_%s_%d_%d', model, meshSize, steps);
            runFolder = fullfile(archiveRuns, runId, 'repeat_1');
        end
        file = fullfile(runFolder, 'time_history.csv');
        history = phaseplot.read_history(file);
        assert(isequal(history.step, (1:steps)') && all(history.accepted == 1) && ...
            abs(history.time(end) - finalTime) <= 16*eps(finalTime), ...
            'Expected %d accepted steps ending at T=%g in %s.', steps, finalTime, file);
        errorAtEnd = [history.error_l2(end), history.error_linf(end)];
        assert(all(isfinite(errorAtEnd) & errorAtEnd > 0), 'Invalid terminal error in %s.', file);
        errors(meshIndex, :, modelIndex) = errorAtEnd;
    end
end

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 800]);
cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
tiles = tiledlayout(fig, 2, numel(models), 'TileSpacing', 'compact', 'Padding', 'compact');
normLabels = {'$L_h^2$ error (log scale)', '$L_h^\infty$ error (log scale)'};
color = [.85 .325 .098];
meshTicks = fliplr(h);
meshLabels = compose('$\\pi/%d$', fliplr(meshSizes)/2);

for normIndex = 1:numel(normLabels)
    for modelIndex = 1:numel(models)
        ax = nexttile(tiles);
        hold(ax, 'on');
        values = errors(:, normIndex, modelIndex);
        guide = values(1)*(h/h(1)).^2;
        reference = loglog(ax, h, guide, '-', 'Color', .66*color + .34, ...
            'LineWidth', 1.05, 'DisplayName', '$\mathcal{O}(h^2)$');
        measured = loglog(ax, h, values, 'LineStyle', 'none', 'Marker', 's', ...
            'Color', color, 'MarkerFaceColor', 'w', 'LineWidth', 1.35, ...
            'MarkerSize', 7, 'DisplayName', 'Numerical error');
        set(ax, 'XScale', 'log', 'YScale', 'log', 'TickLabelInterpreter', 'latex', ...
            'FontSize', 16, 'LineWidth', 1, 'Box', 'on', 'Color', 'w', ...
            'XGrid', 'off', 'YGrid', 'off', 'XMinorGrid', 'off', 'YMinorGrid', 'off');
        xticks(ax, meshTicks);
        xticklabels(ax, meshLabels);
        xlim(ax, [meshTicks(1)/1.12, meshTicks(end)*1.12]);
        ylim(ax, ylim(ax).*[1/1.12, 1.12]);
        title(ax, models(modelIndex), 'Interpreter', 'latex', 'FontSize', 16, 'FontWeight', 'normal');
        xlabel(ax, 'Mesh size $h$', 'Interpreter', 'latex', 'FontSize', 16);
        ylabel(ax, normLabels{normIndex}, 'Interpreter', 'latex', 'FontSize', 16);
        legend(ax, [measured, reference], 'Location', 'northwest', 'Interpreter', 'latex', ...
            'FontSize', 12, 'Color', 'w', 'Box', 'on');
    end
end

pdfPath = fullfile(experimentRoot, 'results', 'E1', 'E1_spatial_accuracy.pdf');
exportgraphics(fig, pdfPath, 'ContentType', 'vector');
fprintf('Saved %s\n', pdfPath);
end
