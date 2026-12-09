function runDirectory = plot_mbe_run(resultDirectory, innerStep)
    %PLOT_MBE_RUN Plot one ordinary mbe2d run using MATLAB only.
    %   plot_mbe_run('results') selects the largest numbered run_N directory.
    %   plot_mbe_run('results/run_000001', 1) selects one physical step's ADMM
    %   history. Without innerStep, the last recorded physical step is selected.
    %   PDF files go to the run's figures folder.

    explicitInnerStep = nargin >= 2;
    if explicitInnerStep && ~(isscalar(innerStep) && isnumeric(innerStep) ...
        && isfinite(innerStep) && innerStep >= 1 && innerStep == fix(innerStep))
        error('mbe:run:Step', 'innerStep must be a positive integer.');
    end
    runDirectory = resolve_directory(char(resultDirectory));
    diagnostics = read_csv(fullfile(runDirectory, 'diagnostics.csv'));
    require_columns(diagnostics, {'step', 't', 'energy', 'mean_error', 'mass_error', ...
        'admm_iterations', 'primal_norm', 'dual_norm', 'pde_scaled_norm', 'accepted', 'step_seconds'});
    accepted = diagnostics(string(diagnostics.accepted) == "1" ...
        | lower(string(diagnostics.accepted)) == "true", :);
    if isempty(accepted)
        error('mbe:run:Accepted', 'No accepted physical states are available.');
    end
    figuresDirectory = fullfile(runDirectory, 'figures');
    if ~isfolder(figuresDirectory)
        mkdir(figuresDirectory);
    end

    fig = new_figure('MBE physical-time diagnostics');
    tiledlayout(fig, 2, 3);
    ax = nexttile;
    plot(ax, accepted.t, accepted.energy, '-');
    xlabel(ax, 'Physical time t');
    ylabel(ax, 'Original energy E_h');
    grid(ax, 'on');
    ax = nexttile;
    positive_plot(ax, accepted.t, accepted.mean_error, 'Mean error');
    xlabel(ax, 'Physical time t');
    ylabel(ax, 'Mean error');
    grid(ax, 'on');
    ax = nexttile;
    positive_plot(ax, accepted.t, accepted.mass_error, 'Mass error');
    xlabel(ax, 'Physical time t');
    ylabel(ax, 'Mass error');
    grid(ax, 'on');
    ax = nexttile;
    plot(ax, accepted.t, accepted.admm_iterations, '-');
    xlabel(ax, 'Physical time t');
    ylabel(ax, 'ADMM iterations');
    grid(ax, 'on');
    ax = nexttile;
    hold(ax, 'on');
    positive_plot(ax, accepted.t, accepted.primal_norm, 'Primal');
    positive_plot(ax, accepted.t, accepted.dual_norm, 'Dual');
    positive_plot(ax, accepted.t, accepted.pde_scaled_norm, 'Scaled equation residual');
    xlabel(ax, 'Physical time t');
    ylabel(ax, 'Residual norm');
    grid(ax, 'on');
    legend(ax, 'Location', 'best', 'Interpreter', 'none');
    ax = nexttile;
    plot(ax, accepted.t, accepted.step_seconds, '-');
    xlabel(ax, 'Physical time t');
    ylabel(ax, 'Solve wall time (s)');
    grid(ax, 'on');
    export_figure(fig, figuresDirectory, 'legacy_summary');

    initialPath = fullfile(runDirectory, 'initial.csv');
    finalPath = fullfile(runDirectory, 'final.csv');
    if isfile(initialPath) && isfile(finalPath)
        [x, y, initial] = read_height(initialPath);
        [finalX, finalY, final] = read_height(finalPath);
        if ~isequal(x, finalX) || ~isequal(y, finalY)
            error('mbe:run:Grid', 'Initial and final field grids differ.');
        end
        finiteValues = [initial(isfinite(initial)); final(isfinite(final))];
        if isempty(finiteValues)
            error('mbe:run:Height', 'No finite height values.');
        end
        limits = [min(finiteValues), max(finiteValues)];
        if limits(1) == limits(2)
            padding = eps(max(1, abs(limits(1))));
            limits = limits + [-padding, padding];
        end
        fig = new_figure('MBE accepted height');
        tiledlayout(fig, 1, 2);
        ax = nexttile;
        imagesc(ax, x, y, initial);
        axis(ax, 'xy');
        axis(ax, 'image');
        caxis(ax, limits);  %#ok<CAXIS>
        colorbar(ax);
        xlabel(ax, 'x');
        ylabel(ax, 'y');
        title(ax, 'Initial u');
        ax = nexttile;
        imagesc(ax, x, y, final);
        axis(ax, 'xy');
        axis(ax, 'image');
        caxis(ax, limits);  %#ok<CAXIS>
        colorbar(ax);
        xlabel(ax, 'x');
        ylabel(ax, 'y');
        title(ax, sprintf('Last accepted u, t=%.8g', accepted.t(end)));
        export_figure(fig, figuresDirectory, 'legacy_height');
    end

    historyPath = fullfile(runDirectory, 'inner_history.csv');
    enabled = history_enabled(fullfile(runDirectory, 'config_used.cfg'));
    if explicitInnerStep && (~enabled || ~isfile(historyPath))
        error('mbe:run:History', 'The selected run has no enabled ADMM history.');
    end
    if enabled && isfile(historyPath)
        history = read_csv(historyPath);
        require_columns(history, {'step', 'iteration', 'primal_norm', 'dual_norm', ...
            'primal_tolerance', 'dual_tolerance', 'pde_scaled_norm', 'pde_tolerance', 'energy'});
        if ~isempty(history)
            if ~explicitInnerStep
                innerStep = history.step(end);
            end
            selected = history(history.step == innerStep, :);
            if isempty(selected)
                error('mbe:run:HistoryStep', 'No inner history exists for physical step %d.', innerStep);
            end
            if any(diff(selected.iteration) <= 0)
                error('mbe:run:Restart', 'A selected inner history must be one uninterrupted iteration.');
            end
            fig = new_figure(sprintf('MBE inner step %d', innerStep));
            tiledlayout(fig, 1, 2);
            ax = nexttile;
            hold(ax, 'on');
            positive_plot(ax, selected.iteration, selected.primal_norm, 'Primal');
            positive_plot(ax, selected.iteration, selected.dual_norm, 'Dual');
            positive_plot(ax, selected.iteration, selected.pde_scaled_norm, 'Scaled equation residual');
            positive_plot(ax, selected.iteration, selected.primal_tolerance, 'Primal tolerance', ':');
            positive_plot(ax, selected.iteration, selected.dual_tolerance, 'Dual tolerance', ':');
            positive_plot(ax, selected.iteration, selected.pde_tolerance, 'Equation tolerance', ':');
            xlabel(ax, 'ADMM iteration');
            ylabel(ax, 'Residual / tolerance');
            grid(ax, 'on');
            legend(ax, 'Location', 'best', 'Interpreter', 'none');
            ax = nexttile;
            plot(ax, selected.iteration, selected.energy, 'o-');
            xlabel(ax, 'ADMM iteration');
            ylabel(ax, 'Original energy E_h');
            grid(ax, 'on');
            title(ax, 'Energy is not required to decrease within ADMM');
            export_figure(fig, figuresDirectory, sprintf('legacy_inner_step_%d', innerStep));
        elseif explicitInnerStep
            error('mbe:run:HistoryEmpty', 'The selected run has an empty inner history.');
        end
    end
    fprintf('Saved MATLAB run figures to %s\n', figuresDirectory);
end

function directory = resolve_directory(directory)
    if ~isfolder(directory)
        error('mbe:run:Directory', 'Result directory does not exist.');
    end
    entries = dir(fullfile(directory, 'run_*'));
    numbers = -Inf(numel(entries), 1);
    for index = 1:numel(entries)
        token = regexp(entries(index).name, '^run_([0-9]+)$', 'tokens', 'once');
        if entries(index).isdir && ~isempty(token)
            numbers(index) = str2double(token{1});
        end
    end
    if any(isfinite(numbers))
        [~, index] = max(numbers);
        directory = fullfile(directory, entries(index).name);
    end
    if ~isfile(fullfile(directory, 'diagnostics.csv'))
        error('mbe:run:Diagnostics', 'Selected run has no diagnostics.csv: %s', directory);
    end
end

function data = read_csv(filename)
    data = readtable(filename, 'TextType', 'string');
end

function require_columns(data, names)
    missing = setdiff(names, data.Properties.VariableNames);
    if ~isempty(missing)
        error('mbe:run:Columns', 'Missing columns: %s', strjoin(missing, ', '));
    end
end

function [x, y, height] = read_height(filename)
    data = read_csv(filename);
    require_columns(data, {'x', 'y', 'u'});
    x = unique(data.x);
    y = unique(data.y);
    if numel(data.u) ~= numel(x) * numel(y)
        error('mbe:run:FieldShape', 'Field is not a complete Cartesian grid: %s', filename);
    end
    expectedX = repmat(x, numel(y), 1);
    expectedY = repelem(y, numel(x));
    if ~isequal(data.x, expectedX) || ~isequal(data.y, expectedY)
        error('mbe:run:FieldOrder', 'Field must have j outer and i inner: %s', filename);
    end
    height = reshape(data.u, numel(x), numel(y)).';
end

function enabled = history_enabled(filename)
    enabled = false;
    if ~isfile(filename)
        return;
    end
    value = regexp(fileread(filename), '(?mi)^\s*save_inner_history\s*=\s*(true|false|1|0)\s*$', ...
        'tokens', 'once');
    if ~isempty(value)
        enabled = any(strcmpi(value{1}, {'true', '1'}));
    end
end

function fig = new_figure(name)
    fig = figure('Visible', 'off', 'Color', 'w', 'Name', name, 'Position', [80, 80, 1250, 760]);
end

function positive_plot(ax, x, values, label, style)
    if nargin < 5
        style = '-';
    end
    invalid = ~isfinite(values) | values <= 0;
    plotted = values;
    plotted(invalid) = NaN;
    semilogy(ax, x, plotted, style, 'DisplayName', label);
    set(ax, 'YScale', 'log');
    if any(invalid)
        fprintf('%s: skipped %d nonpositive/nonfinite logarithmic values; raw CSV retained.\n', label, ...
            sum(invalid));
    end
end

function export_figure(fig, directory, name)
    cleanup = onCleanup(@() close(fig));
    filename = fullfile(directory, name);
    exportgraphics(fig, [filename '.pdf'], 'ContentType', 'vector');
end
