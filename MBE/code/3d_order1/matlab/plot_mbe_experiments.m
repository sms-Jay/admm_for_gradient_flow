function plot_mbe_experiments(resultsRoot)
    %PLOT_MBE_EXPERIMENTS Three-dimensional SS/NSS accuracy, coarsening and efficiency.
    %   addpath('matlab'); plot_mbe_experiments('results');
    %   Read the shared MAT bundle and export the available experiment figures.

    resultsRoot = char(resultsRoot);
    addpath(fullfile(fileparts(mfilename('fullpath')), '..','..','..','..','experiment','matlab'));
    bundlePath = fullfile(resultsRoot, 'data.mat');
    if ~isfile(bundlePath)
        error('mbe:plot:Data', 'Missing results/data.mat; run the C++ experiments first.');
    end
    bundle = load(bundlePath);
    if ~isfield(bundle, 'format_version') || bundle.format_version ~= 3
        error('mbe:plot:Format', 'Expected a three-dimensional format_version=3 MAT bundle.');
    end
    plot_selected_summary(bundle, resultsRoot);
end

function plot_selected_summary(bundle, root)
    selectionPath = fullfile(fileparts(mfilename('fullpath')), '..', ...
        'experiments', 'selected_suite.json');
    if isfield(bundle, 'selection_json') && ~isempty(bundle.selection_json)
        selection = jsondecode(char(bundle.selection_json));
    elseif isfile(selectionPath)
        selection = jsondecode(fileread(selectionPath));
    else
        error('mbe:summary:Selection', 'Missing selected-suite definition.');
    end
    if selection.format_version ~= 1
        error('mbe:summary:Version', 'Unsupported selected-suite version.');
    end
    runs = bundle_table(bundle, 'run_index');
    if has_column(runs, 'tau') && ~has_column(runs, 'dt')
        runs.dt = runs.tau;
    end
    validate_summary_random_inputs(selection, runs, bundle);
    for model = ["SS", "NSS"]
        chosen = selection.models.(char(model));
        if ~isfield(chosen.accuracy, 'space_half_dt')
            chosen.accuracy.space_half_dt = strings(0, 1);
        end
        if ~isfield(chosen.accuracy, 'spatial_interpretation')
            chosen.accuracy.spatial_interpretation = 'time_discrete_manufactured';
        end
        directory = fullfile(root, char(model));
        if ~isfolder(directory)
            mkdir(directory);
        end
        filename = fullfile(directory, 'results.txt');
        summary_report_header(filename, model, chosen, selection.coarsening);
        summary_accuracy(chosen, runs, bundle, directory, filename, model);
        summary_coarsening(chosen, selection.coarsening, runs, bundle, ...
            directory, filename, model);
        summary_efficiency(chosen, runs, bundle, directory, filename, model);
    end
    fprintf('Saved selected SS/NSS accuracy, coarsening and efficiency results to %s.\n', root);
end

function summary_report_header(filename, model, chosen, coarsening)
    file = fopen(filename, 'w', 'n', 'UTF-8');
    if file < 0
        error('mbe:summary:Report', 'Cannot write %s.', filename);
    end
    cleanup = onCleanup(@() fclose(file));
    fprintf(file, '%s\nMODEL %s: SELECTED THREE-DIMENSIONAL MBE RESULTS\n%s\n', ...
        repmat('=', 1, 88), char(model), repmat('=', 1, 88));
    fprintf(file, 'Accuracy; random-initial-data coarsening; fixed-parameter solver efficiency.\n');
    fprintf(file, 'Selected ADMM penalty rho=%.10g; explicit splitting coefficient=%.10g.\n', ...
        chosen.rho, chosen.split_coefficient);
    if model == "NSS"
        fprintf(file, 'NSS convex-splitting beta=%.10g.\n', chosen.beta);
    else
        fprintf(file, 'SS uses its original quartic-potential convex splitting.\n');
    end
    fprintf(file, 'PSD does not use an ADMM penalty; its rho is reported as N/A.\n');
    fprintf(file, 'Coarsening: N=%g; T=%.10g; epsilon={%s}; tau={%s}; seed=%g.\n', ...
        coarsening.grid, coarsening.final_time, ...
        char(strjoin(compose('%.10g', coarsening.epsilon_values(:)), ', ')), ...
        char(strjoin(compose('%.10g', coarsening.time_steps(:)), ', ')), coarsening.seed);
    fprintf(file, 'Coarsening domain: (0,%.10g) x (0,%.10g) x (0,%.10g).\n', ...
        coarsening.domain(1), coarsening.domain(2), coarsening.domain(3));
    fprintf(file, 'Height panels are interpolated z=Lz/2 slices of the saved 3D fields.\n');
    fprintf(file, 'The 3D PDF shows height isosurfaces at the mean of the first saved frame of each run.\n');
    fprintf(file, 'wall_s is elapsed wall time, including initialization, diagnostics and output; kernel_s is solver time.\n');
    fprintf(file, 'Timings are recorded single runs; reused campaigns are not repeated timing averages.\n');
    fprintf(file, 'pending means a required configuration has not been completed; no curve or fit is invented.\n');
    check_text_output(file, filename);
end

function [record, run, status] = summary_record(id, runs, bundle)
    record = [];
    run = runs([], :);
    status = "pending";
    index = find(string(runs.run_id) == string(id), 1);
    if isempty(index)
        return;
    end
    status = string(runs.status(index));
    if status ~= "completed"
        return;
    end
    record = compact_run(bundle, string(id));
    run = runs(index, :);
    if isempty(record)
        status = "missing_data";
    end
end

function validate_summary_model(record, model, chosen, requirePenalty)
    parameters = record_parameters(record);
    actualModel = "SS";
    if isfield(parameters, 'model')
        actualModel = upper(string(parameters.model));
    end
    if actualModel ~= model
        error('mbe:summary:Model', '%s: selected model differs from the saved model.', ...
            char(record.run_id));
    end
    if model == "NSS" && (~isfield(parameters, 'beta') || parameters.beta ~= chosen.beta)
        error('mbe:summary:Beta', '%s: inconsistent fixed beta.', char(record.run_id));
    end
    if requirePenalty && parameters.rho ~= chosen.rho
        error('mbe:summary:Rho', '%s: inconsistent fixed ADMM penalty.', char(record.run_id));
    end
end

function validate_summary_random_inputs(selection, runs, bundle)
    reference = [];
    for model = ["SS", "NSS"]
        chosen = selection.models.(char(model));
        for index = 1:numel(chosen.coarsening)
            planned = chosen.coarsening(index);
            record = summary_record(planned.run_id, runs, bundle);
            if isempty(record)
                continue;
            end
            validate_summary_model(record, model, chosen, true);
            parameters = record_parameters(record);
            if parameters.Nx ~= selection.coarsening.grid ...
                    || parameters.Ny ~= selection.coarsening.grid ...
                    || parameters.Nz ~= selection.coarsening.grid ...
                    || parameters.Lx ~= selection.coarsening.domain(1) ...
                    || parameters.Ly ~= selection.coarsening.domain(2) ...
                    || parameters.Lz ~= selection.coarsening.domain(3) ...
                    || parameters.seed ~= selection.coarsening.seed ...
                    || parameters.tau ~= planned.tau ...
                    || parameters.T ~= selection.coarsening.final_time ...
                    || abs(parameters.epsilon - planned.epsilon) > 64 * eps(planned.epsilon)
                error('mbe:summary:CoarseningParameters', ...
                    '%s: inconsistent selected coarsening parameters.', char(record.run_id));
            end
            if isempty(reference)
                reference = record;
            elseif ~isequal(reference.initial_condition.U0, record.initial_condition.U0)
                error('mbe:summary:CoarseningInitialField', ...
                    'All selected coarsening runs must share the same saved initial field.');
            end
            isSearch = isfield(parameters, 'admm_line_search') && parameters.admm_line_search;
            if isfield(parameters, 'method')
                isSearch = isSearch || string(parameters.method) == "ADMM_J";
            end
            if ~isSearch
                error('mbe:summary:CoarseningMethod', 'Coarsening studies require ADMM-S.');
            end
            baseline = record_parameters(reference);
            common = {'mobility', 'source', 'initial_condition', 'random_amplitude', ...
                'admm_atol', 'admm_rtol', 'pde_atol', 'pde_rtol'};
            for name = common
                if ~isfield(parameters, name{1}) || ~isfield(baseline, name{1}) ...
                        || ~isequaln(parameters.(name{1}), baseline.(name{1}))
                    error('mbe:summary:CoarseningParameters', ...
                        'Selected coarsening runs have different %s.', name{1});
                end
            end
        end
    end
end

function output = summary_accuracy_rows(ids, runs, bundle, spatial)
    ids = string(ids(:));
    names = {'run_id', 'N', 'tau', 'h', 'error_l2', 'order_l2', 'error_linf', ...
        'order_linf', 'wall_s', 'status'};
    output = table('Size', [numel(ids), numel(names)], ...
        'VariableTypes', [{'string'}, repmat({'double'}, 1, 8), {'string'}], ...
        'VariableNames', names);
    output.run_id = ids;
    output{:, 2:9} = nan(numel(ids), 8);
    output.status = repmat("pending", numel(ids), 1);
    for index = 1:numel(ids)
        [record, ~, status] = summary_record(ids(index), runs, bundle);
        output.status(index) = status;
        if isempty(record)
            continue;
        end
        parameters = record_parameters(record);
        summary = record_json(record, 'summary_json');
        output.N(index) = parameters.Nx;
        output.tau(index) = parameters.tau;
        output.h(index) = parameters.Lx / parameters.Nx;
        output.error_l2(index) = scalar_number(summary, 'error_l2');
        output.error_linf(index) = scalar_number(summary, 'error_linf');
        output.wall_s(index) = scalar_number(summary, 'cpu_seconds');
    end
    x = output.tau;
    if spatial
        x = output.h;
    end
    for index = 2:height(output)
        pair = index-1:index;
        if all(output.status(pair) == "completed") && all(isfinite(x(pair))) ...
                && x(index-1) > x(index) && x(index) > 0
            if all(isfinite(output.error_l2(pair)) & output.error_l2(pair) > 0)
                output.order_l2(index) = log(output.error_l2(index-1) / output.error_l2(index)) ...
                    / log(x(index-1) / x(index));
            end
            if all(isfinite(output.error_linf(pair)) & output.error_linf(pair) > 0)
                output.order_linf(index) = log(output.error_linf(index-1) / output.error_linf(index)) ...
                    / log(x(index-1) / x(index));
            end
        end
    end
end

function summary_accuracy(modelSettings, runs, bundle, directory, filename, model)
    chosen = modelSettings.accuracy;
    identifiers = [string(chosen.time(:)); string(chosen.space(:)); string(chosen.space_half_dt(:))];
    for index = 1:numel(identifiers)
        record = summary_record(identifiers(index), runs, bundle);
        if isempty(record)
            continue;
        end
        validate_summary_model(record, model, modelSettings, true);
        parameters = record_parameters(record);
        if isfield(parameters, 'method') && string(parameters.method) ~= "ADMM"
            error('mbe:summary:AccuracyMethod', 'Accuracy studies require ordinary ADMM.');
        end
    end
    time = summary_accuracy_rows(chosen.time, runs, bundle, false);
    space = summary_accuracy_rows(chosen.space, runs, bundle, true);
    half = summary_accuracy_rows(chosen.space_half_dt, runs, bundle, true);
    write_text_table(time, filename, '1. Smooth manufactured solution: time refinement', true);
    write_text_table(space, filename, 'Smooth manufactured solution: spatial refinement', true);
    if ~isempty(half)
        write_text_table(half, filename, 'Spatial refinement: half-time-step check', true);
    end
    coupled = string(chosen.spatial_interpretation) == "coupled_spacetime";
    file = fopen(filename, 'a', 'n', 'UTF-8');
    if file < 0
        error('mbe:summary:Report', 'Cannot append accuracy interpretation.');
    end
    cleanup = onCleanup(@() fclose(file));
    if coupled
        fprintf(file, '\nThe saved SS spatial sequences use tau proportional to h^2. Their order is a coupled space-time error order, not an isolated spatial-order validation.\n');
    elseif string(chosen.spatial_interpretation) == "time_discrete_manufactured"
        fprintf(file, '\nThe spatial study uses a time-discrete manufactured source at a fixed time step. The exact-state temporal defect is removed; reported spatial errors are measured against the smooth manufactured field.\n');
    else
        fprintf(file, '\nSpatial interpretation: %s. Missing runs remain pending.\n', ...
            char(string(chosen.spatial_interpretation)));
    end
    clear cleanup;
    fig = new_figure(char(model + " smooth-data accuracy"));
    set(fig, 'Position', [80, 80, 1300, 560]);
    layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(layout);
    summary_accuracy_panel(ax, {time}, false, {''});
    title(ax, 'Time refinement', 'Interpreter', 'latex', 'FontWeight', 'normal');
    ax = nexttile(layout);
    summary_accuracy_panel(ax, {space, half}, true, {'', ', half $\tau$'});
    label = 'Spatial refinement';
    if coupled
        label = 'Coupled refinement: $\tau\propto h^2$';
    elseif string(chosen.spatial_interpretation) == "time_discrete_manufactured"
        label = 'Spatial refinement: time-discrete forcing';
    end
    title(ax, label, 'Interpreter', 'latex', 'FontWeight', 'normal');
    sgtitle(layout, char(model + ": smooth manufactured-solution accuracy"), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
    export_figure(fig, directory, 'accuracy');
end

function summary_accuracy_panel(ax, sequences, spatial, suffixes)
    hold(ax, 'on');
    colors = [0, 0.447, 0.741; 0.85, 0.325, 0.098];
    count = 0;
    for sequence = 1:numel(sequences)
        values = sequences{sequence};
        x = values.tau;
        if spatial
            x = values.h;
        end
        for metric = 1:2
            y = values.error_l2;
            marker = 'o-';
            label = '$L^2$';
            if metric == 2
                y = values.error_linf;
                marker = 's--';
                label = '$L^\infty$';
            end
            valid = values.status == "completed" & isfinite(x) & x > 0 ...
                & isfinite(y) & y > 0;
            if any(valid)
                loglog(ax, x(valid), y(valid), marker, 'LineWidth', 1.5, ...
                    'MarkerSize', 6, 'Color', colors(sequence, :), ...
                    'DisplayName', [label suffixes{sequence}]);
                count = count + nnz(valid);
            end
        end
    end
    if count == 0
        axis(ax, 'off');
        text(ax, 0.5, 0.5, 'Pending: no completed accuracy series', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 15);
        return;
    end
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, '$\tau$', 'Interpreter', 'latex');
    if spatial
        xlabel(ax, '$h$', 'Interpreter', 'latex');
    end
    ylabel(ax, 'Discrete error', 'Interpreter', 'latex');
    apply_curve_style(ax);
    axis(ax, 'padded');
    legend(ax, 'Interpreter', 'latex', 'Location', 'best', 'FontSize', 12);
end

function summary_coarsening(chosen, settings, runs, bundle, directory, filename, model)
    plans = chosen.coarsening;
    records = cell(numel(plans), 1);
    names = {'run_id', 'epsilon', 'tau', 'T', 'wall_s', 'Inner_mean', 'Inner_max', 'status'};
    output = table('Size', [numel(plans), numel(names)], ...
        'VariableTypes', [{'string'}, repmat({'double'}, 1, 6), {'string'}], 'VariableNames', names);
    output{:, 2:7} = nan(numel(plans), 6);
    radius = 0;
    for index = 1:numel(plans)
        plan = plans(index);
        [record, run, status] = summary_record(plan.run_id, runs, bundle);
        records{index} = record;
        output.run_id(index) = string(plan.run_id);
        output.epsilon(index) = plan.epsilon;
        output.tau(index) = plan.tau;
        output.T(index) = settings.final_time;
        output.status(index) = status;
        if isempty(record)
            continue;
        end
        statistics = run_statistics(run, bundle);
        output.wall_s(index) = statistics.wall_s;
        output.Inner_mean(index) = statistics.Inner_mean;
        output.Inner_max(index) = statistics.Inner_max;
        radius = max(radius, max(abs(record.U(:))));
    end
    write_text_table(output, filename, '2. Random initial field: fixed-step coarsening and epsilon comparison', true);
    radius = max(radius, eps);
    steps = settings.time_steps(:);
    epsilons = settings.epsilon_values(:);
    times = unique([0, 1, 10, settings.final_time]);
    times = times(times <= settings.final_time);
    pdf = fullfile(directory, 'coarsening.pdf');
    volumePDF = fullfile(directory, 'coarsening_3d.pdf');
    appendVolume = false;
    for index = 1:numel(plans)
        record = records{index};
        if isempty(record) || ~isfield(record,'U') || ~isfield(record,'z') || isempty(record.U)
            continue;
        end
        frames = find(ismembertol(record.snapshot_times(:),times,1e-12,'DataScale',max(1,max(times))));
        if isempty(frames),continue;end
        heading = sprintf('%s, $\\varepsilon=%g$, $\\tau=%g$',model,plans(index).epsilon,plans(index).tau);
        phaseplot.isosurface_page(volumePDF,record.snapshot_times(frames),@(k) record.U(:,:,:,frames(k)), ...
            record.x,record.y,record.z,heading,appendVolume);
        appendVolume = true;
    end
    for stepIndex = 1:numel(steps)
        fig = new_figure(char(model + " coarsening snapshots"));
        set(fig, 'Position', [60, 60, 1400, 1000]);
        layout = tiledlayout(fig, numel(epsilons), numel(times), ...
            'TileSpacing', 'compact', 'Padding', 'compact');
        colormap(fig, bone(256));
        for epsilonIndex = 1:numel(epsilons)
            index = find([plans.tau] == steps(stepIndex) ...
                & abs([plans.epsilon] - epsilons(epsilonIndex)) <= 64 * eps(epsilons(epsilonIndex)), 1);
            for frame = 1:numel(times)
                ax = nexttile(layout);
                record = [];
                if ~isempty(index)
                    record = records{index};
                end
                summary_height_panel(ax, record, times(frame), radius);
                title(ax, sprintf('$\\epsilon=%.3g,\\ t=%.4g$', epsilons(epsilonIndex), times(frame)), ...
                    'Interpreter', 'latex', 'FontWeight', 'normal', 'FontSize', 11);
            end
        end
        caption = sprintf('%s: $z=L_z/2$ slices, shared random initial field, $\\tau=%.4g$', ...
            model, steps(stepIndex));
        if any(output.status ~= "completed")
            caption = sprintf('%s; pending rows require computation', caption);
        end
        sgtitle(layout, caption, 'Interpreter', 'latex', 'FontWeight', 'normal');
        exportgraphics(fig, pdf, 'ContentType', 'image', 'Resolution', 220, 'Append', stepIndex > 1);
        close(fig);
    end
    fig = new_figure(char(model + " coarsening statistics"));
    set(fig, 'Position', [60, 60, 1200, 1100]);
    layout = tiledlayout(fig, 3, numel(steps), 'TileSpacing', 'compact', 'Padding', 'compact');
    fields = {'energy', 'roughness', 'slope_l2_mean'};
    labels = {'Energy $E_h$', 'Roughness $W_h$', 'RMS slope'};
    colors = lines(numel(epsilons));
    for metric = 1:3
        for stepIndex = 1:numel(steps)
            ax = nexttile(layout);
            hold(ax, 'on');
            pending = 0;
            for epsilonIndex = 1:numel(epsilons)
                index = find([plans.tau] == steps(stepIndex) ...
                    & abs([plans.epsilon] - epsilons(epsilonIndex)) <= 64 * eps(epsilons(epsilonIndex)), 1);
                if isempty(index) || isempty(records{index})
                    pending = pending + 1;
                    continue;
                end
                diagnostics = bundle_table(records{index}, 'diagnostics');
                diagnostics = diagnostics(diagnostics.accepted == 1, :);
                indices = unique(round(linspace(1, height(diagnostics), min(height(diagnostics), 2000))));
                values = diagnostics.(fields{metric})(indices);
                if metric == 3
                    values = sqrt(values);
                end
                plot(ax, diagnostics.t(indices), values, '-', 'LineWidth', 1.5, ...
                    'Color', colors(epsilonIndex, :), ...
                    'DisplayName', sprintf('$\\epsilon=%.3g$', epsilons(epsilonIndex)));
            end
            xlim(ax, [0, settings.final_time]);
            xlabel(ax, 'Time $t$', 'Interpreter', 'latex');
            ylabel(ax, labels{metric}, 'Interpreter', 'latex');
            title(ax, sprintf('$\\tau=%.4g$', steps(stepIndex)), ...
                'Interpreter', 'latex', 'FontWeight', 'normal');
            apply_curve_style(ax);
            legend(ax, 'Interpreter', 'latex', 'Location', 'best', 'FontSize', 10);
            if pending > 0
                text(ax, 0.03, 0.04, sprintf('%d epsilon cases pending', pending), ...
                    'Units', 'normalized', 'FontSize', 10, 'BackgroundColor', 'white');
            end
        end
    end
    sgtitle(layout, char(model + ": energy, roughness and slope (raw accepted samples)"), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
    exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', true);
    close(fig);
end

function summary_height_panel(ax, record, time, radius)
    if isempty(record) || ~isfield(record, 'U') || ~isfield(record, 'z')
        axis(ax, 'off');
        text(ax, 0.5, 0.5, 'Pending', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'FontSize', 12, 'Color', [0.45, 0.45, 0.45]);
        return;
    end
    frame = find(abs(record.snapshot_times(:) - time) <= 64 * eps(max(1, time)), 1);
    if isempty(frame)
        axis(ax, 'off');
        text(ax, 0.5, 0.5, 'Snapshot not saved', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'FontSize', 12);
        return;
    end
    x = record.x(:);
    y = record.y(:);
    z = record.z(:);
    if numel(x) < 2 || numel(y) < 2 || numel(z) < 2 ...
            || size(record.U, 1) ~= numel(y) || size(record.U, 2) ~= numel(x) ...
            || size(record.U, 3) ~= numel(z) || size(record.U, 4) < frame
        error('mbe:plot:Orientation', 'Expected U with shape Ny-by-Nx-by-Nz-by-Nsnapshots.');
    end
    % Cell centers straddle Lz/2 when Nz is even. Their mean is the linear
    % interpolant at that plane; an odd grid has one centered plane already.
    lower = floor((numel(z) + 1) / 2);
    upper = ceil((numel(z) + 1) / 2);
    values = 0.5 * (record.U(:, :, lower, frame) + record.U(:, :, upper, frame));
    hx = x(2) - x(1);
    hy = y(2) - y(1);
    [X, Y] = meshgrid([x(1)-hx; x; x(end)+hx], [y(1)-hy; y; y(end)+hy]);
    values = values([numel(y), 1:numel(y), 1], [numel(x), 1:numel(x), 1]);
    surface = pcolor(ax, X, Y, values);
    set(surface, 'LineStyle', 'none', 'EdgeColor', 'none', 'FaceColor', 'interp');
    caxis(ax, [-radius, radius]); %#ok<CAXIS>
    axis(ax, [x(1)-hx/2, x(end)+hx/2, y(1)-hy/2, y(end)+hy/2]);
    daspect(ax, [1, 1, 1]);
    axis(ax, 'off');
end

function summary_efficiency(chosen, runs, bundle, directory, filename, model)
    plans = chosen.efficiency;
    names = {'run_id', 'method', 'N', 'tau', 'rho', 'wall_s', 'kernel_s', ...
        'Inner_mean', 'Inner_max', 'status'};
    output = table('Size', [numel(plans), numel(names)], ...
        'VariableTypes', [{'string', 'string'}, repmat({'double'}, 1, 2), {'string'}, ...
        repmat({'double'}, 1, 4), {'string'}], 'VariableNames', names);
    output{:, [3:4, 6:9]} = nan(numel(plans), 6);
    selected = runs([], :);
    for index = 1:numel(plans)
        plan = plans(index);
        [record, run, status] = summary_record(plan.run_id, runs, bundle);
        output.run_id(index) = string(plan.run_id);
        output.method(index) = string(plan.method);
        output.N(index) = plan.Nx;
        output.tau(index) = plan.tau;
        output.rho(index) = string(chosen.rho);
        if string(plan.method) == "PSD"
            output.rho(index) = "N/A";
        end
        output.status(index) = status;
        if isempty(record)
            continue;
        end
        validate_summary_model(record, model, chosen, string(plan.method) ~= "PSD");
        parameters = record_parameters(record);
        if parameters.Nx ~= plan.Nx || parameters.Ny ~= plan.Nx || parameters.Nz ~= plan.Nx ...
                || parameters.tau ~= plan.tau ...
                || string(run.method) ~= string(plan.method)
            error('mbe:summary:EfficiencyParameters', '%s: inconsistent efficiency parameters.', ...
                char(record.run_id));
        end
        statistics = run_statistics(run, bundle);
        output.wall_s(index) = statistics.wall_s;
        output.Inner_mean(index) = statistics.Inner_mean;
        output.Inner_max(index) = statistics.Inner_max;
        summary = record_json(record, 'summary_json');
        output.kernel_s(index) = scalar_number(summary, 'kernel_seconds');
        selected = [selected; run]; %#ok<AGROW>
    end
    for index = 1:height(selected)
        base = compact_run(bundle, string(selected.run_id(index)));
        group = selected.Nx == selected.Nx(index) & selected.dt == selected.dt(index);
        for other = find(group).'
            candidate = compact_run(bundle, string(selected.run_id(other)));
            validate_solver_parameters(candidate, base, ...
                {'rho', 'method', 'admm_line_search', 'line_search_min', 'line_search_max'});
        end
    end
    write_text_table(output, filename, '3. Fixed-parameter solver efficiency: smooth initial field', true);
    [histories, fits, rates] = physical_residual_fits(selected, bundle);
    rates.first_PDE_k = nan(height(rates), 1);
    rates.actual_stop_k = rates.first_PDE_k;
    for index = 1:height(rates)
        history = bundle_table(compact_run(bundle, string(rates.run_id(index))), 'inner_history');
        rates.actual_stop_k(index) = history.k(end);
        first = find(isfinite(history.pde_scaled_norm) & history.pde_tolerance > 0 ...
            & history.pde_scaled_norm <= history.pde_tolerance, 1);
        if ~isempty(first)
            rates.first_PDE_k(index) = history.k(first);
        end
    end
    columns = {'run_id', 'q_fit', 'r_squared', 'k_start', 'k_end', 'n_points', ...
        'first_PDE_k', 'actual_stop_k', 'status'};
    write_text_table(rates(:, columns), filename, ...
        'Physical-step-2 residual fits: all finite positive samples, including k=0', true);
    summary_efficiency_pages(output, selected, histories, fits, directory, model, chosen.rho);
end

function summary_efficiency_pages(output, selected, histories, fits, directory, model, rho)
    methods = ["ADMM", "ADMM_J", "PSD"];
    colors = [0, 0.447, 0.741; 0.466, 0.674, 0.188; 0.85, 0.325, 0.098];
    steps = unique(output.tau);
    grids = unique(output.N);
    pdf = fullfile(directory, 'efficiency.pdf');
    fig = new_figure(char(model + " grid scaling"));
    set(fig, 'Position', [60, 60, 1250, 950]);
    layout = tiledlayout(fig, numel(steps), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for group = 1:numel(steps)
        for metric = 1:2
            ax = nexttile(layout);
            summary_cost_panel(ax, output(output.tau == steps(group), :), ...
                methods, colors, metric, true);
            title(ax, sprintf('$\\tau=%.4g$', steps(group)), ...
                'Interpreter', 'latex', 'FontWeight', 'normal');
        end
    end
    sgtitle(layout, sprintf('%s: grid dependence, fixed ADMM $\\rho=%.4g$', model, rho), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
    exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', false);
    close(fig);
    fig = new_figure(char(model + " time-step scaling"));
    set(fig, 'Position', [60, 60, 1250, 1200]);
    layout = tiledlayout(fig, numel(grids), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for group = 1:numel(grids)
        for metric = 1:2
            ax = nexttile(layout);
            summary_cost_panel(ax, output(output.N == grids(group), :), ...
                methods, colors, metric, false);
            title(ax, sprintf('$N=%g$', grids(group)), ...
                'Interpreter', 'latex', 'FontWeight', 'normal');
        end
    end
    sgtitle(layout, sprintf('%s: time-step dependence, fixed ADMM $\\rho=%.4g$', model, rho), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
    exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', true);
    close(fig);
    fig = new_figure(char(model + " second-step residuals"));
    set(fig, 'Position', [60, 60, 1300, 560]);
    layout = tiledlayout(fig, 1, numel(steps), 'TileSpacing', 'compact', 'Padding', 'compact');
    for group = 1:numel(steps)
        ax = nexttile(layout);
        indices = find(selected.Nx == max(grids) & selected.dt == steps(group));
        solver_residual_panel(ax, indices, selected, histories, fits, methods, colors);
        title(ax, sprintf('$N=%g,\\ \\tau=%.4g$', max(grids), steps(group)), ...
            'Interpreter', 'latex', 'FontWeight', 'normal');
    end
    sgtitle(layout, char(model + ": all positive physical-step-2 residual samples, including k=0"), ...
        'Interpreter', 'latex', 'FontWeight', 'normal');
    exportgraphics(fig, pdf, 'ContentType', 'vector', 'Append', true);
    close(fig);
end

function summary_cost_panel(ax, output, methods, colors, metric, gridScaling)
    hold(ax, 'on');
    pending = sum(output.status ~= "completed");
    for method = 1:3
        values = output(output.method == methods(method), :);
        x = values.tau;
        if gridScaling
            x = values.N;
        end
        y = values.wall_s;
        if metric == 2
            y = values.Inner_mean;
        end
        valid = values.status == "completed" & isfinite(x) & x > 0 & isfinite(y) & y > 0;
        [sorted, order] = sort(x);
        y = y(order);
        valid = valid(order);
        y(~valid) = NaN;
        loglog(ax, sorted, y, 'o-', 'Color', colors(method, :), 'LineWidth', 1.5, ...
            'MarkerSize', 6, 'DisplayName', char(solver_label(methods(method))));
    end
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, '$\tau$', 'Interpreter', 'latex');
    if gridScaling
        xlabel(ax, '$N$', 'Interpreter', 'latex');
        xticks(ax, unique(output.N));
    else
        xticks(ax, unique(output.tau));
    end
    ylabel(ax, 'Wall time (s)', 'Interpreter', 'latex');
    if metric == 2
        ylabel(ax, 'Mean nonlinear iterations', 'Interpreter', 'latex');
    end
    apply_curve_style(ax);
    legend(ax, 'Interpreter', 'latex', 'Location', 'best', 'FontSize', 10);
    if pending > 0
        text(ax, 0.03, 0.04, sprintf('%d solver configurations pending', pending), ...
            'Units', 'normalized', 'FontSize', 10, 'BackgroundColor', 'white');
    end
end

function rows = empty_physical_rate_table()
    names = {'run_id', 'physical_step', 'physical_time', 'dt', 'q_fit', 'r_squared', ...
        'k_start', 'k_end', 'n_points', 'decay_decades', 'status', 'rule'};
    types = [{'string'}, repmat({'double'}, 1, 9), {'string', 'string'}];
    rows = table('Size', [0, numel(names)], 'VariableTypes', types, 'VariableNames', names);
end

function value = nonlinear_summary_value(summary, method, statistic)
    value = scalar_number(summary, ['nonlinear_iterations_' char(statistic)]);
    if ~isfinite(value)
        prefix = lower(char(method));
        value = scalar_number(summary, [prefix '_iterations_' char(statistic)]);
    end
end

function output = run_statistics(runs, bundle)
    names = {'run_id', 'method', 'N', 'tau', 'wall_s', 'Inner_mean', ...
        'Inner_max', 'status'};
    types = [{'string', 'string'}, repmat({'double'}, 1, 5), {'string'}];
    output = table('Size', [0, numel(names)], 'VariableTypes', types, 'VariableNames', names);
    for runIndex = 1:height(runs)
        run = runs(runIndex, :);
        record = compact_run(bundle, string(run.run_id));
        if isempty(record)
            continue;
        end
        summary = record_json(record, 'summary_json');
        method = string(run.method);
        output(end + 1, :) = {string(run.run_id), method, run.Nx, run.dt, ...
            scalar_number(summary, 'cpu_seconds'), ...
            nonlinear_summary_value(summary, method, 'mean'), ...
            nonlinear_summary_value(summary, method, 'max'), ...
            string(run.status)};  %#ok<AGROW>
    end
end

function [histories, fits, rows] = physical_residual_fits(selected, bundle)
    histories = cell(height(selected), 1);
    fits = cell(height(selected), 1);
    rows = empty_physical_rate_table();
    for runIndex = 1:height(selected)
        run = selected(runIndex, :);
        history = bundle_table(compact_run(bundle, string(run.run_id)), 'inner_history');
        if isempty(history) || ~has_column(history, 'equation_residual_norm')
            continue;
        end
        require_columns(history, {'physical_step', 'k', 'physical_time', ...
            'dt', 'equation_residual_norm', 'accepted'});
        if any(history.physical_step ~= 2) || history.k(1) ~= 0 ...
                || any(diff(history.k) ~= 1) || any(history.dt ~= history.dt(1)) ...
                || any(history.physical_time ~= history.physical_time(1)) ...
                || abs(history.dt(1) - run.dt) > 64 * eps(run.dt) ...
                || abs(history.physical_time(1) - 2 * run.dt) > 128 * eps(run.dt)
            error('mbe:summary:ResidualHistory', ...
                '%s: expected one complete physical-step-2 residual history.', char(run.run_id));
        end
        fit = fit_admm_linear_rate(history.k, history.equation_residual_norm, 0, 'all');
        if history.accepted(end) ~= 1
            fit.status = 'physical_step_not_accepted';
        end
        rows(end + 1, :) = {string(run.run_id), 2, history.physical_time(1), run.dt, ...
            fit.q_fit, fit.r_squared, fit.k_start, fit.k_end, fit.n_points, ...
            fit.decay_decades, string(fit.status), string(fit.rule)};  %#ok<AGROW>
        histories{runIndex} = history;
        fits{runIndex} = fit;
    end
end

function label = solver_label(method)
    label = string(method);
    label(label == "ADMM_J") = "ADMM-S";
end

function validate_solver_parameters(current, reference, excluded)
    parameters = record_parameters(current);
    baseline = record_parameters(reference);
    parameters = rmfield(parameters, intersect(fieldnames(parameters), excluded));
    baseline = rmfield(baseline, intersect(fieldnames(baseline), excluded));
    if ~isequaln(orderfields(parameters), orderfields(baseline))
        error('mbe:compact:NSSRhoParameters', '%s: inconsistent comparison parameters.', ...
            char(current.run_id));
    end
    if ~isfield(current, 'initial_condition') || ~isfield(reference, 'initial_condition') ...
            || ~isfield(current.initial_condition, 'U0') ...
            || ~isfield(reference.initial_condition, 'U0') ...
            || ~isequal(current.initial_condition.U0, reference.initial_condition.U0)
        error('mbe:compact:NSSRhoInitialField', '%s: different saved initial field.', ...
            char(current.run_id));
    end
end

function solver_residual_panel(ax, indices, selected, histories, fits, methods, colors)
    hold(ax, 'on');
    fitText = strings(0, 1);
    curveCount = 0;
    for methodIndex = 1:numel(methods)
        index = indices(string(selected.method(indices)) == methods(methodIndex));
        if numel(index) ~= 1 || isempty(histories{index})
            continue;
        end
        history = histories{index};
        fit = fits{index};
        label = solver_label(methods(methodIndex));
        curveCount = curveCount + 1;
        semilogy(ax, history.k, positive_values(history.equation_residual_norm), 'o', ...
            'LineWidth', 1, 'MarkerSize', 5, 'Color', colors(methodIndex, :), ...
            'DisplayName', char(label));
        if ~isempty(fit.fitted_errors)
            semilogy(ax, history.k(fit.indices), fit.fitted_errors, '-', ...
                'LineWidth', 1.5, 'Color', colors(methodIndex, :), 'HandleVisibility', 'off');
        end
        fitText(end + 1, 1) = sprintf('%s: $q=%.6f,\\ R^2=%.6f$', ...
            label, fit.q_fit, fit.r_squared);  %#ok<AGROW>
    end
    if curveCount == 0
        axis(ax, 'off');
        text(ax, 0.5, 0.5, 'Pending: no complete step-2 history', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'FontSize', 12);
        return;
    end
    xlabel(ax, 'Nonlinear iteration $k$', 'Interpreter', 'latex');
    ylabel(ax, 'Residual $\|\mathcal{R}(u^{(k)})\|_h$', 'Interpreter', 'latex');
    set(ax, 'YScale', 'log');
    apply_curve_style(ax);
    legend(ax, 'Location', 'northeast', 'Interpreter', 'latex', 'FontSize', 13);
    if ~isempty(fitText)
        text(ax, 0.04, 0.07, cellstr(fitText), 'Units', 'normalized', ...
            'Interpreter', 'latex', 'FontSize', 11, 'VerticalAlignment', 'bottom', ...
            'BackgroundColor', 'white', 'EdgeColor', 'black', 'Margin', 6);
    end
end

function output = bundle_table(container, name)
    output = table();
    if ~isfield(container, name)
        return;
    end
    value = container.(name);
    if isempty(value)
        return;
    end
    if istable(value)
        output = value;
        return;
    end
    if ~isstruct(value) || isempty(fieldnames(value))
        return;
    end
    output = struct2table(value);
    names = output.Properties.VariableNames;
    for i = 1:numel(names)
        column = output.(names{i});
        if iscell(column) && (isempty(column) || all(cellfun(@(x) ischar(x) || isstring(x), column)))
            output.(names{i}) = string(column);
        elseif iscell(column) && all(cellfun(@(x) isnumeric(x) && isscalar(x), column))
            output.(names{i}) = cell2mat(column);
        elseif ischar(column)
            output.(names{i}) = string(cellstr(column));
        end
    end
end

function record = compact_run(bundle, id)
    record = [];
    if ~isfield(bundle, 'runs') || isempty(bundle.runs)
        return;
    end
    records = bundle.runs;
    if iscell(records)
        records = [records{:}];
    end
    for i = 1:numel(records)
        if string(records(i).run_id) == id
            record = records(i);
            return;
        end
    end
end

function parameters = record_parameters(record)
    config = record_json(record, 'config_json');
    if isfield(config, 'parameters')
        parameters = config.parameters;
    elseif isfield(config, 'actual_configuration')
        parameters = config.actual_configuration;
    else
        parameters = config;
    end
    aliases = {'Nx', 'nx'; 'Ny', 'ny'; 'Nz', 'nz'; 'Lx', 'lx'; ...
        'Ly', 'ly'; 'Lz', 'lz'; 'T', 'final_time'};
    for index = 1:size(aliases, 1)
        if ~isfield(parameters, aliases{index, 1}) && isfield(parameters, aliases{index, 2})
            parameters.(aliases{index, 1}) = parameters.(aliases{index, 2});
            parameters = rmfield(parameters, aliases{index, 2});
        end
    end
end

function value = record_json(record, name)
    value = struct();
    if isfield(record, name) && ~isempty(record.(name))
        value = jsondecode(char(record.(name)));
    end
end

function value = scalar_number(container, name)
    value = NaN;
    if isstruct(container) && isfield(container, name)
        candidate = container.(name);
        if isnumeric(candidate) && isscalar(candidate)
            value = double(candidate);
        end
    end
end

function check_text_output(file, filename)
    [message, code] = ferror(file);
    if code ~= 0
        error('mbe:plot:TextOutput', 'Failed to write %s: %s', filename, message);
    end
end

function write_text_table(data, filename, heading, append)
    if nargin < 4
        append = false;
    end
    mode = 'w';
    if append
        mode = 'a';
    end
    file = fopen(filename, mode, 'n', 'UTF-8');
    if file < 0
        error('mbe:plot:TextOutput', 'Cannot write text table %s.', filename);
    end
    cleanup = onCleanup(@() fclose(file));
    if append
        fprintf(file, '\n');
    end
    fprintf(file, '%s\n', char(heading));
    names = data.Properties.VariableNames;
    cells = cell(height(data) + 1, numel(names));
    cells(1, :) = names;
    for columnIndex = 1:numel(names)
        column = data.(names{columnIndex});
        for rowIndex = 1:height(data)
            value = column(rowIndex, :);
            if iscell(value)
                value = value{1};
            end
            if isnumeric(value) && isscalar(value)
                cells{rowIndex + 1, columnIndex} = sprintf('%.10g', value);
            else
                value = char(string(value));
                value = strrep(value, newline, ' ');
                value = strrep(value, char(13), ' ');
                cells{rowIndex + 1, columnIndex} = value;
            end
        end
    end
    widths = max(cellfun(@numel, cells), [], 1);
    separator = repmat('-', 1, sum(widths) + 2 * (numel(names) - 1));
    for rowIndex = 1:size(cells, 1)
        padded = cell(1, numel(names));
        for columnIndex = 1:numel(names)
            value = cells{rowIndex, columnIndex};
            padded{columnIndex} = [value, repmat(' ', 1, widths(columnIndex) - numel(value))];
        end
        fprintf(file, '%s\n', strjoin(padded, '  '));
        if rowIndex == 1
            fprintf(file, '%s\n', separator);
        end
    end
    [message, code] = ferror(file);
    if code ~= 0
        error('mbe:plot:TextOutput', 'Failed to write %s: %s', filename, message);
    end
end

function require_columns(data, columns)
    missing = setdiff(columns, data.Properties.VariableNames);
    if ~isempty(missing)
        error('mbe:plot:Columns', 'Missing columns: %s.', strjoin(missing, ', '));
    end
end

function result = has_column(data, name)
    result = ismember(name, data.Properties.VariableNames);
end

function fig = new_figure(label)
    fig = figure('Visible', 'off', 'Color', 'w', 'Name', char(label), ...
        'Position', [80, 80, 1200, 760]);
end

function apply_curve_style(ax)
    set(ax, 'FontSize', 16, 'LineWidth', 1, 'Box', 'on', ...
        'XGrid', 'off', 'YGrid', 'off', 'ZGrid', 'off', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'ZMinorGrid', 'off');
end

function export_figure(fig, directory, name, contentType)
    if nargin < 4
        contentType = 'vector';
    end
    cleanup = onCleanup(@() close(fig));
    filename = fullfile(directory, safe_name(name));
    if strcmp(contentType, 'image')
        % Rasterize dense fields inside one PDF to keep the output compact.
        exportgraphics(fig, [filename '.pdf'], 'ContentType', 'image', 'Resolution', 300);
    else
        exportgraphics(fig, [filename '.pdf'], 'ContentType', contentType);
    end
end

function name = safe_name(name)
    name = regexprep(char(name), '[^a-zA-Z0-9_.-]', '_');
end

function values = positive_values(values)
    % NaN breaks curves; data are neither floored nor replaced by their absolute value.
    values(~isfinite(values) | values <= 0) = NaN;
end

