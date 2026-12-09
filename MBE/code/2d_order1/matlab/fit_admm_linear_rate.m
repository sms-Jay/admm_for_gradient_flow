function fit = fit_admm_linear_rate(k, errorValues, errorFloor, pointSelection)
    %FIT_ADMM_LINEAR_RATE Fit one fixed ADMM history using selected or all points.
    %   FIT = FIT_ADMM_LINEAR_RATE(K,E,FLOOR) uses natural logarithms, so
    %   q_fit=exp(slope). FLOOR is an independent error estimate, either scalar
    %   or one value per iteration; its default is zero. It is never estimated
    %   from the observed plateau. The longest eligible consecutive interval is
    %   chosen; ties use the earliest. Neither R^2 nor the decay rate selects it.
    %   Ratios are not clipped. For squared metrics q is a squared-metric factor.
    %   A fourth argument 'all' fits every finite positive sample, including k=0,
    %   without the registered window, relative thresholds or floor exclusion.

    if nargin < 3
        errorFloor = 0;
    end
    if nargin < 4
        pointSelection = 'window';
    end
    if ~any(strcmp(pointSelection, {'window', 'all'}))
        error('mbe:fit:Selection', 'Point selection must be window or all.');
    end
    k = double(k(:));
    errorValues = double(errorValues(:));
    if numel(k) ~= numel(errorValues)
        error('mbe:fit:Size', 'k and errorValues must have equal lengths.');
    end
    if any(~isfinite(k) | k < 0 | k ~= fix(k)) || any(diff(k) <= 0)
        error('mbe:fit:Iterations', 'Iterations must increase strictly and be nonnegative integers.');
    end
    if isscalar(errorFloor)
        errorFloor = repmat(double(errorFloor), size(k));
    end
    errorFloor = double(errorFloor(:));
    if numel(errorFloor) ~= numel(k) || any(~isfinite(errorFloor) | errorFloor < 0)
        error('mbe:fit:Floor', 'The independent error estimate must be finite and nonnegative.');
    end

    fit = struct('status', 'insufficient_points', 'q_fit', NaN, ...
        'r_squared', NaN, 'k_start', NaN, 'k_end', NaN, 'n_points', 0, ...
        'decay_decades', NaN, 'ratio_median', NaN, 'ratio_q1', NaN, ...
        'ratio_q3', NaN, 'normalization', NaN, 'slope', NaN, ...
        'intercept', NaN, 'indices', zeros(0, 1), 'fitted_errors', zeros(0, 1), ...
        'skipped_invalid', sum(~isfinite(errorValues) | errorValues <= 0), ...
        'rule', 'k>=5; 1e-10<e/e0<=0.1; e>10*floor; longest consecutive interval; >=12 points; >=2 decades');
    if strcmp(pointSelection, 'all')
        fit.rule = 'all finite positive samples, including k=0 when valid; >=2 points';
        indices = find(isfinite(errorValues) & errorValues > 0);
        if ~isempty(indices)
            fit.normalization = errorValues(indices(1));
        end
        fit = fit_selected_points(k, errorValues, fit, indices, 2, 0);
        return;
    end
    initialIndex = find(k == 0, 1);
    if isempty(initialIndex)
        fit.status = 'missing_initial_error';
        return
    end
    initialError = errorValues(initialIndex);
    fit.normalization = initialError;
    if ~isfinite(initialError) || initialError <= 0
        fit.status = 'invalid_initial_error';
        return
    end

    relativeError = errorValues / initialError;
    eligible = k >= 5 & isfinite(errorValues) & errorValues > 0 ...
        & relativeError <= 0.1 & relativeError > 1e-10 ...
        & errorValues > 10 * errorFloor;
    bestStart = 0;
    bestLength = 0;
    currentStart = 0;
    for index = 1:numel(k)
        consecutive = index > 1 && k(index) == k(index - 1) + 1;
        if eligible(index)
            if currentStart == 0 || ~consecutive
                currentStart = index;
            end
            currentLength = index - currentStart + 1;
            if currentLength > bestLength
                bestStart = currentStart;
                bestLength = currentLength;
            end
        else
            currentStart = 0;
        end
    end
    if bestLength == 0
        return;
    end
    indices = (bestStart:bestStart + bestLength - 1).';
    fit = fit_selected_points(k, errorValues, fit, indices, 12, 2);
end

function fit = fit_selected_points(k, errorValues, fit, indices, minimumPoints, minimumDecades)
    if isempty(indices)
        return;
    end
    fit.indices = indices;
    fit.k_start = k(indices(1));
    fit.k_end = k(indices(end));
    fit.n_points = numel(indices);
    selected = errorValues(indices);
    fit.decay_decades = log10(max(selected) / min(selected));
    if fit.n_points < minimumPoints
        return;
    end
    if fit.decay_decades < minimumDecades
        fit.status = 'insufficient_decay';
        return
    end

    coefficients = polyfit(k(indices), log(selected), 1);
    fittedLog = polyval(coefficients, k(indices));
    centered = log(selected) - mean(log(selected));
    totalVariation = sum(centered .^ 2);
    if totalVariation > 0
        fit.r_squared = 1 - sum((log(selected) - fittedLog) .^ 2) / totalVariation;
    end
    fit.slope = coefficients(1);
    fit.intercept = coefficients(2);
    fit.q_fit = exp(fit.slope);
    fit.fitted_errors = exp(fittedLog);
    ratios = selected(2:end) ./ selected(1:end - 1);
    ratios = ratios(diff(k(indices)) == 1);
    if ~isempty(ratios)
        fit.ratio_median = local_percentile(ratios, 0.5);
        fit.ratio_q1 = local_percentile(ratios, 0.25);
        fit.ratio_q3 = local_percentile(ratios, 0.75);
    end
    fit.status = 'completed';
    if fit.r_squared < 0.98 || ~(fit.q_fit > 0 && fit.q_fit < 1)
        fit.status = 'poor_fit';
    end
end

function value = local_percentile(values, probability)
    % Linear interpolation at rank 1+(n-1)*p; no Statistics Toolbox is required.
    values = sort(values(:));
    rank = 1 + (numel(values) - 1) * probability;
    lower = floor(rank);
    upper = ceil(rank);
    value = values(lower) + (rank - lower) * (values(upper) - values(lower));
end
