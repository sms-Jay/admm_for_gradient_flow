function test_fit_admm_linear_rate
    %TEST_FIT_ADMM_LINEAR_RATE Deterministic tests; no physical simulation runs.
    k = (0:300).';
    errors = 2 * exp(-0.12 * k);
    fit = fit_admm_linear_rate(k, errors);
    assert(strcmp(fit.status, 'completed'));
    assert(abs(fit.q_fit - exp(-0.12)) < 1e-12);
    assert(abs(fit.r_squared - 1) < 1e-12);
    assert(fit.k_start == 20 && fit.k_end == 191);
    assert(abs(fit.ratio_median - exp(-0.12)) < 1e-12);

    % Equal-length valid intervals select the earlier interval.
    values = NaN(81, 1);
    values(1) = 1;
    values(6:25) = 0.1 * exp(-0.3 * (0:19));
    values(41:60) = 0.09 * exp(-0.3 * (0:19));
    fit = fit_admm_linear_rate((0:80).', values);
    assert(strcmp(fit.status, 'completed'));
    assert(fit.k_start == 5 && fit.k_end == 24 && fit.n_points == 20);

    % A missing iteration breaks continuity even when every value is valid.
    selected = [0, 5:15, 17:28].';
    values = [1; 0.1 * exp(-0.5 * (0:22)).'];
    fit = fit_admm_linear_rate(selected, values);
    assert(fit.k_start == 17 && fit.k_end == 28 && fit.n_points == 12);

    % An independent floor removes late values without inventing a plateau.
    fit = fit_admm_linear_rate(k, errors, 1e-5);
    assert(strcmp(fit.status, 'completed'));
    assert(all(errors(fit.indices) > 1e-4));
    assert(errors(fit.indices(end) + 1) <= 1e-4);

    fit = fit_admm_linear_rate((0:12).', [1; 0.01 * ones(12, 1)]);
    assert(strcmp(fit.status, 'insufficient_points'));
    fit = fit_admm_linear_rate((0:50).', [1; 0.08 * exp(-0.01 * (1:50)).']);
    assert(strcmp(fit.status, 'insufficient_decay'));
    fit = fit_admm_linear_rate((0:5).', zeros(6, 1));
    assert(strcmp(fit.status, 'invalid_initial_error'));

    % Oscillations are retained, including stepwise ratios greater than one.
    oscillatory = NaN(81, 1);
    oscillatory(1) = 1;
    sample = (0:35).';
    oscillatory(6:41) = 0.09 * exp(-0.2 * sample + 0.9 * sin(1.3 * sample));
    fit = fit_admm_linear_rate((0:80).', oscillatory);
    assert(strcmp(fit.status, 'poor_fit'));
    assert(fit.ratio_q3 > 1);

    % Nonpositive and nonfinite data stay invalid, rather than being floored.
    values = errors;
    values(80) = 0;
    values(100) = -1;
    values(120) = NaN;
    fit = fit_admm_linear_rate(k, values);
    assert(fit.skipped_invalid == 3);
    assert(~any(ismember(fit.indices, [80, 100, 120])));

    threw = false;
    try
        fit_admm_linear_rate([0; 2; 1], [1; 0.1; 0.01]);
    catch exception
        threw = strcmp(exception.identifier, 'mbe:fit:Iterations');
    end
    assert(threw);
    fprintf('ADMM rate-fit tests passed. No physical simulation was run.\n');
end
