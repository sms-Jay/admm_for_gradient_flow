#include "lineSearch.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mbe {
namespace {

constexpr int maximum_root_iterations = 64;
constexpr long double root_tolerance = 32.0L * std::numeric_limits<double>::epsilon();

long double derivative(const LineSearchPolynomial& polynomial, long double step) noexcept {
    return ((polynomial.c3 * step + polynomial.c2) * step + polynomial.c1) * step + polynomial.c0;
}

long double curvature(const LineSearchPolynomial& polynomial, long double step) noexcept {
    return (3.0L * polynomial.c3 * step + 2.0L * polynomial.c2) * step + polynomial.c1;
}

bool strictly_convex_on_interval(const LineSearchPolynomial& polynomial,
                                 long double lower,
                                 long double upper) noexcept {
    long double minimum = std::min(curvature(polynomial, lower), curvature(polynomial, upper));
    if (polynomial.c3 > 0.0L) {
        const long double vertex = -polynomial.c2 / (3.0L * polynomial.c3);
        if (vertex > lower && vertex < upper) {
            minimum = std::min(minimum, curvature(polynomial, vertex));
        }
    }
    return std::isfinite(minimum) && minimum > 0.0L;
}

// Integrate the cubic derivative relative to step=1. Factoring out step-1
// avoids subtracting two quartic objective values with a common large term.
long double change_from_baseline(const LineSearchPolynomial& polynomial,
                                 long double step) noexcept {
    const long double square = step * step;
    return (step - 1.0L) * (polynomial.c0 + 0.5L * polynomial.c1 * (step + 1.0L) +
                            (polynomial.c2 / 3.0L) * (square + step + 1.0L) +
                            0.25L * polynomial.c3 * (square * step + square + step + 1.0L));
}

} // namespace

LineSearchResult choose_admm_j_step(const LineSearchPolynomial& polynomial,
                                    double minimum_step,
                                    double maximum_step) {
    if (!std::isfinite(minimum_step) || !std::isfinite(maximum_step) || minimum_step <= 0.0 ||
        minimum_step >= 1.0 || maximum_step <= 1.0 || maximum_step >= 2.0) {
        throw std::invalid_argument("LineSearch: require 0 < minimum_step < 1 < maximum_step < 2.");
    }

    LineSearchResult result;
    if (!std::isfinite(polynomial.c0) || !std::isfinite(polynomial.c1) ||
        !std::isfinite(polynomial.c2) || !std::isfinite(polynomial.c3)) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }
    const long double coefficient_scale = std::max({std::abs(polynomial.c0),
                                                    std::abs(polynomial.c1),
                                                    std::abs(polynomial.c2),
                                                    std::abs(polynomial.c3)});
    if (coefficient_scale == 0.0L) {
        result.reason = LineSearchReason::zero_direction;
        return result;
    }
    if (polynomial.c1 <= 0.0L || polynomial.c3 < 0.0L) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }

    const LineSearchPolynomial scaled{polynomial.c0 / coefficient_scale,
                                      polynomial.c1 / coefficient_scale,
                                      polynomial.c2 / coefficient_scale,
                                      polynomial.c3 / coefficient_scale};
    long double lower = minimum_step;
    long double upper = maximum_step;
    if (!strictly_convex_on_interval(scaled, lower, upper)) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }

    const auto slope_at = [&](long double alpha) {
        ++result.derivative_evaluations;
        return derivative(scaled, alpha);
    };
    long double step = 1.0L;
    if (slope_at(lower) >= 0.0L) {
        step = lower;
        result.reason = LineSearchReason::lower_endpoint;
    } else if (slope_at(upper) <= 0.0L) {
        step = upper;
        result.reason = LineSearchReason::upper_endpoint;
    } else {
        bool converged = false;
        for (int iteration = 0; iteration < maximum_root_iterations; ++iteration) {
            result.root_iterations = iteration + 1;
            const long double value = slope_at(step);
            const long double magnitude =
                std::abs(scaled.c0) +
                step * (std::abs(scaled.c1) + step * (std::abs(scaled.c2) + step * scaled.c3));
            if (std::abs(value) <= root_tolerance * magnitude ||
                upper - lower <= root_tolerance * std::max(1.0L, std::abs(step))) {
                converged = true;
                break;
            }
            if (value < 0.0L) {
                lower = step;
            } else {
                upper = step;
            }
            const long double second_derivative = curvature(scaled, step);
            const long double trial = step - value / second_derivative;
            step =
                std::isfinite(trial) && second_derivative > 0.0L && trial > lower && trial < upper
                    ? trial
                    : lower + 0.5L * (upper - lower);
        }
        if (!converged) {
            result.reason = LineSearchReason::root_iteration_limit;
            return result;
        }
        result.reason = LineSearchReason::interior_root;
    }

    // Assess the representable step that the caller will actually apply.
    const double accepted_step = static_cast<double>(step);
    ++result.objective_evaluations;
    const long double change = change_from_baseline(scaled, accepted_step);
    const long double maximum = maximum_step;
    const long double maximum_squared = maximum * maximum;
    const long double coefficient_sum =
        std::abs(scaled.c0) + std::abs(scaled.c1) + std::abs(scaled.c2) + scaled.c3;
    const long double roundoff_tolerance =
        128.0L * std::numeric_limits<double>::epsilon() * (1.0L + coefficient_sum) *
        (1.0L + maximum + maximum_squared + maximum_squared * maximum +
         maximum_squared * maximum_squared);
    if (!std::isfinite(change) || change >= -roundoff_tolerance) {
        result.reason = LineSearchReason::baseline_tie;
        return result;
    }

    const long double dimensional_change = coefficient_scale * change;
    if (!std::isfinite(dimensional_change) ||
        dimensional_change < -static_cast<long double>(std::numeric_limits<double>::max())) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }
    result.step = accepted_step;
    result.predicted_change = static_cast<double>(dimensional_change);
    return result;
}

const char* line_search_reason_name(LineSearchReason reason) noexcept {
    switch (reason) {
    case LineSearchReason::warmup:
        return "warmup";
    case LineSearchReason::interior_root:
        return "interior_root";
    case LineSearchReason::lower_endpoint:
        return "lower_endpoint";
    case LineSearchReason::upper_endpoint:
        return "upper_endpoint";
    case LineSearchReason::baseline_tie:
        return "baseline_tie";
    case LineSearchReason::zero_direction:
        return "zero_direction";
    case LineSearchReason::invalid_coefficients:
        return "invalid_coefficients";
    case LineSearchReason::root_iteration_limit:
        return "root_iteration_limit";
    }
    return "invalid_coefficients";
}

NSSLineSearch::NSSLineSearch(const Grid& grid)
    : grid(grid), slope_squared(grid.make_cell_field()),
      slope_direction_dot(grid.make_cell_field()), direction_squared(grid.make_cell_field()) {}

void NSSLineSearch::prepare(const LiftedField& current_slope,
                            const LiftedField& current_direction_slope,
                            long double current_linear_derivative,
                            long double current_quadratic_form,
                            double current_beta) {
    const std::size_t count = grid.get_cell_count();
    for (std::size_t component = 0; component < 4; ++component) {
        if (current_slope[component].size() != count ||
            current_direction_slope[component].size() != count)
            throw std::invalid_argument("NSSLineSearch: lifted field size differs from the grid.");
    }
    if (!std::isfinite(current_beta) || current_beta < 1.0)
        throw std::invalid_argument("NSSLineSearch: beta must be finite and at least 1.");
    slope = &current_slope;
    direction_slope = &current_direction_slope;
    linear_derivative = current_linear_derivative;
    quadratic_form = current_quadratic_form;
    beta = current_beta;
    long double nonlinear_origin = 0.0L;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : nonlinear_origin)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        long double a = 0.0L, b = 0.0L, c = 0.0L;
        for (std::size_t component = 0; component < 4; ++component) {
            const long double p = current_slope[component][index];
            const long double s = current_direction_slope[component][index];
            a += p * p;
            b += p * s;
            c += s * s;
        }
        slope_squared[index] = static_cast<double>(a);
        slope_direction_dot[index] = static_cast<double>(b);
        direction_squared[index] = static_cast<double>(c);
        nonlinear_origin += ((static_cast<long double>(beta) - 1.0L) + a / (1.0L + a)) * b;
    }
    origin_derivative = linear_derivative + nonlinear_origin;
}

void NSSLineSearch::block_values(std::size_t index,
                                 long double step,
                                 long double& squared,
                                 long double& dot,
                                 long double& direction_norm) const {
    const long double a = slope_squared[index];
    const long double b = slope_direction_dot[index];
    const long double c = direction_squared[index];
    const long double cross = 2.0L * step * b;
    const long double last = step * step * c;
    squared = a + cross + last;
    dot = b + step * c;
    direction_norm = c;
    const long double scale = std::abs(a) + std::abs(cross) + std::abs(last);
    if (std::isfinite(squared) && std::isfinite(dot) && std::isfinite(c) &&
        squared > 128.0L * std::numeric_limits<double>::epsilon() * scale)
        return;

    // Reconstruct the actual block if cached double moments overflowed or
    // the expansion cancels. No artificial clipping of u or its slopes.
    squared = dot = direction_norm = 0.0L;
    for (std::size_t component = 0; component < 4; ++component) {
        const long double s = (*direction_slope)[component][index];
        const long double z = (*slope)[component][index] + step * s;
        squared += z * z;
        dot += z * s;
        direction_norm += s * s;
    }
}

NSSLineSearch::Evaluation NSSLineSearch::evaluate(long double step) const {
    const std::size_t count = grid.get_cell_count();
    long double first = 0.0L, second = 0.0L, absolute_sum = 0.0L;
    int invalid = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : first, second, absolute_sum) reduction(| : invalid)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        long double squared, dot, direction_norm;
        block_values(index, step, squared, dot, direction_norm);
        const long double inverse = 1.0L / (1.0L + squared);
        const long double factor = (static_cast<long double>(beta) - 1.0L) + squared * inverse;
        const long double contribution = factor * dot;
        first += contribution;
        second += factor * direction_norm + 2.0L * (dot * inverse) * (dot * inverse);
        absolute_sum += std::abs(contribution);
        invalid |= !std::isfinite(squared) || squared < 0.0L || !std::isfinite(contribution) ||
                   !std::isfinite(second);
    }
    const long double quadratic_derivative = step * quadratic_form;
    const long double value = linear_derivative + quadratic_derivative + first;
    const long double curvature_value = quadratic_form + second;
    return {value,
            curvature_value,
            std::abs(linear_derivative) + std::abs(quadratic_derivative) + absolute_sum,
            !invalid && std::isfinite(value) && std::isfinite(curvature_value) &&
                curvature_value > 0.0L};
}

bool NSSLineSearch::relative_change(long double step,
                                    long double& change,
                                    long double& magnitude) const {
    const std::size_t count = grid.get_cell_count();
    long double nonlinear_change = 0.0L, absolute_sum = 0.0L;
    int invalid = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : nonlinear_change, absolute_sum) reduction(| : invalid)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        long double x1, t1, c;
        block_values(index, 1.0L, x1, t1, c);
        // t1=p.s+|s|^2, so this form avoids subtracting nearby block norms.
        const long double delta = (step - 1.0L) * (2.0L * t1 + (step - 1.0L) * c);
        const long double ratio = delta / (1.0L + x1);
        long double logarithm;
        if (ratio > -0.5L) {
            logarithm = std::log1p(ratio);
        } else {
            // When the trial nearly cancels a large block, delta/(1+x1)
            // can round to -1. The two logarithms are then far apart, so
            // their direct difference is stable and keeps the domain valid.
            long double trial_squared, trial_dot, trial_direction;
            block_values(index, step, trial_squared, trial_dot, trial_direction);
            logarithm = std::log1p(trial_squared) - std::log1p(x1);
        }
        const long double quadratic = static_cast<long double>(beta) * delta;
        nonlinear_change += 0.5L * (quadratic - logarithm);
        absolute_sum += 0.5L * (std::abs(quadratic) + std::abs(logarithm));
        invalid |= !std::isfinite(logarithm) || !std::isfinite(quadratic);
    }
    const long double linear_change = (step - 1.0L) * linear_derivative;
    const long double quadratic_change = 0.5L * (step - 1.0L) * (step + 1.0L) * quadratic_form;
    change = linear_change + quadratic_change + nonlinear_change;
    magnitude = std::abs(linear_change) + std::abs(quadratic_change) + absolute_sum;
    return !invalid && std::isfinite(change) && std::isfinite(magnitude);
}

LineSearchResult NSSLineSearch::solve(long double lower,
                                      long double upper,
                                      int preceding_evaluations,
                                      const Evaluation* known_left,
                                      const Evaluation* known_right) const {
    LineSearchResult result;
    result.search_evaluations = preceding_evaluations;
    result.derivative_evaluations = preceding_evaluations;
    if (!slope || !direction_slope || !std::isfinite(linear_derivative) ||
        !std::isfinite(quadratic_form) || quadratic_form < 0.0L) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }
    if (quadratic_form == 0.0L) {
        result.reason = LineSearchReason::zero_direction;
        return result;
    }
    const auto left = known_left ? *known_left : evaluate(lower);
    const auto right = known_right ? *known_right : evaluate(upper);
    result.search_evaluations += (known_left ? 0 : 1) + (known_right ? 0 : 1);
    result.derivative_evaluations = result.search_evaluations;
    if (!left.finite || !right.finite) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }
    long double step = 1.0L;
    if (left.derivative >= 0.0L) {
        step = lower;
        result.reason = LineSearchReason::lower_endpoint;
    } else if (right.derivative <= 0.0L) {
        step = upper;
        result.reason = LineSearchReason::upper_endpoint;
    } else {
        step = std::max(lower, std::min(upper, 1.0L));
        bool converged = false;
        for (int iteration = 0; iteration < maximum_root_iterations; ++iteration) {
            const auto point = evaluate(step);
            ++result.search_evaluations;
            ++result.derivative_evaluations;
            result.root_iterations = iteration + 1;
            if (!point.finite) {
                result.reason = LineSearchReason::invalid_coefficients;
                return result;
            }
            if (std::abs(point.derivative) <= root_tolerance * point.magnitude ||
                upper - lower <= root_tolerance * std::max(1.0L, std::abs(step))) {
                converged = true;
                break;
            }
            if (point.derivative < 0.0L)
                lower = step;
            else
                upper = step;
            const long double trial = step - point.derivative / point.curvature;
            step = std::isfinite(trial) && trial > lower && trial < upper
                       ? trial
                       : lower + 0.5L * (upper - lower);
        }
        if (!converged) {
            result.reason = LineSearchReason::root_iteration_limit;
            return result;
        }
        result.reason = LineSearchReason::interior_root;
    }
    const double accepted_step = static_cast<double>(step);
    long double change, magnitude;
    ++result.search_evaluations;
    if (!std::isfinite(accepted_step) || accepted_step <= 0.0) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }
    ++result.objective_evaluations;
    if (!relative_change(accepted_step, change, magnitude) ||
        change < -static_cast<long double>(std::numeric_limits<double>::max())) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }
    const long double tolerance = 128.0L * std::numeric_limits<double>::epsilon() * magnitude;
    if (change >= -tolerance) {
        result.reason = LineSearchReason::baseline_tie;
        return result;
    }
    result.step = accepted_step;
    result.predicted_change = static_cast<double>(change);
    return result;
}

LineSearchResult NSSLineSearch::restricted_step(double minimum_step, double maximum_step) const {
    if (!std::isfinite(minimum_step) || !std::isfinite(maximum_step) ||
        !(minimum_step > 0.0 && minimum_step < 1.0 && maximum_step > 1.0 && maximum_step < 2.0))
        throw std::invalid_argument(
            "NSSLineSearch: require 0 < minimum_step < 1 < maximum_step < 2.");
    return solve(minimum_step, maximum_step);
}

LineSearchResult NSSLineSearch::positive_step() const {
    if (!slope || !direction_slope || quadratic_form <= 0.0L || !std::isfinite(quadratic_form)) {
        LineSearchResult result;
        result.reason = quadratic_form == 0.0L ? LineSearchReason::zero_direction
                                               : LineSearchReason::invalid_coefficients;
        return result;
    }
    if (!std::isfinite(origin_derivative) || origin_derivative >= 0.0L) {
        LineSearchResult result;
        result.reason = LineSearchReason::invalid_coefficients;
        result.search_evaluations = 1;
        return result;
    }
    const long double general_upper = std::max(1.0L, -origin_derivative / quadratic_form);
    long double lower = 0.0L;
    long double upper = general_upper;
    if (beta > 1.0) {
        lower = 1.0L / (1.0L + 1.0L / (8.0L * beta));
        upper = static_cast<long double>(beta) / (static_cast<long double>(beta) - 1.0L);
    }
    if (!std::isfinite(upper) || upper <= lower) {
        LineSearchResult result;
        result.reason = LineSearchReason::invalid_coefficients;
        result.search_evaluations = 1;
        return result;
    }
    int evaluations = 1; // The origin derivative was formed in prepare().
    auto left = evaluate(lower);
    auto right = evaluate(upper);
    evaluations += 2;
    if (!left.finite || !right.finite) {
        LineSearchResult result;
        result.reason = LineSearchReason::invalid_coefficients;
        result.search_evaluations = evaluations;
        return result;
    }
    if (left.derivative <= 0.0L && right.derivative >= 0.0L)
        return solve(lower, upper, evaluations, &left, &right);

    // The beta-dependent bounds apply to the P=Q+beta*K direction. A caller
    // may provide any other descent direction, so verify rather than assume
    // that bracket. Since phi''>=A1, -phi'(0)/A1 bounds every positive root.
    lower = 0.0L;
    upper = general_upper;
    if (!std::isfinite(upper) || upper <= lower) {
        LineSearchResult result;
        result.reason = LineSearchReason::invalid_coefficients;
        result.search_evaluations = evaluations;
        return result;
    }
    left = evaluate(lower);
    right = evaluate(upper);
    evaluations += 2;
    for (int expansion = 0; right.finite && right.derivative < 0.0L && expansion < 64;
         ++expansion) {
        upper *= 2.0L;
        if (!std::isfinite(upper))
            break;
        right = evaluate(upper);
        ++evaluations;
    }
    if (!left.finite || !right.finite || !std::isfinite(upper) || left.derivative > 0.0L ||
        right.derivative < 0.0L) {
        LineSearchResult result;
        result.reason = LineSearchReason::invalid_coefficients;
        result.search_evaluations = evaluations;
        return result;
    }
    return solve(lower, upper, evaluations, &left, &right);
}

} // namespace mbe
