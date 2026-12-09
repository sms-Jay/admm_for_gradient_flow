#include "lineSearch.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mbe::pfc {
namespace {

constexpr int maximum_root_iterations = 64;
constexpr long double root_tolerance = 32.0L * std::numeric_limits<double>::epsilon();

long double derivative(const LineSearchPolynomial &polynomial, long double step) noexcept {
    return ((polynomial.c3 * step + polynomial.c2) * step + polynomial.c1) * step + polynomial.c0;
}

long double curvature(const LineSearchPolynomial &polynomial, long double step) noexcept {
    return (3.0L * polynomial.c3 * step + 2.0L * polynomial.c2) * step + polynomial.c1;
}

bool strictly_convex_on_interval(const LineSearchPolynomial &polynomial, long double lower,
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
long double change_from_baseline(const LineSearchPolynomial &polynomial,
                                 long double step) noexcept {
    const long double square = step * step;
    return (step - 1.0L) * (polynomial.c0 + 0.5L * polynomial.c1 * (step + 1.0L) +
                            (polynomial.c2 / 3.0L) * (square + step + 1.0L) +
                            0.25L * polynomial.c3 * (square * step + square + step + 1.0L));
}

} // namespace

LineSearchResult choose_admm_j_step(const LineSearchPolynomial &polynomial, double minimum_step,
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
    const long double coefficient_scale =
        std::max({std::abs(polynomial.c0), std::abs(polynomial.c1), std::abs(polynomial.c2),
                  std::abs(polynomial.c3)});
    if (coefficient_scale == 0.0L) {
        result.reason = LineSearchReason::zero_direction;
        return result;
    }
    if (polynomial.c1 <= 0.0L || polynomial.c3 < 0.0L) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }

    const LineSearchPolynomial scaled{
        polynomial.c0 / coefficient_scale, polynomial.c1 / coefficient_scale,
        polynomial.c2 / coefficient_scale, polynomial.c3 / coefficient_scale};
    long double lower = minimum_step;
    long double upper = maximum_step;
    if (!strictly_convex_on_interval(scaled, lower, upper)) {
        result.reason = LineSearchReason::invalid_coefficients;
        return result;
    }

    long double step = 1.0L;
    if (derivative(scaled, lower) >= 0.0L) {
        step = lower;
        result.reason = LineSearchReason::lower_endpoint;
    } else if (derivative(scaled, upper) <= 0.0L) {
        step = upper;
        result.reason = LineSearchReason::upper_endpoint;
    } else {
        bool converged = false;
        for (int iteration = 0; iteration < maximum_root_iterations; ++iteration) {
            result.root_iterations = iteration + 1;
            const long double value = derivative(scaled, step);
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

const char *line_search_reason_name(LineSearchReason reason) noexcept {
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

double positive_stationary_point(long double c0, long double c1, long double c2, long double c3) {
    if (!std::isfinite(c0) || !std::isfinite(c1) || !std::isfinite(c2) || !std::isfinite(c3) ||
        c0 >= 0.0L || c1 <= 0.0L || c3 < 0.0L) {
        throw std::runtime_error("PSDSolver: invalid descent or line-search coefficients.");
    }
    if (c3 == 0.0L) {
        if (c2 != 0.0L)
            throw std::runtime_error("PSDSolver: inconsistent quadratic line derivative.");
        const double root = static_cast<double>(-c0 / c1);
        if (!std::isfinite(root) || root <= 0.0)
            throw std::runtime_error("PSDSolver: the linear search step is not representable.");
        return root;
    }

    const long double scale = std::max({std::abs(c0), c1, std::abs(c2), c3});
    c0 /= scale;
    c1 /= scale;
    c2 /= scale;
    c3 /= scale;
    auto value = [&](long double alpha) { return ((c3 * alpha + c2) * alpha + c1) * alpha + c0; };
    long double lower = 0.0L;
    long double upper = std::max(1.0L, -c0 / c1);
    for (int iteration = 0; value(upper) < 0.0L; ++iteration) {
        upper *= 2.0L;
        if (!std::isfinite(upper) || iteration >= 128)
            throw std::runtime_error("PSDSolver: failed to bracket the exact search step.");
    }
    long double alpha = std::min(-c0 / c1, upper / 2.0L);
    const long double tolerance = 32.0L * std::numeric_limits<double>::epsilon();
    for (int iteration = 0; iteration < 128; ++iteration) {
        const long double derivative_value = value(alpha);
        const long double magnitude =
            std::abs(c0) + alpha * (c1 + alpha * (std::abs(c2) + alpha * c3));
        if (std::abs(derivative_value) <= tolerance * magnitude ||
            upper - lower <= tolerance * upper) {
            const double root = static_cast<double>(alpha);
            if (!std::isfinite(root) || root <= 0.0)
                throw std::runtime_error("PSDSolver: the search step is not representable.");
            return root;
        }
        if (derivative_value < 0.0L)
            lower = alpha;
        else
            upper = alpha;
        const long double second_derivative = (3.0L * c3 * alpha + 2.0L * c2) * alpha + c1;
        const long double trial = alpha - derivative_value / second_derivative;
        alpha = std::isfinite(trial) && second_derivative > 0.0L && trial > lower && trial < upper
                    ? trial
                    : (lower + upper) / 2.0L;
    }
    throw std::runtime_error("PSDSolver: exact line search did not converge.");
}

} // namespace mbe::pfc
