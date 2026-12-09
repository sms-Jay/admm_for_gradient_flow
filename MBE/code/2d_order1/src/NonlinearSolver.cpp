#include "NonlinearSolver.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mbe {
namespace {

constexpr double local_tolerance = 32.0 * std::numeric_limits<double>::epsilon();

std::size_t lifted_size(const LiftedField& field) {
    const std::size_t count = field.x_plus.size();
    if (field.x_minus.size() != count || field.y_plus.size() != count ||
        field.y_minus.size() != count) {
        throw std::invalid_argument("NonlinearSolver: lifted component sizes differ.");
    }
    return count;
}

void resize_lifted(LiftedField& field, std::size_t count) {
    field.x_plus.resize(count);
    field.x_minus.resize(count);
    field.y_plus.resize(count);
    field.y_minus.resize(count);
}

struct ProximalParameters {
    double rho;
    double inverse_rho;
    long double extended_rho;
    long double log_rho;
    long double root_scale;
    long double log_argument_offset;
    long double log_small_ratio;

    explicit ProximalParameters(double penalty)
        : rho(penalty), inverse_rho(0.0), extended_rho(penalty), log_rho(0.0), root_scale(0.0),
          log_argument_offset(0.0), log_small_ratio(0.0) {
        if (!std::isfinite(rho) || rho <= 0.0) {
            throw std::invalid_argument("NonlinearSolver: rho must be finite and positive.");
        }
        inverse_rho = 1.0 / rho;
        log_rho = std::log(extended_rho);
        const long double sqrt_three = 1.732050807568877293527446341505872L;
        root_scale = 2.0L * std::sqrt(extended_rho) / sqrt_three;
        log_argument_offset = std::log(3.0L * sqrt_three / 2.0L) - 0.5L * log_rho;
        log_small_ratio = std::log(static_cast<long double>(local_tolerance) / 4.0L);
    }
};

bool finite_four(double first, double second, double third, double fourth) noexcept {
    return std::isfinite(first) && std::isfinite(second) && std::isfinite(third) &&
           std::isfinite(fourth);
}

// Write v=alpha*z. For ordinary inputs solve the equivalent normalized
// stationarity equation c*alpha^3+alpha=1, c=|z|^2/rho, on [0,1]. This needs
// no norm square root, logarithm or hyperbolic function in the common case.
bool proximal_scale(double radius_squared,
                    const ProximalParameters& parameters,
                    double& scale) noexcept {
    if (!std::isfinite(radius_squared) || radius_squared < std::numeric_limits<double>::min()) {
        return false;
    }
    const double ratio = std::isfinite(parameters.inverse_rho)
                             ? radius_squared * parameters.inverse_rho
                             : radius_squared / parameters.rho;
    if (!std::isfinite(ratio)) {
        return false;
    }
    if (ratio <= local_tolerance / 4.0) {
        scale = 1.0;
        return true;
    }

    double lower = 0.0;
    double upper = ratio > 1.0 ? std::cbrt(1.0 / ratio) : 1.0;
    double alpha = upper;
    for (int iteration = 0; iteration < 20; ++iteration) {
        const double quadratic = ratio * alpha * alpha;
        // This is (t^3+rho*t-rho*a)/(rho*a), with t=alpha*a.
        const double residual = alpha * (quadratic + 1.0) - 1.0;
        if (std::abs(residual) <= local_tolerance) {
            scale = alpha;
            return alpha >= 0.0 && alpha <= 1.0;
        }
        if (residual > 0.0) {
            upper = alpha;
        } else {
            lower = alpha;
        }
        double candidate = alpha - residual / (3.0 * quadratic + 1.0);
        if (!std::isfinite(candidate) || candidate <= lower || candidate >= upper) {
            candidate = lower + (upper - lower) / 2.0;
        }
        alpha = candidate;
    }
    return false;
}

// Extreme-input fallback: t^3+rho*t=rho*a on [0,a]. The sinh expression
// initializes safeguarded Newton; logarithmic residual scaling avoids
// overflow in t^3 and rho*a. All rho-dependent constants are cached per call.
bool solve_radius_scaled(long double a,
                         const ProximalParameters& parameters,
                         long double& result) noexcept {
    const long double tolerance = local_tolerance;
    const long double log_a = std::log(a);
    if (2.0L * log_a - parameters.log_rho <= parameters.log_small_ratio) {
        result = a;
        return true;
    }
    const long double log_argument = parameters.log_argument_offset + log_a;
    const long double inverse_hyperbolic_sine =
        log_argument > 20.0L ? log_argument + 0.693147180559945309417232121458177L
                             : std::asinh(std::exp(log_argument));
    long double radius = parameters.root_scale * std::sinh(inverse_hyperbolic_sine / 3.0L);
    if (!std::isfinite(radius) || radius <= 0.0L || radius > a) {
        radius = a;
    }

    long double lower = 0.0L;
    long double upper = a;
    const long double log_target = parameters.log_rho + log_a;
    for (int iteration = 0; iteration < 100; ++iteration) {
        const long double log_radius = std::log(radius);
        const long double log_cubic = 3.0L * log_radius;
        const long double log_linear = parameters.log_rho + log_radius;
        const long double log_scale = std::max(log_target, std::max(log_cubic, log_linear));
        const long double cubic = std::exp(log_cubic - log_scale);
        const long double linear = std::exp(log_linear - log_scale);
        const long double target = std::exp(log_target - log_scale);
        const long double residual = cubic + linear - target;
        if (std::abs(residual) <= tolerance * target) {
            result = radius;
            return true;
        }
        if (residual > 0.0L) {
            upper = radius;
        } else {
            lower = radius;
        }
        long double candidate = radius - radius * residual / (3.0L * cubic + linear);
        if (!std::isfinite(candidate) || candidate <= lower || candidate >= upper) {
            candidate = lower + (upper - lower) / 2.0L;
        }
        radius = candidate;
    }
    return false;
}

// Kernel error codes are combined by an OpenMP max reduction. No C++
// exception is allowed to leave an OpenMP worker thread.
int proximal_cell_extended(long double first,
                           long double second,
                           long double third,
                           long double fourth,
                           const ProximalParameters& parameters,
                           double (&values)[4]) noexcept {
    if (!std::isfinite(first) || !std::isfinite(second) || !std::isfinite(third) ||
        !std::isfinite(fourth)) {
        return 1;
    }
    const long double input_radius =
        std::hypot(std::hypot(first, second), std::hypot(third, fourth));
    if (!std::isfinite(input_radius)) {
        return 3;
    }
    if (input_radius == 0.0L) {
        values[0] = values[1] = values[2] = values[3] = 0.0;
        return 0;
    }
    long double radius = 0.0L;
    if (!solve_radius_scaled(input_radius, parameters, radius)) {
        return 2;
    }
    const long double scale = radius / input_radius;
    values[0] = static_cast<double>(scale * first);
    values[1] = static_cast<double>(scale * second);
    values[2] = static_cast<double>(scale * third);
    values[3] = static_cast<double>(scale * fourth);
    return finite_four(values[0], values[1], values[2], values[3]) ? 0 : 3;
}

int proximal_cell(double first,
                  double second,
                  double third,
                  double fourth,
                  const ProximalParameters& parameters,
                  double (&values)[4]) noexcept {
    if (!finite_four(first, second, third, fourth)) {
        return 1;
    }
    if (first == 0.0 && second == 0.0 && third == 0.0 && fourth == 0.0) {
        values[0] = values[1] = values[2] = values[3] = 0.0;
        return 0;
    }
    const double radius_squared = first * first + second * second + third * third + fourth * fourth;
    double scale = 0.0;
    if (proximal_scale(radius_squared, parameters, scale)) {
        values[0] = scale * first;
        values[1] = scale * second;
        values[2] = scale * third;
        values[3] = scale * fourth;
        return 0;
    }
    return proximal_cell_extended(first, second, third, fourth, parameters, values);
}

struct NSSProximalParameters {
    long double rho;
    long double minimum_coefficient;
    long double maximum_coefficient;

    NSSProximalParameters(double penalty, double beta)
        : rho(penalty), minimum_coefficient(0.0L), maximum_coefficient(0.0L) {
        if (!std::isfinite(penalty) || penalty <= 0.0 || !std::isfinite(beta) || beta < 1.0)
            throw std::invalid_argument("NonlinearSolver: NSS requires rho>0 and beta>=1.");
        // This grouping retains rho even when beta=1 and rho is very small.
        minimum_coefficient = rho + (static_cast<long double>(beta) - 1.0L);
        maximum_coefficient = minimum_coefficient + 1.0L;
    }
};

bool solve_nss_radius(long double input_radius,
                      const NSSProximalParameters& parameters,
                      long double& result) noexcept {
    const long double base = parameters.minimum_coefficient;
    long double lower = input_radius / parameters.maximum_coefficient;
    long double upper = input_radius / base;

    // Tighten the general bracket when beta=1 and rho is tiny. The original
    // upper bound a/rho can be enormous although the cubic root is small.
    // For r<=1, r^3/(1+r^2)>=r^3/2; for r>=1 it is at least r/2.
    if (input_radius <= base + 0.5L) {
        upper = std::min(upper, std::min(1.0L, std::cbrt(2.0L * input_radius)));
    } else {
        lower = std::max(lower, 1.0L);
        upper = std::min(upper, input_radius / (base + 0.5L));
    }
    if (!std::isfinite(lower) || !std::isfinite(upper) || lower > upper || lower <= 0.0L)
        return false;

    long double radius = upper;
    for (int iteration = 0; iteration < 64; ++iteration) {
        const long double squared = radius * radius;
        const long double inverse = 1.0L / (1.0L + squared);
        const long double fraction = squared > 1.0L ? 1.0L - inverse : squared * inverse;
        const long double value = radius * (base + fraction);
        const long double residual = value - input_radius;
        if (!std::isfinite(value) || !std::isfinite(residual))
            return false;
        if (std::abs(residual) <= local_tolerance * std::max(input_radius, value) ||
            upper - lower <= local_tolerance * std::max(lower, upper)) {
            result = radius;
            return true;
        }
        if (residual > 0.0L)
            upper = radius;
        else
            lower = radius;
        const long double derivative = base + fraction + 2.0L * fraction * inverse;
        const long double candidate = radius - residual / derivative;
        radius = std::isfinite(candidate) && candidate > lower && candidate < upper
                     ? candidate
                     : lower + 0.5L * (upper - lower);
    }
    return false;
}

int nss_proximal_cell(long double first,
                      long double second,
                      long double third,
                      long double fourth,
                      const NSSProximalParameters& parameters,
                      double (&values)[4]) noexcept {
    if (!std::isfinite(first) || !std::isfinite(second) || !std::isfinite(third) ||
        !std::isfinite(fourth))
        return 1;
    const long double input_radius =
        std::hypot(std::hypot(first, second), std::hypot(third, fourth));
    if (input_radius == 0.0L) {
        values[0] = values[1] = values[2] = values[3] = 0.0;
        return 0;
    }
    if (!std::isfinite(input_radius))
        return 3;
    long double radius = 0.0L;
    if (!solve_nss_radius(input_radius, parameters, radius))
        return 2;
    const long double scale = radius / input_radius;
    values[0] = static_cast<double>(scale * first);
    values[1] = static_cast<double>(scale * second);
    values[2] = static_cast<double>(scale * third);
    values[3] = static_cast<double>(scale * fourth);
    return finite_four(values[0], values[1], values[2], values[3]) ? 0 : 3;
}

void nss_proximal_from_gradient(
    const LiftedField& Bu, const LiftedField& lam, double rho, double beta, LiftedField& v) {
    const std::size_t count = lifted_size(Bu);
    if (lifted_size(lam) != count)
        throw std::invalid_argument("NonlinearSolver: gradient and multiplier sizes differ.");
    const NSSProximalParameters parameters(rho, beta);
    resize_lifted(v, count);
    int error_code = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads)                    \
    reduction(max                                                                                  \
              : error_code)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        // Use c=rho*Bu+lambda directly: no 4N z array, division by rho, or
        // loss of range when the unscaled multiplier is appreciably larger.
        const long double first = parameters.rho * Bu.x_plus[index] + lam.x_plus[index];
        const long double second = parameters.rho * Bu.x_minus[index] + lam.x_minus[index];
        const long double third = parameters.rho * Bu.y_plus[index] + lam.y_plus[index];
        const long double fourth = parameters.rho * Bu.y_minus[index] + lam.y_minus[index];
        double values[4];
        const int local_error = nss_proximal_cell(first, second, third, fourth, parameters, values);
        if (local_error != 0) {
            error_code = std::max(error_code, local_error);
            continue;
        }
        v.x_plus[index] = values[0];
        v.x_minus[index] = values[1];
        v.y_plus[index] = values[2];
        v.y_minus[index] = values[3];
    }
    // Error handling is outside the worker team, as for the SS kernel.
    switch (error_code) {
    case 0:
        return;
    case 1:
        throw std::runtime_error("NonlinearSolver: an NSS proximal input is not finite.");
    case 2:
        throw std::runtime_error(
            "NonlinearSolver: the protected NSS radial solve did not converge.");
    default:
        throw std::overflow_error("NonlinearSolver: an NSS proximal result overflowed.");
    }
}

void throw_kernel_error(int error_code) {
    switch (error_code) {
    case 0:
        return;
    case 1:
        throw std::runtime_error("NonlinearSolver: a lifted input is not finite.");
    case 2:
        throw std::runtime_error("NonlinearSolver: the radial cubic did not converge.");
    default:
        throw std::overflow_error("NonlinearSolver: a local nonlinear result overflowed.");
    }
}

} // namespace

long double NonlinearSolver::physical_slope_density(long double x, MBEModel model) {
    if (model == MBEModel::slope_selection) {
        const long double defect = x - 1.0L;
        return 0.25L * defect * defect;
    }
    return -0.5L * std::log1p(x);
}

long double NonlinearSolver::convex_slope_density(long double x, MBEModel model, double beta) {
    if (model == MBEModel::slope_selection)
        return 0.25L * x * x;
    long double logarithmic_difference = 0.0L;
    if (x <= 1e-3L) {
        // x-log(1+x) starts at x^2/2; preserve it when beta=1 and x is tiny.
        long double term = x * x;
        logarithmic_difference = 0.5L * term;
        for (int power = 3; power <= 8; ++power) {
            term *= -x;
            logarithmic_difference += term / power;
        }
    } else {
        logarithmic_difference = x - std::log1p(x);
    }
    return 0.5L * ((static_cast<long double>(beta) - 1.0L) * x + logarithmic_difference);
}

long double NonlinearSolver::convex_gradient_factor(long double x, MBEModel model, double beta) {
    if (model == MBEModel::slope_selection)
        return x;
    const long double fraction = x > 1.0L ? 1.0L - 1.0L / (1.0L + x) : x / (1.0L + x);
    return (static_cast<long double>(beta) - 1.0L) + fraction;
}

LiftedField NonlinearSolver::convex_gradient(const LiftedField& v, MBEModel model, double beta) {
    LiftedField result;
    convex_gradient(v, model, beta, result);
    return result;
}

void NonlinearSolver::convex_gradient(const LiftedField& v,
                                      MBEModel model,
                                      double beta,
                                      LiftedField& result) {
    if (model == MBEModel::slope_selection) {
        quartic_gradient(v, result);
        return;
    }
    if (!std::isfinite(beta) || beta < 1.0)
        throw std::invalid_argument("NonlinearSolver: NSS beta must be finite and at least 1.");
    const std::size_t count = lifted_size(v);
    resize_lifted(result, count);
    int error_code = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads)                    \
    reduction(max                                                                                  \
              : error_code)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const double first = v.x_plus[index], second = v.x_minus[index];
        const double third = v.y_plus[index], fourth = v.y_minus[index];
        if (!finite_four(first, second, third, fourth)) {
            error_code = std::max(error_code, 1);
            continue;
        }
        const long double squared =
            static_cast<long double>(first) * first + static_cast<long double>(second) * second +
            static_cast<long double>(third) * third + static_cast<long double>(fourth) * fourth;
        const long double factor = convex_gradient_factor(squared, model, beta);
        const double a = static_cast<double>(factor * first),
                     b = static_cast<double>(factor * second);
        const double c = static_cast<double>(factor * third),
                     d = static_cast<double>(factor * fourth);
        if (!finite_four(a, b, c, d)) {
            error_code = std::max(error_code, 3);
            continue;
        }
        result.x_plus[index] = a;
        result.x_minus[index] = b;
        result.y_plus[index] = c;
        result.y_minus[index] = d;
    }
    throw_kernel_error(error_code);
}

LiftedField NonlinearSolver::quartic_gradient(const LiftedField& v) {
    LiftedField result;
    quartic_gradient(v, result);
    return result;
}

void NonlinearSolver::quartic_gradient(const LiftedField& v, LiftedField& result) {
    const std::size_t count = lifted_size(v);
    // Exact-object in-place use is safe: valid input sizes equal count, so
    // resize preserves them, and each cell gathers all four values first.
    resize_lifted(result, count);
    int error_code = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads)                    \
    reduction(max                                                                                  \
              : error_code)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const double first = v.x_plus[index];
        const double second = v.x_minus[index];
        const double third = v.y_plus[index];
        const double fourth = v.y_minus[index];
        if (!finite_four(first, second, third, fourth)) {
            error_code = std::max(error_code, 1);
            continue;
        }
        const double radius_squared =
            first * first + second * second + third * third + fourth * fourth;
        const double first_result = radius_squared * first;
        const double second_result = radius_squared * second;
        const double third_result = radius_squared * third;
        const double fourth_result = radius_squared * fourth;
        if (!finite_four(first_result, second_result, third_result, fourth_result)) {
            error_code = std::max(error_code, 3);
            continue;
        }
        result.x_plus[index] = first_result;
        result.x_minus[index] = second_result;
        result.y_plus[index] = third_result;
        result.y_minus[index] = fourth_result;
    }
    throw_kernel_error(error_code);
}

LiftedField NonlinearSolver::proximal_quartic(const LiftedField& z, double rho) {
    LiftedField result;
    proximal_quartic(z, rho, result);
    return result;
}

void NonlinearSolver::proximal_quartic(const LiftedField& z, double rho, LiftedField& result) {
    const std::size_t count = lifted_size(z);
    const ProximalParameters parameters(rho);
    resize_lifted(result, count);
    int error_code = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads)                    \
    reduction(max                                                                                  \
              : error_code)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        double values[4];
        const int local_error = proximal_cell(z.x_plus[index],
                                              z.x_minus[index],
                                              z.y_plus[index],
                                              z.y_minus[index],
                                              parameters,
                                              values);
        if (local_error != 0) {
            error_code = std::max(error_code, local_error);
            continue;
        }
        result.x_plus[index] = values[0];
        result.x_minus[index] = values[1];
        result.y_plus[index] = values[2];
        result.y_minus[index] = values[3];
    }
    throw_kernel_error(error_code);
}

void NonlinearSolver::proximal_from_gradient(const LiftedField& Bu,
                                             const LiftedField& lam,
                                             double rho,
                                             LiftedField& v,
                                             MBEModel model,
                                             double beta) {
    if (model == MBEModel::no_slope_selection) {
        nss_proximal_from_gradient(Bu, lam, rho, beta, v);
        return;
    }
    const std::size_t count = lifted_size(Bu);
    if (lifted_size(lam) != count) {
        throw std::invalid_argument("NonlinearSolver: gradient and multiplier sizes differ.");
    }
    const ProximalParameters parameters(rho);
    resize_lifted(v, count);
    int error_code = 0;
    const bool finite_inverse_rho = std::isfinite(parameters.inverse_rho);
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads)                    \
    reduction(max                                                                                  \
              : error_code)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        // Gather first: v may be the same object as Bu or lam.
        const double gradient_first = Bu.x_plus[index];
        const double gradient_second = Bu.x_minus[index];
        const double gradient_third = Bu.y_plus[index];
        const double gradient_fourth = Bu.y_minus[index];
        const double multiplier_first = lam.x_plus[index];
        const double multiplier_second = lam.x_minus[index];
        const double multiplier_third = lam.y_plus[index];
        const double multiplier_fourth = lam.y_minus[index];
        const double first =
            gradient_first + (finite_inverse_rho ? multiplier_first * parameters.inverse_rho
                                                 : multiplier_first / rho);
        const double second =
            gradient_second + (finite_inverse_rho ? multiplier_second * parameters.inverse_rho
                                                  : multiplier_second / rho);
        const double third =
            gradient_third + (finite_inverse_rho ? multiplier_third * parameters.inverse_rho
                                                 : multiplier_third / rho);
        const double fourth =
            gradient_fourth + (finite_inverse_rho ? multiplier_fourth * parameters.inverse_rho
                                                  : multiplier_fourth / rho);
        double values[4];
        int local_error = 0;
        if (finite_four(first, second, third, fourth)) {
            local_error = proximal_cell(first, second, third, fourth, parameters, values);
        } else if (finite_four(gradient_first, gradient_second, gradient_third, gradient_fourth) &&
                   finite_four(
                       multiplier_first, multiplier_second, multiplier_third, multiplier_fourth)) {
            // z itself can exceed double range while its proximal value is
            // representable. Only this rare path constructs extended inputs.
            local_error = proximal_cell_extended(
                static_cast<long double>(gradient_first) +
                    static_cast<long double>(multiplier_first) / parameters.extended_rho,
                static_cast<long double>(gradient_second) +
                    static_cast<long double>(multiplier_second) / parameters.extended_rho,
                static_cast<long double>(gradient_third) +
                    static_cast<long double>(multiplier_third) / parameters.extended_rho,
                static_cast<long double>(gradient_fourth) +
                    static_cast<long double>(multiplier_fourth) / parameters.extended_rho,
                parameters,
                values);
        } else {
            local_error = 1;
        }
        if (local_error != 0) {
            error_code = std::max(error_code, local_error);
            continue;
        }
        v.x_plus[index] = values[0];
        v.x_minus[index] = values[1];
        v.y_plus[index] = values[2];
        v.y_minus[index] = values[3];
    }
    throw_kernel_error(error_code);
}

} // namespace mbe
