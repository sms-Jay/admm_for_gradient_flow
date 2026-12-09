#include "NonlinearSolver.h"
#include "Parallel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mbe {
namespace {
constexpr double local_tolerance = 32.0 * std::numeric_limits<double>::epsilon();
constexpr std::size_t components = 6;

std::size_t lifted_size(const LiftedField& field) {
    const std::size_t count = field[0].size();
    for (std::size_t c = 1; c < components; ++c)
        if (field[c].size() != count)
            throw std::invalid_argument("NonlinearSolver: lifted component sizes differ.");
    return count;
}

void resize_lifted(LiftedField& field, std::size_t count) {
    for (std::size_t c = 0; c < components; ++c)
        field[c].resize(count);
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

// Write v=alpha*z. For ordinary inputs solve the equivalent normalized
// stationarity equation c*alpha^3+alpha=1, c=|z|^2/rho, on [0,1]. This needs
// no norm square root, logarithm or hyperbolic function in the common case.
bool proximal_scale(double radius_squared, const ProximalParameters& parameters,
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
bool solve_radius_scaled(long double a, const ProximalParameters& parameters,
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

bool solve_nss_radius(long double input_radius, const NSSProximalParameters& parameters,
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

template <class T> bool finite_block(const std::array<T, components>& values) noexcept {
    for (T value : values)
        if (!std::isfinite(value))
            return false;
    return true;
}

int extended_ss_block(const std::array<long double, components>& input,
                      const ProximalParameters& parameters,
                      std::array<double, components>& values) noexcept {
    if (!finite_block(input))
        return 1;
    long double input_radius = 0.0L;
    for (long double value : input)
        input_radius = std::hypot(input_radius, value);
    if (!std::isfinite(input_radius))
        return 3;
    if (input_radius == 0.0L) {
        values.fill(0.0);
        return 0;
    }
    long double radius = 0.0L;
    if (!solve_radius_scaled(input_radius, parameters, radius))
        return 2;
    const long double scale = radius / input_radius;
    for (std::size_t c = 0; c < components; ++c)
        values[c] = static_cast<double>(scale * input[c]);
    return finite_block(values) ? 0 : 3;
}

int ss_block(const std::array<double, components>& input, const ProximalParameters& parameters,
             std::array<double, components>& values) noexcept {
    if (!finite_block(input))
        return 1;
    double squared = 0.0;
    for (double value : input)
        squared += value * value;
    if (squared == 0.0 &&
        std::all_of(input.begin(), input.end(), [](double x) { return x == 0; })) {
        values.fill(0.0);
        return 0;
    }
    double scale = 0.0;
    if (proximal_scale(squared, parameters, scale)) {
        for (std::size_t c = 0; c < components; ++c)
            values[c] = scale * input[c];
        return finite_block(values) ? 0 : 3;
    }
    std::array<long double, components> extended;
    std::copy(input.begin(), input.end(), extended.begin());
    return extended_ss_block(extended, parameters, values);
}

int nss_block(const std::array<long double, components>& input,
              const NSSProximalParameters& parameters,
              std::array<double, components>& values) noexcept {
    if (!finite_block(input))
        return 1;
    long double input_radius = 0.0L;
    for (long double value : input)
        input_radius = std::hypot(input_radius, value);
    if (!std::isfinite(input_radius))
        return 3;
    if (input_radius == 0.0L) {
        values.fill(0.0);
        return 0;
    }
    long double radius = 0.0L;
    if (!solve_nss_radius(input_radius, parameters, radius))
        return 2;
    const long double scale = radius / input_radius;
    for (std::size_t c = 0; c < components; ++c)
        values[c] = static_cast<double>(scale * input[c]);
    return finite_block(values) ? 0 : 3;
}

void throw_kernel_error(int code) {
    if (code == 1)
        throw std::runtime_error("NonlinearSolver: a lifted input is not finite.");
    if (code == 2)
        throw std::runtime_error("NonlinearSolver: the protected radial solve did not converge.");
    if (code != 0)
        throw std::overflow_error("NonlinearSolver: a nonlinear result overflowed.");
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

void NonlinearSolver::convex_gradient(const LiftedField& v, MBEModel model, double beta,
                                      LiftedField& result) {
    if (model == MBEModel::no_slope_selection && (!std::isfinite(beta) || beta < 1))
        throw std::invalid_argument("NonlinearSolver: NSS beta must be finite and at least one.");
    const std::size_t count = lifted_size(v);
    resize_lifted(result, count);
    int error = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(max      \
                                                                                          : error)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        std::array<double, components> input, values;
        long double squared = 0.0L;
        for (std::size_t c = 0; c < components; ++c) {
            input[c] = v[c][index];
            squared += static_cast<long double>(input[c]) * input[c];
        }
        if (!finite_block(input)) {
            error = std::max(error, 1);
            continue;
        }
        const long double factor = convex_gradient_factor(squared, model, beta);
        for (std::size_t c = 0; c < components; ++c)
            values[c] = static_cast<double>(factor * input[c]);
        if (!finite_block(values)) {
            error = std::max(error, 3);
            continue;
        }
        for (std::size_t c = 0; c < components; ++c)
            result[c][index] = values[c];
    }
    throw_kernel_error(error);
}

LiftedField NonlinearSolver::quartic_gradient(const LiftedField& v) {
    return convex_gradient(v, MBEModel::slope_selection, 2.0);
}

void NonlinearSolver::quartic_gradient(const LiftedField& v, LiftedField& result) {
    convex_gradient(v, MBEModel::slope_selection, 2.0, result);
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
    int error = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(max      \
                                                                                          : error)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        std::array<double, components> input, values;
        for (std::size_t c = 0; c < components; ++c)
            input[c] = z[c][index];
        const int code = ss_block(input, parameters, values);
        error = std::max(error, code);
        if (code == 0)
            for (std::size_t c = 0; c < components; ++c)
                result[c][index] = values[c];
    }
    throw_kernel_error(error);
}

void NonlinearSolver::proximal_from_gradient(const LiftedField& Bu, const LiftedField& lam,
                                             double rho, LiftedField& v, MBEModel model,
                                             double beta) {
    const std::size_t count = lifted_size(Bu);
    if (lifted_size(lam) != count)
        throw std::invalid_argument("NonlinearSolver: gradient and multiplier sizes differ.");
    resize_lifted(v, count);
    int error = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
    if (model == MBEModel::no_slope_selection) {
        const NSSProximalParameters parameters(rho, beta);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(max      \
                                                                                          : error)
#endif
        for (std::size_t index = 0; index < count; ++index) {
            std::array<long double, components> input;
            std::array<double, components> values;
            for (std::size_t c = 0; c < components; ++c)
                input[c] = parameters.rho * Bu[c][index] + lam[c][index];
            const int code = nss_block(input, parameters, values);
            error = std::max(error, code);
            if (code == 0)
                for (std::size_t c = 0; c < components; ++c)
                    v[c][index] = values[c];
        }
    } else {
        const ProximalParameters parameters(rho);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(max      \
                                                                                          : error)
#endif
        for (std::size_t index = 0; index < count; ++index) {
            std::array<double, components> input, values;
            bool valid_original = true;
            for (std::size_t c = 0; c < components; ++c) {
                const double b = Bu[c][index], l = lam[c][index];
                valid_original = valid_original && std::isfinite(b) && std::isfinite(l);
                input[c] = b + (std::isfinite(parameters.inverse_rho) ? l * parameters.inverse_rho
                                                                      : l / rho);
            }
            int code = 1;
            if (finite_block(input)) {
                code = ss_block(input, parameters, values);
            } else if (valid_original) {
                std::array<long double, components> extended;
                for (std::size_t c = 0; c < components; ++c)
                    extended[c] = static_cast<long double>(Bu[c][index]) +
                                  static_cast<long double>(lam[c][index]) / parameters.extended_rho;
                code = extended_ss_block(extended, parameters, values);
            }
            error = std::max(error, code);
            if (code == 0)
                for (std::size_t c = 0; c < components; ++c)
                    v[c][index] = values[c];
        }
    }
    throw_kernel_error(error);
}

} // namespace mbe
