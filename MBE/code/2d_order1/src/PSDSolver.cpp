#include "PSDSolver.h"
#include "NonlinearSolver.h"
#include "Parallel.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mbe {
namespace {

using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

void require_finite(double value, const char* description) {
    if (!std::isfinite(value))
        throw std::runtime_error(description);
}

void require_field(const CellField& field, std::size_t size, const char* description) {
    if (field.size() != size)
        throw std::invalid_argument(description);
    for (double value : field) {
        if (!std::isfinite(value))
            throw std::invalid_argument(description);
    }
}

long double magnitude_squared(double a, double b, double c, double d) noexcept {
    return static_cast<long double>(a) * a + static_cast<long double>(b) * b +
           static_cast<long double>(c) * c + static_cast<long double>(d) * d;
}

double weighted_norm(long double squared_sum, double area) {
    const double value = static_cast<double>(std::sqrt(area * squared_sum));
    require_finite(value, "PSDSolver: a discrete norm is not finite.");
    return value;
}

// A strictly convex quartic has a strictly increasing derivative along every
// nonzero direction. c0<0 therefore gives exactly one positive stationary point.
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

} // namespace

PSDSolver::PSDSolver(const Grid& grid, const Config& config)
    : grid(grid), config(config), fft_solver(grid,
                                             config.effective_dt(),
                                             config.epsilon,
                                             config.is_nss() ? config.beta : 1.0,
                                             config.explicit_slope_coefficient()),
      K_previous(grid.make_cell_field()), K_candidate(grid.make_cell_field()),
      K_squared_candidate(grid.make_cell_field()), nonlinear_term(grid.make_cell_field()),
      residual(grid.make_cell_field()), direction(grid.make_cell_field()),
      K_direction(grid.make_cell_field()), candidate_slope(grid.make_lifted_field()),
      direction_slope(grid.make_lifted_field()), quartic_force(grid.make_lifted_field()),
      nss_line_search(config.is_nss() ? std::make_unique<NSSLineSearch>(grid) : nullptr) {
    if (config.max_admm_iter < 1)
        throw std::invalid_argument("PSDSolver: the nonlinear iteration limit must be positive.");
}

double PSDSolver::energy_from_fields(const CellField& Ku, const LiftedField& slope) const {
    const std::size_t count = grid.get_cell_count();
    const long double bending_factor = 0.5L * config.epsilon * config.epsilon;
    long double sum = 0.0L;
#ifdef _OPENMP
    const int threads = parallel_thread_count(count);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : sum)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const long double slope_squared = magnitude_squared(
            slope.x_plus[index], slope.x_minus[index], slope.y_plus[index], slope.y_minus[index]);
        const long double defect = slope_squared - 1.0L;
        sum += bending_factor * static_cast<long double>(Ku[index]) * Ku[index] +
               (config.is_nss() ? -0.5L * std::log1p(slope_squared) : 0.25L * defect * defect);
    }
    const double value = static_cast<double>(grid.get_cell_area() * sum);
    require_finite(value, "PSDSolver: the original CCFD energy is not finite.");
    return value;
}

double PSDSolver::energy(const CellField& u) const {
    return energy_from_fields(grid.K_h(u), grid.B_h(u));
}

void PSDSolver::evaluate_candidate(const CellField& u,
                                   const CellField& u_previous,
                                   const CellField* source,
                                   double old_energy,
                                   double base_rhs_norm,
                                   StepDiagnostics& diagnostics) {
    // Refresh the true operators once per iterate. The same Bu and Ku are
    // then reused in the quartic line polynomial; no search trial needs FFTs.
    grid.B_h(u, candidate_slope);
    grid.K_h(u, K_candidate);
    grid.K_h(K_candidate, K_squared_candidate);
    NonlinearSolver::convex_gradient(candidate_slope, config.model, config.beta, quartic_force);
    grid.Bstar_h(quartic_force, nonlinear_term);

    const std::size_t count = grid.get_cell_count();
    const double theta = config.effective_dt();
    const double bending = theta * config.epsilon * config.epsilon;
    const long double bending_energy = 0.5L * config.epsilon * config.epsilon;
    long double residual_squared = 0.0L, height_squared = 0.0L, increment_squared = 0.0L;
    long double residual_increment = 0.0L, source_increment = 0.0L, energy_sum = 0.0L;
    int invalid_result = 0;
#ifdef _OPENMP
    const int threads = parallel_thread_count(count);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : residual_squared, height_squared, increment_squared, residual_increment,          \
                  source_increment, energy_sum) reduction(| : invalid_result)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const double increment = u[index] - u_previous[index];
        const double value = increment + bending * K_squared_candidate[index] +
                             theta * nonlinear_term[index] -
                             theta * config.explicit_slope_coefficient() * K_previous[index] -
                             (source ? config.tau * (*source)[index] : 0.0);
        residual[index] = value;
        invalid_result |= !std::isfinite(value) || !std::isfinite(increment);
        residual_squared += static_cast<long double>(value) * value;
        height_squared += static_cast<long double>(u[index]) * u[index];
        increment_squared += static_cast<long double>(increment) * increment;
        residual_increment += static_cast<long double>(value) * increment;
        if (source)
            source_increment += static_cast<long double>((*source)[index]) * increment;
        const long double slope_squared = magnitude_squared(candidate_slope.x_plus[index],
                                                            candidate_slope.x_minus[index],
                                                            candidate_slope.y_plus[index],
                                                            candidate_slope.y_minus[index]);
        const long double defect = slope_squared - 1.0L;
        energy_sum +=
            bending_energy * static_cast<long double>(K_candidate[index]) * K_candidate[index] +
            (config.is_nss() ? -0.5L * std::log1p(slope_squared) : 0.25L * defect * defect);
    }
    if (invalid_result)
        throw std::runtime_error(
            "PSDSolver: candidate or original equation residual is not finite.");
    const double area = grid.get_cell_area();
    diagnostics.pde_scaled_norm = weighted_norm(residual_squared, area);
    diagnostics.pde_scale = std::max(weighted_norm(height_squared, area), base_rhs_norm);
    diagnostics.pde_tolerance = config.pde_atol + config.pde_rtol * diagnostics.pde_scale;
    diagnostics.step_l2 = weighted_norm(increment_squared, area);
    diagnostics.energy = static_cast<double>(area * energy_sum);
    diagnostics.energy_certificate_defect =
        static_cast<double>(static_cast<long double>(diagnostics.energy) - old_energy +
                            area * (increment_squared - residual_increment) / theta -
                            area * source_increment / config.mobility);
    diagnostics.energy_roundoff_tol =
        config.energy_roundoff_factor * std::numeric_limits<double>::epsilon() *
        std::max({1.0, std::abs(old_energy), std::abs(diagnostics.energy)});
    require_finite(diagnostics.pde_tolerance, "PSDSolver: the PDE tolerance is not finite.");
    require_finite(diagnostics.energy, "PSDSolver: the original energy is not finite.");
    require_finite(diagnostics.energy_certificate_defect,
                   "PSDSolver: the energy certificate is not finite.");
    diagnostics.accepted =
        diagnostics.pde_scaled_norm <= diagnostics.pde_tolerance &&
        (source || diagnostics.energy <= old_energy + diagnostics.energy_roundoff_tol);
}

double PSDSolver::exact_line_search() const {
    const std::size_t count = grid.get_cell_count();
    const long double theta = config.effective_dt();
    const long double bending = theta * config.epsilon * config.epsilon;
    long double c0 = 0.0L, c1 = 0.0L, c2 = 0.0L, c3 = 0.0L;
#ifdef _OPENMP
    const int threads = parallel_thread_count(count);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : c0, c1, c2, c3)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const long double a = magnitude_squared(candidate_slope.x_plus[index],
                                                candidate_slope.x_minus[index],
                                                candidate_slope.y_plus[index],
                                                candidate_slope.y_minus[index]);
        const long double b = static_cast<long double>(candidate_slope.x_plus[index]) *
                                  direction_slope.x_plus[index] +
                              static_cast<long double>(candidate_slope.x_minus[index]) *
                                  direction_slope.x_minus[index] +
                              static_cast<long double>(candidate_slope.y_plus[index]) *
                                  direction_slope.y_plus[index] +
                              static_cast<long double>(candidate_slope.y_minus[index]) *
                                  direction_slope.y_minus[index];
        const long double c = magnitude_squared(direction_slope.x_plus[index],
                                                direction_slope.x_minus[index],
                                                direction_slope.y_plus[index],
                                                direction_slope.y_minus[index]);
        c0 += static_cast<long double>(residual[index]) * direction[index];
        c1 += static_cast<long double>(direction[index]) * direction[index] +
              bending * static_cast<long double>(K_direction[index]) * K_direction[index] +
              theta * (a * c + 2.0L * b * b);
        c2 += 3.0L * theta * b * c;
        c3 += theta * c * c;
    }
    // The common cell-area factor cancels in the scalar root equation.
    return positive_stationary_point(c0, c1, c2, c3);
}

LineSearchResult PSDSolver::nss_search_step() {
    const std::size_t count = grid.get_cell_count();
    const long double inverse_dt = 1.0L / config.effective_dt();
    const long double bending = static_cast<long double>(config.epsilon) * config.epsilon;
    long double linear_derivative = 0.0L, quadratic_form = 0.0L;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : linear_derivative, quadratic_form)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const long double displacement = direction[index];
        // residual stores eta*grad J. Remove only the nonlinear part when
        // forming A0; prepare() adds the true NSS slope derivative at trials.
        linear_derivative +=
            (static_cast<long double>(residual[index]) * inverse_dt - nonlinear_term[index]) *
            displacement;
        quadratic_form +=
            displacement * displacement * inverse_dt +
            bending * static_cast<long double>(K_direction[index]) * K_direction[index];
    }
    nss_line_search->prepare(
        candidate_slope, direction_slope, linear_derivative, quadratic_form, config.beta);
    auto result = nss_line_search->positive_step();
    result.predicted_change *= grid.get_cell_area();
    return result;
}

StepDiagnostics PSDSolver::solve_time_step(const CellField& u_previous,
                                           int step,
                                           CellField& u_candidate,
                                           const PSDSolveOptions& options) {
    (void)step;
    const auto start = Clock::now();
    auto kernel_start = start;
    const auto fft_start = fft_solver.fft_count();
    const std::size_t count = grid.get_cell_count();
    require_field(u_previous, count, "PSDSolver: invalid previous field.");
    if (&u_previous == &u_candidate)
        throw std::invalid_argument("PSDSolver: previous and candidate fields must be different.");
    if (options.source)
        require_field(*options.source, count, "PSDSolver: invalid source field.");
    if (options.initial_guess)
        require_field(*options.initial_guess, count, "PSDSolver: invalid initial guess.");

    grid.K_h(u_previous, K_previous);
    grid.B_h(u_previous, candidate_slope);
    const double old_energy = energy_from_fields(K_previous, candidate_slope);
    long double base_rhs_squared = 0.0L;
#ifdef _OPENMP
    const int threads = parallel_thread_count(count);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : base_rhs_squared)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const double value =
            u_previous[index] +
            config.effective_dt() * config.explicit_slope_coefficient() * K_previous[index] +
            (options.source ? config.tau * (*options.source)[index] : 0.0);
        base_rhs_squared += static_cast<long double>(value) * value;
    }
    const double base_rhs_norm = weighted_norm(base_rhs_squared, grid.get_cell_area());
    u_candidate = options.initial_guess ? *options.initial_guess : u_previous;
    double kernel_seconds = elapsed(kernel_start);
    double diagnostics_seconds = 0.0;
    double line_search_seconds = 0.0;
    LineSearchResult last_search;
    for (int iteration = 0; iteration <= config.max_admm_iter; ++iteration) {
        kernel_start = Clock::now();
        StepDiagnostics diagnostics;
        diagnostics.psd_iterations = iteration;
        if (config.is_nss()) {
            diagnostics.line_search_step = last_search.step;
            diagnostics.line_search_root_iterations = last_search.root_iterations;
            diagnostics.line_search_predicted_change = last_search.predicted_change;
            diagnostics.line_search_reason = last_search.reason;
            diagnostics.line_search_evaluations = last_search.search_evaluations;
            diagnostics.line_search_seconds = line_search_seconds;
            diagnostics.line_search_applied = iteration > 0 && last_search.step != 1.0;
        }
        evaluate_candidate(
            u_candidate, u_previous, options.source, old_energy, base_rhs_norm, diagnostics);
        kernel_seconds += elapsed(kernel_start);
        diagnostics.kernel_seconds = kernel_seconds;
        diagnostics.fft_count = fft_solver.fft_count() - fft_start;
        diagnostics.diagnostics_seconds = diagnostics_seconds;
        diagnostics.step_seconds = elapsed(start);
        if (options.observer) {
            const auto observer_start = Clock::now();
            options.observer(
                {iteration, u_candidate, diagnostics, kernel_seconds, diagnostics.fft_count});
            diagnostics_seconds += elapsed(observer_start);
        }
        if (diagnostics.accepted || iteration == config.max_admm_iter) {
            diagnostics.diagnostics_seconds = diagnostics_seconds;
            diagnostics.step_seconds = elapsed(start);
            return diagnostics;
        }

        kernel_start = Clock::now();
        fft_solver.apply_inverse(residual, direction);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t index = 0; index < count; ++index)
            direction[index] = -direction[index];
        grid.K_h(direction, K_direction);
        grid.B_h(direction, direction_slope);
        double alpha;
        if (config.is_nss()) {
            const auto search_start = Clock::now();
            last_search = nss_search_step();
            line_search_seconds += elapsed(search_start);
            alpha = last_search.step;
        } else {
            alpha = exact_line_search();
        }
        int invalid_candidate = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(|                                                                                    \
              : invalid_candidate)
#endif
        for (std::size_t index = 0; index < count; ++index) {
            u_candidate[index] += alpha * direction[index];
            invalid_candidate |= !std::isfinite(u_candidate[index]);
        }
        if (invalid_candidate)
            throw std::runtime_error("PSDSolver: the line-search candidate is not finite.");
        kernel_seconds += elapsed(kernel_start);
    }
    throw std::logic_error("PSDSolver: the nonlinear iteration loop was not entered.");
}

} // namespace mbe
