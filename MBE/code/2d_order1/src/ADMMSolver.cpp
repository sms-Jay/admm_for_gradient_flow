#include "ADMMSolver.h"
#include "NonlinearSolver.h"
#include "Parallel.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace mbe {
namespace {

void require_finite(double value, const char* description) {
    if (!std::isfinite(value))
        throw std::runtime_error(description);
}

void require_field(const CellField& values, std::size_t size, const char* description) {
    if (values.size() != size)
        throw std::invalid_argument(description);
    for (double value : values) {
        if (!std::isfinite(value))
            throw std::invalid_argument(description);
    }
}

using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

inline long double magnitude_squared(double a, double b, double c, double d) noexcept {
    return static_cast<long double>(a) * a + static_cast<long double>(b) * b +
           static_cast<long double>(c) * c + static_cast<long double>(d) * d;
}

double weighted_norm(long double squared_sum, double cell_area, const char* description) {
    const double norm =
        static_cast<double>(std::sqrt(static_cast<long double>(cell_area) * squared_sum));
    require_finite(norm, description);
    return norm;
}

void write_inner_diagnostics(std::ostream& stream, int step, const StepDiagnostics& diagnostics) {
    stream << std::setprecision(17) << step << ',' << diagnostics.admm_iterations << ','
           << diagnostics.primal_norm << ',' << diagnostics.dual_norm << ','
           << diagnostics.primal_tolerance << ',' << diagnostics.dual_tolerance << ','
           << diagnostics.pde_scaled_norm << ',' << diagnostics.pde_tolerance << ','
           << diagnostics.energy << ',' << diagnostics.energy_roundoff_tol << ','
           << (diagnostics.accepted ? 1 : 0) << '\n';
    if (!stream) {
        throw std::runtime_error("ADMMSolver: failed to write inner diagnostics.");
    }
}

} // namespace

ADMMSolver::ADMMSolver(const Grid& grid, const Config& config)
    : grid(grid), config(config), fft_solver(grid,
                                             config.effective_dt(),
                                             config.epsilon,
                                             config.rho,
                                             config.explicit_slope_coefficient()),
      Bu(grid.make_lifted_field()), Bu_new(grid.make_lifted_field()), v(grid.make_lifted_field()),
      lam(grid.make_lifted_field()), linear_force(grid.make_lifted_field()),
      correction(grid.make_cell_field()), K_previous(grid.make_cell_field()),
      K_candidate(grid.make_cell_field()), K_squared_candidate(grid.make_cell_field()),
      current_u(config.admm_line_search ? grid.get_cell_count() : 0),
      K_direction(config.admm_line_search ? grid.get_cell_count() : 0),
      nss_line_search(config.is_nss() && config.admm_line_search
                          ? std::make_unique<NSSLineSearch>(grid)
                          : nullptr) {
    if (!config.shifted_method.empty()) {
        shifted = std::make_unique<Shifted>(grid.get_cell_count(),
            parallel_thread_count(grid.get_cell_count()), config.is_nss(), config.beta);
        shifted->setup(grid, 1.0/config.effective_dt(), config.epsilon * config.epsilon,
                       config.rho, config.shifted_method);
    }
    if (config.alpha != 1.0) {
        throw std::invalid_argument("ADMMSolver: the multiplier step alpha must be 1.");
    }
    if (config.max_admm_iter <= 0) {
        throw std::invalid_argument("ADMMSolver: max_admm_iter must be positive.");
    }
    if (config.admm_line_search &&
        !(std::isfinite(config.line_search_min) && std::isfinite(config.line_search_max) &&
          config.line_search_min > 0.0 && config.line_search_min < 1.0 &&
          config.line_search_max > 1.0 && config.line_search_max < 2.0)) {
        throw std::invalid_argument("ADMMSolver: line-search bounds must straddle 1 inside (0,2).");
    }
}

LineSearchResult ADMMSolver::select_line_search_step(const CellField& u_candidate) {
    const std::size_t count = grid.get_cell_count();
    [[maybe_unused]] const int threads = parallel_thread_count(count);
    long double displacement_squared = 0.0L;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : displacement_squared)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const double displacement = u_candidate[index] - current_u[index];
        correction[index] = displacement;
        displacement_squared += static_cast<long double>(displacement) * displacement;
    }
    if (displacement_squared == 0.0L) {
        LineSearchResult result;
        result.reason = LineSearchReason::zero_direction;
        return result;
    }

    // A five-point stencil gives the positive quadratic form without a new
    // FFT or cancellation in -<candidate_lambda-lambda, B_h d>.
    grid.K_h(correction, K_direction);
    const long double inverse_dt = 1.0L / config.effective_dt();
    const long double bending = static_cast<long double>(config.epsilon) * config.epsilon;
    if (config.is_nss()) {
        long double linear_derivative = 0.0L, quadratic_form = 0.0L;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : linear_derivative, quadratic_form)
#endif
        for (std::size_t index = 0; index < count; ++index) {
            const double dxp = Bu_new.x_plus[index] - Bu.x_plus[index];
            const double dxm = Bu_new.x_minus[index] - Bu.x_minus[index];
            const double dyp = Bu_new.y_plus[index] - Bu.y_plus[index];
            const double dym = Bu_new.y_minus[index] - Bu.y_minus[index];
            // The candidate RHS is no longer needed. Reuse its lifted buffer
            // for B_h*d throughout every rational line-search evaluation.
            linear_force.x_plus[index] = dxp;
            linear_force.x_minus[index] = dxm;
            linear_force.y_plus[index] = dyp;
            linear_force.y_minus[index] = dym;
            linear_derivative -= static_cast<long double>(lam.x_plus[index]) * dxp +
                                 static_cast<long double>(lam.x_minus[index]) * dxm +
                                 static_cast<long double>(lam.y_plus[index]) * dyp +
                                 static_cast<long double>(lam.y_minus[index]) * dym;
            quadratic_form +=
                inverse_dt * static_cast<long double>(correction[index]) * correction[index] +
                bending * static_cast<long double>(K_direction[index]) * K_direction[index];
        }
        nss_line_search->prepare(Bu, linear_force, linear_derivative, quadratic_form, config.beta);
        auto result =
            nss_line_search->restricted_step(config.line_search_min, config.line_search_max);
        result.predicted_change *= grid.get_cell_area();
        return result;
    }
    long double c0 = 0.0L, c1 = 0.0L, c2 = 0.0L, c3 = 0.0L;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : c0, c1, c2, c3)
#endif
    for (std::size_t index = 0; index < count; ++index) {
        const long double slope_x_plus = Bu.x_plus[index], slope_x_minus = Bu.x_minus[index];
        const long double slope_y_plus = Bu.y_plus[index], slope_y_minus = Bu.y_minus[index];
        const long double direction_x_plus = Bu_new.x_plus[index] - slope_x_plus;
        const long double direction_x_minus = Bu_new.x_minus[index] - slope_x_minus;
        const long double direction_y_plus = Bu_new.y_plus[index] - slope_y_plus;
        const long double direction_y_minus = Bu_new.y_minus[index] - slope_y_minus;
        const long double slope_squared =
            slope_x_plus * slope_x_plus + slope_x_minus * slope_x_minus +
            slope_y_plus * slope_y_plus + slope_y_minus * slope_y_minus;
        const long double direction_squared =
            direction_x_plus * direction_x_plus + direction_x_minus * direction_x_minus +
            direction_y_plus * direction_y_plus + direction_y_minus * direction_y_minus;
        const long double slope_direction_dot =
            slope_x_plus * direction_x_plus + slope_x_minus * direction_x_minus +
            slope_y_plus * direction_y_plus + slope_y_minus * direction_y_minus;
        // The first plain sweep establishes Q_h*u-b_h+B_h^*lambda=0.
        // Form the difference locally before summation to limit cancellation.
        c0 += (slope_squared * slope_x_plus - lam.x_plus[index]) * direction_x_plus +
              (slope_squared * slope_x_minus - lam.x_minus[index]) * direction_x_minus +
              (slope_squared * slope_y_plus - lam.y_plus[index]) * direction_y_plus +
              (slope_squared * slope_y_minus - lam.y_minus[index]) * direction_y_minus;
        c1 += inverse_dt * static_cast<long double>(correction[index]) * correction[index] +
              bending * static_cast<long double>(K_direction[index]) * K_direction[index] +
              slope_squared * direction_squared + 2.0L * slope_direction_dot * slope_direction_dot;
        c2 += 3.0L * slope_direction_dot * direction_squared;
        c3 += direction_squared * direction_squared;
    }
    // All terms share h^2; include it only in the reported objective difference.
    auto result =
        choose_admm_j_step({c0, c1, c2, c3}, config.line_search_min, config.line_search_max);
    result.predicted_change *= grid.get_cell_area();
    return result;
}

double ADMMSolver::energy_from_fields(const CellField& Ku, const LiftedField& slope) const {
    const std::size_t cell_count = grid.get_cell_count();
    const long double bending_factor = 0.5L * config.epsilon * config.epsilon;
    long double energy_sum = 0.0L;
#ifdef _OPENMP
    const int threads = parallel_thread_count(cell_count);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : energy_sum)
#endif
    for (std::size_t index = 0; index < cell_count; ++index) {
        const long double slope_squared = magnitude_squared(
            slope.x_plus[index], slope.x_minus[index], slope.y_plus[index], slope.y_minus[index]);
        const long double slope_defect = slope_squared - 1.0L;
        const long double slope_energy =
            config.is_nss() ? NonlinearSolver::physical_slope_density(slope_squared, config.model)
                            : 0.25L * slope_defect * slope_defect;
        energy_sum +=
            bending_factor * static_cast<long double>(Ku[index]) * Ku[index] + slope_energy;
    }
    const double total_energy = static_cast<double>(grid.get_cell_area() * energy_sum);
    require_finite(total_energy, "ADMMSolver: the original CCFD energy is not finite.");
    return total_energy;
}

double ADMMSolver::energy(const CellField& u) const {
    // Public convenience wrapper; the inner solver reuses its existing K_h u
    // and B_h u buffers instead of allocating or differentiating them again.
    const CellField Ku = grid.K_h(u);
    const LiftedField slope = grid.B_h(u);
    return energy_from_fields(Ku, slope);
}

CellField ADMMSolver::time_step_residual(const CellField& u,
                                         const CellField& u_previous,
                                         const CellField* source) const {
    if (source)
        require_field(*source, grid.get_cell_count(), "ADMMSolver: invalid source field.");
    const CellField Ku = grid.K_h(u);
    const CellField K_squared_u = grid.K_h(Ku);
    const CellField K_old = grid.K_h(u_previous);
    const LiftedField slope = grid.B_h(u);
    const LiftedField convex_force =
        NonlinearSolver::convex_gradient(slope, config.model, config.beta);
    const CellField nonlinear_term = grid.Bstar_h(convex_force);
    CellField result = grid.make_cell_field();
    const std::size_t cell_count = grid.get_cell_count();
    const double bending_coefficient = config.effective_dt() * config.epsilon * config.epsilon;
    int invalid_result = 0;
#ifdef _OPENMP
    const int threads = parallel_thread_count(cell_count);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(|                                                                                    \
              : invalid_result)
#endif
    for (std::size_t index = 0; index < cell_count; ++index) {
        result[index] =
            u[index] - u_previous[index] + bending_coefficient * K_squared_u[index] +
            config.effective_dt() * nonlinear_term[index] -
            config.effective_dt() * (config.explicit_slope_coefficient() * K_old[index]) -
            (source ? config.tau * (*source)[index] : 0.0);
        if (!std::isfinite(result[index]))
            invalid_result = 1;
    }
    if (invalid_result) {
        throw std::runtime_error("ADMMSolver: the original time-step residual is not finite.");
    }
    return result;
}

void ADMMSolver::evaluate_candidate(const CellField& u,
                                    const CellField& u_previous,
                                    const LiftedField& candidate_slope,
                                    double old_energy,
                                    double base_rhs_norm,
                                    StepDiagnostics& diagnostics,
                                    const CellField* source,
                                    bool laplacians_ready) {
    // candidate_slope is B_h(u), computed immediately after this candidate's
    // FFT solve. It is the true height derivative, never the independent v.
    // Observed iterations already evaluated both operators for the linear
    // subproblem residual. No height update occurs between these diagnostics.
    if (!laplacians_ready) {
        grid.K_h(u, K_candidate);
        grid.K_h(K_candidate, K_squared_candidate);
    }
    NonlinearSolver::convex_gradient(candidate_slope, config.model, config.beta, linear_force);
    grid.Bstar_h(linear_force, correction);

    const std::size_t cell_count = grid.get_cell_count();
    const double bending_coefficient = config.effective_dt() * config.epsilon * config.epsilon;
    const long double bending_factor = 0.5L * config.epsilon * config.epsilon;
    long double residual_squared_sum = 0.0L;
    long double height_squared_sum = 0.0L;
    long double increment_squared_sum = 0.0L;
    long double residual_increment_sum = 0.0L;
    long double energy_sum = 0.0L;
    long double source_increment_sum = 0.0L;
    int invalid_result = 0;
#ifdef _OPENMP
    const int threads = parallel_thread_count(cell_count);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : residual_squared_sum,                                                            \
                  height_squared_sum,                                                              \
                  increment_squared_sum,                                                           \
                  residual_increment_sum,                                                          \
                  energy_sum,                                                                      \
                  source_increment_sum) reduction(| : invalid_result)
#endif
    for (std::size_t index = 0; index < cell_count; ++index) {
        const double increment = u[index] - u_previous[index];
        const double residual_value =
            increment + bending_coefficient * K_squared_candidate[index] +
            config.effective_dt() * correction[index] -
            config.effective_dt() * (config.explicit_slope_coefficient() * K_previous[index]) -
            (source ? config.tau * (*source)[index] : 0.0);
        if (!std::isfinite(residual_value) || !std::isfinite(increment)) {
            invalid_result = 1;
        }
        residual_squared_sum += static_cast<long double>(residual_value) * residual_value;
        height_squared_sum += static_cast<long double>(u[index]) * u[index];
        increment_squared_sum += static_cast<long double>(increment) * increment;
        residual_increment_sum += static_cast<long double>(residual_value) * increment;
        if (source)
            source_increment_sum += static_cast<long double>((*source)[index]) * increment;

        const long double slope_squared = magnitude_squared(candidate_slope.x_plus[index],
                                                            candidate_slope.x_minus[index],
                                                            candidate_slope.y_plus[index],
                                                            candidate_slope.y_minus[index]);
        const long double slope_defect = slope_squared - 1.0L;
        const long double slope_energy =
            config.is_nss() ? NonlinearSolver::physical_slope_density(slope_squared, config.model)
                            : 0.25L * slope_defect * slope_defect;
        energy_sum +=
            bending_factor * static_cast<long double>(K_candidate[index]) * K_candidate[index] +
            slope_energy;
    }
    if (invalid_result) {
        throw std::runtime_error("ADMMSolver: the candidate residual or increment is not finite.");
    }

    const double cell_area = grid.get_cell_area();
    diagnostics.pde_scaled_norm =
        weighted_norm(residual_squared_sum,
                      cell_area,
                      "ADMMSolver: the original time-step residual norm is not finite.");
    const double height_norm = weighted_norm(
        height_squared_sum, cell_area, "ADMMSolver: the candidate height norm is not finite.");
    diagnostics.pde_scale = std::max(height_norm, base_rhs_norm);
    diagnostics.pde_tolerance = config.pde_atol + config.pde_rtol * diagnostics.pde_scale;
    diagnostics.energy = static_cast<double>(cell_area * energy_sum);
    diagnostics.step_l2 =
        weighted_norm(increment_squared_sum,
                      cell_area,
                      "ADMMSolver: the physical time-step increment is not finite.");
    diagnostics.energy_certificate_defect = static_cast<double>(
        static_cast<long double>(diagnostics.energy) - old_energy +
        cell_area * (increment_squared_sum - residual_increment_sum) / config.effective_dt() -
        cell_area * source_increment_sum / config.mobility);
    diagnostics.energy_roundoff_tol =
        config.energy_roundoff_factor * std::numeric_limits<double>::epsilon() *
        std::max({1.0, std::abs(old_energy), std::abs(diagnostics.energy)});

    require_finite(diagnostics.pde_tolerance, "ADMMSolver: the PDE tolerance is not finite.");
    require_finite(diagnostics.energy, "ADMMSolver: the candidate energy is not finite.");
    require_finite(diagnostics.energy_certificate_defect,
                   "ADMMSolver: the energy certificate is not finite.");
    require_finite(diagnostics.energy_roundoff_tol,
                   "ADMMSolver: the energy roundoff tolerance is not finite.");
}

StepResult
ADMMSolver::solve_time_step(const CellField& u_previous, int step, std::ostream* inner_history) {
    StepResult result;
    result.diagnostics = solve_time_step(u_previous, step, result.u, inner_history);
    return result;
}

StepDiagnostics ADMMSolver::solve_time_step(const CellField& u_previous,
                                            int step,
                                            CellField& u_candidate,
                                            std::ostream* inner_history) {
    return solve_time_step(u_previous, step, u_candidate, SolveOptions{}, inner_history);
}

ADMMState ADMMSolver::export_state() const {
    return {v, lam, has_warm_start, prediction_history};
}

void ADMMSolver::import_state(const ADMMState& state) {
    for (std::size_t component = 0; component < 4; ++component) {
        require_field(
            state.v[component], grid.get_cell_count(), "ADMMSolver: invalid checkpoint v.");
        require_field(state.lambda[component],
                      grid.get_cell_count(),
                      "ADMMSolver: invalid checkpoint multiplier.");
    }
    ADMMState copy = state;
    v = std::move(copy.v);
    lam = std::move(copy.lambda);
    has_warm_start = copy.has_warm_start;
    prediction_history = std::move(copy.prediction_history);
}

StepDiagnostics ADMMSolver::solve_time_step(const CellField& u_previous,
                                            int step,
                                            CellField& u_candidate,
                                            const SolveOptions& options,
                                            std::ostream* inner_history) {
    const auto start = Clock::now();
    auto kernel_start = start;
    double kernel_seconds = 0.0;
    double diagnostics_seconds = 0.0;
    double line_search_seconds = 0.0;
    const std::uint64_t fft_start = fft_solver.fft_count();
    if (step <= 0) {
        throw std::invalid_argument("ADMMSolver: the physical step number starts at 1.");
    }
    if (&u_previous == &u_candidate) {
        throw std::invalid_argument("ADMMSolver: the frozen input and candidate must not alias.");
    }
    const std::size_t cell_count = grid.get_cell_count();
    require_field(u_previous, cell_count, "ADMMSolver: invalid frozen field.");
    if (options.source) {
        require_field(*options.source, cell_count, "ADMMSolver: invalid source field.");
        if (options.source == &u_candidate) {
            throw std::invalid_argument("ADMMSolver: source and candidate must not alias.");
        }
    }
    if (options.initial_guess) {
        require_field(
            *options.initial_guess, cell_count, "ADMMSolver: invalid controlled initial guess.");
        if (options.initial_guess == &u_candidate) {
            throw std::invalid_argument("ADMMSolver: initial guess and candidate must not alias.");
        }
    }

    // The caller keeps this input immutable until return; the separate output
    // buffer makes a full frozen-state copy and an initial candidate copy unnecessary.
    const CellField& un = u_previous;
    const double cell_area = grid.get_cell_area();
    const bool reuse_multiplier = config.warm_start && has_warm_start && !options.initial_guess;
    has_warm_start = false;
    u_candidate.resize(cell_count);
    grid.K_h(un, K_previous);
    grid.B_h(un, Bu);
    const double old_energy = energy_from_fields(K_previous, Bu);

    long double base_rhs_squared_sum = 0.0L;
#ifdef _OPENMP
    const int threads = parallel_thread_count(cell_count);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : base_rhs_squared_sum)
#endif
    for (std::size_t index = 0; index < cell_count; ++index) {
        const double base_value =
            un[index] +
            config.effective_dt() * (config.explicit_slope_coefficient() * K_previous[index]) +
            (options.source ? config.tau * (*options.source)[index] : 0.0);
        base_rhs_squared_sum += static_cast<long double>(base_value) * base_value;
    }
    const double base_rhs_norm = weighted_norm(
        base_rhs_squared_sum, cell_area, "ADMMSolver: the frozen right-hand side is not finite.");
    if (shifted) {
        StepDiagnostics result;
        auto inspect = [&](int k, const secadmm::mbe::Split& split) {
            result.admm_iterations = k;
            result.primal_norm = split.primal;
            result.dual_norm = split.dual;
            result.primal_tolerance = split.primal_tol;
            result.dual_tolerance = split.dual_tol;
            evaluate_candidate(u_candidate, un, Bu, old_energy, base_rhs_norm, result, options.source);
            result.accepted = (k == 0 || split.passed()) &&
                result.pde_scaled_norm <= result.pde_tolerance &&
                (options.source || result.energy <= old_energy + result.energy_roundoff_tol);
            result.fft_count = fft_solver.fft_count() - fft_start;
            result.kernel_seconds = elapsed(start) - diagnostics_seconds;
            const auto reporting = Clock::now();
            if (options.observer)
                options.observer({k, u_candidate, v, lam, result, result.kernel_seconds, result.fft_count});
            if (inner_history) write_inner_diagnostics(*inner_history, step, result);
            diagnostics_seconds += elapsed(reporting);
            return result.accepted;
        };
        shifted->run(grid, config, fft_solver, un, nullptr, options.initial_guess,
                     reuse_multiplier, prediction_history, u_candidate, correction,
                     Bu, v, lam, Bu_new, linear_force, parallel_thread_count(cell_count),
                     [&] { fft_solver.prepare_time_step(un, options.source, config.tau); }, inspect);
        has_warm_start = result.accepted && result.admm_iterations > 0;
        if (result.accepted && shifted->options.secant) prediction_history.advance(un, nullptr);
        result.step_seconds = elapsed(start);
        result.diagnostics_seconds = diagnostics_seconds;
        result.kernel_seconds = result.step_seconds - diagnostics_seconds;
        return result;
    }
    fft_solver.prepare_time_step(un, options.source, config.tau);
    if (options.initial_guess)
        grid.B_h(*options.initial_guess, Bu);
    if (!reuse_multiplier)
        NonlinearSolver::convex_gradient(Bu, config.model, config.beta, lam);
    if (!reuse_multiplier && options.observer)
        v = Bu;
    kernel_seconds += elapsed(kernel_start);

    if (options.observer) {
        const auto diagnostics_start = Clock::now();
        u_candidate = options.initial_guess ? *options.initial_guess : un;
        StepDiagnostics initial;
        initial.admm_iterations = 0;
        long double primal_squared_sum = 0.0L;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : primal_squared_sum)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            primal_squared_sum += magnitude_squared(Bu.x_plus[index] - v.x_plus[index],
                                                    Bu.x_minus[index] - v.x_minus[index],
                                                    Bu.y_plus[index] - v.y_plus[index],
                                                    Bu.y_minus[index] - v.y_minus[index]);
        }
        initial.primal_norm = weighted_norm(
            primal_squared_sum, cell_area, "ADMMSolver: invalid initial primal norm.");
        evaluate_candidate(u_candidate, un, Bu, old_energy, base_rhs_norm, initial, options.source);
        initial.kernel_seconds = kernel_seconds;
        initial.fft_count = fft_solver.fft_count() - fft_start;
        initial.diagnostics_seconds = diagnostics_seconds + elapsed(diagnostics_start);
        initial.step_seconds = elapsed(start);
        options.observer({0, u_candidate, v, lam, initial, kernel_seconds, initial.fft_count});
        diagnostics_seconds += elapsed(diagnostics_start);
    }

    for (int completed = 0; completed < config.max_admm_iter; ++completed) {
        const int iteration = completed + 1;
        kernel_start = Clock::now();
        StepDiagnostics diagnostics;
        diagnostics.admm_iterations = iteration;

        // Form four local z scalars inside the proximal kernel: no 4N z array.
        NonlinearSolver::proximal_from_gradient(Bu, lam, config.rho, v, config.model, config.beta);
        kernel_seconds += elapsed(kernel_start);

        if (options.observer) {
            const auto diagnostics_start = Clock::now();
            long double proximal_squared_sum = 0.0L;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : proximal_squared_sum)
#endif
            for (std::size_t index = 0; index < cell_count; ++index) {
                const double norm_squared =
                    v.x_plus[index] * v.x_plus[index] + v.x_minus[index] * v.x_minus[index] +
                    v.y_plus[index] * v.y_plus[index] + v.y_minus[index] * v.y_minus[index];
                const double force_factor =
                    config.is_nss() ? static_cast<double>(NonlinearSolver::convex_gradient_factor(
                                          norm_squared, config.model, config.beta))
                                    : norm_squared;
                proximal_squared_sum += magnitude_squared(
                    force_factor * v.x_plus[index] +
                        config.rho * (v.x_plus[index] - Bu.x_plus[index]) - lam.x_plus[index],
                    force_factor * v.x_minus[index] +
                        config.rho * (v.x_minus[index] - Bu.x_minus[index]) - lam.x_minus[index],
                    force_factor * v.y_plus[index] +
                        config.rho * (v.y_plus[index] - Bu.y_plus[index]) - lam.y_plus[index],
                    force_factor * v.y_minus[index] +
                        config.rho * (v.y_minus[index] - Bu.y_minus[index]) - lam.y_minus[index]);
            }
            diagnostics.proximal_norm = weighted_norm(
                proximal_squared_sum, cell_area, "ADMMSolver: invalid proximal residual.");
            diagnostics_seconds += elapsed(diagnostics_start);
        }
        kernel_start = Clock::now();

        // The old lam remains intact until its contribution to the u solve
        // has been fully consumed. Bstar_h itself carries the negative sign.
        int invalid_force = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(|                                                                                    \
              : invalid_force)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            const double fxp = config.rho * v.x_plus[index] - lam.x_plus[index];
            const double fxm = config.rho * v.x_minus[index] - lam.x_minus[index];
            const double fyp = config.rho * v.y_plus[index] - lam.y_plus[index];
            const double fym = config.rho * v.y_minus[index] - lam.y_minus[index];
            linear_force.x_plus[index] = fxp;
            linear_force.x_minus[index] = fxm;
            linear_force.y_plus[index] = fyp;
            linear_force.y_minus[index] = fym;
            if (!std::isfinite(fxp) || !std::isfinite(fxm) || !std::isfinite(fyp) ||
                !std::isfinite(fym))
                invalid_force = 1;
        }
        if (invalid_force) {
            throw std::runtime_error("ADMMSolver: the linear ADMM force is not finite.");
        }
        grid.Bstar_h(linear_force, correction);
        fft_solver.solve(correction, u_candidate);
        grid.B_h(u_candidate, Bu_new);
        kernel_seconds += elapsed(kernel_start);

        if (options.observer && !config.admm_line_search) {
            const auto diagnostics_start = Clock::now();
            grid.K_h(u_candidate, K_candidate);
            grid.K_h(K_candidate, K_squared_candidate);
            long double linear_squared_sum = 0.0L;
            const double theta = config.effective_dt();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : linear_squared_sum)
#endif
            for (std::size_t index = 0; index < cell_count; ++index) {
                const long double residual_value =
                    u_candidate[index] +
                    theta * config.epsilon * config.epsilon * K_squared_candidate[index] +
                    theta * config.rho * K_candidate[index] - un[index] -
                    theta * (config.explicit_slope_coefficient() * K_previous[index]) -
                    (options.source ? config.tau * (*options.source)[index] : 0.0) -
                    theta * correction[index];
                linear_squared_sum += residual_value * residual_value;
            }
            diagnostics.linear_subproblem_norm = weighted_norm(
                linear_squared_sum, cell_area, "ADMMSolver: invalid linear residual.");
            diagnostics_seconds += elapsed(diagnostics_start);
        }
        kernel_start = Clock::now();

        if (config.admm_line_search) {
            diagnostics.line_search_reason = LineSearchReason::warmup;
            if (iteration > 1) {
                const auto search_start = Clock::now();
                const auto search = select_line_search_step(u_candidate);
                line_search_seconds += elapsed(search_start);
                diagnostics.line_search_step = search.step;
                diagnostics.line_search_predicted_change = search.predicted_change;
                diagnostics.line_search_root_iterations = search.root_iterations;
                diagnostics.line_search_evaluations = search.search_evaluations;
                diagnostics.line_search_reason = search.reason;
                diagnostics.line_search_applied = search.step != 1.0;
            }
            diagnostics.line_search_seconds = line_search_seconds;
        }
        const double relaxation_step = diagnostics.line_search_step;
        const bool relax_candidate = config.admm_line_search && relaxation_step != 1.0;

        // One traversal updates lam and reduces all six required norms.
        // Bu still holds the previous inner slope for s=rho*(Bu_new-Bu).
        long double primal_squared_sum = 0.0L;
        long double dual_squared_sum = 0.0L;
        long double slope_squared_sum = 0.0L;
        long double auxiliary_squared_sum = 0.0L;
        long double multiplier_squared_sum = 0.0L;
        long double convex_force_squared_sum = 0.0L;
        int invalid_multiplier = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : primal_squared_sum,                                                              \
                  dual_squared_sum,                                                                \
                  slope_squared_sum,                                                               \
                  auxiliary_squared_sum,                                                           \
                  multiplier_squared_sum,                                                          \
                  convex_force_squared_sum) reduction(| : invalid_multiplier)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            const double candidate_xp = Bu_new.x_plus[index];
            const double candidate_xm = Bu_new.x_minus[index];
            const double candidate_yp = Bu_new.y_plus[index];
            const double candidate_ym = Bu_new.y_minus[index];
            const double bxp =
                relax_candidate
                    ? Bu.x_plus[index] + relaxation_step * (candidate_xp - Bu.x_plus[index])
                    : candidate_xp;
            const double bxm =
                relax_candidate
                    ? Bu.x_minus[index] + relaxation_step * (candidate_xm - Bu.x_minus[index])
                    : candidate_xm;
            const double byp =
                relax_candidate
                    ? Bu.y_plus[index] + relaxation_step * (candidate_yp - Bu.y_plus[index])
                    : candidate_yp;
            const double bym =
                relax_candidate
                    ? Bu.y_minus[index] + relaxation_step * (candidate_ym - Bu.y_minus[index])
                    : candidate_ym;
            const double vxp = v.x_plus[index];
            const double vxm = v.x_minus[index];
            const double vyp = v.y_plus[index];
            const double vym = v.y_minus[index];
            const double rxp = bxp - vxp;
            const double rxm = bxm - vxm;
            const double ryp = byp - vyp;
            const double rym = bym - vym;
            // Relax the ordinary candidate multiplier increment. It is not
            // rho*(accepted_Bu-v), since v remains the unrelaxed proximal result.
            const double lxp = lam.x_plus[index] + (relax_candidate ? relaxation_step * config.rho *
                                                                          (candidate_xp - vxp)
                                                                    : config.rho * rxp);
            const double lxm =
                lam.x_minus[index] + (relax_candidate
                                          ? relaxation_step * config.rho * (candidate_xm - vxm)
                                          : config.rho * rxm);
            const double lyp = lam.y_plus[index] + (relax_candidate ? relaxation_step * config.rho *
                                                                          (candidate_yp - vyp)
                                                                    : config.rho * ryp);
            const double lym =
                lam.y_minus[index] + (relax_candidate
                                          ? relaxation_step * config.rho * (candidate_ym - vym)
                                          : config.rho * rym);
            lam.x_plus[index] = lxp;
            lam.x_minus[index] = lxm;
            lam.y_plus[index] = lyp;
            lam.y_minus[index] = lym;

            primal_squared_sum += magnitude_squared(rxp, rxm, ryp, rym);
            slope_squared_sum += magnitude_squared(bxp, bxm, byp, bym);
            const long double cell_auxiliary_squared = magnitude_squared(vxp, vxm, vyp, vym);
            const long double force_factor =
                config.is_nss() ? NonlinearSolver::convex_gradient_factor(
                                      cell_auxiliary_squared, config.model, config.beta)
                                : cell_auxiliary_squared;
            if (config.admm_line_search || config.is_nss()) {
                // For a=1 this equals the old rho*Delta(Bu) norm up to local
                // solve roundoff. For a!=1 only this KKT residual is valid.
                const long double dxp = force_factor * vxp - lxp;
                const long double dxm = force_factor * vxm - lxm;
                const long double dyp = force_factor * vyp - lyp;
                const long double dym = force_factor * vym - lym;
                dual_squared_sum += dxp * dxp + dxm * dxm + dyp * dyp + dym * dym;
                if (relax_candidate) {
                    u_candidate[index] = current_u[index] + relaxation_step * correction[index];
                    Bu_new.x_plus[index] = bxp;
                    Bu_new.x_minus[index] = bxm;
                    Bu_new.y_plus[index] = byp;
                    Bu_new.y_minus[index] = bym;
                }
            } else {
                const double sxp = config.rho * (bxp - Bu.x_plus[index]);
                const double sxm = config.rho * (bxm - Bu.x_minus[index]);
                const double syp = config.rho * (byp - Bu.y_plus[index]);
                const double sym = config.rho * (bym - Bu.y_minus[index]);
                dual_squared_sum += magnitude_squared(sxp, sxm, syp, sym);
            }
            auxiliary_squared_sum += cell_auxiliary_squared;
            multiplier_squared_sum += magnitude_squared(lxp, lxm, lyp, lym);
            // Reuse the block norm to obtain ||grad psi(v)||^2 without a force array.
            convex_force_squared_sum +=
                config.is_nss()
                    ? force_factor * force_factor * cell_auxiliary_squared
                    : cell_auxiliary_squared * cell_auxiliary_squared * cell_auxiliary_squared;
            if (!std::isfinite(lxp) || !std::isfinite(lxm) || !std::isfinite(lyp) ||
                !std::isfinite(lym))
                invalid_multiplier = 1;
        }
        if (invalid_multiplier) {
            throw std::runtime_error("ADMMSolver: the multiplier update is not finite.");
        }

        diagnostics.primal_norm = weighted_norm(
            primal_squared_sum, cell_area, "ADMMSolver: the primal residual norm is not finite.");
        diagnostics.dual_norm = weighted_norm(
            dual_squared_sum, cell_area, "ADMMSolver: the dual residual norm is not finite.");
        const double slope_norm = weighted_norm(
            slope_squared_sum, cell_area, "ADMMSolver: the lifted slope norm is not finite.");
        const double auxiliary_norm = weighted_norm(
            auxiliary_squared_sum, cell_area, "ADMMSolver: the auxiliary norm is not finite.");
        const double multiplier_norm = weighted_norm(
            multiplier_squared_sum, cell_area, "ADMMSolver: the multiplier norm is not finite.");
        const double convex_force_norm =
            weighted_norm(convex_force_squared_sum,
                          cell_area,
                          "ADMMSolver: the convex force norm is not finite.");
        diagnostics.primal_tolerance =
            config.admm_atol + config.admm_rtol * std::max(slope_norm, auxiliary_norm);
        diagnostics.dual_tolerance =
            config.admm_atol + config.admm_rtol * std::max(multiplier_norm, convex_force_norm);
        require_finite(diagnostics.primal_tolerance,
                       "ADMMSolver: the primal tolerance is not finite.");
        require_finite(diagnostics.dual_tolerance, "ADMMSolver: the dual tolerance is not finite.");
        const bool admm_converged = diagnostics.primal_norm <= diagnostics.primal_tolerance &&
                                    diagnostics.dual_norm <= diagnostics.dual_tolerance;
        kernel_seconds += elapsed(kernel_start);

        // No expensive original-equation diagnostics on ordinary unfinished
        // iterations. The final failed candidate is nevertheless fully recorded.
        const auto diagnostics_start = Clock::now();
        if (options.observer && config.admm_line_search) {
            // Both caches and this linear optimality residual belong to the
            // accepted joint state, rather than the unrelaxed candidate.
            grid.K_h(u_candidate, K_candidate);
            grid.K_h(K_candidate, K_squared_candidate);
            grid.Bstar_h(lam, correction);
            long double linear_squared_sum = 0.0L;
            const double effective_dt = config.effective_dt();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : linear_squared_sum)
#endif
            for (std::size_t index = 0; index < cell_count; ++index) {
                const long double residual =
                    static_cast<long double>(u_candidate[index]) - un[index] +
                    effective_dt * config.epsilon * config.epsilon * K_squared_candidate[index] -
                    effective_dt * (config.explicit_slope_coefficient() * K_previous[index]) +
                    effective_dt * correction[index] -
                    (options.source ? config.tau * (*options.source)[index] : 0.0);
                linear_squared_sum += residual * residual;
            }
            diagnostics.linear_subproblem_norm =
                weighted_norm(linear_squared_sum,
                              cell_area,
                              "ADMMSolver: invalid accepted linear optimality residual.");
        }
        if (admm_converged || iteration == config.max_admm_iter || options.observer) {
            evaluate_candidate(u_candidate,
                               un,
                               Bu_new,
                               old_energy,
                               base_rhs_norm,
                               diagnostics,
                               options.source,
                               static_cast<bool>(options.observer));
            diagnostics.accepted =
                admm_converged && diagnostics.pde_scaled_norm <= diagnostics.pde_tolerance &&
                (options.source ||
                 diagnostics.energy <= old_energy + diagnostics.energy_roundoff_tol);
        }
        diagnostics.kernel_seconds = kernel_seconds;
        diagnostics.fft_count = fft_solver.fft_count() - fft_start;
        diagnostics.diagnostics_seconds = diagnostics_seconds + elapsed(diagnostics_start);
        diagnostics.step_seconds = elapsed(start);
        if (options.observer) {
            options.observer({iteration,
                              u_candidate,
                              v,
                              lam,
                              diagnostics,
                              kernel_seconds,
                              diagnostics.fft_count});
        }
        if (inner_history)
            write_inner_diagnostics(*inner_history, step, diagnostics);
        diagnostics_seconds += elapsed(diagnostics_start);

        if (diagnostics.accepted || iteration == config.max_admm_iter) {
            has_warm_start = diagnostics.accepted;
            diagnostics.step_seconds = elapsed(start);
            diagnostics.diagnostics_seconds = diagnostics_seconds;
            return diagnostics;
        }
        if (config.admm_line_search)
            current_u.swap(u_candidate);
        std::swap(Bu, Bu_new);
    }
    throw std::logic_error("ADMMSolver: the inner iteration loop was not entered.");
}

} // namespace mbe
