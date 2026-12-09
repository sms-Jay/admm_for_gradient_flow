#include "ADMMSolver.h"
#include "NonlinearSolver.h"
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace mbe::pfc {
namespace {
using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}
} // namespace

ADMMSolver::ADMMSolver(const Grid &mesh, const Config &parameters)
    : grid(mesh), config(parameters), threads(parallel_thread_count(grid.get_cell_count())),
      u(grid.get_cell_count()), trial(u.size()), v(u.size()), lambda(u.size()),
      trial_lambda(u.size()), correction(u.size()), residual(u.size()), uhat(u.size()),
      trial_hat(u.size()), direction_hat(u.size()) {}

void ADMMSolver::import_multiplier(const CellField &values) {
    if (values.size() != lambda.size())
        throw std::invalid_argument("Checkpoint multiplier size mismatch.");
    for (double value : values)
        if (!std::isfinite(value))
            throw std::invalid_argument("Checkpoint multiplier is not finite.");
    lambda = values;
    warm_start = true;
}

StepDiagnostics ADMMSolver::solve_time_step(StepTarget &target, CellField &candidate,
                                            const IterationObserver &observer) {
    const auto start = Clock::now();
    const auto first_fft = target.transforms().fft_count();
    StepDiagnostics diagnostics;
    u = target.previous();
    if (!warm_start) {
        for (std::size_t i = 0; i < u.size(); ++i)
            lambda[i] = u[i] * u[i] * u[i];
    }
    warm_start = false;
    target.residual(u, residual);
    diagnostics.opt_norm = grid.cell_l2_norm(residual);
    diagnostics.opt_tolerance = config.opt_atol + config.opt_rtol * diagnostics.opt_norm;
    target.transforms().forward(u, uhat);
    auto publish = [&]() {
        diagnostics.step_seconds = seconds(start);
        diagnostics.fft_count = target.transforms().fft_count() - first_fft;
        if (observer)
            observer(diagnostics);
    };
    if (diagnostics.opt_norm <= diagnostics.opt_tolerance &&
        target.verify(u, diagnostics.opt_tolerance, diagnostics)) {
        candidate = u;
        publish();
        return diagnostics;
    }
    publish();
    for (int iteration = 1; iteration <= config.max_iterations; ++iteration) {
        const auto prox_start = Clock::now();
        proximal_quartic(u, lambda, config.rho, v);
        diagnostics.proximal_seconds += seconds(prox_start);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t i = 0; i < u.size(); ++i)
            correction[i] = config.rho * v[i] - lambda[i];
        target.solve_admm(correction, trial, trial_hat);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t i = 0; i < u.size(); ++i)
            trial_lambda[i] = lambda[i] + config.rho * (trial[i] - v[i]);

        LineSearchResult search;
        search.reason = LineSearchReason::warmup;
        if (config.method == "ADMM_J" && iteration > 1) {
            const auto search_start = Clock::now();
            long double c0 = 0, c1 = 0, c2 = 0, c3 = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : c0, c1, c2, c3)
#endif
            for (std::size_t i = 0; i < u.size(); ++i) {
                const long double value = u[i];
                const long double d = static_cast<long double>(trial[i]) - value;
                const long double d2 = d * d;
                c0 += (value * value * value - lambda[i]) * d;
                c1 += 3 * value * value * d2;
                c2 += 3 * value * d2 * d;
                c3 += d2 * d2;
                direction_hat[i] = trial_hat[i] - uhat[i];
            }
            const long double volume = grid.get_cell_volume();
            const LineSearchPolynomial polynomial{
                volume * c0, volume * c1 + target.quadratic_form(direction_hat), volume * c2,
                volume * c3};
            search = choose_admm_j_step(polynomial, config.search_min, config.search_max);
            diagnostics.search_seconds += seconds(search_start);
        }
        diagnostics.line_search_step = search.step;
        diagnostics.predicted_change = search.predicted_change;
        diagnostics.search_root_iterations = search.root_iterations;
        diagnostics.search_reason = line_search_reason_name(search.reason);
        const double alpha = search.step;
        long double primal_squared = 0, multiplier_squared = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : primal_squared, multiplier_squared)
#endif
        for (std::size_t i = 0; i < u.size(); ++i) {
            u[i] += alpha * (trial[i] - u[i]);
            uhat[i] += alpha * (trial_hat[i] - uhat[i]);
            lambda[i] += alpha * (trial_lambda[i] - lambda[i]);
            residual[i] = u[i] * u[i] * u[i] - lambda[i];
            const long double primal = u[i] - v[i];
            const long double multiplier = static_cast<long double>(v[i]) * v[i] * v[i] - lambda[i];
            primal_squared += primal * primal;
            multiplier_squared += multiplier * multiplier;
        }
        target.project_zero_mean(residual);
        diagnostics.iterations = iteration;
        diagnostics.opt_norm = grid.cell_l2_norm(residual);
        diagnostics.primal_norm =
            std::sqrt(static_cast<double>(grid.get_cell_volume() * primal_squared));
        diagnostics.multiplier_norm =
            std::sqrt(static_cast<double>(grid.get_cell_volume() * multiplier_squared));
        if (diagnostics.opt_norm <= diagnostics.opt_tolerance ||
            iteration == config.max_iterations) {
            if (target.verify(u, diagnostics.opt_tolerance, diagnostics)) {
                warm_start = true;
                publish();
                break;
            }
            // Repair the projected invariant if accumulated roundoff makes
            // the cheap multiplier residual disagree with independent Q*u.
            const auto &exact = target.independently_verified_residual();
            for (std::size_t i = 0; i < u.size(); ++i)
                lambda[i] += residual[i] - exact[i];
            target.transforms().forward(u, uhat);
        }
        publish();
    }
    candidate = u;
    diagnostics.step_seconds = seconds(start);
    diagnostics.fft_count = target.transforms().fft_count() - first_fft;
    return diagnostics;
}
} // namespace mbe::pfc
