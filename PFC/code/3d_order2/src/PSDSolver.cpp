#include "PSDSolver.h"
#include "lineSearch.h"
#include <chrono>
#include <cmath>

namespace mbe::pfc {
PSDSolver::PSDSolver(const Grid &mesh, const Config &parameters)
    : grid(mesh), config(parameters), threads(parallel_thread_count(grid.get_cell_count())),
      u(grid.get_cell_count()), gradient(u.size()), residual(u.size()), direction(u.size()),
      direction_hat(u.size()) {}

StepDiagnostics PSDSolver::solve_time_step(StepTarget &target, CellField &candidate,
                                           const IterationObserver &observer) {
    const auto start = std::chrono::steady_clock::now();
    const auto first_fft = target.transforms().fft_count();
    auto elapsed = [](auto time) {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - time).count();
    };
    u = target.previous();
    target.linear_gradient(u, gradient);
    auto refresh_residual = [&]() {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t i = 0; i < u.size(); ++i)
            residual[i] = gradient[i] + u[i] * u[i] * u[i];
        target.project_zero_mean(residual);
    };
    refresh_residual();
    StepDiagnostics diagnostics;
    diagnostics.opt_tolerance = config.opt_atol + config.opt_rtol * grid.cell_l2_norm(residual);
    const double gamma =
        3 * grid.cell_inner_product(u, u) / (grid.get_lx() * grid.get_ly() * grid.get_lz());
    for (int iteration = 0; iteration <= config.max_iterations; ++iteration) {
        diagnostics.iterations = iteration;
        diagnostics.opt_norm = grid.cell_l2_norm(residual);
        if (diagnostics.opt_norm <= diagnostics.opt_tolerance ||
            iteration == config.max_iterations) {
            target.verify(u, diagnostics.opt_tolerance, diagnostics);
            if (!diagnostics.accepted) {
                target.linear_gradient(u, gradient);
                refresh_residual();
            }
        }
        diagnostics.step_seconds = elapsed(start);
        diagnostics.fft_count = target.transforms().fft_count() - first_fft;
        if (observer)
            observer(diagnostics);
        if (diagnostics.accepted || iteration == config.max_iterations)
            break;
        target.solve_psd(residual, gamma, direction, direction_hat);
        const auto search_start = std::chrono::steady_clock::now();
        long double c0 = 0, c1 = 0, c2 = 0, c3 = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : c0, c1, c2, c3)
#endif
        for (std::size_t i = 0; i < u.size(); ++i) {
            const long double value = u[i], d = direction[i], square = d * d;
            c0 += residual[i] * d;
            c1 += 3 * value * value * square;
            c2 += 3 * value * square * d;
            c3 += square * square;
        }
        c1 += target.quadratic_form(direction_hat) / grid.get_cell_volume();
        const double alpha = positive_stationary_point(c0, c1, c2, c3);
        diagnostics.search_seconds += elapsed(search_start);
        diagnostics.line_search_step = alpha;
        diagnostics.search_reason = "positive_root";
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t i = 0; i < u.size(); ++i) {
            gradient[i] += alpha * (-residual[i] - gamma * direction[i]);
            u[i] += alpha * direction[i];
        }
        target.project_zero_mean(gradient);
        refresh_residual();
    }
    candidate = u;
    diagnostics.step_seconds = elapsed(start);
    diagnostics.fft_count = target.transforms().fft_count() - first_fft;
    return diagnostics;
}
} // namespace mbe::pfc
