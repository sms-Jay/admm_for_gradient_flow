#include "ADMMSolver.h"
#include "FFTSolver.h"
#include "Grid.h"
#include "NonlinearSolver.h"
#include "PSDSolver.h"
#include "Parallel.h"
#include "lineSearch.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using mbe::CellField;
using mbe::Config;
using mbe::Grid;
using mbe::LiftedField;
using mbe::LineSearchPolynomial;
using mbe::LineSearchReason;

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void close(double actual, double expected, double tolerance, const std::string& message) {
    require(std::isfinite(actual) && std::isfinite(expected) &&
                std::abs(actual - expected) <= tolerance,
            message);
}

CellField difference(const CellField& left, const CellField& right) {
    CellField result(left.size());
    for (std::size_t index = 0; index < result.size(); ++index) {
        result[index] = left[index] - right[index];
    }
    return result;
}

LiftedField difference(const LiftedField& left, const LiftedField& right) {
    return {difference(left.x_plus, right.x_plus),
            difference(left.x_minus, right.x_minus),
            difference(left.y_plus, right.y_plus),
            difference(left.y_minus, right.y_minus)};
}

Config configuration(int n = 8) {
    Config config;
    config.nx = n;
    config.ny = n;
    config.lx = 2.0 * std::acos(-1.0);
    config.ly = config.lx;
    config.epsilon = 0.08;
    config.tau = 0.04;
    config.mobility = 0.35;
    config.final_time = 2.0 * config.tau;
    config.admm_atol = 1e-12;
    config.admm_rtol = 1e-10;
    config.pde_atol = 1e-12;
    config.pde_rtol = 1e-10;
    config.max_admm_iter = 2000;
    config.num_threads = 1;
    return config;
}

CellField smooth_field(const Grid& grid, double mean = 0.17) {
    auto result = grid.make_cell_field();
    for (int i = 0; i < grid.get_nx(); ++i) {
        for (int j = 0; j < grid.get_ny(); ++j) {
            const double x = grid.x_center(i);
            const double y = grid.y_center(j);
            result[grid.idx_center(i, j)] = mean + 0.08 * std::sin(x) * std::cos(2.0 * y) +
                                            0.035 * std::cos(3.0 * x) * std::sin(y);
        }
    }
    return result;
}

CellField manufactured_source(const Grid& grid,
                              const Config& config,
                              const CellField& previous,
                              const CellField& target) {
    const auto K_previous = grid.K_h(previous);
    const auto K_squared = grid.K_h(grid.K_h(target));
    const auto nonlinear = grid.Bstar_h(mbe::NonlinearSolver::quartic_gradient(grid.B_h(target)));
    auto source = grid.make_cell_field();
    for (std::size_t index = 0; index < source.size(); ++index) {
        source[index] = (target[index] - previous[index]) / config.tau +
                        config.mobility * (config.epsilon * config.epsilon * K_squared[index] +
                                           nonlinear[index] - K_previous[index]);
    }
    return source;
}

CellField scaled_residual(const Grid& grid,
                          const Config& config,
                          const CellField& u,
                          const CellField& previous,
                          const CellField* source) {
    const auto K_previous = grid.K_h(previous);
    const auto K_squared = grid.K_h(grid.K_h(u));
    const auto nonlinear = grid.Bstar_h(mbe::NonlinearSolver::quartic_gradient(grid.B_h(u)));
    auto result = grid.make_cell_field();
    for (std::size_t index = 0; index < result.size(); ++index) {
        result[index] =
            u[index] - previous[index] +
            config.effective_dt() * (config.epsilon * config.epsilon * K_squared[index] +
                                     nonlinear[index] - K_previous[index]) -
            (source ? config.tau * (*source)[index] : 0.0);
    }
    return result;
}

// Direct objective evaluation deliberately recomputes B_h(u) rather than using
// any line polynomial or caches supplied by the solver under test.
long double objective(const Grid& grid,
                      const Config& config,
                      const CellField& u,
                      const CellField& previous,
                      const CellField* source) {
    const auto Ku = grid.K_h(u);
    const auto K_previous = grid.K_h(previous);
    const auto slope = grid.B_h(u);
    long double result = 0.0L;
    for (std::size_t index = 0; index < u.size(); ++index) {
        const long double increment = static_cast<long double>(u[index]) - previous[index];
        long double slope_squared = 0.0L;
        for (std::size_t component = 0; component < 4; ++component) {
            slope_squared +=
                static_cast<long double>(slope[component][index]) * slope[component][index];
        }
        result += increment * increment / (2.0L * config.effective_dt()) +
                  0.5L * config.epsilon * config.epsilon * static_cast<long double>(Ku[index]) *
                      Ku[index] -
                  static_cast<long double>(K_previous[index]) * u[index] +
                  0.25L * slope_squared * slope_squared -
                  (source ? static_cast<long double>((*source)[index]) * u[index] / config.mobility
                          : 0.0L);
    }
    return grid.get_cell_area() * result;
}

void test_scalar_search() {
    const auto quadratic = mbe::choose_admm_j_step({-1.4L, 1.0L, 0.0L, 0.0L}, 0.5, 1.8);
    close(quadratic.step, 1.4, 2e-14, "quadratic stationary point");
    close(quadratic.predicted_change, -0.08, 2e-14, "quadratic objective difference");
    require(quadratic.reason == LineSearchReason::interior_root, "quadratic reason");
    const long double root = 1.25L;
    const LineSearchPolynomial quartic{-root - root * root * root, 1.0L, 0.0L, 1.0L};
    for (long double scale : {1e-200L, 1.0L, 1e200L}) {
        const auto search = mbe::choose_admm_j_step(
            {scale * quartic.c0, scale * quartic.c1, 0.0L, scale * quartic.c3}, 0.5, 1.8);
        close(search.step, static_cast<double>(root), 3e-14, "quartic scale invariance");
        require(search.predicted_change < 0.0 && std::isfinite(search.predicted_change),
                "quartic finite improving objective difference");
    }
    const auto lower = mbe::choose_admm_j_step({1.0L, 1.0L, 0.0L, 0.0L}, 0.5, 1.8);
    const auto shifted = mbe::choose_admm_j_step({-2.928L, 5.32L, -3.6L, 1.0L}, 0.5, 1.8);
    close(shifted.step, 1.2, 3e-14, "shifted quartic with interior curvature minimum");
    close(shifted.predicted_change, -0.0204, 3e-14, "shifted quartic objective difference");
    require(lower.step == 0.5 && lower.reason == LineSearchReason::lower_endpoint,
            "positive c0 must allow the lower endpoint");
    const auto upper = mbe::choose_admm_j_step({-3.0L, 1.0L, 0.0L, 0.0L}, 0.5, 1.8);
    require(upper.step == 1.8 && upper.reason == LineSearchReason::upper_endpoint,
            "upper endpoint");
    const auto tie = mbe::choose_admm_j_step({-1.0L, 1.0L, 0.0L, 0.0L}, 0.5, 1.8);
    require(tie.step == 1.0 && tie.reason == LineSearchReason::baseline_tie, "baseline tie");
    const auto zero = mbe::choose_admm_j_step({}, 0.5, 1.8);
    require(zero.step == 1.0 && zero.reason == LineSearchReason::zero_direction, "zero direction");
    const auto invalid = mbe::choose_admm_j_step(
        {std::numeric_limits<long double>::quiet_NaN(), 1.0L, 0.0L, 0.0L}, 0.5, 1.8);
    require(invalid.step == 1.0 && invalid.reason == LineSearchReason::invalid_coefficients,
            "invalid coefficients");
    bool rejected_bounds = false;
    try {
        mbe::choose_admm_j_step(quartic, 1.0, 1.8);
    } catch (const std::invalid_argument&) {
        rejected_bounds = true;
    }
    require(rejected_bounds, "invalid interval must be rejected");
    Config config;
    require(!config.admm_line_search, "line search must default to disabled");
    config.set("admm_line_search", "true");
    config.validate();
    require(config.admm_line_search, "configuration switch");
}

void test_independent_admm_updates(bool use_line_search) {
    auto config = configuration();
    config.admm_line_search = use_line_search;
    const Grid grid(config.nx, config.ny, config.lx, config.ly);
    mbe::ADMMSolver solver(grid, config);
    auto previous = smooth_field(grid);
    int nontrivial_searches = 0;
    for (int physical_step = 1; physical_step <= 2; ++physical_step) {
        auto target = previous;
        for (int i = 0; i < config.nx; ++i) {
            for (int j = 0; j < config.ny; ++j) {
                target[grid.idx_center(i, j)] +=
                    config.tau * (0.02 + 0.01 * std::cos(grid.x_center(i) + physical_step) *
                                             std::sin(grid.y_center(j)));
            }
        }
        const auto source = manufactured_source(grid, config, previous, target);
        mbe::FFTSolver reference(grid, config.effective_dt(), config.epsilon, config.rho);
        reference.prepare_time_step(previous, &source, config.tau);
        CellField old_u;
        LiftedField old_lambda;
        std::uint64_t previous_fft_count = 0;
        int observed_sweeps = 0;
        mbe::SolveOptions options;
        options.source = &source;
        options.observer = [&](const mbe::ADMMIterationView& view) {
            if (view.k == 0) {
                old_u = view.u;
                old_lambda = view.lambda;
                previous_fft_count = view.fft_count_cumulative;
                return;
            }
            ++observed_sweeps;
            require(view.fft_count_cumulative - previous_fft_count == 2,
                    "each production ADMM sweep must keep its original transform work");
            previous_fft_count = view.fft_count_cumulative;
            const double step = view.diagnostics.line_search_step;
            require(step >= config.line_search_min && step <= config.line_search_max,
                    "accepted line step lies in its interval");
            if (view.k == 1) {
                require(step == 1.0, "every physical time step starts with a plain sweep");
                if (use_line_search) {
                    require(view.diagnostics.line_search_reason == LineSearchReason::warmup,
                            "warmup reason resets each physical time step");
                }
            }
            if (step != 1.0) {
                ++nontrivial_searches;
            }

            // Reconstruct the ordinary candidate independently, including its
            // own linear solve. These validation transforms are not solver work.
            const auto old_slope = grid.B_h(old_u);
            auto try_v = grid.make_lifted_field();
            mbe::NonlinearSolver::proximal_from_gradient(old_slope, old_lambda, config.rho, try_v);
            auto force = grid.make_lifted_field();
            for (std::size_t component = 0; component < 4; ++component) {
                for (std::size_t index = 0; index < old_u.size(); ++index) {
                    force[component][index] =
                        config.rho * try_v[component][index] - old_lambda[component][index];
                }
            }
            const auto try_u = reference.solve(grid.Bstar_h(force));
            const auto try_slope = grid.B_h(try_u);
            auto expected_u = old_u;
            auto expected_lambda = old_lambda;
            for (std::size_t index = 0; index < old_u.size(); ++index) {
                expected_u[index] += step * (try_u[index] - old_u[index]);
                for (std::size_t component = 0; component < 4; ++component) {
                    expected_lambda[component][index] +=
                        step * config.rho * (try_slope[component][index] - try_v[component][index]);
                }
            }
            require(grid.cell_l2_norm(difference(view.u, expected_u)) < 3e-12,
                    "accepted height equals the joint relaxed candidate");
            require(grid.lifted_l2_norm(difference(view.lambda, expected_lambda)) < 3e-12,
                    "accepted multiplier equals the joint relaxed candidate");
            require(grid.lifted_l2_norm(difference(view.v, try_v)) < 3e-12,
                    "independent v remains the ordinary proximal candidate");

            const auto true_slope = grid.B_h(view.u);
            const auto constraint = difference(true_slope, view.v);
            const auto stationarity =
                difference(mbe::NonlinearSolver::quartic_gradient(view.v), view.lambda);
            close(view.diagnostics.primal_norm,
                  grid.lifted_l2_norm(constraint),
                  3e-12,
                  "constraint diagnostic belongs to the accepted state");
            close(view.diagnostics.dual_norm,
                  grid.lifted_l2_norm(stationarity),
                  3e-12,
                  "quartic KKT diagnostic belongs to the accepted state");
            const auto K_squared = grid.K_h(grid.K_h(view.u));
            const auto K_previous = grid.K_h(previous);
            const auto adjoint_lambda = grid.Bstar_h(view.lambda);
            auto linear_residual = grid.make_cell_field();
            for (std::size_t index = 0; index < old_u.size(); ++index) {
                linear_residual[index] =
                    view.u[index] - previous[index] +
                    config.effective_dt() * (config.epsilon * config.epsilon * K_squared[index] -
                                             K_previous[index] + adjoint_lambda[index]) -
                    config.tau * source[index];
            }
            require(grid.cell_l2_norm(linear_residual) < 3e-11,
                    "linear optimality relation survives joint relaxation");
            const auto residual = scaled_residual(grid, config, view.u, previous, &source);
            close(view.diagnostics.pde_scaled_norm,
                  grid.cell_l2_norm(residual),
                  3e-12,
                  "original PDE diagnostic belongs to the accepted state");

            const long double accepted_J = objective(grid, config, view.u, previous, &source);
            const long double candidate_J = objective(grid, config, try_u, previous, &source);
            const long double tolerance =
                3e-12L * std::max({1.0L, std::abs(accepted_J), std::abs(candidate_J)});
            require(accepted_J <= candidate_J + tolerance,
                    "direct accepted objective is no larger than the ordinary candidate");
            if (use_line_search && view.k > 1) {
                close(static_cast<double>(accepted_J - candidate_J),
                      view.diagnostics.line_search_predicted_change,
                      static_cast<double>(tolerance),
                      "predicted objective change agrees with independent direct J");
                for (double trial_step : {0.5, 0.75, 1.0, 1.25, 1.5, 1.8}) {
                    auto trial_u = old_u;
                    for (std::size_t index = 0; index < old_u.size(); ++index) {
                        trial_u[index] += trial_step * (try_u[index] - old_u[index]);
                    }
                    require(accepted_J <=
                                objective(grid, config, trial_u, previous, &source) + tolerance,
                            "direct objective agrees with constrained minimization");
                }
            }
            old_u = view.u;
            old_lambda = view.lambda;
        };
        auto solution = grid.make_cell_field();
        const auto diagnostics = solver.solve_time_step(previous, physical_step, solution, options);
        require(diagnostics.accepted && observed_sweeps > 1, "manufactured time step converges");
        const double bound =
            grid.cell_l2_norm(scaled_residual(grid, config, solution, previous, &source)) +
            grid.cell_l2_norm(scaled_residual(grid, config, target, previous, &source));
        require(grid.cell_l2_norm(difference(solution, target)) <= bound + 3e-12,
                "manufactured solution satisfies the strong-monotonicity error bound");
        close(grid.cell_mean(solution),
              grid.cell_mean(target),
              3e-14,
              "nonzero-mean source advances the mean correctly");
        previous = solution;
    }
    require(!use_line_search || nontrivial_searches > 0,
            "test must exercise a nonunit search step");
}

void test_manufactured_method_agreement() {
    auto config = configuration(16);
    const Grid grid(config.nx, config.ny, config.lx, config.ly);
    const auto previous = smooth_field(grid);
    auto target = previous;
    for (std::size_t index = 0; index < target.size(); ++index) {
        target[index] = 0.0008 + 0.98 * target[index];
    }
    const auto source = manufactured_source(grid, config, previous, target);
    std::vector<CellField> solutions;
    std::vector<double> error_bounds;
    for (int method = 0; method < 3; ++method) {
        config.admm_line_search = method == 1;
        auto solution = grid.make_cell_field();
        mbe::StepDiagnostics diagnostics;
        if (method == 2) {
            mbe::PSDSolver solver(grid, config);
            mbe::PSDSolveOptions options;
            options.source = &source;
            diagnostics = solver.solve_time_step(previous, 1, solution, options);
        } else {
            mbe::ADMMSolver solver(grid, config);
            mbe::SolveOptions options;
            options.source = &source;
            diagnostics = solver.solve_time_step(previous, 1, solution, options);
        }
        require(diagnostics.accepted, "all nonlinear methods solve the manufactured equation");
        const double bound =
            grid.cell_l2_norm(scaled_residual(grid, config, solution, previous, &source)) +
            grid.cell_l2_norm(scaled_residual(grid, config, target, previous, &source));
        require(grid.cell_l2_norm(difference(solution, target)) <= bound + 3e-12,
                "each method satisfies the target error bound");
        solutions.push_back(std::move(solution));
        error_bounds.push_back(bound);
    }
    for (std::size_t method = 1; method < solutions.size(); ++method) {
        require(grid.cell_l2_norm(difference(solutions[0], solutions[method])) <=
                    error_bounds[0] + error_bounds[method] + 6e-12,
                "ADMM, line-search ADMM and PSD agree at their common equation accuracy");
    }
}

void test_constant_and_zero_displacement() {
    auto config = configuration();
    config.admm_line_search = true;
    const Grid grid(config.nx, config.ny, config.lx, config.ly);
    const auto previous = grid.make_cell_field(0.375);
    mbe::ADMMSolver cold_solver(grid, config);
    const auto constant = cold_solver.solve_time_step(previous, 1);
    require(constant.diagnostics.accepted, "constant state accepted");
    require(grid.cell_l2_norm(difference(constant.u, previous)) == 0.0,
            "constant state preserved exactly");

    // Constant lifted multipliers lie in ker(B_h^*). They leave u fixed while
    // the local nonlinear/constraint iteration must continue updating lambda.
    mbe::ADMMSolver warm_solver(grid, config);
    auto state = warm_solver.export_state();
    state.v = grid.make_lifted_field();
    state.lambda = grid.make_lifted_field(0.125);
    state.has_warm_start = true;
    warm_solver.import_state(state);
    int zero_displacements = 0;
    int sweeps = 0;
    double first_multiplier_norm = 0.0;
    mbe::SolveOptions options;
    options.observer = [&](const mbe::ADMMIterationView& view) {
        if (view.k == 0) {
            first_multiplier_norm = grid.lifted_l2_norm(view.lambda);
            return;
        }
        ++sweeps;
        if (view.k > 1 && view.diagnostics.line_search_reason == LineSearchReason::zero_direction) {
            ++zero_displacements;
            require(view.diagnostics.line_search_step == 1.0, "zero displacement uses plain step");
        }
        require(grid.cell_l2_norm(difference(view.u, previous)) == 0.0,
                "kernel multiplier must not change a constant height");
    };
    auto solution = grid.make_cell_field();
    const auto diagnostics = warm_solver.solve_time_step(previous, 1, solution, options);
    require(diagnostics.accepted && sweeps > 1 && zero_displacements > 0,
            "zero height displacement must allow further multiplier updates");
    require(grid.lifted_l2_norm(warm_solver.export_state().lambda) < first_multiplier_norm,
            "zero-displacement iteration actually updates the multiplier");
}

void test_parallel_agreement() {
#ifdef _OPENMP
    auto config = configuration(64);
    config.admm_line_search = true;
    const Grid grid(config.nx, config.ny, config.lx, config.ly);
    const auto previous = smooth_field(grid);
    CellField serial_solution;
    CellField parallel_solution;
    mbe::configure_parallelism(1);
    mbe::ADMMSolver serial_solver(grid, config);
    const auto serial = serial_solver.solve_time_step(previous, 1, serial_solution);
    mbe::configure_parallelism(4);
    require(mbe::parallel_thread_count(grid.get_cell_count()) == 4,
            "parallel cell kernels must request four threads");
    const int previous_dynamic = omp_get_dynamic();
    omp_set_dynamic(0);
    int observed_threads = 1;
#pragma omp parallel num_threads(4)
    {
#pragma omp single
        observed_threads = omp_get_num_threads();
    }
    require(observed_threads == 4, "OpenMP must create a four-thread team");
    mbe::ADMMSolver parallel_solver(grid, config);
    const auto parallel = parallel_solver.solve_time_step(previous, 1, parallel_solution);
    mbe::configure_parallelism(1);
    omp_set_dynamic(previous_dynamic);
    require(serial.accepted && parallel.accepted, "serial and parallel solves both converge");
    require(grid.cell_l2_norm(difference(serial_solution, parallel_solution)) <=
                serial.pde_scaled_norm + parallel.pde_scaled_norm + 3e-11,
            "parallel and serial solutions agree within their equation error bounds");
#endif
}

} // namespace

int main() {
    int passed = 0;
    const char* current_test = "initialization";
    try {
        mbe::configure_parallelism(1);
        current_test = "scalar search and optional configuration";
        test_scalar_search();
        ++passed;
        current_test = "ordinary ADMM independent updates";
        test_independent_admm_updates(false);
        ++passed;
        current_test = "line-search ADMM independent updates";
        test_independent_admm_updates(true);
        ++passed;
        current_test = "manufactured equation method agreement";
        test_manufactured_method_agreement();
        ++passed;
        current_test = "constant state and zero displacement";
        test_constant_and_zero_displacement();
        ++passed;
        current_test = "parallel agreement";
#ifdef _OPENMP
        test_parallel_agreement();
        ++passed;
#else
        std::cout << "Skipped parallel agreement: OpenMP is disabled.\n";
#endif
        std::cout << "Passed " << passed << " line-search test groups.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Failed " << current_test << ": " << error.what() << '\n';
        return 1;
    }
}
