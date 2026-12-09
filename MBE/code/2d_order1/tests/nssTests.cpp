#include "ADMMSolver.h"
#include "FFTSolver.h"
#include "Grid.h"
#include "NonlinearSolver.h"
#include "PSDSolver.h"
#include "Parallel.h"
#include "lineSearch.h"

#include <algorithm>
#include <array>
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
    config.model = mbe::MBEModel::no_slope_selection;
    config.beta = 2.0;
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

// Independent reference for the gradient of beta*|v|^2/2-log(1+|v|^2)/2.
LiftedField independent_gradient(const LiftedField& field, double beta) {
    LiftedField result = field;
    for (std::size_t index = 0; index < field.x_plus.size(); ++index) {
        long double squared = 0.0L;
        for (std::size_t component = 0; component < 4; ++component)
            squared += static_cast<long double>(field[component][index]) * field[component][index];
        const long double factor = static_cast<long double>(beta) - 1.0L / (1.0L + squared);
        for (std::size_t component = 0; component < 4; ++component)
            result[component][index] = static_cast<double>(factor * field[component][index]);
    }
    return result;
}

CellField manufactured_source(const Grid& grid,
                              const Config& config,
                              const CellField& previous,
                              const CellField& target) {
    const auto K_previous = grid.K_h(previous);
    const auto K_squared = grid.K_h(grid.K_h(target));
    const auto nonlinear = grid.Bstar_h(independent_gradient(grid.B_h(target), config.beta));
    auto source = grid.make_cell_field();
    for (std::size_t index = 0; index < source.size(); ++index) {
        source[index] = (target[index] - previous[index]) / config.tau +
                        config.mobility * (config.epsilon * config.epsilon * K_squared[index] +
                                           nonlinear[index] - config.beta * K_previous[index]);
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
    const auto nonlinear = grid.Bstar_h(independent_gradient(grid.B_h(u), config.beta));
    auto result = grid.make_cell_field();
    for (std::size_t index = 0; index < result.size(); ++index) {
        result[index] =
            u[index] - previous[index] +
            config.effective_dt() * (config.epsilon * config.epsilon * K_squared[index] +
                                     nonlinear[index] - config.beta * K_previous[index]) -
            (source ? config.tau * (*source)[index] : 0.0);
    }
    return result;
}

CellField alternative_scaled_residual(const Grid& grid,
                                      const Config& config,
                                      const CellField& u,
                                      const CellField& previous,
                                      const CellField* source) {
    const auto K_increment = grid.K_h(difference(u, previous));
    const auto K_squared = grid.K_h(grid.K_h(u));
    auto rational_slope = grid.B_h(u);
    for (std::size_t index = 0; index < u.size(); ++index) {
        long double squared = 0.0L;
        for (std::size_t component = 0; component < 4; ++component)
            squared += static_cast<long double>(rational_slope[component][index]) *
                       rational_slope[component][index];
        for (std::size_t component = 0; component < 4; ++component)
            rational_slope[component][index] =
                static_cast<double>(rational_slope[component][index] / (1.0L + squared));
    }
    const auto rational_adjoint = grid.Bstar_h(rational_slope);
    auto result = grid.make_cell_field();
    for (std::size_t index = 0; index < u.size(); ++index)
        result[index] =
            u[index] - previous[index] +
            config.effective_dt() * (config.epsilon * config.epsilon * K_squared[index] +
                                     config.beta * K_increment[index] - rational_adjoint[index]) -
            (source ? config.tau * (*source)[index] : 0.0);
    return result;
}

double physical_energy(const Grid& grid, const Config& config, const CellField& u) {
    const auto Ku = grid.K_h(u);
    const auto slope = grid.B_h(u);
    long double sum = 0.0L;
    for (std::size_t index = 0; index < u.size(); ++index) {
        long double squared = 0.0L;
        for (std::size_t component = 0; component < 4; ++component)
            squared += static_cast<long double>(slope[component][index]) * slope[component][index];
        sum += 0.5L * config.epsilon * config.epsilon * static_cast<long double>(Ku[index]) *
                   Ku[index] -
               0.5L * std::log1p(squared);
    }
    return static_cast<double>(grid.get_cell_area() * sum);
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
                  config.beta * static_cast<long double>(K_previous[index]) * u[index] +
                  0.5L * config.beta * slope_squared - 0.5L * std::log1p(slope_squared) -
                  (source ? static_cast<long double>((*source)[index]) * u[index] / config.mobility
                          : 0.0L);
    }
    return grid.get_cell_area() * result;
}

void test_potential() {
    const std::array<std::array<double, 4>, 4> samples{{{{0.0, 0.0, 0.0, 0.0}},
                                                        {{1e-10, -2e-10, 3e-10, 1e-10}},
                                                        {{0.3, -0.2, 0.5, 0.1}},
                                                        {{100.0, -200.0, 0.5, 1.0}}}};
    const std::array<long double, 4> direction{{0.3L, -0.4L, 0.2L, 0.1L}};
    for (double beta : {1.0, 2.0}) {
        for (const auto& sample : samples) {
            LiftedField field{{sample[0]}, {sample[1]}, {sample[2]}, {sample[3]}};
            const auto gradient = mbe::NonlinearSolver::convex_gradient(
                field, mbe::MBEModel::no_slope_selection, beta);
            long double squared = 0.0L, dot = 0.0L, direction_squared = 0.0L;
            for (std::size_t component = 0; component < 4; ++component) {
                squared += static_cast<long double>(sample[component]) * sample[component];
                dot += sample[component] * direction[component];
                direction_squared += direction[component] * direction[component];
            }
            const long double increment = 5e-6L * std::max(1.0L, std::sqrt(squared));
            auto plus = field, minus = field;
            for (std::size_t component = 0; component < 4; ++component) {
                plus[component][0] += static_cast<double>(increment * direction[component]);
                minus[component][0] -= static_cast<double>(increment * direction[component]);
            }
            const auto grad_plus = mbe::NonlinearSolver::convex_gradient(
                plus, mbe::MBEModel::no_slope_selection, beta);
            const auto grad_minus = mbe::NonlinearSolver::convex_gradient(
                minus, mbe::MBEModel::no_slope_selection, beta);
            auto direct_density = [&](const LiftedField& values) {
                long double x = 0.0L;
                for (std::size_t component = 0; component < 4; ++component)
                    x += static_cast<long double>(values[component][0]) * values[component][0];
                return 0.5L * beta * x - 0.5L * std::log1p(x);
            };
            long double directional_gradient = 0.0L, rayleigh = 0.0L;
            const long double inverse = 1.0L / (1.0L + squared);
            for (std::size_t component = 0; component < 4; ++component) {
                directional_gradient += gradient[component][0] * direction[component];
                const long double hessian_direction =
                    (beta - inverse) * direction[component] +
                    2.0L * sample[component] * dot * inverse * inverse;
                const long double difference_direction =
                    (static_cast<long double>(grad_plus[component][0]) - grad_minus[component][0]) /
                    (2.0L * increment);
                require(std::abs(difference_direction - hessian_direction) <=
                            8e-8L * std::max(1.0L, std::abs(hessian_direction)),
                        "NSS gradient directional difference agrees with independent Hessian");
                rayleigh += direction[component] * hessian_direction;
            }
            const long double finite_difference =
                (direct_density(plus) - direct_density(minus)) / (2 * increment);
            require(std::abs(finite_difference - directional_gradient) <=
                        8e-8L * std::max(1.0L, std::abs(directional_gradient)),
                    "NSS density difference agrees with its gradient");
            rayleigh /= direction_squared;
            require(rayleigh >= beta - 1.0L - 1e-14L && rayleigh <= beta + 0.125L + 1e-14L,
                    "NSS Hessian Rayleigh quotient lies in the analytic bounds");
        }
    }
    const long double tiny = 1e-20L;
    const long double density =
        mbe::NonlinearSolver::convex_slope_density(tiny, mbe::MBEModel::no_slope_selection, 1.0);
    require(density > 0.0L && std::abs(density / (0.25L * tiny * tiny) - 1.0L) < 1e-17L,
            "beta=1 tiny-slope density retains its quadratic leading term");
    Config config;
    std::ostringstream ss;
    config.write(ss);
    require(ss.str().find("model=") == std::string::npos &&
                ss.str().find("beta=") == std::string::npos,
            "SS configuration serialization retains legacy model defaults");
    config.set("model", "nss");
    config.set("beta", "1");
    config.validate();
    std::ostringstream nss;
    config.write(nss);
    require(config.is_nss() && config.explicit_slope_coefficient() == 1.0 &&
                nss.str().find("model=NSS") != std::string::npos,
            "model and convex-splitting selection are explicit");
}

void test_proximal() {
    const Grid grid(4, 4, 1.0, 1.0);
    for (double beta : {1.0, 2.0})
        for (double rho : {1e-250, 1e-12, 1.0, 1e12}) {
            auto slope = grid.make_lifted_field(), lambda = grid.make_lifted_field();
            const std::array<double, 8> magnitudes{
                {0.0, 1e-150, 1e-10, 1e-4, 0.1, 1.0, 10.0, 1e100}};
            for (std::size_t index = 0; index < grid.get_cell_count(); ++index) {
                const double value = magnitudes[index % magnitudes.size()];
                for (std::size_t component = 0; component < 4; ++component) {
                    slope[component][index] = value * (0.2 + 0.1 * component);
                    lambda[component][index] =
                        value * ((component % 2 ? -1.0 : 1.0) * (0.15 + 0.02 * component));
                }
            }
            auto v = grid.make_lifted_field();
            mbe::NonlinearSolver::proximal_from_gradient(
                slope, lambda, rho, v, mbe::MBEModel::no_slope_selection, beta);
            for (std::size_t index = 0; index < grid.get_cell_count(); ++index) {
                long double squared = 0.0L, input_squared = 0.0L;
                for (std::size_t component = 0; component < 4; ++component) {
                    squared += static_cast<long double>(v[component][index]) * v[component][index];
                    const long double input =
                        static_cast<long double>(rho) * slope[component][index] +
                        lambda[component][index];
                    input_squared += input * input;
                }
                const long double radius = std::sqrt(squared),
                                  input_radius = std::sqrt(input_squared);
                const long double base =
                    static_cast<long double>(rho) + (static_cast<long double>(beta) - 1.0L);
                const long double factor = base + squared / (1.0L + squared);
                long double error_squared = 0.0L;
                for (std::size_t component = 0; component < 4; ++component) {
                    const long double input =
                        static_cast<long double>(rho) * slope[component][index] +
                        lambda[component][index];
                    const long double residual = factor * v[component][index] - input;
                    error_squared += residual * residual;
                }
                require(std::sqrt(error_squared) <= 8e-13L * std::max(input_radius, 1e-300L),
                        "NSS radial proximal vector satisfies its original stationarity equation");
                require(radius >= input_radius / (base + 1.0L) * (1.0L - 8e-13L) &&
                            radius <= input_radius / base * (1.0L + 8e-13L),
                        "NSS radial proximal norm lies in its positive analytic bracket");
            }
        }
}

void test_nss_search() {
    const Grid grid(4, 4, 1.0, 1.0);
    auto slope = grid.make_lifted_field(), direction = grid.make_lifted_field();
    for (std::size_t index = 0; index < grid.get_cell_count(); ++index)
        for (std::size_t component = 0; component < 4; ++component) {
            slope[component][index] = 0.02 * (1 + component) + 0.001 * index;
            direction[component][index] = 0.01 * (component % 2 ? -1.0 : 1.0) * (1 + component);
        }
    mbe::NSSLineSearch search(grid);
    const long double quadratic = 3.0L;
    for (double beta : {1.0, 2.0}) {
        auto nonlinear_derivative = [&](long double step) {
            long double result = 0.0L;
            for (std::size_t index = 0; index < grid.get_cell_count(); ++index) {
                long double squared = 0.0L, dot = 0.0L;
                for (std::size_t component = 0; component < 4; ++component) {
                    const long double value = static_cast<long double>(slope[component][index]) +
                                              step * direction[component][index];
                    squared += value * value;
                    dot += value * direction[component][index];
                }
                result += (beta - 1.0L / (1.0L + squared)) * dot;
            }
            return result;
        };
        auto line_objective = [&](long double step, long double linear) {
            long double result = step * linear + 0.5L * quadratic * step * step;
            for (std::size_t index = 0; index < grid.get_cell_count(); ++index) {
                long double squared = 0.0L;
                for (std::size_t component = 0; component < 4; ++component) {
                    const long double value = static_cast<long double>(slope[component][index]) +
                                              step * direction[component][index];
                    squared += value * value;
                }
                result += 0.5L * beta * squared - 0.5L * std::log1p(squared);
            }
            return result;
        };
        for (double root : {1.3, 2.7}) {
            const long double linear = -quadratic * root - nonlinear_derivative(root);
            search.prepare(slope, direction, linear, quadratic, beta);
            const auto result =
                root < 2.0 ? search.restricted_step(0.5, 1.8) : search.positive_step();
            close(result.step, root, 5e-11, "NSS rational derivative has the known unique root");
            close(result.predicted_change,
                  static_cast<double>(line_objective(result.step, linear) -
                                      line_objective(1.0L, linear)),
                  5e-12,
                  "NSS stable objective change matches an independent direct objective");
            const long double increment = 1e-5L;
            const long double derivative = (line_objective(root + increment, linear) -
                                            line_objective(root - increment, linear)) /
                                           (2 * increment);
            require(std::abs(derivative) < 1e-8L,
                    "NSS target search agrees with independent objective differences");
            require(result.search_evaluations > 0,
                    "NSS target search records grid evaluation work");
        }
        search.prepare(slope, direction, 1.0L, quadratic, beta);
        const auto non_descent = search.restricted_step(0.5, 1.8);
        require(
            non_descent.step == 0.5 && non_descent.reason == LineSearchReason::lower_endpoint,
            "NSS ADMM search accepts a non-descent direction and selects the constrained endpoint");
    }
    for (std::size_t component = 0; component < 4; ++component)
        for (std::size_t index = 0; index < grid.get_cell_count(); ++index)
            slope[component][index] = -1.3 * direction[component][index];
    search.prepare(slope, direction, -quadratic * 1.3L, quadratic, 2.0);
    close(search.restricted_step(0.5, 1.8).step,
          1.3,
          5e-11,
          "NSS search handles cancellation in cached block norms");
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
        mbe::FFTSolver reference(
            grid, config.effective_dt(), config.epsilon, config.rho, config.beta);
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
            mbe::NonlinearSolver::proximal_from_gradient(
                old_slope, old_lambda, config.rho, try_v, config.model, config.beta);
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
                difference(independent_gradient(view.v, config.beta), view.lambda);
            close(view.diagnostics.primal_norm,
                  grid.lifted_l2_norm(constraint),
                  3e-12,
                  "constraint diagnostic belongs to the accepted state");
            close(view.diagnostics.dual_norm,
                  grid.lifted_l2_norm(stationarity),
                  3e-12,
                  "NSS KKT diagnostic belongs to the accepted state");
            const auto K_squared = grid.K_h(grid.K_h(view.u));
            const auto K_previous = grid.K_h(previous);
            const auto adjoint_lambda = grid.Bstar_h(view.lambda);
            auto linear_residual = grid.make_cell_field();
            for (std::size_t index = 0; index < old_u.size(); ++index) {
                linear_residual[index] =
                    view.u[index] - previous[index] +
                    config.effective_dt() *
                        (config.epsilon * config.epsilon * K_squared[index] -
                         config.beta * K_previous[index] + adjoint_lambda[index]) -
                    config.tau * source[index];
            }
            require(grid.cell_l2_norm(linear_residual) < 3e-11,
                    "linear optimality relation survives joint relaxation");
            const auto residual = scaled_residual(grid, config, view.u, previous, &source);
            require(grid.cell_l2_norm(difference(
                        residual,
                        alternative_scaled_residual(grid, config, view.u, previous, &source))) <
                        3e-12,
                    "NSS original equation agrees with its independent rational-flux form");
            close(view.diagnostics.energy,
                  physical_energy(grid, config, view.u),
                  3e-12,
                  "NSS diagnostic energy uses the original logarithmic physical density");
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

void test_manufactured_method_agreement(double beta) {
    auto config = configuration(16);
    config.beta = beta;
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
        current_test = "NSS potential derivatives and Hessian bounds";
        test_potential();
        ++passed;
        current_test = "NSS protected radial proximal map";
        test_proximal();
        ++passed;
        current_test = "NSS rational target search";
        test_nss_search();
        ++passed;
        current_test = "NSS ordinary ADMM independent updates";
        test_independent_admm_updates(false);
        ++passed;
        current_test = "NSS searched ADMM independent updates";
        test_independent_admm_updates(true);
        ++passed;
        current_test = "NSS manufactured equation beta=1 and beta=2";
        test_manufactured_method_agreement(1.0);
        test_manufactured_method_agreement(2.0);
        ++passed;
        current_test = "NSS constant state and zero displacement";
        test_constant_and_zero_displacement();
        ++passed;
#ifdef _OPENMP
        current_test = "NSS parallel agreement";
        test_parallel_agreement();
        ++passed;
#else
        std::cout << "Skipped NSS parallel agreement: OpenMP is disabled.\n";
#endif
        std::cout << "Passed " << passed << " NSS test groups.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Failed " << current_test << ": " << error.what() << '\n';
        return 1;
    }
}
