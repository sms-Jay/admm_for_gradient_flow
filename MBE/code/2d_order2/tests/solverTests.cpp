#include "BDF2Solver.h"
#include "Parallel.h"
#include "../../tests/SecADMMTests.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition)
        throw std::runtime_error(message);
}

void test_model(mbe::MBEModel model) {
    mbe::BDF2Config config;
    config.model = model;
    config.nx = 4;
    config.ny = 4;
#if MBE_SPATIAL_DIM == 3
    config.nz = 4;
#endif
    config.lx = 4;
    config.ly = 4;
#if MBE_SPATIAL_DIM == 3
    config.lz = 4;
#endif
    config.tau = 0.02;
    config.final_time = 0.04;
    config.mobility = 1.7;
    config.epsilon = 0.2;
    config.rho = 1;
    config.pde_atol = 1e-9;
    config.pde_rtol = 1e-9;
    config.max_admm_iter = 2000;
    config.validate();
#if MBE_SPATIAL_DIM == 2
    mbe::Grid grid(4, 4, 4, 4);
#else
    mbe::Grid grid(4, 4, 4, 4, 4, 4);
#endif
    auto old = grid.make_cell_field();
    auto current = grid.make_cell_field();
    auto source = grid.make_cell_field(0.07);
    auto direction = grid.make_cell_field();
    for (std::size_t i = 0; i < old.size(); ++i) {
        old[i] = 0.12 + 0.03 * std::sin(static_cast<double>(i));
        current[i] = 0.18 + 0.05 * std::cos(0.7 * static_cast<double>(i));
        direction[i] = std::sin(0.3 * static_cast<double>(i));
    }
    mbe::TimeStepTarget target(grid, config);
    target.assemble(current, old, &source);
    auto slope = grid.B_h(current);
    auto residual = grid.make_cell_field();
    target.residual(current, slope, residual);
    const double h = 1e-6;
    auto plus = current, minus = current;
    for (std::size_t i = 0; i < old.size(); ++i) {
        plus[i] += h * direction[i];
        minus[i] -= h * direction[i];
    }
    const double finite_difference = (target.objective(plus) - target.objective(minus)) / (2 * h);
    const double analytic = grid.cell_inner_product(residual, direction) / config.effective_dt();
    require(std::abs(finite_difference - analytic) < 1e-6 * std::max(1.0, std::abs(analytic)),
            "BDF2 target derivative mismatch.");

    shifted_test::run(grid, config, old);
    if (config.is_nss()) {
        auto beta_one = config;
        beta_one.beta = 1.0;
        shifted_test::run(grid, beta_one, old);
    }
    auto solutions = std::vector<mbe::CellField>{};
    for (const auto method :
         {mbe::BDF2Method::admm, mbe::BDF2Method::admm_search, mbe::BDF2Method::psd,
          mbe::BDF2Method::padmm, mbe::BDF2Method::secadmm}) {
        mbe::BDF2Solver solver(grid, config, method);
        auto candidate = grid.make_cell_field();
        mbe::BDF2SolveOptions options;
        options.source = &source;
        const auto diagnostics = solver.solve_time_step(current, old, candidate, options);
        require(diagnostics.accepted, "BDF2 inner solver failed.");
        const double expected_mean = (4 * grid.cell_mean(current) - grid.cell_mean(old) +
                                      2 * config.tau * grid.cell_mean(source)) /
                                     3;
        const double mean_tolerance = method == mbe::BDF2Method::psd ? 1e-8 : 1e-10;
        if (std::abs(grid.cell_mean(candidate) - expected_mean) >= mean_tolerance) {
            std::cerr << "method=" << static_cast<int>(method)
                      << " actual=" << grid.cell_mean(candidate) << " expected=" << expected_mean
                      << '\n';
            throw std::runtime_error("BDF2 zero mode mismatch.");
        }
        solutions.push_back(candidate);
    }
    for (std::size_t i = 1; i < solutions.size(); ++i) {
        auto delta = solutions[0];
        for (std::size_t j = 0; j < delta.size(); ++j)
            delta[j] -= solutions[i][j];
        require(grid.cell_l2_norm(delta) < 1e-6, "BDF2 methods disagree on the frozen objective.");
    }
}

} // namespace

int main() {
    try {
        mbe::configure_parallelism(2);
        test_model(mbe::MBEModel::slope_selection);
        test_model(mbe::MBEModel::no_slope_selection);
        std::cout << "BDF2 SS/NSS target and solver checks passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
