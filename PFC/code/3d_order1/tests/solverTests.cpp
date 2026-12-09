#include "ADMMSolver.h"
#include "NonlinearSolver.h"
#include "PSDSolver.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace mbe;
using namespace mbe::pfc;

void require(bool value, const char *message) {
    if (!value)
        throw std::runtime_error(message);
}

double difference(const Grid &grid, CellField a, const CellField &b) {
    for (std::size_t i = 0; i < a.size(); ++i)
        a[i] -= b[i];
    return grid.cell_l2_norm(a);
}

CellField smooth(const Grid &grid, double mean, double time = 0) {
    CellField u(grid.get_cell_count());
    const double pi = std::acos(-1.0);
    for (int i = 0; i < grid.get_nx(); ++i)
        for (int j = 0; j < grid.get_ny(); ++j)
            for (int k = 0; k < grid.get_nz(); ++k)
                u[grid.idx_center(i, j, k)] =
                    mean + 0.1 * std::cos(time) *
                               std::sin(2 * pi * grid.x_center(i) / grid.get_lx()) *
                               std::sin(2 * pi * grid.y_center(j) / grid.get_ly()) *
                               std::sin(2 * pi * grid.z_center(k) / grid.get_lz());
    return u;
}

void test_operators_and_target() {
    Config config;
    config.mobility = 1.7;
    Grid grid(8, 6, 5, 4, 3, 2.5);
    StepTarget target(grid, config);
    const auto u = smooth(grid, config.mean);
    const double m = config.mean;
    const double constant_energy =
        grid.get_lx() * grid.get_ly() * grid.get_lz() *
        (0.5 * m * m + 0.25 * m * m * m * m - 0.5 * config.pfc_epsilon * m * m);
    require(std::abs(target.energy(grid.make_cell_field(m)) - constant_energy) < 1e-12,
            "Three-dimensional energy must use cell volume h^3.");
    auto z = smooth(grid, 0, 0.3);
    CellField inverse, result, residual;
    target.apply_poisson_inverse(z, inverse);
    grid.K_h(inverse, result);
    require(difference(grid, result, z) < 1e-12, "K*Kdagger != projection.");
    grid.K_h(grid.make_cell_field(1), result);
    require(grid.cell_l2_norm(result) == 0, "K does not annihilate constants.");
    target.assemble(u);
    auto v = u;
    for (std::size_t i = 0; i < v.size(); ++i)
        v[i] += 0.05 * z[i];
    target.residual(v, residual);
    auto plus = v, minus = v;
    for (std::size_t i = 0; i < v.size(); ++i) {
        plus[i] += 1e-5 * z[i];
        minus[i] -= 1e-5 * z[i];
    }
    const double derivative = (target.objective(plus) - target.objective(minus)) / 2e-5;
    require(std::abs(derivative - grid.cell_inner_product(residual, z)) < 1e-8,
            "Objective directional derivative mismatch.");
    CellField physical, expected;
    target.physical_residual(v, physical);
    grid.K_h(residual, expected);
    for (double &value : expected)
        value *= config.mobility;
    require(difference(grid, physical, expected) < 1e-10, "Rphys != M*K*Ropt.");
    CellField correction(u.size(), 0.8), trial;
    FourierField trial_hat;
    for (std::size_t i = 0; i < u.size(); ++i)
        correction[i] += z[i];
    target.solve_admm(correction, trial, trial_hat);
    target.linear_gradient(trial, result);
    for (std::size_t i = 0; i < u.size(); ++i)
        result[i] += config.rho * trial[i] - correction[i];
    target.project_zero_mean(result);
    require(grid.cell_l2_norm(result) < 1e-11, "Constrained FFT stationarity failed.");
    require(std::abs(grid.cell_mean(trial) - config.mean) < 1e-14, "FFT mass constraint failed.");
}

void test_prox() {
    for (double rho : {1e-6, 0.1, 1.0, 1000.0})
        for (long double c : {-1e200L, -2.0L, -1e-200L, 0.0L, 1e-200L, 2.0L, 1e200L}) {
            const long double v = quartic_root(c, rho);
            const long double residual = v * v * v + rho * v - c;
            require(std::abs(residual) <= 1e-13L * std::max(std::abs(c), 1e-300L),
                    "Signed quartic proximal residual failed.");
        }
}

void test_solvers() {
    Config config;
    config.opt_atol = 1e-11;
    config.opt_rtol = 1e-10;
    config.mobility = 2.3;
    config.tau = 0.5;
    Grid grid(8, 8, 8, 8, 8, 8);
    auto previous = smooth(grid, config.mean);
    CellField reference;
    for (const std::string method : {"ADMM", "ADMM_J", "PSD"}) {
        config.method = method;
        StepTarget target(grid, config);
        target.assemble(previous);
        CellField candidate;
        StepDiagnostics diagnostics;
        if (method == "PSD") {
            PSDSolver solver(grid, config);
            diagnostics = solver.solve_time_step(target, candidate);
        } else {
            ADMMSolver solver(grid, config);
            diagnostics = solver.solve_time_step(target, candidate);
        }
        std::cout << method << ": iterations=" << diagnostics.iterations
                  << " opt=" << diagnostics.opt_norm << " mass=" << diagnostics.mass_error << '\n';
        require(diagnostics.accepted, "Solver did not pass independent verification.");
        require(diagnostics.energy <= target.energy(previous) + 1e-12, "Energy increased.");
        if (reference.empty())
            reference = candidate;
        else
            require(difference(grid, reference, candidate) < 1e-8, "Solver solutions differ.");
        target.assemble(grid.make_cell_field(config.mean));
        if (method == "PSD") {
            PSDSolver solver(grid, config);
            diagnostics = solver.solve_time_step(target, candidate);
        } else {
            ADMMSolver solver(grid, config);
            diagnostics = solver.solve_time_step(target, candidate);
        }
        require(diagnostics.accepted && diagnostics.iterations == 0,
                "Constant nonzero state is not stationary.");
    }
}

double manufactured_error(double tau) {
    Config config;
    config.tau = tau;
    config.mobility = 1.7;
    config.opt_atol = 1e-12;
    config.opt_rtol = 1e-11;
    config.method = "ADMM_J";
    Grid grid(8, 8, 8, 8, 8, 8);
    StepTarget target(grid, config);
    ADMMSolver solver(grid, config);
    CellField u = smooth(grid, config.mean), candidate, source, ku, kku;
    const auto phi = smooth(grid, 0);
    for (int step = 1; step <= static_cast<int>(std::round(1 / tau)); ++step) {
        const double time = step * tau;
        const auto exact = smooth(grid, config.mean, time);
        grid.K_h(exact, ku);
        grid.K_h(ku, kku);
        for (std::size_t i = 0; i < exact.size(); ++i)
            kku[i] += exact[i] - 2 * ku[i] + exact[i] * exact[i] * exact[i] -
                      config.pfc_epsilon * exact[i];
        grid.K_h(kku, source);
        for (std::size_t i = 0; i < exact.size(); ++i)
            source[i] = config.mobility * source[i] - std::sin(time) * phi[i];
        target.assemble(u, &source);
        const auto diagnostics = solver.solve_time_step(target, candidate);
        require(diagnostics.accepted, "Forced MMS step failed.");
        u.swap(candidate);
    }
    return difference(grid, u, smooth(grid, config.mean, 1));
}

void test_parallel_kernels() {
    Grid grid(16, 12, 12, 16, 12, 12);
    auto u = smooth(grid, -0.25);
    CellField lambda(u.size(), 0.13), serial, parallel, inverse;
    configure_parallelism(1);
    proximal_quartic(u, lambda, 0.7, serial);
    FFTSolver serial_fft(grid);
    FourierField serial_hat, parallel_hat;
    serial_fft.forward(u, serial_hat);
    configure_parallelism(2);
    proximal_quartic(u, lambda, 0.7, parallel);
    FFTSolver parallel_fft(grid);
    parallel_fft.forward(u, parallel_hat);
    parallel_fft.inverse(parallel_hat, inverse);
    require(difference(grid, serial, parallel) < 1e-14, "Parallel proximal mismatch.");
    require(difference(grid, inverse, u) < 1e-12, "Parallel FFT round trip failed.");
    for (std::size_t i = 0; i < serial_hat.size(); ++i)
        require(std::abs(serial_hat[i] - parallel_hat[i]) < 1e-12, "Parallel FFT mismatch.");
}

int main() {
    try {
        configure_parallelism(2);
        test_prox();
        test_operators_and_target();
        test_solvers();
        test_parallel_kernels();
        const double coarse = manufactured_error(0.05);
        const double medium = manufactured_error(0.025);
        const double fine = manufactured_error(0.0125);
        std::cout << "BE temporal error ratios=" << coarse / medium << ", " << medium / fine
                  << '\n';
        require(medium / fine > 1.8 && medium / fine < 2.2,
                "BE temporal order check failed in the refined sequence.");
        std::cout << "PFC 3D first-order checks passed.\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
