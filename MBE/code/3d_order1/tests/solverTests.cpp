#include "ADMMSolver.h"
#include "NonlinearSolver.h"
#include "PSDSolver.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
constexpr double pi = 3.141592653589793238462643383279502884;
void check(bool condition, const std::string& message) {
    if (!condition)
        throw std::runtime_error(message);
}
double difference(const mbe::CellField& a, const mbe::CellField& b) {
    double result = 0;
    for (std::size_t n = 0; n < a.size(); ++n)
        result = std::max(result, std::abs(a[n] - b[n]));
    return result;
}

void operators_and_fft(int nx, int ny, int nz, int threads) {
    mbe::configure_parallelism(threads);
    const double h = 0.2;
    mbe::Grid grid(nx, ny, nz, nx * h, ny * h, nz * h);
    auto u = grid.make_cell_field();
    auto v = grid.make_lifted_field();
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                const auto n = grid.idx_center(i, j, k);
                u[n] = 0.3 + std::sin(2 * pi * (i + 0.5) / nx) * std::cos(2 * pi * (j + 0.5) / ny) +
                       0.17 * std::sin(2 * pi * (k + 0.5) / nz);
                for (std::size_t c = 0; c < 6; ++c)
                    v[c][n] = std::sin(0.19 * (n + 1) * (c + 1));
            }
    const auto Bu = grid.B_h(u);
    const auto K = grid.K_h(u);
    check(difference(K, grid.Bstar_h(Bu)) < 2e-12, "Bstar B != K (six-component lifting)");
    const double left = grid.lifted_inner_product(Bu, v),
                 right = grid.cell_inner_product(u, grid.Bstar_h(v));
    check(std::abs(left - right) < 2e-11 * std::max(1.0, std::abs(left)),
          "Lifted adjoint identity failed");
    check(std::abs(grid.cell_integral(K)) < 2e-10, "Periodic negative Laplacian has nonzero mean");
    const auto gradient = grid.compute_gradient(u);
    check(difference(grid.compute_negative_divergence(gradient), K) < 2e-12,
          "Staggered grad/div mismatch");
    auto z = grid.make_cell_field();
    const double eigen = 4 / (h * h) * std::pow(std::sin(pi / nz), 2);
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k)
                z[grid.idx_center(i, j, k)] = std::sin(2 * pi * (k + 0.5) / nz);
    auto expected = z;
    for (double& value : expected)
        value *= eigen;
    check(difference(grid.K_h(z), expected) < 3e-12, "Pure z Fourier mode has wrong eigenvalue");
    const double eta = 0.035, epsilon = 0.13, rho = 1.7;
    mbe::FFTSolver fft(grid, eta, epsilon, rho, 2.0);
    const auto KK = grid.K_h(K);
    auto rhs = u;
    for (std::size_t n = 0; n < u.size(); ++n)
        rhs[n] += eta * rho * K[n] + eta * epsilon * epsilon * KK[n];
    mbe::CellField solved;
    fft.apply_inverse(rhs, solved);
    check(difference(solved, u) < 2e-11, "Three-dimensional FFT inverse failed");
    auto source = grid.make_cell_field(0.007), correction = grid.make_cell_field(0);
    fft.prepare_time_step(u, &source, 0.1);
    fft.solve(correction, solved);
    check(std::abs(grid.cell_mean(solved) - grid.cell_mean(u) - 0.0007) < 2e-13,
          "FFT source zero-mode mismatch");
}

void nonlinear_models() {
    mbe::Grid grid(3, 4, 5, 0.6, 0.8, 1.0);
    auto Bu = grid.make_lifted_field(), lambda = grid.make_lifted_field(),
         v = grid.make_lifted_field();
    for (std::size_t c = 0; c < 6; ++c)
        for (std::size_t n = 0; n < grid.get_cell_count(); ++n) {
            Bu[c][n] = 0.1 * (c + 1) * std::cos(0.2 * n);
            lambda[c][n] = 0.03 * (c + 1);
        }
    for (auto model : {mbe::MBEModel::slope_selection, mbe::MBEModel::no_slope_selection}) {
        const double rho = 1.9, beta = 2.0;
        mbe::NonlinearSolver::proximal_from_gradient(Bu, lambda, rho, v, model, beta);
        auto gradient = mbe::NonlinearSolver::convex_gradient(v, model, beta);
        double residual = 0;
        for (std::size_t c = 0; c < 6; ++c)
            for (std::size_t n = 0; n < grid.get_cell_count(); ++n)
                residual = std::max(
                    residual, std::abs(gradient[c][n] + rho * (v[c][n] - Bu[c][n]) - lambda[c][n]));
        check(residual < 2e-12, "Six-dimensional radial proximal stationarity failed");
        const std::size_t index = 7;
        const double delta = 1e-6;
        auto density = [&]() {
            long double q = 0;
            for (std::size_t c = 0; c < 6; ++c)
                q += static_cast<long double>(v[c][index]) * v[c][index];
            return mbe::NonlinearSolver::convex_slope_density(q, model, beta);
        };
        v.z_minus[index] += delta;
        const auto upper = density();
        v.z_minus[index] -= 2 * delta;
        const auto lower = density();
        v.z_minus[index] += delta;
        check(std::abs(static_cast<double>((upper - lower) / (2 * delta)) -
                       gradient.z_minus[index]) < 2e-9,
              "z-minus energy derivative failed");
    }
}

void solver_models() {
    mbe::configure_parallelism(2);
    for (auto model : {mbe::MBEModel::slope_selection, mbe::MBEModel::no_slope_selection}) {
        mbe::Config c;
        c.nx = 5;
        c.ny = 5;
        c.nz = 5;
        c.lx = 2 * pi;
        c.ly = 2 * pi;
        c.lz = 2 * pi;
        c.model = model;
        c.beta = 2;
        c.epsilon = 0.1;
        c.mobility = 0.35;
        c.tau = 0.03;
        c.final_time = 0.06;
        c.rho = model == mbe::MBEModel::no_slope_selection ? 2 : 1;
        c.num_threads = 2;
        c.admm_atol = 1e-11;
        c.admm_rtol = 1e-9;
        c.pde_atol = 1e-11;
        c.pde_rtol = 1e-9;
        mbe::Grid grid(c.nx, c.ny, c.nz, c.lx, c.ly, c.lz);
        auto initial = grid.make_cell_field(), source = grid.make_cell_field(0.004);
        for (int i = 0; i < c.nx; ++i)
            for (int j = 0; j < c.ny; ++j)
                for (int k = 0; k < c.nz; ++k)
                    initial[grid.idx_center(i, j, k)] =
                        0.2 + 0.03 * std::sin(grid.x_center(i)) * std::cos(grid.y_center(j)) +
                        0.04 * std::cos(2 * grid.z_center(k));
        auto plain = initial, search = initial, psd_height = initial;
        mbe::ADMMSolver admm(grid, c);
        auto searched = c;
        searched.admm_line_search = true;
        mbe::ADMMSolver admm_search(grid, searched);
        mbe::PSDSolver psd(grid, c);
        mbe::SolveOptions options;
        options.source = &source;
        mbe::PSDSolveOptions psd_options;
        psd_options.source = &source;
        mbe::CellField candidate;
        for (int step = 1; step <= 2; ++step) {
            const auto previous = plain;
            const double previous_psd_mean = grid.cell_mean(psd_height);
            const auto a = admm.solve_time_step(plain, step, candidate, options);
            check(a.accepted, "3D ADMM did not accept a step");
            plain.swap(candidate);
            const auto b = admm_search.solve_time_step(search, step, candidate, options);
            check(b.accepted, "3D searched ADMM did not accept a step");
            search.swap(candidate);
            const auto p = psd.solve_time_step(psd_height, step, candidate, psd_options);
            check(p.accepted, "3D PSD did not accept a step");
            psd_height.swap(candidate);
            check(difference(plain, psd_height) < 2e-7 && difference(search, psd_height) < 2e-7,
                  "Three solvers disagree on the same 3D time step");
            const double expected = grid.cell_mean(initial) + step * c.tau * 0.004;
            check(std::abs(grid.cell_mean(plain) - expected) < 2e-13 &&
                      std::abs(grid.cell_mean(search) - expected) < 2e-13,
                  "Physical mean/source normalization failed");
            // PSD's constant mode is solved to the equation tolerance. Its
            // mean defect is bounded by ||R||_h/sqrt(|Omega|).
            const double volume = c.lx * c.ly * c.lz;
            check(std::abs(grid.cell_mean(psd_height) - previous_psd_mean - c.tau * 0.004) <=
                      p.pde_tolerance / std::sqrt(volume) + 2e-14,
                  "PSD mean/source defect exceeds its physical residual bound");
            const double residual =
                grid.cell_l2_norm(admm.time_step_residual(plain, previous, &source));
            check(std::isfinite(residual) && residual <= a.pde_tolerance,
                  "Independent physical residual exceeds tolerance");
            check(std::abs(residual - a.pde_scaled_norm) < 1e-12,
                  "Recorded and independently evaluated residuals differ");
        }
        const auto state = admm.export_state();
        mbe::ADMMSolver restarted(grid, c);
        restarted.import_state(state);
        auto d = restarted.solve_time_step(plain, 3, candidate, options);
        check(d.accepted, "Warm-state restart failed");
    }
}

void parallel_solver() {
    mbe::Config config;
    config.nx = 16;
    config.ny = 16;
    config.nz = 16;
    config.lx = 2 * pi;
    config.ly = 2 * pi;
    config.lz = 2 * pi;
    config.epsilon = 0.1;
    config.tau = 0.02;
    config.admm_line_search = true;
    mbe::Grid grid(16, 16, 16, config.lx, config.ly, config.lz);
    auto initial = grid.make_cell_field();
    for (int i = 0; i < 16; ++i)
        for (int j = 0; j < 16; ++j)
            for (int k = 0; k < 16; ++k)
                initial[grid.idx_center(i, j, k)] = 0.3 + 0.02 * std::sin(grid.x_center(i)) *
                                                              std::cos(grid.y_center(j)) *
                                                              std::sin(grid.z_center(k));
    for (auto model : {mbe::MBEModel::slope_selection, mbe::MBEModel::no_slope_selection}) {
        config.model = model;
        config.rho = config.is_nss() ? 2 : 1;
        mbe::configure_parallelism(1);
        mbe::ADMMSolver serial(grid, config);
        auto first = serial.solve_time_step(initial, 1);
        mbe::configure_parallelism(4);
        mbe::ADMMSolver parallel(grid, config);
        auto second = parallel.solve_time_step(initial, 1);
        check(first.diagnostics.accepted && second.diagnostics.accepted,
              "Parallel solver step failed");
        check(difference(first.u, second.u) < 2e-12,
              "Serial and four-thread solver results differ");
    }
}
} // namespace

int main() {
    try {
        operators_and_fft(5, 7, 9, 1);
        operators_and_fft(16, 12, 24, 4);
        nonlinear_models();
        solver_models();
        parallel_solver();
        std::cout << "3D grid, adjoint, non-power-of-two FFT, six-component proximal, SS/NSS "
                     "solver and source checks passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
