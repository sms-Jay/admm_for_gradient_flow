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

void test_operators_and_target(bool bdf2 = false) {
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
    const auto older = smooth(grid, config.mean, 0.7);
    target.assemble(u, &z, bdf2 ? &older : nullptr);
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
    // Independent physical-space BDF2 equation: no spectral target calls.
    CellField ku, kku, old_ku, direct;
    grid.K_h(v, ku);
    grid.K_h(ku, kku);
    grid.K_h(u, old_ku);
    const double eta = bdf2 ? config.stabilization_sigma * config.pfc_epsilon * config.pfc_epsilon *
                                  config.effective_dt()
                            : 0;
    for (std::size_t i = 0; i < v.size(); ++i)
        kku[i] += v[i] - 2 * ku[i] + v[i] * v[i] * v[i] -
                  config.pfc_epsilon * (bdf2 ? 2 * u[i] - older[i] : u[i]) +
                  eta * (ku[i] - old_ku[i]);
    grid.K_h(kku, direct);
    for (std::size_t i = 0; i < v.size(); ++i)
        direct[i] =
            config.mobility * direct[i] - z[i] +
            ((bdf2 ? 1.5 : 1) * (v[i] - u[i]) - (bdf2 ? 0.5 * (u[i] - older[i]) : 0)) / config.tau;
    require(difference(grid, physical, direct) < 1e-10,
            "Wrong temporal or stabilizing coefficients.");
    CellField direction, qdirection;
    FourierField dhat;
    target.solve_psd(residual, 0.37, direction, dhat);
    target.apply_Q(direction, qdirection);
    for (std::size_t i = 0; i < v.size(); ++i)
        qdirection[i] += 0.37 * direction[i] + residual[i];
    require(grid.cell_l2_norm(qdirection) < 1e-10 && std::abs(grid.cell_mean(direction)) < 1e-14,
            "PSD direction equation or mass failed.");
    // The exact quartic along the direction must agree with actual objective differences.
    long double c0 = 0, c1 = target.quadratic_form(dhat), c2 = 0, c3 = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
        const long double d = direction[i], value = v[i], measure = grid.get_cell_volume();
        c0 += measure * residual[i] * d;
        c1 += measure * 3 * value * value * d * d;
        c2 += measure * 3 * value * d * d * d;
        c3 += measure * d * d * d * d;
    }
    const double alpha = 1.23;
    auto along = v;
    for (std::size_t i = 0; i < v.size(); ++i)
        along[i] += alpha * direction[i];
    const double predicted = alpha * (c0 + alpha * (c1 / 2 + alpha * (c2 / 3 + alpha * c3 / 4)));
    require(std::abs(target.objective(along) - target.objective(v) - predicted) < 1e-10,
            "Line-search polynomial does not match the common objective.");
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

void test_solvers(bool bdf2 = false) {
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
        const auto older = smooth(grid, config.mean, 0.2);
        target.assemble(previous, nullptr, bdf2 ? &older : nullptr);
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
        if (!bdf2)
            require(diagnostics.energy <= target.energy(previous) + 1e-12, "BE energy increased.");
        require(diagnostics.certificate <= 1e-10, "Energy certificate failed.");
        if (reference.empty())
            reference = candidate;
        else
            require(difference(grid, reference, candidate) < 1e-8, "Solver solutions differ.");
        const auto constant = grid.make_cell_field(config.mean);
        target.assemble(constant, nullptr, bdf2 ? &constant : nullptr);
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

double manufactured_error(double tau, bool bdf2 = false, double tighten = 1) {
    Config config;
    config.tau = tau;
    config.mobility = 1.7;
    config.opt_atol = 1e-12 * tighten;
    config.opt_rtol = 1e-11 * tighten;
    config.method = "ADMM_J";
    Grid grid(8, 8, 8, 8, 8, 8);
    StepTarget target(grid, config);
    ADMMSolver solver(grid, config);
    CellField u = smooth(grid, config.mean), candidate, source, ku, kku;
    CellField older = u;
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
        target.assemble(u, &source, bdf2 && step > 1 ? &older : nullptr);
        const auto diagnostics = solver.solve_time_step(target, candidate);
        require(diagnostics.accepted, "Forced MMS step failed.");
        older.swap(u);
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

// Dense KKT reference uses only physical-space K stencils and pivoted elimination.
// It does not call the FFT, Poisson inverse, or Q routines under test.
std::vector<double> dense_solve(std::vector<std::vector<double>> a, std::vector<double> b) {
    const std::size_t n = b.size();
    for (std::size_t j = 0; j < n; ++j) {
        std::size_t pivot = j;
        for (std::size_t i = j + 1; i < n; ++i)
            if (std::abs(a[i][j]) > std::abs(a[pivot][j]))
                pivot = i;
        require(std::abs(a[pivot][j]) > 1e-14, "Singular dense KKT reference.");
        std::swap(a[j], a[pivot]);
        std::swap(b[j], b[pivot]);
        for (std::size_t i = j + 1; i < n; ++i) {
            const double factor = a[i][j] / a[j][j];
            for (std::size_t k = j + 1; k < n; ++k)
                a[i][k] -= factor * a[j][k];
            b[i] -= factor * b[j];
        }
    }
    std::vector<double> x(n);
    for (std::size_t i = n; i-- > 0;) {
        double value = b[i];
        for (std::size_t j = i + 1; j < n; ++j)
            value -= a[i][j] * x[j];
        x[i] = value / a[i][i];
    }
    return x;
}

void test_length_150_fft() {
    Grid grid(150, 12, 10, 150, 12, 10);
    CellField u(grid.get_cell_count()), inverse, stencil, poisson;
    const double pi = std::acos(-1.0);
    for (int i = 0; i < grid.get_nx(); ++i)
        for (int j = 0; j < grid.get_ny(); ++j)
            for (int k = 0; k < grid.get_nz(); ++k)
                u[grid.idx_center(i, j, k)] =
                    std::cos(2 * pi * 7 * grid.x_center(i) / grid.get_lx()) *
                    std::sin(2 * pi * 5 * grid.y_center(j) / grid.get_ly()) *
                    std::cos(2 * pi * 3 * grid.z_center(k) / grid.get_lz());
    FFTSolver fft(grid);
    FourierField uhat;
    fft.forward(u, uhat);
    fft.inverse(uhat, inverse);
    require(difference(grid, inverse, u) < 2e-12, "Length-150 FFT round trip failed.");
    auto square_sine = [pi](int wave, int count) {
        const double sine = std::sin(pi * wave / count);
        return sine * sine;
    };
    const double kappa =
        4 * (square_sine(7, 150) + square_sine(5, 12) + square_sine(3, 10));
    grid.K_h(u, stencil);
    for (double &value : stencil)
        value /= kappa;
    require(difference(grid, stencil, u) < 2e-12, "Three-dimensional stencil symbol failed.");
    StepTarget target(grid, Config{});
    target.apply_poisson_inverse(u, poisson);
    for (double &value : poisson)
        value *= kappa;
    require(difference(grid, poisson, u) < 2e-12, "Three-dimensional FFT symbol failed.");
}

void test_dense_kkt() {
    Config config;
    config.mobility = 1.9;
    config.tau = 0.31;
    config.rho = 0.7;
    Grid grid(4, 3, 2, 4, 3, 2);
    const auto n = grid.get_cell_count();
    using Matrix = std::vector<std::vector<double>>;
    Matrix poisson(n + 1, std::vector<double>(n + 1));
    Matrix kkt(n + 1, std::vector<double>(n + 1));
    CellField basis(n), kb, kkb, old(n), older(n), forcing(n), correction(n), old_k;
    for (std::size_t j = 0; j < n; ++j) {
        basis[j] = 1;
        grid.K_h(basis, kb);
        for (std::size_t i = 0; i < n; ++i)
            poisson[i][j] = kb[i];
        poisson[j][n] = poisson[n][j] = 1;
        basis[j] = 0;
        old[j] = std::sin(0.7 * j);
        older[j] = std::cos(0.31 * j);
        forcing[j] = std::sin(0.47 * j);
        correction[j] = 0.2 + std::cos(0.9 * j);
    }
    const double old_mean = grid.cell_mean(old), older_mean = grid.cell_mean(older);
    const double source_mean = grid.cell_mean(forcing);
    for (std::size_t i = 0; i < n; ++i) {
        old[i] = config.mean + 0.03 * (old[i] - old_mean);
        older[i] = config.mean + 0.03 * (older[i] - older_mean);
        forcing[i] = 0.01 * (forcing[i] - source_mean);
    }
    const double s = config.effective_dt();
    const double eta = config.stabilization_sigma * config.pfc_epsilon * config.pfc_epsilon * s;
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<double> rhs(n + 1, 0);
        for (std::size_t i = 0; i < n; ++i)
            rhs[i] = (i == j ? 1.0 : 0.0) - 1.0 / n;
        const auto inverse_column = dense_solve(poisson, rhs);
        basis[j] = 1;
        grid.K_h(basis, kb);
        grid.K_h(kb, kkb);
        for (std::size_t i = 0; i < n; ++i)
            kkt[i][j] = 1.5 / s * inverse_column[i] + basis[i] - 2 * kb[i] + kkb[i] + eta * kb[i] +
                        config.rho * basis[i];
        kkt[j][n] = kkt[n][j] = 1;
        basis[j] = 0;
    }
    std::vector<double> known(n + 1, 0);
    for (std::size_t i = 0; i < n; ++i)
        known[i] =
            (2 * old[i] - 0.5 * older[i] - 1.5 * config.mean) / s + forcing[i] / config.mobility;
    const auto inverse_known = dense_solve(poisson, known);
    grid.K_h(old, old_k);
    for (std::size_t i = 0; i < n; ++i)
        known[i] = inverse_known[i] + config.pfc_epsilon * (2 * old[i] - older[i]) +
                   eta * old_k[i] + correction[i];
    known[n] = n * config.mean;
    const auto reference = dense_solve(kkt, known);
    StepTarget target(grid, config);
    target.assemble(old, &forcing, &older);
    CellField actual;
    FourierField spectrum;
    target.solve_admm(correction, actual, spectrum);
    CellField expected(reference.begin(), reference.begin() + n);
    require(difference(grid, actual, expected) < 1e-10,
            "FFT solve differs from independent dense KKT.");
}

int main() {
    try {
        configure_parallelism(2);
        test_prox();
        test_dense_kkt();
        test_operators_and_target();
        test_operators_and_target(true);
        test_solvers();
        test_solvers(true);
        test_parallel_kernels();
        test_length_150_fft();
        const double coarse = manufactured_error(0.05);
        const double medium = manufactured_error(0.025);
        const double fine = manufactured_error(0.0125);
        std::cout << "BE temporal error ratios=" << coarse / medium << ", " << medium / fine
                  << '\n';
        require(medium / fine > 1.8 && medium / fine < 2.2,
                "BE temporal order check failed in the refined sequence.");
        const double bdf_coarse = manufactured_error(0.05, true);
        const double bdf_medium = manufactured_error(0.025, true);
        const double bdf_fine = manufactured_error(0.0125, true);
        const double bdf_tight = manufactured_error(0.0125, true, 0.1);
        std::cout << "BDF2 errors=" << bdf_coarse << ", " << bdf_medium << ", " << bdf_fine
                  << "; ratios=" << bdf_coarse / bdf_medium << ", " << bdf_medium / bdf_fine
                  << "; tightened=" << bdf_tight << '\n';
        require(bdf_medium / bdf_fine > 3.5 && bdf_medium / bdf_fine < 4.5,
                "BDF2 temporal order failed.");
        require(std::abs(bdf_fine - bdf_tight) < 0.01 * bdf_fine,
                "Inner tolerance contaminates time accuracy.");
        std::cout << "PFC 3D BE startup and BDF2 checks passed.\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
