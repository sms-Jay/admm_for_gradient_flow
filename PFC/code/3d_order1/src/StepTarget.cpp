#include "StepTarget.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace mbe::pfc {

StepTarget::StepTarget(const Grid &mesh, const Config &parameters)
    : grid(mesh), config(parameters), fft(grid),
      threads(parallel_thread_count(grid.get_cell_count())), target_mean(config.mean),
      kappa(grid.get_cell_count()), qhat(kappa.size()), inverse_denominator(kappa.size()),
      old_u(kappa.size()), source(kappa.size()), laplacian(kappa.size()), chemical(kappa.size()),
      scratch(kappa.size()), residual_buffer(kappa.size()), frozen_rhs(kappa.size()),
      b_hat(kappa.size()), old_hat(kappa.size()), source_hat(kappa.size()), work_hat(kappa.size()) {
    const double pi = std::acos(-1.0);
    const double factor = 4 / grid.get_h2();
    const double s = config.effective_dt();
    for (int i = 0; i < grid.get_nx(); ++i) {
        for (int j = 0; j < grid.get_ny(); ++j) {
            for (int k = 0; k < grid.get_nz(); ++k) {
                const auto index = grid.idx_center(i, j, k);
                const double x = std::sin(pi * std::min(i, grid.get_nx() - i) / grid.get_nx());
                const double y = std::sin(pi * std::min(j, grid.get_ny() - j) / grid.get_ny());
                const double z = std::sin(pi * std::min(k, grid.get_nz() - k) / grid.get_nz());
                const double symbol = factor * (x * x + y * y + z * z);
                kappa[index] = symbol;
                qhat[index] = symbol > 0 ? 1 / (s * symbol) + (1 - symbol) * (1 - symbol) : 0;
                const double denominator =
                    1 + s * symbol * ((1 - symbol) * (1 - symbol) + config.rho);
                if (!std::isfinite(qhat[index]) || !std::isfinite(denominator))
                    throw std::overflow_error("PFC three-dimensional Fourier symbol overflow.");
                inverse_denominator[index] = 1 / denominator;
            }
        }
    }
}

void StepTarget::project_zero_mean(CellField &values) const {
    const double mean = grid.cell_mean(values);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < values.size(); ++i)
        values[i] -= mean;
}

void StepTarget::assemble(const CellField &previous, const CellField *forcing) {
    prepared = false;
    if (previous.size() != old_u.size())
        throw std::invalid_argument("PFC previous field size mismatch.");
    old_u = previous;
    if (std::abs(grid.cell_mean(old_u) - target_mean) > config.mass_tolerance)
        throw std::runtime_error("PFC history does not have the prescribed mass.");
    std::fill(source.begin(), source.end(), 0);
    if (forcing) {
        if (forcing->size() != source.size())
            throw std::invalid_argument("PFC source field size mismatch.");
        source = *forcing;
        if (std::abs(grid.cell_mean(source)) > config.mass_tolerance)
            throw std::invalid_argument("PFC source must have zero mean.");
    }
    fft.forward(old_u, old_hat);
    std::fill(source_hat.begin(), source_hat.end(), Complex{});
    if (forcing)
        fft.forward(source, source_hat);
    const double s = config.effective_dt();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 1; i < kappa.size(); ++i) {
        const double k = kappa[i];
        frozen_rhs[i] = (1 + s * config.pfc_epsilon * k) * old_hat[i] + config.tau * source_hat[i];
        b_hat[i] =
            (1 / (s * k) + config.pfc_epsilon) * old_hat[i] + source_hat[i] / (config.mobility * k);
    }
    b_hat[0] = frozen_rhs[0] = source_hat[0] = 0;
    old_energy = energy(old_u);
    prepared = true;
}

void StepTarget::solve_admm(const CellField &correction, CellField &u, FourierField &uhat) {
    if (!prepared)
        throw std::logic_error("Assemble the PFC target before solving.");
    fft.forward(correction, uhat);
    const double s = config.effective_dt();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 1; i < kappa.size(); ++i)
        uhat[i] = (frozen_rhs[i] + s * kappa[i] * uhat[i]) * inverse_denominator[i];
    uhat[0] = static_cast<double>(kappa.size()) * target_mean;
    fft.inverse(uhat, u);
}

void StepTarget::solve_psd(const CellField &residual, double gamma, CellField &direction,
                           FourierField &direction_hat) {
    fft.forward(residual, direction_hat);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 1; i < kappa.size(); ++i)
        direction_hat[i] *= -1 / (qhat[i] + gamma);
    direction_hat[0] = 0;
    fft.inverse(direction_hat, direction);
}

void StepTarget::linear_gradient(const CellField &u, CellField &result) {
    if (!prepared)
        throw std::logic_error("Assemble the PFC target before evaluating it.");
    fft.forward(u, work_hat);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 1; i < kappa.size(); ++i)
        work_hat[i] = qhat[i] * work_hat[i] - b_hat[i];
    work_hat[0] = 0;
    fft.inverse(work_hat, result);
}

void StepTarget::residual(const CellField &u, CellField &result) {
    linear_gradient(u, result);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < u.size(); ++i)
        result[i] += u[i] * u[i] * u[i];
    project_zero_mean(result);
}

void StepTarget::apply_Q(const CellField &values, CellField &result) {
    fft.forward(values, work_hat);
    for (std::size_t i = 0; i < kappa.size(); ++i)
        work_hat[i] *= qhat[i];
    fft.inverse(work_hat, result);
}

void StepTarget::apply_poisson_inverse(const CellField &values, CellField &result) {
    fft.forward(values, work_hat);
    work_hat[0] = 0;
    for (std::size_t i = 1; i < kappa.size(); ++i)
        work_hat[i] /= kappa[i];
    fft.inverse(work_hat, result);
}

double StepTarget::quadratic_form(const FourierField &direction_hat) const {
    long double sum = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : sum)
#endif
    for (std::size_t i = 1; i < kappa.size(); ++i) {
        const auto z = direction_hat[i];
        sum += qhat[i] * (static_cast<long double>(z.real()) * z.real() +
                          static_cast<long double>(z.imag()) * z.imag());
    }
    return static_cast<double>(grid.get_cell_volume() * sum / kappa.size());
}

double StepTarget::negative_norm_squared(const CellField &values) {
    fft.forward(values, work_hat);
    long double sum = 0;
    for (std::size_t i = 1; i < kappa.size(); ++i)
        sum += static_cast<long double>(std::norm(work_hat[i])) / kappa[i];
    return static_cast<double>(grid.get_cell_volume() * sum / kappa.size());
}

double StepTarget::energy(const CellField &u) {
    grid.K_h(u, laplacian);
    long double sum = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : sum)
#endif
    for (std::size_t i = 0; i < u.size(); ++i) {
        const long double value = u[i];
        const long double square = value * value;
        const long double shifted = value - laplacian[i];
        sum +=
            0.5L * shifted * shifted + 0.25L * square * square - 0.5L * config.pfc_epsilon * square;
    }
    return static_cast<double>(grid.get_cell_volume() * sum);
}

double StepTarget::objective(const CellField &u) {
    if (!prepared)
        throw std::logic_error("Assemble the PFC target before evaluating it.");
    // Evaluate the same quadratic objective on the fixed-mass affine space.
    fft.forward(u, work_hat);
    long double quadratic = 0;
    for (std::size_t i = 1; i < kappa.size(); ++i)
        quadratic +=
            0.5L * qhat[i] * std::norm(work_hat[i]) - std::real(std::conj(b_hat[i]) * work_hat[i]);
    long double quartic = 0;
    for (double value : u) {
        const long double square = static_cast<long double>(value) * value;
        quartic += 0.25L * square * square;
    }
    return static_cast<double>(grid.get_cell_volume() * (quadratic / kappa.size() + quartic));
}

void StepTarget::physical_residual(const CellField &u, CellField &result) {
    grid.K_h(u, laplacian);
    grid.K_h(laplacian, chemical);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < u.size(); ++i)
        chemical[i] += u[i] - 2 * laplacian[i] + u[i] * u[i] * u[i] - config.pfc_epsilon * old_u[i];
    grid.K_h(chemical, result);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < u.size(); ++i)
        result[i] = (u[i] - old_u[i]) / config.tau + config.mobility * result[i] - source[i];
}

bool StepTarget::verify(const CellField &u, double tolerance, StepDiagnostics &diagnostics) {
    const auto start = std::chrono::steady_clock::now();
    residual(u, residual_buffer); // Fresh transform: no cached iterate or multiplier.
    diagnostics.opt_norm = grid.cell_l2_norm(residual_buffer);
    diagnostics.mass_error = std::abs(grid.cell_mean(u) - target_mean);
    physical_residual(u, scratch); // Independent physical-space stencil evaluation.
    diagnostics.phys_norm = grid.cell_l2_norm(scratch);
    diagnostics.energy = energy(u);
    for (std::size_t i = 0; i < u.size(); ++i)
        scratch[i] = u[i] - old_u[i];
    const double error_work = grid.cell_inner_product(residual_buffer, scratch);
    const double dissipation = negative_norm_squared(scratch) / config.effective_dt();
    // work_hat now contains the transform of the actual time increment.
    long double source_work = 0;
    for (std::size_t i = 1; i < kappa.size(); ++i)
        source_work +=
            std::real(std::conj(source_hat[i]) * work_hat[i]) / (config.mobility * kappa[i]);
    source_work *= grid.get_cell_volume() / static_cast<double>(kappa.size());
    diagnostics.certificate = diagnostics.energy - old_energy + dissipation - error_work -
                              static_cast<double>(source_work);
    const double roundoff = 2048 * std::numeric_limits<double>::epsilon() *
                            (1 + std::abs(old_energy) + std::abs(diagnostics.energy) + dissipation +
                             std::abs(error_work) + std::abs(static_cast<double>(source_work)));
    diagnostics.accepted =
        std::isfinite(diagnostics.opt_norm) && std::isfinite(diagnostics.phys_norm) &&
        std::isfinite(diagnostics.certificate) && diagnostics.opt_norm <= tolerance &&
        diagnostics.mass_error <= config.mass_tolerance && diagnostics.certificate <= roundoff;
    diagnostics.verification_seconds +=
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return diagnostics.accepted;
}
} // namespace mbe::pfc
