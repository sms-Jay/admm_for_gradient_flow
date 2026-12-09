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
      alternate_qhat(kappa.size()), alternate_denominator(kappa.size()), old_u(kappa.size()),
      older_u(kappa.size()), old_ku(kappa.size()), source(kappa.size()), laplacian(kappa.size()),
      chemical(kappa.size()), scratch(kappa.size()), residual_buffer(kappa.size()),
      frozen_rhs(kappa.size()), b_hat(kappa.size()), old_hat(kappa.size()),
      source_hat(kappa.size()), work_hat(kappa.size()), older_hat(kappa.size()),
      previous_increment_hat(kappa.size()) {
    const double pi = std::acos(-1.0);
    const double hx = grid.get_lx() / grid.get_nx();
    const double hy = grid.get_ly() / grid.get_ny();
    const double hz = grid.get_lz() / grid.get_nz();
    const double factor_x = 4 / (hx * hx);
    const double factor_y = 4 / (hy * hy);
    const double factor_z = 4 / (hz * hz);
    const double s = config.effective_dt();
    const double stabilization =
        config.stabilization_sigma * config.pfc_epsilon * config.pfc_epsilon * s;
    for (int i = 0; i < grid.get_nx(); ++i) {
        for (int j = 0; j < grid.get_ny(); ++j) {
            for (int k = 0; k < grid.get_nz(); ++k) {
                const auto index = grid.idx_center(i, j, k);
                const double x = std::sin(pi * std::min(i, grid.get_nx() - i) / grid.get_nx());
                const double y = std::sin(pi * std::min(j, grid.get_ny() - j) / grid.get_ny());
                const double z = std::sin(pi * std::min(k, grid.get_nz() - k) / grid.get_nz());
                const double symbol = factor_x * x * x + factor_y * y * y + factor_z * z * z;
                kappa[index] = symbol;
                qhat[index] = symbol > 0 ? 1 / (s * symbol) + (1 - symbol) * (1 - symbol) : 0;
                const double denominator =
                    1 + s * symbol * ((1 - symbol) * (1 - symbol) + config.rho);
                if (!std::isfinite(qhat[index]) || !std::isfinite(denominator))
                    throw std::overflow_error("PFC three-dimensional Fourier symbol overflow.");
                inverse_denominator[index] = 1 / denominator;
                alternate_qhat[index] =
                    symbol > 0
                        ? 1.5 / (s * symbol) + (1 - symbol) * (1 - symbol) + stabilization * symbol
                        : 0;
                const double bdf_denominator =
                    1.5 + s * symbol *
                              ((1 - symbol) * (1 - symbol) + stabilization * symbol + config.rho);
                if (!std::isfinite(alternate_qhat[index]) || !std::isfinite(bdf_denominator))
                    throw std::overflow_error("PFC BDF2 Fourier symbol overflow.");
                alternate_denominator[index] = 1 / bdf_denominator;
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

void StepTarget::assemble(const CellField &previous, const CellField *forcing,
                          const CellField *older) {
    const bool reuse_older_transform = prepared && older && *older == old_u;
    prepared = false;
    if (previous.size() != old_u.size())
        throw std::invalid_argument("PFC previous field size mismatch.");
    old_u = previous;
    const bool next_bdf2 = older != nullptr;
    if (next_bdf2 != bdf2) {
        qhat.swap(alternate_qhat);
        inverse_denominator.swap(alternate_denominator);
    }
    bdf2 = next_bdf2;
    time_weight = bdf2 ? 1.5 : 1;
    eta = bdf2 ? config.stabilization_sigma * config.pfc_epsilon * config.pfc_epsilon *
                     config.effective_dt()
               : 0;
    if (older) {
        if (older->size() != old_u.size() ||
            std::abs(grid.cell_mean(*older) - target_mean) > config.mass_tolerance)
            throw std::invalid_argument("BDF2 older history size or mass mismatch.");
        older_u = *older;
    } else {
        older_u = old_u;
    }
    for (std::size_t i = 0; i < old_u.size(); ++i)
        if (!std::isfinite(old_u[i]) || !std::isfinite(older_u[i]))
            throw std::invalid_argument("PFC history must be finite.");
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
    if (bdf2 && reuse_older_transform)
        older_hat = old_hat;
    fft.forward(old_u, old_hat);
    if (bdf2 && !reuse_older_transform)
        fft.forward(older_u, older_hat);
    std::fill(source_hat.begin(), source_hat.end(), Complex{});
    if (forcing)
        fft.forward(source, source_hat);
    const double s = config.effective_dt();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 1; i < kappa.size(); ++i) {
        const double k = kappa[i];
        const Complex history = bdf2 ? 2.0 * old_hat[i] - 0.5 * older_hat[i] : old_hat[i];
        const Complex extrapolated = bdf2 ? 2.0 * old_hat[i] - older_hat[i] : old_hat[i];
        frozen_rhs[i] = history + s * config.pfc_epsilon * k * extrapolated +
                        s * eta * k * k * old_hat[i] + config.tau * source_hat[i];
        b_hat[i] = frozen_rhs[i] / (s * k);
        previous_increment_hat[i] = bdf2 ? old_hat[i] - older_hat[i] : Complex{};
    }
    b_hat[0] = source_hat[0] = previous_increment_hat[0] = 0;
    frozen_rhs[0] = time_weight * static_cast<double>(kappa.size()) * target_mean;
    old_energy = energy(old_u);
    old_ku = laplacian; // Reuse the stencil already evaluated by energy().
    long double correction = 0;
    if (bdf2)
        for (std::size_t i = 1; i < kappa.size(); ++i)
            correction += (1 / (4 * s * kappa[i]) + config.pfc_epsilon / 2) *
                          std::norm(previous_increment_hat[i]);
    old_modified_energy =
        old_energy + static_cast<double>(grid.get_cell_volume() * correction / kappa.size());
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

void StepTarget::residual(const CellField &u, const FourierField &uhat, CellField &result) {
    // Use the iterate's canonical Fourier coefficients, as in the 2D driver.
    // Form the original gradient before inversion to avoid a stiff round trip.
    for (std::size_t i = 0; i < u.size(); ++i)
        scratch[i] = u[i] * u[i] * u[i];
    fft.forward(scratch, work_hat);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 1; i < u.size(); ++i)
        work_hat[i] += qhat[i] * uhat[i] - b_hat[i];
    work_hat[0] = 0;
    fft.inverse(work_hat, result);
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
        chemical[i] += u[i] - 2 * laplacian[i] + u[i] * u[i] * u[i] -
                       config.pfc_epsilon * (bdf2 ? 2 * old_u[i] - older_u[i] : old_u[i]) +
                       eta * (laplacian[i] - old_ku[i]);
    grid.K_h(chemical, result);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < u.size(); ++i)
        result[i] = (time_weight * (u[i] - old_u[i]) - (bdf2 ? 0.5 * (old_u[i] - older_u[i]) : 0)) /
                        config.tau +
                    config.mobility * result[i] - source[i];
}

bool StepTarget::verify(const CellField &u, double tolerance, StepDiagnostics &diagnostics,
                        const FourierField *uhat) {
    const auto start = std::chrono::steady_clock::now();
    if (uhat)
        residual(u, *uhat, residual_buffer);
    else
        residual(u, residual_buffer);
    diagnostics.opt_norm = grid.cell_l2_norm(residual_buffer);
    diagnostics.mass_error = std::abs(grid.cell_mean(u) - target_mean);
    physical_residual(u, scratch); // Independent physical-space stencil evaluation.
    diagnostics.phys_norm = grid.cell_l2_norm(scratch);
    diagnostics.energy = energy(u);
    for (std::size_t i = 0; i < u.size(); ++i)
        scratch[i] = u[i] - old_u[i];
    const double error_work = grid.cell_inner_product(residual_buffer, scratch);
    fft.forward(scratch, work_hat);
    const double s = config.effective_dt();
    long double increment_energy = 0, dissipated = 0, source_work = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : increment_energy, dissipated, source_work)
#endif
    for (std::size_t i = 1; i < kappa.size(); ++i) {
        const double k = kappa[i];
        const double a2 = std::norm(work_hat[i]);
        increment_energy += (1 / (4 * s * k) + config.pfc_epsilon / 2) * a2;
        dissipated += a2 / (s * k);
        if (bdf2) {
            const double difference2 = std::norm(work_hat[i] - previous_increment_hat[i]);
            dissipated += (eta * k - config.pfc_epsilon / 2) * a2 +
                          (1 / (4 * s * k) + config.pfc_epsilon / 2) * difference2;
        }
        source_work += std::real(std::conj(source_hat[i]) * work_hat[i]) / (config.mobility * k);
    }
    const double parseval = grid.get_cell_volume() / static_cast<double>(kappa.size());
    source_work *= parseval;
    const double dissipation = static_cast<double>(parseval * dissipated);
    diagnostics.time_order = bdf2 ? 2 : 1;
    diagnostics.modified_energy =
        diagnostics.energy + static_cast<double>(parseval * increment_energy);
    const double previous_energy = bdf2 ? old_modified_energy : old_energy;
    const double current_energy = bdf2 ? diagnostics.modified_energy : diagnostics.energy;
    diagnostics.certificate = current_energy - previous_energy + dissipation - error_work -
                              static_cast<double>(source_work);
    const double roundoff =
        2048 * std::numeric_limits<double>::epsilon() *
        (1 + std::abs(previous_energy) + std::abs(current_energy) + std::abs(dissipation) +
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
