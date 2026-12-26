#include "BDF2Solver.h"
#include "NonlinearSolver.h"
#include "Parallel.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace mbe {
namespace {

constexpr std::size_t components = 2 * MBE_SPATIAL_DIM;
using Clock = std::chrono::steady_clock;

double volume(const Grid& grid) {
#if MBE_SPATIAL_DIM == 2
    return grid.get_cell_area();
#else
    return grid.get_cell_volume();
#endif
}

double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

void check_field(const CellField& field, std::size_t count) {
    if (field.size() != count)
        throw std::invalid_argument("BDF2: field has the wrong size.");
    for (double value : field)
        if (!std::isfinite(value))
            throw std::invalid_argument("BDF2: field contains a nonfinite value.");
}

double norm(const Grid& grid, const CellField& field) {
    return grid.cell_l2_norm(field);
}

double lifted_norm(const Grid& grid, const LiftedField& field) {
    return grid.lifted_l2_norm(field);
}

double positive_root(long double c0, long double c1, long double c2, long double c3) {
    if (c0 >= 0)
        return 0;
    long double lo = 0, hi = 1;
    auto derivative = [&](long double a) { return c0 + a * (c1 + a * (c2 + a * c3)); };
    for (int k = 0; k < 80 && derivative(hi) < 0; ++k)
        hi *= 2;
    if (!std::isfinite(hi) || derivative(hi) < 0)
        throw std::runtime_error("BDF2 PSD line search failed to bracket a root.");
    for (int k = 0; k < 80; ++k) {
        const long double mid = (lo + hi) / 2;
        if (derivative(mid) < 0)
            lo = mid;
        else
            hi = mid;
    }
    return static_cast<double>((lo + hi) / 2);
}

} // namespace

TimeStepTarget::TimeStepTarget(const Grid& grid, const BDF2Config& config)
    : grid(grid), config(config), effective_step(config.effective_dt()),
      time_coefficient(1.5 / effective_step),
      fourth_order_coefficient(config.epsilon * config.epsilon +
                               config.stabilization_sigma * config.explicit_slope_coefficient() *
                                   config.explicit_slope_coefficient() * effective_step),
      scaled_rhs(grid.make_cell_field()), extrapolated(grid.make_cell_field()),
      K_extrapolated(grid.make_cell_field()), Ku(grid.make_cell_field()),
      KKu(grid.make_cell_field()), nonlinear(grid.make_cell_field()),
      slope_force(grid.make_lifted_field()) {}

void TimeStepTarget::assemble(const CellField& newer,
                              const CellField& older,
                              const CellField* forcing) {
    const auto count = grid.get_cell_count();
    check_field(newer, count);
    check_field(older, count);
    if (forcing)
        check_field(*forcing, count);
    u_n = &newer;
    u_nm1 = &older;
    source = forcing;
    grid.K_h(newer, Ku);
    grid.K_h(Ku, KKu);
    for (std::size_t i = 0; i < count; ++i)
        extrapolated[i] = 2.0 * newer[i] - older[i];
    grid.K_h(extrapolated, K_extrapolated);
    const double c = config.explicit_slope_coefficient();
    const double s = effective_step;
    const double stabilization = config.stabilization_sigma * c * c * s * s;
    [[maybe_unused]] const int threads = parallel_thread_count(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < count; ++i)
        scaled_rhs[i] = 2.0 * newer[i] - 0.5 * older[i] + s * c * K_extrapolated[i] +
                        stabilization * KKu[i] + (forcing ? config.tau * (*forcing)[i] : 0.0);
    rhs_magnitude = norm(grid, scaled_rhs);
    old_modified_energy = modified_energy(newer, older);
}

void TimeStepTarget::residual(const CellField& u, const LiftedField& Bu, CellField& result) const {
    if (!u_n)
        throw std::logic_error("BDF2 target is not assembled.");
    grid.K_h(u, Ku);
    grid.K_h(Ku, KKu);
    NonlinearSolver::convex_gradient(Bu, config.model, config.beta, slope_force);
    grid.Bstar_h(slope_force, nonlinear);
    result.resize(u.size());
    [[maybe_unused]] const int threads = parallel_thread_count(u.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < u.size(); ++i)
        result[i] = 1.5 * u[i] +
                    effective_step * (fourth_order_coefficient * KKu[i] + nonlinear[i]) -
                    scaled_rhs[i];
}

double TimeStepTarget::energy(const CellField& u) const {
    grid.K_h(u, Ku);
    const auto B = grid.B_h(u);
    return energy_from_cached_K(B);
}

double TimeStepTarget::energy_from_cached_K(const LiftedField& B) const {
    long double density = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(Ku.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : density)
#endif
    for (std::size_t i = 0; i < Ku.size(); ++i) {
        long double q = 0;
        for (std::size_t j = 0; j < components; ++j)
            q += static_cast<long double>(B[j][i]) * B[j][i];
        density += 0.5L * config.epsilon * config.epsilon * Ku[i] * Ku[i] +
                   NonlinearSolver::physical_slope_density(q, config.model);
    }
    return static_cast<double>(volume(grid) * density);
}

double TimeStepTarget::objective(const CellField& u) const {
    const auto K = grid.K_h(u);
    const auto B = grid.B_h(u);
    long double density = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(u.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : density)
#endif
    for (std::size_t i = 0; i < u.size(); ++i) {
        long double q = 0;
        for (std::size_t j = 0; j < components; ++j)
            q += static_cast<long double>(B[j][i]) * B[j][i];
        density += 0.5L * time_coefficient * u[i] * u[i] +
                   0.5L * fourth_order_coefficient * K[i] * K[i] -
                   scaled_rhs[i] * u[i] / effective_step +
                   NonlinearSolver::convex_slope_density(q, config.model, config.beta);
    }
    return static_cast<double>(volume(grid) * density);
}

double TimeStepTarget::modified_energy(const CellField& u, const CellField& older) const {
    return modified_energy(u, older, energy(u));
}

double TimeStepTarget::modified_energy(const CellField& u,
                                       const CellField& older,
                                       double physical_energy) const {
    CellField difference(u.size());
    for (std::size_t i = 0; i < u.size(); ++i)
        difference[i] = u[i] - older[i];
    const auto B = grid.B_h(difference);
    return physical_energy +
           grid.cell_inner_product(difference, difference) / (4.0 * effective_step) +
           0.5 * config.explicit_slope_coefficient() * grid.lifted_inner_product(B, B);
}

double TimeStepTarget::certificate(const CellField& u,
                                   const CellField& scaled_residual,
                                   double new_modified_energy) const {
    const auto count = u.size();
    CellField a(count), b(count), a_minus_b(count);
    for (std::size_t i = 0; i < count; ++i) {
        a[i] = u[i] - (*u_n)[i];
        b[i] = (*u_n)[i] - (*u_nm1)[i];
        a_minus_b[i] = a[i] - b[i];
    }
    const auto Ka = grid.K_h(a);
    const auto Ba = grid.B_h(a);
    const auto Bab = grid.B_h(a_minus_b);
    const double c = config.explicit_slope_coefficient();
    const double s = effective_step;
    const double dissipation =
        grid.cell_inner_product(a, a) / s +
        config.stabilization_sigma * c * c * s * grid.cell_inner_product(Ka, Ka) -
        0.5 * c * grid.lifted_inner_product(Ba, Ba) +
        grid.cell_inner_product(a_minus_b, a_minus_b) / (4.0 * s) +
        0.5 * c * grid.lifted_inner_product(Bab, Bab);
    const double forcing_work =
        source ? grid.cell_inner_product(*source, a) / config.mobility : 0.0;
    return new_modified_energy - old_modified_energy + dissipation -
           grid.cell_inner_product(scaled_residual, a) / s - forcing_work;
}

double TimeStepTarget::rhs_norm() const {
    return rhs_magnitude;
}

BDF2Solver::BDF2Solver(const Grid& grid, const BDF2Config& config, BDF2Method method)
    : grid(grid), config(config), method(method), frozen_target(grid, config),
      fft(grid,
          2.0 * config.effective_dt() / 3.0,
          std::sqrt(config.epsilon * config.epsilon +
                    config.stabilization_sigma * config.explicit_slope_coefficient() *
                        config.explicit_slope_coefficient() * config.effective_dt()),
          method == BDF2Method::psd ? (config.is_nss() ? config.beta : 1.0) : config.rho),
      residual(grid.make_cell_field()), direction(grid.make_cell_field()),
      K_direction(grid.make_cell_field()), linear_rhs(grid.make_cell_field()),
      trial(grid.make_cell_field()), Bu(grid.make_lifted_field()),
      Bu_trial(grid.make_lifted_field()), B_direction(grid.make_lifted_field()),
      v(grid.make_lifted_field()), lambda(grid.make_lifted_field()),
      force(grid.make_lifted_field()),
      nss_search(config.is_nss() ? std::make_unique<NSSLineSearch>(grid) : nullptr) {
    if (method == BDF2Method::padmm || method == BDF2Method::secadmm) {
        shifted = std::make_unique<Shifted>(grid.get_cell_count(),
            parallel_thread_count(grid.get_cell_count()), config.is_nss(), config.beta);
        shifted->setup(grid, frozen_target.a0(), frozen_target.a4(), config.rho,
                       method == BDF2Method::padmm ? "PADMM" : "SECADMM");
    }
    if (!std::isfinite(config.stabilization_sigma) || config.stabilization_sigma < 1.0 / 16.0)
        throw std::invalid_argument("BDF2 requires stabilization_sigma >= 1/16.");
}

BDF2Diagnostics BDF2Solver::evaluate(const CellField& u, int iteration, bool force_full) {
    if (!shifted) grid.B_h(u, Bu_trial);
    const auto& slope = shifted ? Bu : Bu_trial;
    frozen_target.residual(u, slope, residual);
    BDF2Diagnostics d;
    d.iterations = iteration;
    d.pde_scaled_norm = norm(grid, residual);
    d.pde_tolerance =
        config.pde_atol + config.pde_rtol * std::max(1.5 * norm(grid, u), frozen_target.rhs_norm());
    if (!force_full && d.pde_scaled_norm > d.pde_tolerance)
        return d;
    d.energy = frozen_target.energy_from_cached_K(slope);
    d.modified_energy = frozen_target.modified_energy(u, frozen_target.previous(), d.energy);
    d.certificate_defect = frozen_target.certificate(u, residual, d.modified_energy);
    const double roundoff = config.energy_roundoff_factor * std::numeric_limits<double>::epsilon() *
                            std::max({1.0, std::abs(d.energy), std::abs(d.modified_energy)});
    d.accepted = d.pde_scaled_norm <= d.pde_tolerance && d.certificate_defect <= roundoff;
    return d;
}

double BDF2Solver::search_admm(const CellField& current,
                               const CellField& next,
                               const LiftedField& current_slope,
                               const LiftedField& next_slope) {
    for (std::size_t i = 0; i < current.size(); ++i)
        direction[i] = next[i] - current[i];
    grid.K_h(direction, K_direction);
    long double c0 = 0, c1 = 0, c2 = 0, c3 = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(current.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : c0, c1, c2, c3)
#endif
    for (std::size_t i = 0; i < current.size(); ++i) {
        long double a = 0, b = 0, g = 0;
        for (std::size_t j = 0; j < components; ++j) {
            const long double p = current_slope[j][i];
            const long double z = next_slope[j][i] - p;
            B_direction[j][i] = static_cast<double>(z);
            a += p * p;
            b += p * z;
            g += z * z;
            c0 -= static_cast<long double>(lambda[j][i]) * z;
        }
        c1 += frozen_target.a0() * static_cast<long double>(direction[i]) * direction[i] +
              frozen_target.a4() * static_cast<long double>(K_direction[i]) * K_direction[i];
        if (!config.is_nss()) {
            c0 += a * b;
            c1 += a * g + 2 * b * b;
            c2 += 3 * b * g;
            c3 += g * g;
        }
    }
    if (config.is_nss()) {
        nss_search->prepare(current_slope, B_direction, c0, c1, config.beta);
        return nss_search->restricted_step(config.line_search_min, config.line_search_max).step;
    }
    return choose_admm_j_step({c0, c1, c2, c3}, config.line_search_min, config.line_search_max)
        .step;
}

double BDF2Solver::search_psd() {
    grid.K_h(direction, K_direction);
    grid.B_h(direction, B_direction);
    const double s = frozen_target.s();
    long double c0 = 0, c1 = 0, c2 = 0, c3 = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(direction.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : c0, c1, c2, c3)
#endif
    for (std::size_t i = 0; i < direction.size(); ++i) {
        long double a = 0, b = 0, g = 0;
        for (std::size_t j = 0; j < components; ++j) {
            const long double p = Bu_trial[j][i], z = B_direction[j][i];
            a += p * p;
            b += p * z;
            g += z * z;
        }
        c0 += static_cast<long double>(residual[i]) * direction[i];
        c1 += 1.5L * static_cast<long double>(direction[i]) * direction[i] +
              s * frozen_target.a4() * static_cast<long double>(K_direction[i]) * K_direction[i];
        if (!config.is_nss()) {
            c1 += s * (a * g + 2 * b * b);
            c2 += 3 * s * b * g;
            c3 += s * g * g;
        }
    }
    if (config.is_nss()) {
        NonlinearSolver::convex_gradient(Bu_trial, config.model, config.beta, force);
        grid.Bstar_h(force, linear_rhs);
        long double linear = 0, quadratic = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) \
    reduction(+ : linear, quadratic)
#endif
        for (std::size_t i = 0; i < direction.size(); ++i) {
            linear += (static_cast<long double>(residual[i]) / s - linear_rhs[i]) * direction[i];
            quadratic +=
                frozen_target.a0() * static_cast<long double>(direction[i]) * direction[i] +
                frozen_target.a4() * static_cast<long double>(K_direction[i]) * K_direction[i];
        }
        nss_search->prepare(Bu_trial, B_direction, linear, quadratic, config.beta);
        return nss_search->positive_step().step;
    }
    return positive_root(c0, c1, c2, c3);
}

BDF2Diagnostics BDF2Solver::solve_admm(CellField& candidate, const BDF2SolveOptions& options) {
    grid.B_h(candidate, Bu);
    if (!has_warm_start || !config.warm_start || options.initial_guess)
        NonlinearSolver::convex_gradient(Bu, config.model, config.beta, lambda);
    has_warm_start = false;
    if (options.observer) {
        auto initial = evaluate(candidate, 0);
        initial.accepted = false;
        options.observer(0, candidate, initial);
    }
    [[maybe_unused]] const int threads = parallel_thread_count(candidate.size());
    for (int iteration = 1; iteration <= config.max_admm_iter; ++iteration) {
        NonlinearSolver::proximal_from_gradient(
            Bu, lambda, config.rho, v, config.model, config.beta);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t i = 0; i < candidate.size(); ++i)
            for (std::size_t j = 0; j < components; ++j)
                force[j][i] = config.rho * v[j][i] - lambda[j][i];
        grid.Bstar_h(force, linear_rhs);
        fft.solve(linear_rhs, trial);
        grid.B_h(trial, Bu_trial);
        double alpha = 1.0;
        if (method == BDF2Method::admm_search && iteration > 1)
            alpha = search_admm(candidate, trial, Bu, Bu_trial);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t i = 0; i < candidate.size(); ++i) {
            if (alpha != 1.0)
                trial[i] = candidate[i] + alpha * (trial[i] - candidate[i]);
            for (std::size_t j = 0; j < components; ++j) {
                // Relax the plain multiplier increment with the same alpha.
                lambda[j][i] += alpha * config.rho * (Bu_trial[j][i] - v[j][i]);
                if (alpha != 1.0)
                    Bu_trial[j][i] = Bu[j][i] + alpha * (Bu_trial[j][i] - Bu[j][i]);
            }
        }
        const double primal = [&] {
            long double sum = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : sum)
#endif
            for (std::size_t i = 0; i < candidate.size(); ++i)
                for (std::size_t j = 0; j < components; ++j) {
                    const long double x = Bu_trial[j][i] - v[j][i];
                    sum += x * x;
                }
            return std::sqrt(static_cast<double>(volume(grid) * sum));
        }();
        NonlinearSolver::convex_gradient(v, config.model, config.beta, force);
        long double dual_squared = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : dual_squared)
#endif
        for (std::size_t i = 0; i < candidate.size(); ++i)
            for (std::size_t j = 0; j < components; ++j) {
                const long double x = force[j][i] - lambda[j][i];
                dual_squared += x * x;
            }
        const double dual = std::sqrt(static_cast<double>(volume(grid) * dual_squared));
        const double primal_tol =
            config.admm_atol +
            config.admm_rtol * std::max(lifted_norm(grid, Bu_trial), lifted_norm(grid, v));
        const double dual_tol =
            config.admm_atol +
            config.admm_rtol * std::max(lifted_norm(grid, force), lifted_norm(grid, lambda));
        const bool split_converged = primal <= primal_tol && dual <= dual_tol;
        candidate.swap(trial);
        std::swap(Bu, Bu_trial);
        BDF2Diagnostics d;
        d.iterations = iteration;
        d.primal_norm = primal;
        d.dual_norm = dual;
        d.line_search_step = alpha;
        if (split_converged || iteration == config.max_admm_iter || options.observer) {
            auto full = evaluate(candidate, iteration);
            full.primal_norm = primal;
            full.dual_norm = dual;
            full.line_search_step = alpha;
            full.accepted = full.accepted && split_converged;
            d = full;
        }
        if (options.observer)
            options.observer(iteration, candidate, d);
        if (d.accepted || iteration == config.max_admm_iter) {
            has_warm_start = d.accepted;
            return d;
        }
    }
    throw std::logic_error("BDF2 ADMM loop was not entered.");
}

BDF2Diagnostics BDF2Solver::solve_psd(CellField& candidate, const BDF2SolveOptions& options) {
    for (int iteration = 0; iteration <= config.max_admm_iter; ++iteration) {
        auto d = evaluate(candidate,
                          iteration,
                          iteration == config.max_admm_iter || static_cast<bool>(options.observer));
        if (options.observer)
            options.observer(iteration, candidate, d);
        if (d.accepted || iteration == config.max_admm_iter)
            return d;
        fft.apply_inverse(residual, direction);
        [[maybe_unused]] const int threads = parallel_thread_count(direction.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t i = 0; i < direction.size(); ++i)
            direction[i] *= -2.0 / 3.0;
        const double alpha = search_psd();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t i = 0; i < candidate.size(); ++i)
            candidate[i] += alpha * direction[i];
    }
    throw std::logic_error("BDF2 PSD loop was not entered.");
}

BDF2Diagnostics BDF2Solver::solve_time_step(const CellField& u_n,
                                            const CellField& u_nm1,
                                            CellField& candidate,
                                            const BDF2SolveOptions& options) {
    const auto start = Clock::now();
    const auto fft_before = fft.fft_count();
    if (&candidate == &u_n || &candidate == &u_nm1)
        throw std::invalid_argument("BDF2 candidate must not alias either frozen field.");
    if (options.source == &candidate || options.initial_guess == &candidate)
        throw std::invalid_argument("BDF2 source or initial guess must not alias the output.");
    if (options.initial_guess)
        check_field(*options.initial_guess, grid.get_cell_count());
    frozen_target.assemble(u_n, u_nm1, options.source);
    if (shifted) {
        BDF2Diagnostics result;
        auto inspect = [&](int k, const secadmm::mbe::Split& split) {
            result = evaluate(candidate, k, k == config.max_admm_iter || bool(options.observer));
            result.primal_norm = split.primal;
            result.dual_norm = split.dual;
            result.accepted = result.accepted && (k == 0 || split.passed());
            if (options.observer) options.observer(k, candidate, result);
            return result.accepted;
        };
        auto prepare = [&] {
            const auto& rhs = frozen_target.rhs_scaled();
            for (std::size_t i = 0; i < rhs.size(); ++i) linear_rhs[i] = rhs[i] / 1.5;
            fft.prepare_frozen_rhs(linear_rhs);
        };
        shifted->run(grid, config, fft, u_n, &u_nm1, options.initial_guess,
                     config.warm_start && has_warm_start && !options.initial_guess,
                     prediction_history, candidate, linear_rhs, Bu, v, lambda, force,
                     B_direction, parallel_thread_count(u_n.size()), prepare, inspect);
        has_warm_start = result.accepted && result.iterations > 0;
        if (result.accepted && shifted->options.secant) prediction_history.advance(u_n, &u_nm1);
        result.seconds = seconds_since(start);
        result.fft_count = fft.fft_count() - fft_before;
        return result;
    }
    if (method != BDF2Method::psd) {
        const auto& bbar = frozen_target.rhs_scaled();
        for (std::size_t i = 0; i < bbar.size(); ++i)
            linear_rhs[i] = bbar[i] / 1.5;
        fft.prepare_frozen_rhs(linear_rhs);
    }
    candidate = options.initial_guess ? *options.initial_guess : u_n;
    auto result =
        method == BDF2Method::psd ? solve_psd(candidate, options) : solve_admm(candidate, options);
    result.seconds = seconds_since(start);
    result.fft_count = fft.fft_count() - fft_before;
    return result;
}

void BDF2Solver::import_state(const BDF2ADMMState& state) {
    for (std::size_t j = 0; j < components; ++j) {
        check_field(state.v[j], grid.get_cell_count());
        check_field(state.lambda[j], grid.get_cell_count());
    }
    v = state.v;
    lambda = state.lambda;
    has_warm_start = state.has_warm_start;
    prediction_history = state.prediction_history;
}

} // namespace mbe
