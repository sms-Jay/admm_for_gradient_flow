#pragma once

#include "SecADMMSolver.h"
#include "StepTarget.h"
#include <chrono>
#include <iomanip>
#include <ostream>

namespace mbe::pfc {

struct SecantStats {
    static constexpr double missing = std::numeric_limits<double>::quiet_NaN();
    int degree = 0, prox_calls = 0, fallback_cells = 0, clipped = 0, tiny = 0;
    std::uint64_t fft_linear = 0, fft_residual = 0, fft_verify = 0;
    double initial = missing, first = missing, last_failed = missing;
    double c = missing, Lp = missing, s_initial = missing, t = missing, s = missing;
    double setup_seconds = 0, prediction_seconds = 0, secant_seconds = 0;
    double forward_seconds = 0, inverse_seconds = 0, modes_seconds = 0;
    double multiplier_seconds = 0, residual_seconds = 0;
    bool internal = false;

    static void write_header(std::ostream &out) {
        out << "step,prediction_degree,prox_calls,linear_solves,r0,r1,r_last_failed,r_final,"
               "threshold,internal_spectrum,c,Lp,s_initial,t_last,s_last,clipped,tiny,"
               "root_fallback_cells,fft_linear,fft_residual,fft_verify,setup_s,prediction_s,"
               "prox_and_reduction_s,secant_and_y_s,forward_s,modes_s,inverse_s,multiplier_s,"
               "residual_s,verify_s,accepted\n";
    }
    void write(std::ostream &out, int step, const StepDiagnostics &d) const {
        out << std::setprecision(17) << step << ',' << degree << ',' << prox_calls << ','
            << d.iterations << ',' << initial << ',' << first << ',' << last_failed << ','
            << d.opt_norm << ',' << d.opt_tolerance << ',' << internal << ',' << c << ','
            << Lp << ',' << s_initial << ',' << t << ',' << s << ',' << clipped << ','
            << tiny << ',' << fallback_cells << ',' << fft_linear << ',' << fft_residual
            << ',' << fft_verify << ',' << setup_seconds << ',' << prediction_seconds << ','
            << d.proximal_seconds << ',' << secant_seconds << ',' << forward_seconds << ','
            << modes_seconds << ',' << inverse_seconds << ',' << multiplier_seconds << ','
            << residual_seconds << ',' << d.verification_seconds << ',' << d.accepted << '\n';
        out.flush();
    }
};

// Shared by the 2D and 3D BE/BDF2 drivers. PADMM uses the same linear block
// with s fixed during a solve and the last accepted original multiplier.
class SecADMMSolver {
    using Kernel = secadmm::pfc::SecADMMSolver;
    using Clock = std::chrono::steady_clock;
    static double elapsed(Clock::time_point start) {
        return std::chrono::duration<double>(Clock::now() - start).count();
    }
    const Grid &grid;
    Config config;
    int threads;
    Kernel kernel;
    CellField v, y, residual, lambda;
    FourierField uhat;
    SecantStats stat;
    bool warm = false;
    std::array<double, 2> coercivity{};
    const StepTarget *cached_target = nullptr;

  public:
    SecADMMSolver(const Grid &mesh, const Config &parameters)
        : grid(mesh), config(parameters), threads(parallel_thread_count(grid.get_cell_count())),
          kernel(grid.get_cell_count(), threads), v(grid.get_cell_count()), y(v.size()),
          residual(v.size()), lambda(config.secant() ? 0 : v.size()), uhat(v.size()) {
        if (!config.preconditioned())
            throw std::invalid_argument("Expected PADMM or SECADMM.");
        kernel.options.secant = config.secant();
        kernel.options.implicit = config.secant();
    }

    const SecantStats &stats() const { return stat; }
    bool has_warm_start() const { return warm; }
    // Only PADMM carries a multiplier across accepted time steps.
    const CellField &multiplier() const { return lambda; }
    void import_multiplier(const CellField &values) {
        if (config.secant() || values.size() != v.size() ||
            !std::all_of(values.begin(), values.end(), [](double x) { return std::isfinite(x); }))
            throw std::invalid_argument("Invalid PADMM checkpoint multiplier.");
        lambda = values;
        warm = true;
    }

    // Older and oldest are u_{j-2} and u_{j-3} on the same uniform time
    // grid, including fields accepted at sweep zero. No forecast enters b.
    template<class Target = StepTarget>
    StepDiagnostics solve_time_step(Target &target, CellField &u,
                                    const IterationObserver &observer = {},
                                    const CellField *older = nullptr,
                                    const CellField *oldest = nullptr) {
        const auto start = Clock::now();
        auto &fft = target.transforms();
        const auto first_fft = fft.fft_count();
        if (&target.mesh() != &grid || target.parameters().tau != config.tau)
            throw std::invalid_argument("PFC solver and time-step target disagree.");
        stat = {};
        StepDiagnostics d;
        if constexpr (Target::supports_growth)
            stat.internal = target.parameters().crystal_growth();
        u = target.previous();
        auto measure = [&] {
            const auto tick = Clock::now();
            const auto before = fft.fft_count();
            if constexpr (Target::supports_growth) {
                // E7 explicitly uses the maintained spectrum and max(1,r0).
                if (stat.internal) {
                    if (!d.iterations)
                        fft.forward(u, uhat);
                    target.residual(u, uhat, residual);
                } else
                    target.residual(u, residual);
            } else
                target.residual(u, residual);
            d.opt_norm = grid.cell_l2_norm(residual);
            stat.fft_residual += fft.fft_count() - before;
            stat.residual_seconds += elapsed(tick);
            if (!std::isfinite(d.opt_norm))
                throw std::runtime_error("Nonfinite PFC optimality residual.");
        };
        auto verify = [&] {
            const auto before = fft.fft_count();
            if constexpr (Target::supports_growth)
                target.verify(u, d.opt_tolerance, d, stat.internal ? &uhat : nullptr);
            else
                target.verify(u, d.opt_tolerance, d);
            stat.fft_verify += fft.fft_count() - before;
        };
        auto publish = [&] {
            d.step_seconds = elapsed(start);
            d.fft_count = fft.fft_count() - first_fft;
            if (observer)
                observer(d);
        };

        measure();
        stat.initial = d.opt_norm;
        d.residual_scale = stat.internal ? std::max(1.0, d.opt_norm) : 1;
        d.opt_tolerance = config.opt_atol + config.opt_rtol *
            (stat.internal ? d.residual_scale : d.opt_norm);
        if (d.opt_norm <= d.opt_tolerance) {
            verify();
            publish();
            return d;
        }
        stat.last_failed = d.opt_norm;
        publish();

        auto tick = Clock::now();
        if (cached_target != &target) {
            cached_target = &target;
            coercivity.fill(0);
        }
        double &c = coercivity[target.is_bdf2() ? 1 : 0];
        if (!c)
            c = Kernel::coercivity(target.quadratic_symbol());
        kernel.begin(c, {u.data()}, {v.data()});
        stat.c = c;
        stat.Lp = kernel.L;
        stat.s_initial = kernel.s;
        stat.setup_seconds = elapsed(tick);

        // The prediction is read once. Use the residual buffer, which is
        // overwritten only after the first solve. Reuse y for lambda^0=0
        // in the implicit implementation; each cell reads before writing.
        tick = Clock::now();
        const Kernel::View prediction{residual.data()};
        if (config.secant() && older) {
            if (older->size() != u.size() || (oldest && oldest->size() != u.size()))
                throw std::invalid_argument("Invalid PFC prediction history size.");
            stat.degree = oldest ? 2 : 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
            for (std::size_t i = 0; i < u.size(); ++i)
                residual[i] = oldest ? 3 * (u[i] - (*older)[i]) + (*oldest)[i]
                                     : 2 * u[i] - (*older)[i];
        } else if (config.secant()) {
            std::fill(y.begin(), y.end(), 0);
        }
        stat.prediction_seconds = elapsed(tick);
        const Kernel::View lv{kernel.options.implicit ? y.data() : lambda.data()};
        for (int k = 1; k <= config.max_iterations; ++k) {
            const bool predicted = k == 1 && stat.degree;
            kernel.sweep({u.data()}, {v.data()}, lv, {y.data()}, predicted ? &prediction : nullptr);
            stat.prox_calls += !predicted;
            stat.t = kernel.t;
            stat.s = kernel.s;
            stat.clipped += kernel.clamped;
            stat.tiny += kernel.tiny;
            stat.fallback_cells += kernel.fallbacks;
            stat.secant_seconds += kernel.secant_seconds;
            d.proximal_seconds += kernel.proximal_seconds;
            const auto before = fft.fft_count();
            tick = Clock::now();
            fft.forward(y, uhat);
            stat.forward_seconds += elapsed(tick);
            tick = Clock::now();
            Kernel::solve_modes(uhat, target.quadratic_symbol(), target.quadratic_rhs(),
                                kernel.s, target.fixed_mean(), threads);
            stat.modes_seconds += elapsed(tick);
            tick = Clock::now();
            fft.inverse(uhat, u);
            stat.inverse_seconds += elapsed(tick);
            stat.fft_linear += fft.fft_count() - before;
            if (!kernel.options.implicit) {
                tick = Clock::now();
                kernel.finish({u.data()}, {v.data()}, lv, {y.data()});
                stat.multiplier_seconds += elapsed(tick);
            }
            d.iterations = k;
            measure();
            if (k == 1)
                stat.first = d.opt_norm;
            if (d.opt_norm > d.opt_tolerance)
                stat.last_failed = d.opt_norm;
            if (d.opt_norm <= d.opt_tolerance || k == config.max_iterations)
                verify();
            publish();
            if (d.accepted || d.opt_norm <= d.opt_tolerance)
                break;
        }
        warm = d.accepted && !config.secant();
        return d;
    }
};

} // namespace mbe::pfc
