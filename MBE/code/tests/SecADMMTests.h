#pragma once

#include "ADMMSolver.h"
#include "BDF2Solver.h"
#include <sstream>

namespace shifted_test {

inline void check(bool good, const char *message) {
    if (!good)
        throw std::runtime_error(message);
}

// Consume real sweeps, checking the original equations independently in
// physical space. The audit does not generate iterates.
struct Audit {
    static constexpr int dim = MBE_SPATIAL_DIM;
    const mbe::Grid &grid;
    const mbe::BDF2Config &cfg;
    mbe::LiftedField x, v, multiplier;
    double mass, bending, c, mu, L, s;
    Audit(const mbe::Grid &grid, const mbe::BDF2Config &cfg, bool bdf2)
        : grid(grid), cfg(cfg), multiplier(grid.make_lifted_field()) {
        const double slope = cfg.explicit_slope_coefficient();
        mass = (bdf2 ? 1.5 : 1.0) / cfg.effective_dt();
        bending = cfg.epsilon * cfg.epsilon +
                  (bdf2 ? cfg.stabilization_sigma * slope * slope * cfg.effective_dt() : 0);
        c = std::numeric_limits<double>::infinity();
        // Independently enumerate frequencies on the cubic test grid.
        for (std::size_t k = 1; k < grid.get_cell_count(); ++k) {
            std::size_t index = k;
            double nu = 0;
            for (int a = 0; a < dim; ++a) {
                const auto w = 2 *
                               std::sin(std::acos(-1.) * (index % grid.get_nx()) / grid.get_nx()) /
                               grid.get_h();
                nu += w * w;
                index /= grid.get_nx();
            }
            c = std::min(c, (mass + bending * nu * nu) / nu);
        }
    }
    long double norm2(const mbe::LiftedField &z, std::size_t i) const {
        long double value = 0;
        for (int a = 0; a < 2 * dim; ++a)
            value += static_cast<long double>(z[a][i]) * z[a][i];
        return value;
    }
    long double factor(const mbe::LiftedField &z, std::size_t i) const {
        const auto r = norm2(z, i);
        return cfg.is_nss() ? cfg.beta - 1 / (1 + r) : r;
    }
    void inspect(int k, const mbe::CellField &u, const mbe::LiftedField &aux,
                 const mbe::LiftedField &lambda, const mbe::CellField &rhs,
                 const mbe::LiftedField *forecast = nullptr) {
        auto slope = grid.B_h(u);
        if (!k) {
            v = x = slope;
            mu = cfg.is_nss() ? cfg.beta - 1 : 0;
            L = cfg.is_nss() ? cfg.beta + 0.125 : 0;
            if (!cfg.is_nss())
                for (std::size_t i = 0; i < u.size(); ++i)
                    L = std::max(L, double(3 * norm2(x, i)));
            s = (c * (mu + L) + mu * L) / (std::sqrt((c + mu) * (c + L)) + c);
            return;
        }
        const double t = s + 2 * c;
        long double num = 0, den = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            const auto f = factor(aux, i), f0 = factor(v, i);
            for (int a = 0; a < 2 * dim; ++a) {
                const long double delta = aux[a][i] - v[a][i];
                num += delta * (f * aux[a][i] - f0 * v[a][i]);
                den += delta * delta;
                if (k == 1 && forecast)
                    check(std::abs(aux[a][i] - (*forecast)[a][i]) < 2e-12, "Bad predictor.");
                else
                    check(std::abs(t * (aux[a][i] - x[a][i]) + f * aux[a][i] - multiplier[a][i]) <
                              2e-11,
                          "Proximal equation mismatch.");
            }
        }
        if (den > 1e-26 * u.size() * 2 * dim)
            s = std::clamp(double(num / den), mu, std::min(L, s + c));
        const auto kku = grid.K_h(grid.K_h(u)), adj = grid.Bstar_h(lambda);
        for (std::size_t i = 0; i < u.size(); ++i) {
            const auto f = factor(aux, i);
            for (int a = 0; a < 2 * dim; ++a)
                check(std::abs(lambda[a][i] - s * (slope[a][i] - aux[a][i]) - f * aux[a][i]) <
                          2e-11,
                      "Secant or multiplier mismatch.");
            check(std::abs(mass * u[i] + bending * kku[i] + adj[i] - rhs[i]) < 2e-11,
                  "Quadratic stationarity mismatch.");
        }
        x = slope;
        v = aux;
        multiplier = lambda;
    }
};

inline void run(const mbe::Grid &grid, mbe::BDF2Config cfg, const mbe::CellField &u0) {
    // Check both BE and BDF2, including the case in which the initial slope
    // is excluded from each of the first three predictor stencils.
    for (bool rough : {false, true}) {
        cfg.initial_condition = rough ? "uniform_random" : "smooth_modes";
        cfg.shifted_method = "SECADMM";
        mbe::ADMMSolver be(grid, cfg);
        Audit be_audit(grid, cfg, false);
        auto be_rhs = grid.K_h(u0);
        for (std::size_t i = 0; i < u0.size(); ++i)
            be_rhs[i] = u0[i] / cfg.effective_dt() + cfg.explicit_slope_coefficient() * be_rhs[i];
        mbe::SolveOptions be_options;
        be_options.observer = [&](const mbe::ADMMIterationView &view) {
            if (rough && !view.k)
                for (double z : view.u)
                    check(std::abs(z - grid.cell_mean(u0)) < 2e-14, "Bad constant initialization.");
            be_audit.inspect(view.k, view.u, view.v, view.lambda, be_rhs);
        };
        mbe::CellField u, v;
        auto d = be.solve_time_step(u0, 1, u, be_options);
        check(d.accepted && d.fft_count == 1 + 2u * d.admm_iterations, "BE solve or FFT count.");
        auto be_state = be.export_state();
        std::stringstream checkpoint;
        be_state.prediction_history.write(checkpoint);
        be_state.prediction_history = {};
        be_state.prediction_history.read(checkpoint, u0.size(), false, 1);
        mbe::ADMMSolver be_restart(grid, cfg);
        be_restart.import_state(be_state);
        auto be2 = be.solve_time_step(u, 2), restarted2 = be_restart.solve_time_step(u, 2);
        check(be2.diagnostics.accepted && restarted2.diagnostics.accepted && be2.u == restarted2.u,
              "BE history mismatch.");

        mbe::BDF2Solver solve(grid, cfg, mbe::BDF2Method::secadmm);
        mbe::CellField oldest;
        auto old = u0;
        for (int j = 2; j <= 5; ++j) {
            auto state = solve.export_state();
            Audit audit(grid, cfg, true);
            auto extrap = u;
            for (std::size_t i = 0; i < u.size(); ++i) {
                if (j >= 3 + int(rough))
                    extrap[i] = 3 * u[i] - 3 * old[i] + oldest[i];
                else if (j >= 2 + int(rough))
                    extrap[i] = 2 * u[i] - old[i];
            }
            const auto predicted = grid.B_h(extrap);
            mbe::BDF2SolveOptions options;
            options.observer = [&](int k, const mbe::CellField &a, const mbe::BDF2Diagnostics &) {
                const auto observed = solve.export_state();
                auto rhs = solve.target().rhs_scaled();
                for (auto &value : rhs)
                    value /= cfg.effective_dt();
                audit.inspect(k, a, observed.v, observed.lambda, rhs, &predicted);
            };
            auto next = grid.make_cell_field();
            auto step = solve.solve_time_step(u, old, next, options);
            check(step.accepted && step.fft_count == 1 + 2u * step.iterations,
                  "BDF2 solve or FFT count.");
            std::stringstream bytes;
            state.prediction_history.write(bytes);
            state.prediction_history = {};
            state.prediction_history.read(bytes, u0.size(), true, j - 1);
            mbe::BDF2Solver restarted(grid, cfg, mbe::BDF2Method::secadmm);
            restarted.import_state(state);
            auto resumed = restarted.solve_time_step(u, old, v);
            check(resumed.accepted && v == next, "BDF2 restart did not reproduce the trajectory.");
            oldest = old;
            old.swap(u);
            u.swap(next);
        }
    }
    auto flat = grid.make_cell_field(0.25);
    for (auto method : {mbe::BDF2Method::padmm, mbe::BDF2Method::secadmm}) {
        mbe::BDF2Solver solver(grid, cfg, method);
        auto out = grid.make_cell_field();
        auto zero = solver.solve_time_step(flat, flat, out);
        check(zero.accepted && zero.fft_count == 0 && zero.iterations == 0 && out == flat &&
                  std::isnan(zero.primal_norm),
              "Zero-sweep solve did extra work.");
    }
}

} // namespace shifted_test
