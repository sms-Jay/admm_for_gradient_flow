#include "PFCSecantDriver.h"
#include "ADMMSolver.h"
#include "NonlinearSolver.h"
#include <iostream>

using namespace mbe;
using namespace mbe::pfc;

namespace {
void require(bool value, const char *message) {
    if (!value)
        throw std::runtime_error(message);
}
double difference(const Grid &grid, CellField x, const CellField &y) {
    for (std::size_t i = 0; i < x.size(); ++i)
        x[i] -= y[i];
    return grid.cell_l2_norm(x);
}
void assemble(StepTarget &target, const CellField &current, const CellField *older) {
#if PFC_ORDER == 2
    target.assemble(current, nullptr, older);
#else
    (void)older;
    target.assemble(current);
#endif
}

void test_fourier_and_reconstruction(const Grid &grid, StepTarget &target, CellField u) {
    using Solver = secadmm::pfc::SecADMMSolver;
    const auto n = u.size();
    Solver fast(n, 1);
    const double c = Solver::coercivity(target.quadratic_symbol());
    CellField v(n), y(n), z(n), lambda(n), residual(n), prox(n), recovered(n);
    FourierField modes(n);
    fast.begin(c, {u.data()}, {v.data()});
    for (std::size_t i = 0; i < n; ++i) {
        z[i] = 1.1 * u[i];
        lambda[i] = z[i] * z[i] * z[i] + fast.t * (z[i] - u[i]);
    }
    const Solver::View predicted{z.data()};
    for (int j = 0; j < 5; ++j) {
        const CellField old = v;
        const double t = fast.s + 2 * c;
        // A virtual multiplier must give the prediction as its ordinary prox.
        // Later calls use the original multiplier reconstructed independently.
        proximal_quartic(u, lambda, t, prox);
        fast.sweep({u.data()}, {v.data()}, {lambda.data()}, {y.data()}, j ? nullptr : &predicted);
        require(fast.s >= 0 && fast.s <= fast.L && fast.t - fast.s >= c - 1e-13 &&
                std::abs(fast.t - t) < 1e-12, "PFC secant protection failed.");
        require(difference(grid, v, prox) < 1e-10, "PFC cubic proximal mismatch.");
        // Compare the secant on identical inputs. Two nearly equal increments
        // may give poorly conditioned quotients at the end of a solve.
        long double num = 0, den = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const long double a = v[i], b = old[i];
            num += (a - b) * (a*a*a - b*b*b);
            den += (a - b) * (a - b);
            require(std::abs(y[i] - (fast.s * a - a*a*a)) < 1e-12,
                    "PFC Fourier correction mismatch.");
        }
        const double direct = den <= 1e-26L * n ? fast.previous_s
            : std::clamp(static_cast<double>(num / den), 0.0,
                         std::min(fast.L, fast.previous_s + c));
        require(std::abs(direct - fast.s) < 1e-10, "PFC direct secant mismatch.");
        target.transforms().forward(y, modes);
        Solver::solve_modes(modes, target.quadratic_symbol(), target.quadratic_rhs(),
                            fast.s, target.fixed_mean(), 1);
        target.transforms().inverse(modes, u);
        fast.finish({u.data()}, {v.data()}, {recovered.data()}, {y.data()});
        target.linear_gradient(u, residual);
        for (std::size_t i = 0; i < n; ++i) {
            lambda[i] = v[i] * v[i] * v[i] + fast.s * (u[i] - v[i]);
            residual[i] += lambda[i];
        }
        require(difference(grid, lambda, recovered) < 1e-10, "PFC multiplier mismatch.");
        target.project_zero_mean(residual);
        require(grid.cell_l2_norm(residual) < 5e-10, "Projected stationarity failed.");
    }
}
void test_driver() {
    Config cfg;
    cfg.nx = 8; cfg.ny = 6; cfg.lx = 8; cfg.ly = 6;
    cfg.pfc_epsilon = 0.35;
    cfg.opt_atol = 1e-9;
    cfg.opt_rtol = 0;
    cfg.max_iterations = 160;
    cfg.method = "SECADMM";
#if PFC_DIM == 2
    Grid grid(cfg.nx, cfg.ny, cfg.lx, cfg.ly);
#else
    cfg.nz = 5; cfg.lz = 5;
    Grid grid(cfg.nx, cfg.ny, cfg.nz, cfg.lx, cfg.ly, cfg.lz);
#endif
    cfg.validate();
    StepTarget target(grid, cfg);
    auto u = grid.make_cell_field(cfg.mean);
    target.assemble(u);
    SecADMMSolver secant(grid, cfg);
    CellField next, prior, prior2, r;
    auto zero = secant.solve_time_step(target, next, {}, &u, &u);
    require(zero.accepted && !zero.iterations && !secant.stats().prox_calls &&
            !secant.stats().fft_linear && !secant.stats().degree && std::isnan(zero.primal_norm),
            "Zero-sweep PFC acceptance must precede prediction and proximal evaluation.");
    for (std::size_t i = 0; i < u.size(); ++i)
        u[i] += 0.1 * std::sin(i * 0.11);
    const double correction = cfg.mean - grid.cell_mean(u);
    for (double &value : u)
        value += correction;
    target.assemble(u);
    test_fourier_and_reconstruction(grid, target, u);
    Config old_cfg = cfg;
    old_cfg.method = "ADMM";
    ADMMSolver old(grid, old_cfg);
    Config fixed_cfg = cfg;
    fixed_cfg.method = "PADMM";
    SecADMMSolver fixed(grid, fixed_cfg);
    for (int j = 1; j <= 4; ++j) {
        const CellField *a = j > 1 ? &prior : nullptr;
        const CellField *b = j > 2 ? &prior2 : nullptr;
        assemble(target, u, a);
        CellField baseline, padmm;
        const auto result = secant.solve_time_step(target, next, {}, a, b);
        require(result.accepted && fixed.solve_time_step(target, padmm).accepted &&
                old.solve_time_step(target, baseline).accepted &&
                difference(grid, next, baseline) < 1e-8 && difference(grid, next, padmm) < 1e-8,
                "PFC shifted solve disagrees with the original minimizer.");
        target.residual(next, r);
        require(grid.cell_l2_norm(r) <= cfg.opt_atol && result.mass_error <= cfg.mass_tolerance &&
                std::isfinite(result.certificate), "Independent PFC checks failed.");
        const auto &st = secant.stats();
        require(st.degree == (result.iterations ? std::min(2, j - 1) : 0) &&
                st.fft_linear == 2u * result.iterations &&
                result.fft_count == st.fft_linear + st.fft_residual + st.fft_verify &&
                st.prox_calls == result.iterations - (st.degree != 0), "PFC work accounting failed.");
        if (j == 1) {
            CellField trial;
            Config cap = cfg;
            cap.max_iterations = result.iterations;
            SecADMMSolver at_cap(grid, cap);
            require(at_cap.solve_time_step(target, trial).accepted,
                    "Must check the last permitted sweep.");
            require(--cap.max_iterations > 0, "Test requires a nontrivial first step.");
            SecADMMSolver too_short(grid, cap);
            require(!too_short.solve_time_step(target, trial).accepted,
                    "An exhausted sweep cap is not success.");
        }
        prior2.swap(prior);
        prior.swap(u);
        u.swap(next);
    }
}
} // namespace

int main() {
    try {
        configure_parallelism(1);
        test_driver();
        std::cout << "PFC PADMM / SecADMM tests passed.\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
