#pragma once

#include "../../common/SecantADMM.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <istream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace secadmm::mbe {

inline bool shifted(const std::string &name) {
    return name == "PADMM" || name == "SECADMM";
}

using Field = std::vector<double>;

// These extra fields belong to the predictor, not the time discretization.
// A BDF2 caller already supplies the latest two accepted fields.
struct History {
    int steps = 0;
    Field previous, older;

    void advance(const Field &current, const Field *preceding) {
        if (preceding) {
            older = *preceding;
        } else {
            older.swap(previous);
            previous = current;
        }
        ++steps;
    }

    void write(std::ostream &out) const {
        out.write(reinterpret_cast<const char *>(&steps), sizeof steps);
        for (auto field : {&previous, &older}) {
            const unsigned char present = !field->empty();
            out.put(static_cast<char>(present));
            if (present)
                out.write(reinterpret_cast<const char *>(field->data()),
                          field->size() * sizeof(double));
        }
        if (!out)
            throw std::runtime_error("Cannot write SecADMM history.");
    }

    void read(std::istream &in, std::size_t cells, bool bdf2, int completed) {
        in.read(reinterpret_cast<char *>(&steps), sizeof steps);
        if (!in || steps != completed - int(bdf2) || steps < 0)
            throw std::runtime_error("Inconsistent SecADMM history index.");
        for (auto field : {&previous, &older}) {
            const bool expected = field == &previous ? (!bdf2 && steps > 0) : steps > int(!bdf2);
            if (in.get() != int(expected))
                throw std::runtime_error("Missing SecADMM history.");
            field->resize(expected ? cells : 0);
            if (expected)
                in.read(reinterpret_cast<char *>(field->data()), cells * sizeof(double));
            if (!in || !std::all_of(field->begin(), field->end(),
                                    [](double x) { return std::isfinite(x); }))
                throw std::runtime_error("Invalid SecADMM checkpoint field.");
        }
    }
};

struct Split {
    double primal = std::numeric_limits<double>::quiet_NaN();
    double dual = primal, primal_tol = primal, dual_tol = primal;
    bool passed() const { return primal <= primal_tol && dual <= dual_tol; }
};

// The native MBE grid stores the 2d one-sided slopes in distinct arrays.
// The shared nonlinear kernel operates directly on these arrays.
template <std::size_t N> class SecADMMSolver : public Kernel<N> {
    static_assert(N == 4 || N == 6);
    using Base = Kernel<N>;
    using Pointers = std::array<double *, N>;
    Field nu;
    double a0 = 0, a4 = 0, cached_rho = 0, coupling = 0;

  public:
    using Base::Base;

    template <class Lifted> static Pointers view(Lifted &a) {
        Pointers v{};
        for (std::size_t j = 0; j < N; ++j)
            v[j] = a[j].data();
        return v;
    }

    static double ellipticity(const Field &symbols, double mass, double bending) {
        double c = std::numeric_limits<double>::infinity();
        for (double k : symbols)
            if (k > 0)
                c = std::min(c, mass / k + bending * k);
        return c;
    }

    // Match the existing periodic finite-difference FFT layout (last index fastest).
    template <class Grid>
    void setup(const Grid &grid, double mass, double bending, double rho,
               const std::string &method) {
        if (!shifted(method))
            throw std::invalid_argument("Unknown shifted MBE method.");
        this->options.secant = method != "PADMM";
        this->options.implicit = true;
        a0 = mass;
        a4 = bending;
        cached_rho = rho;
        const auto axis = [&](int n) {
            Field d(n);
            for (int i = 0; i < n; ++i) {
                const double w =
                    2 * std::sin(std::acos(-1.0) * std::min(i, n - i) / n) / grid.get_h();
                d[i] = w * w;
            }
            return d;
        };
        const auto dx = axis(grid.get_nx()), dy = axis(grid.get_ny());
        Field dz(1, 0);
        if constexpr (N == 6)
            dz = axis(grid.get_nz());
        nu.resize(grid.get_cell_count());
        std::size_t i = 0;
        for (double x : dx)
            for (double y : dy)
                for (double z : dz)
                    nu[i++] = x + y + z;
        coupling = ellipticity(nu, a0, a4);
    }

    template <class Grid, class Lifted>
    static void predict(const Grid &grid, const Field &u, const Field *older, const Field *oldest,
                        Field &work, Lifted &predicted) {
        for (std::size_t i = 0; i < u.size(); ++i)
            work[i] = oldest ? 3 * (u[i] - (*older)[i]) + (*oldest)[i]
                             : older ? 2 * u[i] - (*older)[i] : u[i];
        grid.B_h(work, predicted);
    }

    template <class Config, class Lifted>
    static Split check(const Config &cfg, Lifted &slope, Lifted &proximal, Lifted &multiplier,
                       double volume, [[maybe_unused]] int threads, Lifted *output = nullptr,
                       double s = 0) {
        // Fuse the full multiplier reconstruction needed by the native split
        // test with its norm reduction.
        const auto x = view(slope), v = view(proximal), lambda = view(multiplier);
        const auto y = output ? view(*output) : Pointers{};
        const auto cells = slope[0].size();
        double p2 = 0, d2 = 0, x2 = 0, v2 = 0, f2 = 0, l2 = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if(threads>1) \
    reduction(+:p2,d2,x2,v2,l2,f2)
#endif
        for (std::size_t i = 0; i < cells; ++i) {
            double r = 0;
            for (std::size_t j = 0; j < N; ++j)
                r += v[j][i] * v[j][i];
            const double factor = cfg.is_nss() ? cfg.beta - 1 + r / (1 + r) : r;
            for (std::size_t j = 0; j < N; ++j) {
                if (output)
                    lambda[j][i] = s * x[j][i] - y[j][i];
                const double a = x[j][i], b = v[j][i], l = lambda[j][i], f = factor * b;
                p2 += (a - b) * (a - b);
                d2 += (l - f) * (l - f);
                x2 += a * a;
                v2 += b * b;
                l2 += l * l;
                f2 += f * f;
            }
        }
        auto norm = [volume](double r) { return std::sqrt(volume * r); };
        return {norm(p2), norm(d2), cfg.admm_atol + cfg.admm_rtol * norm(std::max(x2, v2)),
                cfg.admm_atol + cfg.admm_rtol * norm(std::max(l2, f2))};
    }

    // prepare() freezes the original RHS only after the k=0 test. inspect()
    // uses the native BE/BDF2 residual, energy and split tolerances.
    template <class Grid, class Config, class FFT, class Lifted, class Prepare, class Inspect>
    bool run(const Grid &grid, const Config &cfg, FFT &fft, const Field &un, const Field *unm1,
             const Field *guess, bool reuse, History &history, Field &u, Field &work, Lifted &x,
             Lifted &v, Lifted &lambda, Lifted &y, Lifted &prediction, int threads, Prepare prepare,
             Inspect inspect) {
        const bool rough = cfg.initial_condition == "uniform_random";
        const bool first = !unm1 && !history.steps;
        if (guess)
            u = *guess;
        else if (first && rough && this->options.secant)
            u.assign(un.size(), grid.cell_mean(un));
        else
            u = un;
        grid.B_h(u, x);
        if (inspect(0, Split{}))
            return true;
        prepare();
        if (!std::isfinite(coupling)) {
            // B vanishes on a one-cell periodic grid.
            std::fill(work.begin(), work.end(), 0.0);
            fft.solve(work, u);
            grid.B_h(u, x);
            v = x;
            lambda = x;
            return inspect(1, check(cfg, x, v, lambda, 1.0, threads));
        }
        auto vx = view(x), vv = view(v), vl = view(lambda), vy = view(y);
        this->begin(coupling, vx, vv);
        const bool extrapolate = this->options.secant && !first && !guess;
        Pointers predicted{};
        if (extrapolate) {
            const Field *prev = unm1 ? unm1 : &history.previous;
            const Field *older = history.older.empty() ? nullptr : &history.older;
            if (rough) {
                const int step = history.steps + (unm1 ? 2 : 1);
                if (step == 2)
                    prev = nullptr;
                if (step <= 3)
                    older = nullptr;
            }
            predict(grid, un, prev, older, work, prediction);
            predicted = view(prediction);
        } else if (!reuse || this->options.secant) {
            for (std::size_t j = 0; j < N; ++j)
                std::fill(lambda[j].begin(), lambda[j].end(), 0.0);
        }
        double volume;
        if constexpr (N == 4)
            volume = grid.get_cell_area();
        else
            volume = grid.get_cell_volume();
        for (int k = 1; k <= cfg.max_admm_iter; ++k) {
            this->sweep(vx, vv, vl, vy, k == 1 && extrapolate ? &predicted : nullptr);
            grid.Bstar_h(y, work);
            // Cached FFT coefficients use the old diagonal Q + rho K.
            // Correct both RHS contributions together, without another transform.
            fft.solve_scaled(work, u, [&](std::size_t i) {
                const double b = nu[i], q = a0 + a4 * b * b;
                return (q + cached_rho * b) / (q + this->s * b);
            });
            grid.B_h(u, x);
            auto split = check(cfg, x, v, lambda, volume, threads, &y, this->s);
            if (inspect(k, split))
                return true;
        }
        return false;
    }
};

} // namespace secadmm::mbe
