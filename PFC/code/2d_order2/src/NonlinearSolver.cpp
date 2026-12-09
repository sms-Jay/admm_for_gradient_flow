#include "NonlinearSolver.h"
#include "Parallel.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mbe::pfc {
namespace {
double root_kernel(long double c, double rho) noexcept {
    if (c == 0)
        return 0;
    if (!std::isfinite(c))
        return std::numeric_limits<double>::quiet_NaN();
    const long double magnitude = std::abs(c);
    const long double upper = std::min(magnitude / rho, std::cbrt(magnitude));
    // Normalize to a*t^3+b*t=1 on [0,1]. Both coefficients are <= 1.
    const long double a = (upper / magnitude) * upper * upper;
    const long double b = (upper / magnitude) * rho;
    long double lower = 0, higher = 1, t = 1;
    const long double tolerance = 32 * std::numeric_limits<double>::epsilon();
    for (int iteration = 0; iteration < 64; ++iteration) {
        const long double residual = (a * t * t + b) * t - 1;
        if (std::abs(residual) <= tolerance)
            return static_cast<double>(std::copysign(upper * t, c));
        if (residual > 0)
            higher = t;
        else
            lower = t;
        const long double trial = t - residual / (3 * a * t * t + b);
        t = std::isfinite(trial) && trial > lower && trial < higher ? trial : (lower + higher) / 2;
    }
    return std::numeric_limits<double>::quiet_NaN();
}
} // namespace

double quartic_root(long double c, double rho) {
    if (!std::isfinite(rho) || rho <= 0)
        throw std::invalid_argument("Quartic prox requires positive finite rho.");
    const double value = root_kernel(c, rho);
    if (!std::isfinite(value))
        throw std::runtime_error("Quartic prox failed its local residual check.");
    return value;
}

void proximal_quartic(const CellField &u, const CellField &lambda, double rho, CellField &v) {
    if (u.size() != lambda.size() || !std::isfinite(rho) || rho <= 0)
        throw std::invalid_argument("Invalid quartic proximal inputs.");
    v.resize(u.size());
    int invalid = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(u.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(|                                                                                    \
              : invalid)
#endif
    for (std::size_t i = 0; i < u.size(); ++i) {
        const long double c = static_cast<long double>(rho) * u[i] + lambda[i];
        v[i] = root_kernel(c, rho);
        invalid |= !std::isfinite(v[i]);
    }
    if (invalid)
        throw std::runtime_error("Quartic prox failed its local residual check.");
}
} // namespace mbe::pfc
