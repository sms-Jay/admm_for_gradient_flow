#pragma once

#include "../../common/SecantADMM.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace secadmm::pfc {

// PFC has a scalar auxiliary variable. The fixed mean constrains only u:
// neither the cubic proximal map nor the multiplier is projected.
class SecADMMSolver : public Kernel<1> {
  public:
    using Kernel<1>::Kernel;

    static double coercivity(const std::vector<double> &qhat) {
        if (qhat.size() < 2)
            throw std::invalid_argument("PFC requires a nonconstant Fourier mode.");
        const double c = *std::min_element(qhat.begin() + 1, qhat.end());
        if (!std::isfinite(c) || c <= 0)
            throw std::invalid_argument("Nonpositive PFC tangent-space coercivity.");
        return c;
    }

    // B=I. Replace FFT(s*v - f(v)) in place with the solution spectrum.
    // Forward FFT is unnormalized; K^dagger and Q are never inverted at k=0.
    static void solve_modes(std::vector<std::complex<double>> &yhat,
                            const std::vector<double> &qhat,
                            const std::vector<std::complex<double>> &bhat,
                            double s, double mean, int threads) {
        if (yhat.size() < 2 || qhat.size() != yhat.size() || bhat.size() != yhat.size())
            throw std::invalid_argument("Incompatible PFC spectra.");
        yhat[0] = static_cast<double>(yhat.size()) * mean;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#else
        (void)threads;
#endif
        for (std::size_t i = 1; i < yhat.size(); ++i)
            yhat[i] = (bhat[i] + yhat[i]) / (qhat[i] + s);
    }
};

} // namespace secadmm::pfc
