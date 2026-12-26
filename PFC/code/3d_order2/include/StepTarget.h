#ifndef PFC_3D_ORDER2_STEP_TARGET_H
#define PFC_3D_ORDER2_STEP_TARGET_H

#include "Config.h"
#include "FFTSolver.h"
#include <functional>
#include <limits>

namespace mbe::pfc {

struct StepDiagnostics {
    int iterations = 0;
    double opt_norm = 0;
    double opt_tolerance = 0;
    double residual_scale = 1;
    double phys_norm = std::numeric_limits<double>::quiet_NaN();
    double mass_error = 0;
    double primal_norm = std::numeric_limits<double>::quiet_NaN();
    double multiplier_norm = std::numeric_limits<double>::quiet_NaN();
    double energy = std::numeric_limits<double>::quiet_NaN();
    int time_order = 1;
    double modified_energy = std::numeric_limits<double>::quiet_NaN();
    double certificate = std::numeric_limits<double>::quiet_NaN();
    double step_seconds = 0;
    double proximal_seconds = 0;
    double search_seconds = 0;
    double verification_seconds = 0;
    double observer_seconds = 0;
    double line_search_step = 1;
    double predicted_change = 0;
    int search_root_iterations = 0;
    const char *search_reason = "warmup";
    std::uint64_t fft_count = 0;
    std::uint64_t observer_fft_count = 0;
    bool accepted = false;
};

using IterationObserver = std::function<void(const StepDiagnostics &)>;

// One frozen BE startup or stabilized BDF2 objective for all solvers.
// Only u is constrained to target_mean; neither v nor lambda is projected.
// Mutable workspaces make an instance unsuitable for concurrent solves.
class StepTarget {
  public:
    StepTarget(const Grid &grid, const Config &config);
    // Omit older only for the BE startup step.
    void assemble(const CellField &previous, const CellField *source = nullptr,
                  const CellField *older = nullptr);
    void project_zero_mean(CellField &values) const;
    void solve_admm(const CellField &correction, CellField &u, FourierField &uhat);
    void solve_psd(const CellField &residual, double gamma, CellField &direction,
                   FourierField &direction_hat);
    void linear_gradient(const CellField &u, CellField &result);
    void residual(const CellField &u, CellField &result);
    void residual(const CellField &u, const FourierField &uhat, CellField &result);
    void physical_residual(const CellField &u, CellField &result);
    void apply_Q(const CellField &zero_mean, CellField &result);
    void apply_poisson_inverse(const CellField &values, CellField &result);
    double quadratic_form(const FourierField &direction_hat) const;
    double energy(const CellField &u);
    double objective(const CellField &u);
    double negative_norm_squared(const CellField &zero_mean);
    bool verify(const CellField &u, double tolerance, StepDiagnostics &diagnostics,
                const FourierField *uhat = nullptr);

    const CellField &previous() const {
        return old_u;
    }
    const Grid &mesh() const {
        return grid;
    }
    const Config &parameters() const {
        return config;
    }
    // The active symbol changes at BE -> BDF2, while the right-hand side
    // is assembled from the current accepted fields on every step.
    const CellField &quadratic_symbol() const { return qhat; }
    const FourierField &quadratic_rhs() const { return b_hat; }
    bool is_bdf2() const { return bdf2; }
    static constexpr bool supports_growth = true;
    double fixed_mean() const {
        return target_mean;
    }
    FFTSolver &transforms() {
        return fft;
    }
    const CellField &independently_verified_residual() const {
        return residual_buffer;
    }

  private:
    const Grid &grid;
    Config config;
    FFTSolver fft;
    int threads;
    double target_mean;
    double old_energy = 0;
    bool prepared = false;
    bool bdf2 = false;
    double time_weight = 1;
    double eta = 0;
    double old_modified_energy = 0;
    CellField kappa, qhat, inverse_denominator, alternate_qhat, alternate_denominator;
    CellField old_u, older_u, old_ku, source, laplacian, chemical, scratch, residual_buffer;
    FourierField frozen_rhs, b_hat, old_hat, source_hat, work_hat, older_hat,
        previous_increment_hat;
};

} // namespace mbe::pfc
#endif
