#ifndef MBE_2D_ADMM_SOLVER_H
#define MBE_2D_ADMM_SOLVER_H

#include "Config.h"
#include "FFTSolver.h"
#include "Grid.h"
#include "../../SecADMMSolver.h"
#include "lineSearch.h"

#include <iosfwd>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>

namespace mbe {

struct StepDiagnostics {
    int admm_iterations = 0;
    int psd_iterations = 0;
    int nonlinear_iterations() const noexcept {
        return admm_iterations + psd_iterations;
    }
    double energy = std::numeric_limits<double>::quiet_NaN();
    double primal_norm = std::numeric_limits<double>::quiet_NaN();
    double dual_norm = std::numeric_limits<double>::quiet_NaN();
    double primal_tolerance = std::numeric_limits<double>::quiet_NaN();
    double dual_tolerance = std::numeric_limits<double>::quiet_NaN();
    double pde_scaled_norm = std::numeric_limits<double>::quiet_NaN();
    double pde_tolerance = std::numeric_limits<double>::quiet_NaN();
    double pde_scale = std::numeric_limits<double>::quiet_NaN();
    double proximal_norm = std::numeric_limits<double>::quiet_NaN();
    double linear_subproblem_norm = std::numeric_limits<double>::quiet_NaN();
    double step_l2 = std::numeric_limits<double>::quiet_NaN();
    double energy_certificate_defect = std::numeric_limits<double>::quiet_NaN();
    double energy_roundoff_tol = std::numeric_limits<double>::quiet_NaN();
    double step_seconds = std::numeric_limits<double>::quiet_NaN();
    double kernel_seconds = 0.0;
    double diagnostics_seconds = 0.0;
    std::uint64_t fft_count = 0;
    double line_search_step = 1.0;
    double line_search_predicted_change = 0.0;
    // Accumulated coefficient formation and scalar search time in this physical step.
    double line_search_seconds = 0.0;
    int line_search_root_iterations = 0;
    int line_search_evaluations = 0;
    bool line_search_applied = false; // An accepted step different from 1.
    LineSearchReason line_search_reason = LineSearchReason::baseline_tie;
    bool accepted = false;
};

struct StepResult {
    // Always the last candidate, including on failure. The physical time loop
    // must replace its accepted u only when diagnostics.accepted is true.
    CellField u;
    StepDiagnostics diagnostics;
};

// Views remain valid only for the duration of the callback. k=0 is the
// controlled initial guess; its dual increment residual is undefined (NaN).
struct ADMMIterationView {
    int k;
    const CellField& u;
    const LiftedField& v;
    const LiftedField& lambda;
    const StepDiagnostics& diagnostics;
    double kernel_seconds_cumulative;
    std::uint64_t fft_count_cumulative;
};

struct SolveOptions {
    const CellField* source = nullptr;
    const CellField* initial_guess = nullptr;
    std::function<void(const ADMMIterationView&)> observer;
};

struct ADMMState {
    LiftedField v;
    LiftedField lambda;
    bool has_warm_start = false;
    secadmm::mbe::History prediction_history{};
};

// Solve one frozen physical time step. The two ADMM blocks are u and the
// entire four-component v; lam is the unscaled multiplier. Updates use the
// fixed order v -> u -> lam, with alpha=1 and a fixed positive rho.
// Optional J line search jointly relaxes u and lam after a plain first sweep
// in every physical time step. The independent v remains the proximal result.
// Work buffers belong to this instance; concurrent callers must use separate
// ADMMSolver objects. Each solve parallelizes its own independent cell kernels.
class ADMMSolver {
  public:
    ADMMSolver(const Grid& grid, const Config& config);

    // Optional inner_history CSV columns (the caller writes the header):
    // step,iteration,primal_norm,dual_norm,primal_tolerance,dual_tolerance,
    // pde_scaled_norm,pde_tolerance,energy,energy_roundoff_tol,accepted
    // Expensive diagnostics are NaN until the ADMM residuals pass, except
    // that the last allowed iteration always records the candidate values.
    StepResult
    solve_time_step(const CellField& u_previous, int step, std::ostream* inner_history = nullptr);

    // Allocation-free inner solve when u_candidate already has grid size.
    // u_previous and u_candidate must be different fields. The caller owns
    // the candidate buffer and commits it only when accepted is true.
    StepDiagnostics solve_time_step(const CellField& u_previous,
                                    int step,
                                    CellField& u_candidate,
                                    std::ostream* inner_history = nullptr);

    StepDiagnostics solve_time_step(const CellField& u_previous,
                                    int step,
                                    CellField& u_candidate,
                                    const SolveOptions& options,
                                    std::ostream* inner_history = nullptr);

    // State is exported only between physical steps. It preserves the
    // unscaled multiplier, independent lifted v and successful warm-start flag.
    ADMMState export_state() const;
    void import_state(const ADMMState& state);

    // The original CCFD energy, including the constant |Omega|/4.
    double energy(const CellField& u) const;

    // R_theta,h^g = u-un + theta*(epsilon^2*K_h^2*u
    //                + Bstar_h(|B_h*u|^2*B_h*u) - K_h*un) - tau*g,
    // theta=mobility*tau. This is the time-scaled equation residual.
    CellField time_step_residual(const CellField& u,
                                 const CellField& u_previous,
                                 const CellField* source = nullptr) const;

  private:
    LineSearchResult select_line_search_step(const CellField& u_candidate);
    double energy_from_fields(const CellField& Ku, const LiftedField& Bu) const;
    void evaluate_candidate(const CellField& u,
                            const CellField& u_previous,
                            const LiftedField& candidate_slope,
                            double old_energy,
                            double base_rhs_norm,
                            StepDiagnostics& diagnostics,
                            const CellField* source,
                            bool laplacians_ready = false);

    const Grid& grid;
    Config config;
    FFTSolver fft_solver;

    // Persistent workspaces, resized once at construction. The old slope
    // remains intact until the fused primal/dual reduction has finished.
    LiftedField Bu;
    LiftedField Bu_new;
    LiftedField v;
    LiftedField lam;
    LiftedField linear_force;
    CellField correction;
    CellField K_previous;
    CellField K_candidate;
    CellField K_squared_candidate;

    // Allocated only when line search is enabled. correction temporarily holds
    // the candidate displacement after its linear-solve RHS has been consumed.
    // Swapping the accepted height into current_u avoids an inner-loop copy.
    CellField current_u;
    CellField K_direction;
    std::unique_ptr<NSSLineSearch> nss_line_search;

    // In v -> u order, the next first v update does not use the previous v.
    // Only lam is a useful warm start. While a solve is in progress this flag
    // is false; an unsuccessful solve consequently forces the next cold start.
    using Shifted = secadmm::mbe::SecADMMSolver<4>;
    std::unique_ptr<Shifted> shifted;
    secadmm::mbe::History prediction_history;
    bool has_warm_start = false;
};

} // namespace mbe

#endif // MBE_2D_ADMM_SOLVER_H
