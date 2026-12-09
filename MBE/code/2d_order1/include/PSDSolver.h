#ifndef MBE_2D_PSD_SOLVER_H
#define MBE_2D_PSD_SOLVER_H

#include "ADMMSolver.h"

#include <cstdint>
#include <functional>
#include <memory>

namespace mbe {

struct PSDIterationView {
    int k;
    const CellField& u;
    const StepDiagnostics& diagnostics;
    double kernel_seconds_cumulative;
    std::uint64_t fft_count_cumulative;
};

struct PSDSolveOptions {
    const CellField* source = nullptr;
    const CellField* initial_guess = nullptr;
    std::function<void(const PSDIterationView&)> observer;
};

// Preconditioned steepest descent for exactly the same convex-split scalar
// subproblem as ADMM. The constant-coefficient metric is
// P = I + theta*K_h + theta*epsilon^2*K_h^2, theta=mobility*tau.
// Each search direction uses two FFTs, followed by an exact one-dimensional
// minimization of the model's convex objective. NSS uses the metric with
// beta*K_h and a rational line derivative. All grid-sized buffers are reused.
class PSDSolver {
  public:
    PSDSolver(const Grid& grid, const Config& config);

    StepDiagnostics solve_time_step(const CellField& u_previous,
                                    int step,
                                    CellField& u_candidate,
                                    const PSDSolveOptions& options = {});

    double energy(const CellField& u) const;

  private:
    double energy_from_fields(const CellField& Ku, const LiftedField& slope) const;
    void evaluate_candidate(const CellField& u,
                            const CellField& u_previous,
                            const CellField* source,
                            double old_energy,
                            double base_rhs_norm,
                            StepDiagnostics& diagnostics);
    double exact_line_search() const;
    LineSearchResult nss_search_step();

    const Grid& grid;
    Config config;
    FFTSolver fft_solver;

    CellField K_previous;
    CellField K_candidate;
    CellField K_squared_candidate;
    CellField nonlinear_term;
    CellField residual;
    CellField direction;
    CellField K_direction;
    LiftedField candidate_slope;
    LiftedField direction_slope;
    LiftedField quartic_force;
    std::unique_ptr<NSSLineSearch> nss_line_search;
};

} // namespace mbe

#endif // MBE_2D_PSD_SOLVER_H
