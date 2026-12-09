#ifndef PFC_2D_ORDER2_ADMM_SOLVER_H
#define PFC_2D_ORDER2_ADMM_SOLVER_H
#include "StepTarget.h"
#include "lineSearch.h"

namespace mbe::pfc {

class ADMMSolver {
  public:
    ADMMSolver(const Grid &grid, const Config &config);
    // The caller commits candidate only when accepted is true.
    StepDiagnostics solve_time_step(StepTarget &target, CellField &candidate,
                                    const IterationObserver &observer = {});
    const CellField &multiplier() const {
        return lambda;
    }
    bool has_warm_start() const {
        return warm_start;
    }
    void import_multiplier(const CellField &values);

  private:
    const Grid &grid;
    Config config;
    int threads;
    bool warm_start = false;
    CellField u, trial, v, lambda, trial_lambda, correction, residual;
    FourierField uhat, trial_hat, direction_hat;
};
} // namespace mbe::pfc
#endif
