#ifndef PFC_3D_ORDER2_PSD_SOLVER_H
#define PFC_3D_ORDER2_PSD_SOLVER_H
#include "StepTarget.h"

namespace mbe::pfc {
class PSDSolver {
  public:
    PSDSolver(const Grid &grid, const Config &config);
    StepDiagnostics solve_time_step(StepTarget &target, CellField &candidate,
                                    const IterationObserver &observer = {});

  private:
    const Grid &grid;
    Config config;
    int threads;
    CellField u, gradient, residual, direction;
    FourierField direction_hat;
};
} // namespace mbe::pfc
#endif
