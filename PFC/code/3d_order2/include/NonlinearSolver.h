#ifndef PFC_3D_ORDER2_NONLINEAR_SOLVER_H
#define PFC_3D_ORDER2_NONLINEAR_SOLVER_H
#include "Grid.h"

namespace mbe::pfc {
// Signed unique root of v^3 + rho*v = c. No density clipping.
double quartic_root(long double c, double rho);
void proximal_quartic(const CellField &u, const CellField &lambda, double rho, CellField &v);
} // namespace mbe::pfc
#endif
