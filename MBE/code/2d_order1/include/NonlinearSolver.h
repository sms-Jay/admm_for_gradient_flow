#ifndef MBE_2D_NONLINEAR_SOLVER_H
#define MBE_2D_NONLINEAR_SOLVER_H

#include "Config.h"
#include "Grid.h"

namespace mbe {

class NonlinearSolver {
  public:
    // Block densities use x=|v|^2, including all four lifted components.
    // The physical density is distinct from the convex split density.
    static long double physical_slope_density(long double x, MBEModel model);
    static long double convex_slope_density(long double x, MBEModel model, double beta);
    static long double convex_gradient_factor(long double x, MBEModel model, double beta);
    static LiftedField convex_gradient(const LiftedField& v, MBEModel model, double beta);
    static void
    convex_gradient(const LiftedField& v, MBEModel model, double beta, LiftedField& result);

    // Output overloads reuse resized buffers and permit the same LiftedField
    // object as both input and output: each cell gathers all inputs first.
    // Local gradient of Phi(v)=|v|^4/4 in R^4; not a spatial derivative.
    static LiftedField quartic_gradient(const LiftedField& v);
    static void quartic_gradient(const LiftedField& v, LiftedField& result);

    // argmin_w {|w|^4/4 + rho*|w-z|^2/2}, independently for each cell.
    // The four components share one radial cubic solve. No h^2 or tau
    // factor occurs: the common weighted-inner-product factor cancels.
    static LiftedField proximal_quartic(const LiftedField& z, double rho);
    static void proximal_quartic(const LiftedField& z, double rho, LiftedField& result);

    // Form z=Bu+lam/rho inside each cell kernel, avoiding a temporary 4N field.
    // All local inputs are gathered before writing, so pointwise in-place use
    // of the nonlinear output overloads is supported.
    static void proximal_from_gradient(const LiftedField& Bu,
                                       const LiftedField& lam,
                                       double rho,
                                       LiftedField& v,
                                       MBEModel model = MBEModel::slope_selection,
                                       double beta = 2.0);
};

} // namespace mbe

#endif // MBE_2D_NONLINEAR_SOLVER_H
