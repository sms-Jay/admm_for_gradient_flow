#ifndef PFC_3D_ORDER2_LINE_SEARCH_H
#define PFC_3D_ORDER2_LINE_SEARCH_H

#include "Grid.h"

namespace mbe::pfc {

enum class LineSearchReason {
    warmup,
    interior_root,
    lower_endpoint,
    upper_endpoint,
    baseline_tie,
    zero_direction,
    invalid_coefficients,
    root_iteration_limit
};

// Coefficients of dJ(u + step*d)/dstep. The common positive cell-volume
// factor may be omitted, provided it is omitted from all four coefficients.
struct LineSearchPolynomial {
    long double c0 = 0.0L;
    long double c1 = 0.0L;
    long double c2 = 0.0L;
    long double c3 = 0.0L;
};

struct LineSearchResult {
    double step = 1.0;
    // J(u + step*d) - J(u + d), in the supplied coefficients' normalization.
    double predicted_change = 0.0;
    int root_iterations = 0;
    LineSearchReason reason = LineSearchReason::baseline_tie;
    int search_evaluations = 0;
};

// Minimize a strictly convex quartic over minimum_step <= step <= maximum_step.
// The interval must satisfy 0 < minimum_step < 1 < maximum_step < 2.
// Unlike PSD, an ADMM direction need not descend at step=0, so c0 may be positive.
// Numerical failures return the ordinary step=1 and an explicit reason.
LineSearchResult choose_admm_j_step(const LineSearchPolynomial &polynomial, double minimum_step,
                                    double maximum_step);

double positive_stationary_point(long double c0, long double c1, long double c2, long double c3);

const char *line_search_reason_name(LineSearchReason reason) noexcept;

} // namespace mbe::pfc
#endif
