#ifndef MBE_2D_LINE_SEARCH_H
#define MBE_2D_LINE_SEARCH_H

#include "Grid.h"

namespace mbe {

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

// Coefficients of dJ(u + step*d)/dstep. The common positive cell-area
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
    int objective_evaluations = 0;
    int derivative_evaluations = 0;
};

// Minimize a strictly convex quartic over minimum_step <= step <= maximum_step.
// The interval must satisfy 0 < minimum_step < 1 < maximum_step < 2.
// Unlike PSD, an ADMM direction need not descend at step=0, so c0 may be positive.
// Numerical failures return the ordinary step=1 and an explicit reason.
LineSearchResult choose_admm_j_step(const LineSearchPolynomial& polynomial,
                                    double minimum_step,
                                    double maximum_step);

const char* line_search_reason_name(LineSearchReason reason) noexcept;

// NSS searches have rational derivatives rather than the SS cubic. Three
// scalar moment arrays are allocated once and reused by every trial point.
// prepare() borrows its lifted fields until the next prepare() call.
class NSSLineSearch {
  public:
    explicit NSSLineSearch(const Grid& grid);
    void prepare(const LiftedField& slope,
                 const LiftedField& direction_slope,
                 long double linear_derivative,
                 long double quadratic_form,
                 double beta);
    LineSearchResult restricted_step(double minimum_step, double maximum_step) const;
    LineSearchResult positive_step() const;

  private:
    struct Evaluation {
        long double derivative;
        long double curvature;
        long double magnitude;
        bool finite;
    };

    Evaluation evaluate(long double step) const;
    LineSearchResult solve(long double lower,
                           long double upper,
                           int preceding_evaluations = 0,
                           const Evaluation* known_left = nullptr,
                           const Evaluation* known_right = nullptr) const;
    bool relative_change(long double step, long double& change, long double& magnitude) const;
    void block_values(std::size_t index,
                      long double step,
                      long double& squared,
                      long double& dot,
                      long double& direction_squared) const;

    const Grid& grid;
    const LiftedField* slope = nullptr;
    const LiftedField* direction_slope = nullptr;
    CellField slope_squared;
    CellField slope_direction_dot;
    CellField direction_squared;
    long double linear_derivative = 0.0L;
    long double quadratic_form = 0.0L;
    long double origin_derivative = 0.0L;
    double beta = 2.0;
};

} // namespace mbe

#endif // MBE_2D_LINE_SEARCH_H
