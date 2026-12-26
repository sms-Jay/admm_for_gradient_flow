#ifndef MBE_BDF2_SOLVER_H
#define MBE_BDF2_SOLVER_H

#include "BDF2FFTSolver.h"
#include "BDF2Config.h"
#include "Grid.h"
#include "../../SecADMMSolver.h"
#include "lineSearch.h"

#include <cstdint>
#include <functional>
#include <limits>
#include <memory>

namespace mbe {

enum class BDF2Method { admm, admm_search, psd, padmm, secadmm };

struct BDF2Diagnostics {
    int iterations = 0;
    double energy = std::numeric_limits<double>::quiet_NaN();
    double modified_energy = std::numeric_limits<double>::quiet_NaN();
    double certificate_defect = std::numeric_limits<double>::quiet_NaN();
    double pde_scaled_norm = std::numeric_limits<double>::quiet_NaN();
    double pde_tolerance = std::numeric_limits<double>::quiet_NaN();
    double primal_norm = std::numeric_limits<double>::quiet_NaN();
    double dual_norm = std::numeric_limits<double>::quiet_NaN();
    double line_search_step = 1.0;
    double seconds = 0.0;
    std::uint64_t fft_count = 0;
    bool accepted = false;
};

// The one immutable objective shared by ADMM, ADMM-S and PSD.
class TimeStepTarget {
  public:
    TimeStepTarget(const Grid& grid, const BDF2Config& config);
    void assemble(const CellField& u_n, const CellField& u_nm1, const CellField* source = nullptr);
    void residual(const CellField& u, const LiftedField& Bu, CellField& result) const;
    double energy(const CellField& u) const;
    double energy_from_cached_K(const LiftedField& Bu) const;
    double objective(const CellField& u) const;
    double modified_energy(const CellField& u, const CellField& older) const;
    double
    modified_energy(const CellField& u, const CellField& older, double physical_energy) const;
    double certificate(const CellField& u,
                       const CellField& scaled_residual,
                       double new_modified_energy) const;
    double rhs_norm() const;

    double s() const noexcept {
        return effective_step;
    }
    double a0() const noexcept {
        return time_coefficient;
    }
    double a4() const noexcept {
        return fourth_order_coefficient;
    }
    const CellField& rhs_scaled() const noexcept {
        return scaled_rhs;
    }
    const CellField& previous() const {
        return *u_n;
    }
    const CellField& older() const {
        return *u_nm1;
    }

  private:
    const Grid& grid;
    BDF2Config config;
    double effective_step;
    double time_coefficient;
    double fourth_order_coefficient;
    CellField scaled_rhs;
    CellField extrapolated;
    CellField K_extrapolated;
    mutable CellField Ku;
    mutable CellField KKu;
    mutable CellField nonlinear;
    mutable LiftedField slope_force;
    const CellField* u_n = nullptr;
    const CellField* u_nm1 = nullptr;
    const CellField* source = nullptr;
    double old_modified_energy = std::numeric_limits<double>::quiet_NaN();
    double rhs_magnitude = std::numeric_limits<double>::quiet_NaN();
};

struct BDF2SolveOptions {
    const CellField* source = nullptr;
    const CellField* initial_guess = nullptr;
    std::function<void(int, const CellField&, const BDF2Diagnostics&)> observer;
};

struct BDF2ADMMState {
    LiftedField v;
    LiftedField lambda;
    bool has_warm_start = false;
    secadmm::mbe::History prediction_history{};
};

class BDF2Solver {
  public:
    BDF2Solver(const Grid& grid, const BDF2Config& config, BDF2Method method);
    BDF2Diagnostics solve_time_step(const CellField& u_n,
                                    const CellField& u_nm1,
                                    CellField& candidate,
                                    const BDF2SolveOptions& options = {});
    const TimeStepTarget& target() const noexcept {
        return frozen_target;
    }
    BDF2ADMMState export_state() const {
        return {v, lambda, has_warm_start, prediction_history};
    }
    void import_state(const BDF2ADMMState& state);

  private:
    BDF2Diagnostics evaluate(const CellField& u, int iteration, bool force_full = true);
    double search_admm(const CellField& current,
                       const CellField& trial,
                       const LiftedField& current_slope,
                       const LiftedField& trial_slope);
    double search_psd();
    BDF2Diagnostics solve_admm(CellField& candidate, const BDF2SolveOptions& options);
    BDF2Diagnostics solve_psd(CellField& candidate, const BDF2SolveOptions& options);

    const Grid& grid;
    BDF2Config config;
    BDF2Method method;
    TimeStepTarget frozen_target;
    BDF2FFTSolver fft;
    CellField residual;
    CellField direction;
    CellField K_direction;
    CellField linear_rhs;
    CellField trial;
    LiftedField Bu;
    LiftedField Bu_trial;
    LiftedField B_direction;
    LiftedField v;
    LiftedField lambda;
    LiftedField force;
    std::unique_ptr<NSSLineSearch> nss_search;
    using Shifted = secadmm::mbe::SecADMMSolver<4>;
    std::unique_ptr<Shifted> shifted;
    secadmm::mbe::History prediction_history;
    bool has_warm_start = false;
};

} // namespace mbe

#endif
