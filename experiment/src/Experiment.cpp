#include "Experiment.h"
#include "SecProfile.h"
#include "MBE/code/SecADMMSolver.h"
#include "PFC/code/SecADMMSolver.h"
#include <type_traits>
#include "PFCTransforms.h"
#include "Parallel.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <ctime>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace mbe::pfc {
void proximal_quartic(const CellField&, const CellField&, double, CellField&);
double positive_stationary_point(long double, long double, long double, long double);
}
namespace experiment {
using namespace mbe;
using mbe::pfc::FourierField;
using mbe::pfc::FFTSolver;
using Clock = std::chrono::steady_clock;
namespace fs = std::filesystem;
#ifndef EXPERIMENT_SOURCE_HASH
#define EXPERIMENT_SOURCE_HASH "unrecorded_manual_build"
#endif
#ifndef __VERSION__
#define __VERSION__ "MSVC"
#endif
constexpr double pi = 3.14159265358979323846;
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
double seconds(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}
double process_cpu_seconds() {
#ifdef _WIN32
    FILETIME created, exited, kernel, user;
    if (!GetProcessTimes(GetCurrentProcess(), &created, &exited, &kernel, &user))
        throw std::runtime_error("Cannot read process CPU time.");
    const auto ticks = [](const FILETIME& value) {
        return (static_cast<std::uint64_t>(value.dwHighDateTime) << 32) | value.dwLowDateTime;
    };
    return (ticks(kernel)+ticks(user))*1e-7;
#else
    return static_cast<double>(std::clock())/CLOCKS_PER_SEC;
#endif
}
std::string trim(std::string s) {
    auto a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos)
        return {};
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
void Parameters::set(const std::string& raw, const std::string& text) {
    const auto key = trim(raw), value = trim(text);
    if (key=="sec_variant") {sec_variant=value;return;}
    if (key=="grid_normalized" || key=="regularity_safe") {
        if(value!="true" && value!="false") throw std::runtime_error("Expected true/false");
        (key=="grid_normalized"?grid_normalized:regularity_safe)=value=="true";
        return;
    }
    if (key == "benchmark") { benchmark = value; return; }
    if (key == "role") { role = value; return; }
    if (key == "restart") {
        if (value != "true" && value != "false") throw std::runtime_error("Invalid restart flag.");
        restart = value == "true"; return;
    }
    if (key == "notes") { notes = value; return; }
    if (key == "reference_scheme") { reference_scheme = value; return; }
    if (key == "start_time" || key == "rho_reference" || key == "rho_ratio") {
        std::size_t used = 0;
        const double number = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(number))
            throw std::runtime_error("Invalid number: " + key);
        if (key == "start_time") start_time = number;
        if (key == "rho_reference") rho_reference = number;
        if (key == "rho_ratio") rho_ratio = number;
        return;
    }
    if (key == "id") {
        id = value;
        return;
    }
    if (key == "study") {
        study = value;
        return;
    }
    if (key == "model") {
        model = value;
        return;
    }
    if (key == "method") {
        method = value;
        return;
    }
    if (key == "initial") {
        initial = value;
        return;
    }
    if (key == "source") {
        source = value;
        return;
    }
    if (key == "mode") {
        mode = value;
        return;
    }
    if (key == "replay") {
        replay = value;
        return;
    }
    if (key == "output") {
        output = value;
        return;
    }
    if (key == "reference") {
        reference = value;
        return;
    }
    if (key == "snapshots") {
        snapshots = value;
        return;
    }
    if (key == "replay_times") {
        replay_times = value;
        return;
    }
    if (key == "rho_policy") {
        rho_policy = value;
        return;
    }
    if (key == "nx") {
        std::size_t used = 0;
        nx = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "ny") {
        std::size_t used = 0;
        ny = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "order") {
        std::size_t used = 0;
        order = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "steps") {
        std::size_t used = 0;
        steps = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "threads") {
        std::size_t used = 0;
        threads = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "max_iterations") {
        std::size_t used = 0;
        max_iterations = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "history_step") {
        std::size_t used = 0;
        history_step = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "repeat") {
        std::size_t used = 0;
        repeat = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "rng_grid") {
        std::size_t used = 0;
        rng_grid = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "stop_after") {
        std::size_t used = 0;
        stop_after = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "checkpoint_every") {
        std::size_t used = 0;
        checkpoint_every = std::stoi(value, &used);
        if (used != value.size())
            throw std::runtime_error("Invalid integer: " + key);
        return;
    }
    if (key == "lx") {
        std::size_t used = 0;
        lx = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(lx))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "ly") {
        std::size_t used = 0;
        ly = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(ly))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "final_time") {
        std::size_t used = 0;
        final_time = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(final_time))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "epsilon") {
        std::size_t used = 0;
        epsilon = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(epsilon))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "mean") {
        std::size_t used = 0;
        mean = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(mean))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "amplitude") {
        std::size_t used = 0;
        amplitude = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(amplitude))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "rho") {
        std::size_t used = 0;
        rho = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(rho))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "beta") {
        std::size_t used = 0;
        beta = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(beta))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "mobility") {
        std::size_t used = 0;
        mobility = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(mobility))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "sigma") {
        std::size_t used = 0;
        sigma = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(sigma))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "tolerance") {
        std::size_t used = 0;
        tolerance = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(tolerance))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "state_tolerance") {
        std::size_t used = 0;
        state_tolerance = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(state_tolerance))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "absolute_tolerance") {
        std::size_t used = 0;
        absolute_tolerance = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(absolute_tolerance) || absolute_tolerance < 0)
            throw std::runtime_error("Invalid absolute tolerance.");
        return;
    }
    if (key == "seed") {
        std::size_t used = 0;
        seed = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(seed))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "radius") {
        std::size_t used = 0;
        radius = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(radius))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "requested_ly") {
        std::size_t used = 0;
        requested_ly = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(requested_ly))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "fixed_alpha") {
        std::size_t used = 0;
        fixed_alpha = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(fixed_alpha))
            throw std::runtime_error("Invalid number: " + key);
        return;
    }
    if (key == "sweep_diagnostics") {
        if (value != "true" && value != "false")
            throw std::runtime_error("Expected boolean: " + key);
        sweep_diagnostics = value == "true";
        return;
    }
    if (key == "reuse_accepted" || key == "padmm_diagnostics") {
        if (value != "true" && value != "false")
            throw std::runtime_error("Expected a boolean for " + key);
        (key == "reuse_accepted" ? reuse_accepted : padmm_diagnostics) = value == "true";
        return;
    }
    if (key == "cold") {
        if (value != "true" && value != "false")
            throw std::runtime_error("Expected boolean: " + key);
        cold = value == "true";
        return;
    }
    if (key == "full_state") {
        if (value != "true" && value != "false")
            throw std::runtime_error("Expected boolean: " + key);
        full_state = value == "true";
        return;
    }
    if (key == "capture") {
        if (value != "true" && value != "false")
            throw std::runtime_error("Expected boolean: " + key);
        capture = value == "true";
        return;
    }
    if (key == "resume") {
        if (value != "true" && value != "false")
            throw std::runtime_error("Expected boolean: " + key);
        resume = value == "true";
        return;
    }
    throw std::runtime_error("Unknown parameter: " + key);
}
void Parameters::validate() {
    if (ny == 0)
        ny = nx;
    if (ly == 0)
        ly = lx;
    if (model != "SS" && model != "NSS" && model != "PFC")
        throw std::runtime_error("Unknown model.");
    if (method != "ADMM" && method != "ADMM_J" && method != "PSD" &&
        method != "PADMM" && method != "PR" && !shifted())
        throw std::runtime_error("Unknown method.");
    if(grid_normalized && !(absolute_tolerance>0)) throw std::runtime_error("Set grid tolerance.");
    if(shifted() && (mode=="algebra" || full_state)) throw std::runtime_error("Use the original residual in time stepping.");
    const std::string variants=" opt cardano cold_newton normalized precompute ";
    if(sec_variant.empty() || sec_variant.find(' ')!=std::string::npos || variants.find(" "+sec_variant+" ")==std::string::npos)
        throw std::runtime_error("Unknown sec_variant.");
    if (padmm_diagnostics && (method != "PADMM" || study != "E11"))
        throw std::runtime_error("PADMM diagnostics require the E11 PADMM driver.");
    if (!(fixed_alpha > 0 && fixed_alpha < 2) || (method != "ADMM" && fixed_alpha != 1))
        throw std::runtime_error("Fixed relaxation requires method=ADMM and 0 < fixed_alpha < 2.");
    if (sweep_diagnostics && method != "ADMM" && method != "ADMM_J")
        throw std::runtime_error("Sweep diagnostics are available for ADMM and ADMM_J.");
    if (checkpoint_every < 0 || stop_after < 0 || stop_after > steps || seed != std::floor(seed) ||
        seed >= 18446744073709551616.0)
        throw std::runtime_error("Invalid checkpoint, stop step or random seed.");
    if (source != "none" &&
        (std::abs(lx - 2 * pi) > 1e-12 || std::abs(ly - 2 * pi) > 1e-12))
        throw std::runtime_error("Registered manufactured/algebraic cases require (0,2*pi)^2.");
    if (order != 1 && order != 2)
        throw std::runtime_error("order must be 1 or 2.");
    if (nx < 4 || ny < 4 || steps < 1 || threads < 1 || threads > 16 || repeat < 1 ||
        max_iterations < 1 || rng_grid < 4)
        throw std::runtime_error("Invalid grid, steps, threads or repetitions.");
    if (lx <= 0 || ly <= 0 || final_time <= 0 || rho <= 0 || mobility <= 0 || tolerance <= 0 ||
        state_tolerance <= 0 || epsilon < 0 || sigma < .0625 || beta < 1 || seed < 0 || radius <= 0)
        throw std::runtime_error("Invalid physical or solver parameters.");
    if (mode != "evolution" && mode != "algebra" && mode != "replay" && mode != "window")
        throw std::runtime_error("Unknown mode.");
    if (source != "none" && source != "semidiscrete" && source != "continuous")
        throw std::runtime_error("Unknown source.");
    if (initial != "mms" && initial != "two_mode" && initial != "pfc_smooth" &&
        initial != "random" && initial != "single" && initial != "multi" && initial != "constant" &&
        initial != "literature_mms" && initial != "psd_algebra" &&
        initial != "literature_random" && initial != "pfc_li_qiao")
        throw std::runtime_error("Unknown initial condition.");
    if (initial == "psd_algebra" && (mode != "algebra" || model != "SS" ||
                                     std::abs(lx - 1) > 1e-12 || std::abs(ly - 1) > 1e-12))
        throw std::runtime_error("PSD algebra benchmark requires SS on the unit periodic square.");
    if (start_time < 0 || rho_reference < 0 || rho_ratio <= 0)
        throw std::runtime_error("Invalid segment origin or rho policy.");
    if (absolute_tolerance > 0 && full_state)
        throw std::runtime_error("Absolute residual stopping cannot require an auxiliary-state tolerance.");
}
void Parameters::write(std::ostream& out) const {
    out << std::setprecision(17);
    out << "id=" << id << '\n';
    out << "study=" << study << '\n';
    out << "model=" << model << '\n';
    out << "method=" << method << '\n';
    if(study=="E12" || shifted() || grid_normalized)
        out<<"sec_variant="<<sec_variant<<"\nregularity_safe="<<(regularity_safe?"true":"false")
           <<"\ngrid_normalized="<<(grid_normalized?"true":"false")<<'\n';
    if (reuse_accepted) out << "reuse_accepted=true\n";
    if (padmm_diagnostics) out << "padmm_diagnostics=true\n";
    if (fixed_alpha != 1 || sweep_diagnostics)
        out << "fixed_alpha=" << fixed_alpha << '\n';
    if (sweep_diagnostics)
        out << "sweep_diagnostics=true\n";
    out << "initial=" << initial << '\n';
    out << "source=" << source << '\n';
    out << "mode=" << mode << '\n';
    out << "replay=" << replay << '\n';
    out << "reference=" << reference << '\n';
    out << "snapshots=" << snapshots << '\n';
    out << "replay_times=" << replay_times << '\n';
    out << "rho_policy=" << rho_policy << '\n';
    out << "nx=" << nx << '\n';
    out << "ny=" << ny << '\n';
    out << "order=" << order << '\n';
    out << "steps=" << steps << '\n';
    out << "threads=" << threads << '\n';
    out << "max_iterations=" << max_iterations << '\n';
    out << "checkpoint_every=" << checkpoint_every << '\n';
    out << "history_step=" << history_step << '\n';
    out << "repeat=" << repeat << '\n';
    out << "rng_grid=" << rng_grid << '\n';
    out << "lx=" << lx << '\n';
    out << "ly=" << ly << '\n';
    out << "final_time=" << final_time << '\n';
    out << "epsilon=" << epsilon << '\n';
    out << "mean=" << mean << '\n';
    out << "amplitude=" << amplitude << '\n';
    out << "rho=" << rho << '\n';
    out << "beta=" << beta << '\n';
    out << "mobility=" << mobility << '\n';
    out << "sigma=" << sigma << '\n';
    out << "tolerance=" << tolerance << '\n';
    out << "state_tolerance=" << state_tolerance << '\n';
    if (absolute_tolerance > 0)
        out << "absolute_tolerance=" << absolute_tolerance << '\n';
    out << "seed=" << seed << '\n';
    out << "radius=" << radius << '\n';
    out << "requested_ly=" << requested_ly << '\n';
    out << "cold=" << (cold ? "true" : "false") << '\n';
    out << "full_state=" << (full_state ? "true" : "false") << '\n';
    out << "capture=" << (capture ? "true" : "false") << '\n';
    out << "benchmark=" << benchmark << '\n';
    out << "role=" << role << '\n';
    out << "restart=" << (restart ? "true" : "false") << '\n';
    out << "notes=" << notes << '\n';
    out << "reference_scheme=" << reference_scheme << '\n';
    out << "start_time=" << start_time << '\n';
    out << "rho_reference=" << rho_reference << '\n';
    out << "rho_ratio=" << rho_ratio << '\n';
}

// FFT normalization and all nonlinear kernels are the production implementations.
// This target fixes one unscaled J for every experimental stopping/cost comparison.
class Target {
  public:
    const Grid& grid;
    const Parameters& p;
    FFTSolver fft;
    SecProfile profile;
    double residual_work=nan, energy_dissipation=nan, previous_energy=nan, energy_bound=nan;
    bool pfc, second = false;
    double tau, s, a = 1, eta = 0, mean, c;
    CellField k, q, b, old, older, forcing, work, work2, nonlinear;
    LiftedField slope, force;
    FourierField hat, rhs, old_hat, older_hat;
    std::uint64_t forward_count = 0, inverse_count = 0;
    Target(const Grid& g, const Parameters& parameters)
        : grid(g), p(parameters), fft(g), pfc(p.model == "PFC"), tau(p.final_time / p.steps),
          s(p.mobility * tau), mean(p.mean), c(pfc ? p.epsilon : (p.model == "NSS" ? p.beta : 1)),
          k(g.get_cell_count()), q(k.size()), b(k.size()), old(k.size()), older(k.size()),
          forcing(k.size()), work(k.size()), work2(k.size()), nonlinear(k.size()),
          slope(g.make_lifted_field()), force(g.make_lifted_field()), hat(k.size()), rhs(k.size()),
          old_hat(k.size()), older_hat(k.size()) {
        for (int i = 0; i < g.get_nx(); ++i)
            for (int j = 0; j < g.get_ny(); ++j) {
                double x = std::sin(pi * std::min(i, g.get_nx() - i) / g.get_nx());
                double y = std::sin(pi * std::min(j, g.get_ny() - j) / g.get_ny());
                k[g.idx_center(i, j)] = 4 * (x * x / (g.get_hx() * g.get_hx()) +
                                             y * y / (g.get_hy() * g.get_hy()));
            }
    }
    void forward(const CellField& u, FourierField& z) {
        const auto start=Clock::now();
        fft.forward(u, z);
        profile.forward+=seconds(start);
        ++forward_count;
    }
    void inverse(const FourierField& z, CellField& u) {
        const auto start=Clock::now();
        fft.inverse(z, u);
        profile.inverse+=seconds(start);
        ++inverse_count;
    }
    void project(CellField& u) const {
        if (pfc) {
            double m = grid.cell_mean(u);
            for (auto& x : u)
                x -= m;
        }
    }
    MBEModel model() const {
        return p.model == "NSS" ? MBEModel::no_slope_selection : MBEModel::slope_selection;
    }
    void assemble(const CellField& un, const CellField& unm1, const CellField& source, bool bdf) {
        old = un;
        older = unm1;
        forcing = source;
        second = bdf;
        mean = grid.cell_mean(un);
        a = second ? 1.5 : 1;
        eta = second ? p.sigma * c * c * s : 0;
        if (pfc) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
            for (std::size_t i = 0; i < un.size(); ++i)
                work[i] = un[i] - mean;
            forward(work, old_hat);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
            for (std::size_t i = 0; i < un.size(); ++i)
                work[i] = unm1[i] - mean;
            forward(work, older_hat);
        } else {
            forward(un, old_hat);
            forward(unm1, older_hat);
        }
        forward(source, hat);
        for (std::size_t i = 0; i < k.size(); ++i) {
            double z = k[i];
            auto history = second ? 2.0 * old_hat[i] - .5 * older_hat[i] : old_hat[i];
            auto ext = second ? 2.0 * old_hat[i] - older_hat[i] : old_hat[i];
            if (pfc) {
                q[i] = z > 0 ? a / (s * z) + (1 - z) * (1 - z) + eta * z : 0;
                rhs[i] = z > 0 ? history / (s * z) + c * ext + eta * z * old_hat[i] +
                                     hat[i] / (p.mobility * z)
                               : 0;
            } else {
                q[i] = a / s + (p.epsilon * p.epsilon + eta) * z * z;
                rhs[i] = history / s + c * z * ext + eta * z * z * old_hat[i] + hat[i] / p.mobility;
            }
        }
        inverse(rhs, b);
    }
    void apply_Q(const CellField& u, CellField& result) {
        if (pfc) {
            const double average = grid.cell_mean(u);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
            for (std::size_t i = 0; i < u.size(); ++i)
                work2[i] = u[i] - average;
            forward(work2, hat);
        } else
            forward(u, hat);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
        for (std::size_t i = 0; i < k.size(); ++i)
            hat[i] *= q[i];
        inverse(hat, result);
    }
    void gradient_nonlinear(const CellField& u, CellField& result) {
        if (pfc) {
            result.resize(u.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
            for (std::size_t i = 0; i < u.size(); ++i)
                result[i] = u[i] * u[i] * u[i];
        } else {
            grid.B_h(u, slope);
            NonlinearSolver::convex_gradient(slope, model(), p.beta, force);
            grid.Bstar_h(force, result);
        }
    }
    void residual(const CellField& u, CellField& result) {
        apply_Q(u, result);
        gradient_nonlinear(u, nonlinear);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
        for (std::size_t i = 0; i < u.size(); ++i)
            result[i] += nonlinear[i] - b[i];
        project(result);
    }
    // The FFT coefficients are the authoritative linear state. Evaluating
    // Q*uhat - rhs before transforming avoids a round trip through a rounded
    // physical field followed by a stiff fourth-order multiplier.
    // All three solvers use this same original, unscaled target gradient.
    void residual_spectral(const CellField& u, const FourierField& uhat, CellField& result) {
        gradient_nonlinear(u, nonlinear);
        forward(nonlinear, hat);
        for (std::size_t i = 0; i < hat.size(); ++i)
            hat[i] += q[i] * uhat[i] - rhs[i];
        if (pfc) hat[0] = 0;
        inverse(hat, result);
        project(result);
    }
    void algebra(const CellField& exact) {
        FourierField exact_hat;
        forward(exact, exact_hat);
        gradient_nonlinear(exact, nonlinear);
        forward(nonlinear, rhs);
        for (std::size_t i = 0; i < rhs.size(); ++i)
            rhs[i] += q[i] * exact_hat[i];
        if (pfc) rhs[0] = 0;
        inverse(rhs, b);
    }
    double dot(const CellField& x, const CellField& y) const {
        return grid.cell_inner_product(x, y);
    }
    double norm(const CellField& x) const {
        return grid.cell_l2_norm(x);
    }
    double nonlinear_energy(const CellField& u) {
        long double total = 0;
        if (pfc) {
            for (double x : u) {
                long double z = x;
                total += z * z * z * z / 4;
            }
        } else {
            grid.B_h(u, slope);
            for (std::size_t i = 0; i < u.size(); ++i) {
                long double z = 0;
                for (int j = 0; j < 4; ++j)
                    z += (long double)slope[j][i] * slope[j][i];
                total += NonlinearSolver::convex_slope_density(z, model(), p.beta);
            }
        }
        return static_cast<double>(total * grid.get_h2());
    }
    double objective(const CellField& u) {
        apply_Q(u, work);
        return .5 * dot(u, work) - dot(b, u) + nonlinear_energy(u);
    }
    double physical_energy(const CellField& u) {
        grid.K_h(u, work);
        long double total = 0;
        if (pfc) {
            for (std::size_t i = 0; i < u.size(); ++i) {
                long double x = u[i], z = x - work[i];
                total += .5L * z * z + .25L * x * x * x * x - .5L * p.epsilon * x * x;
            }
        } else {
            grid.B_h(u, slope);
            for (std::size_t i = 0; i < u.size(); ++i) {
                long double z = 0;
                for (int j = 0; j < 4; ++j)
                    z += (long double)slope[j][i] * slope[j][i];
                total += .5L * p.epsilon * p.epsilon * work[i] * work[i] +
                         NonlinearSolver::physical_slope_density(z, model());
            }
        }
        return static_cast<double>(total * grid.get_h2());
    }
    double negative_norm(const CellField& u) {
        forward(u, hat);
        long double total = 0;
        for (std::size_t i = 1; i < k.size(); ++i)
            total += std::norm(hat[i]) / k[i];
        return static_cast<double>(total * grid.get_h2() / k.size());
    }
    double metric(const CellField& u) {
        return pfc ? negative_norm(u) : dot(u, u);
    }
    double modified(const CellField& u, const CellField& prev, double energy) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
        for (std::size_t i = 0; i < u.size(); ++i)
            work2[i] = u[i] - prev[i];
        double correction = metric(work2) / (4 * s);
        if (pfc)
            correction += c * .5 * dot(work2, work2);
        else {
            grid.K_h(work2, work);
            correction += c * .5 * dot(work2, work);
        }
        return energy + correction;
    }
    double
    certificate(const CellField& u, const CellField& r, double energy, double modified_energy) {
        CellField increment(u.size()), difference(u.size());
        for (std::size_t i = 0; i < u.size(); ++i) {
            increment[i] = u[i] - old[i];
            difference[i] = increment[i] - (old[i] - older[i]);
        }
        const double old_energy = physical_energy(old);
        double previous = second ? modified(old, older, old_energy) : old_energy;
        double dissipation = metric(increment) / s;
        if (second) {
            grid.K_h(increment, work);
            dissipation += eta * (pfc ? dot(increment, work) : dot(work, work));
            if (pfc)
                dissipation -= .5 * c * dot(increment, increment);
            else
                dissipation -= .5 * c * dot(increment, work);
            dissipation += metric(difference) / (4 * s);
            if (pfc)
                dissipation += .5 * c * dot(difference, difference);
            else {
                grid.K_h(difference, work);
                dissipation += .5 * c * dot(difference, work);
            }
        }
        double source_work;
        if (pfc) {
            forward(forcing, hat);
            hat[0] = 0;
            for (std::size_t i = 1; i < k.size(); ++i)
                hat[i] /= k[i];
            inverse(hat, work);
            source_work = dot(work, increment) / p.mobility;
        } else
            source_work = dot(forcing, increment) / p.mobility;
        residual_work = dot(r, increment);
        energy_dissipation = dissipation;
        previous_energy = previous;
        return (second ? modified_energy : energy) - previous + dissipation - residual_work -
               source_work;
    }
    double physical_residual(const CellField& u) {
        // Independent real-space stencil evaluation, not M*K applied to the cached r.
        CellField ku, kku, mu, result, old_k, ext(u.size());
        grid.K_h(u, ku);
        grid.K_h(ku, kku);
        grid.K_h(old, old_k);
        for (std::size_t i = 0; i < u.size(); ++i)
            ext[i] = second ? 2 * old[i] - older[i] : old[i];
        if (pfc) {
            mu.resize(u.size());
            for (std::size_t i = 0; i < u.size(); ++i)
                mu[i] = u[i] - 2 * ku[i] + kku[i] + u[i] * u[i] * u[i] - c * ext[i] +
                        eta * (ku[i] - old_k[i]);
            grid.K_h(mu, result);
        } else {
            gradient_nonlinear(u, result);
            grid.K_h(ext, mu);
            grid.K_h(old_k, work2);
            // work2 is K^2 old; mu is K of the explicit extrapolation.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
            for (std::size_t i = 0; i < u.size(); ++i)
                result[i] += (p.epsilon * p.epsilon + eta) * kku[i] - c * mu[i] - eta * work2[i];
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (grid.get_cell_count() > 2048)
#endif
        for (std::size_t i = 0; i < u.size(); ++i)
            result[i] = ((a * (u[i] - old[i]) - (second ? .5 * (old[i] - older[i]) : 0)) / tau) +
                        p.mobility * result[i] - forcing[i];
        return norm(result);
    }
};

// The stored multiplier always belongs to the original constraint Bu-v=0.
// Only the two penalties change when part of Q is assigned to F.
struct ShiftParams {
    double shift = nan, mu = nan, L = nan, rho = nan, s_lin = nan, t_prox = nan, q_est = nan;
};
ShiftParams split_parameters(Target& t) {
    const auto& p = t.p;
    if (p.method == "PR")
        return {0, nan, nan, p.rho, p.rho, p.rho, nan};
    double c = std::numeric_limits<double>::infinity(), peak = 0;
    if (p.model == "SS") t.grid.B_h(t.old, t.slope);
    const bool nss = p.model == "NSS";
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.k.size()>2048) reduction(min:c) reduction(max:peak)
    for (std::size_t i = 0; i < t.k.size(); ++i) {
        if (t.k[i] > 0) c = std::min(c, t.pfc ? t.q[i] : t.q[i]/t.k[i]);
        if (nss) continue;
        double a = 0;
        if (t.pfc) a = t.old[i]*t.old[i];
        else for (int j=0; j<4; ++j) a += t.slope[j][i]*t.slope[j][i];
        peak = std::max(peak,a);
    }
    const double mu = nss ? p.beta-1 : 0, L = nss ? p.beta+.125 : 3*peak;
    const double rho = std::sqrt((c+mu)*(c+L)), tp = rho+c;
    const double sl = (c*(mu+L)+mu*L)/tp; // valid also for a zero quartic input
    const double sum = std::sqrt(c+mu)+std::sqrt(c+L), q = (L-mu)/(sum*sum);
    if (!(c>0 && mu>=0 && L>=mu && rho>0 && sl>=0 && tp>0 && q>=0 && q<=1 &&
          std::isfinite(c+L+rho+tp+sl) &&
          std::abs(tp-sl-2*c)<=32*std::numeric_limits<double>::epsilon()*tp))
        throw std::runtime_error("Invalid PADMM splitting parameters.");
    return {c,mu,L,rho,sl,tp,q};
}

struct AbsoluteVerification {
    int first_below_tolerance = -1;
    double maintained_residual = nan, grid_residual = nan, seconds = 0;
    double scale=1;
    std::uint64_t forward_fft = 0, inverse_fft = 0;
};

// Read-only observer. The state-difference estimate is for the fixed, unit
// ADMM map, not a sequence of different relaxed maps.
bool trace_nss_dr(const Parameters& p) {
    return p.study == "E9b_NSS_beta1_contraction" && p.model == "NSS" &&
           p.method == "ADMM" && p.fixed_alpha == 1 && p.beta == 1 &&
           p.mode == "window" && !p.restart && p.order == 2 && p.absolute_tolerance > 0;
}

struct NSSIncrement {
    double kappa = 0, dz = nan, prox = nan, identity_error = nan, z0 = nan, z1 = nan;
    void measure(const Target& t, const LiftedField& x, const LiftedField& next_x,
                 const LiftedField& lambda, const LiftedField& next_lambda,
                 const LiftedField& v) {
        // Both multipliers are unscaled. Use the actual trial state for dz
        // and the proximal output independently for the identity check.
        double sd = 0, sp = 0, se = 0, s0 = 0, s1 = 0;
        for (int j = 0; j < 4; ++j)
            for (std::size_t i = 0; i < t.k.size(); ++i) {
                const double a = x[j][i] - lambda[j][i] / t.p.rho;
                const double b = next_x[j][i] - next_lambda[j][i] / t.p.rho;
                const double d = b - a, e = v[j][i] - x[j][i];
                sd += d*d;
                sp += e*e;
                se += (d-e)*(d-e);
                s0 += a*a;
                s1 += b*b;
            }
        const auto norm = [&](double s) { return std::sqrt(t.grid.get_h2()*s); };
        dz = norm(sd);
        prox = norm(sp);
        identity_error = norm(se);
        z0 = norm(s0);
        z1 = norm(s1);
    }
};

struct Iteration {
    AbsoluteVerification absolute;
    ShiftParams parameters;
    bool reused = false;
    double acceptance_seconds = 0, verification_cpu = 0, diagnostic_seconds = 0;
    std::uint64_t acceptance_fft = 0;
    int k = 0, common_k = -1, searches = 0, ordinary_corrections = 0;
    double residual = nan, primal = nan, dual = nan, alpha = 1, common_seconds = nan, elapsed = 0;
    double energy = nan, modified = nan, certificate = nan, physical = nan;
    double reconstruction_residual = nan;
    double cpu_seconds = 0;
    std::string stop_reason = "iteration_limit";
    bool accepted = false, warm = false;
};
// Optional observations at the residual check, before energy certification.
// Keeping the trace in memory excludes per-iteration file I/O.
struct GridObservation {
    AbsoluteVerification residual;
    std::uint64_t forward, inverse;
    double seconds;
};
struct Solver {
    Target& t;
    const Parameters& p;
    CellField u, trial, d, r, linear, scalar_v, scalar_lambda, trial_lambda, direct_r;
    LiftedField Bu, Btrial, Bd, v, lambda, lambda_trial, force;
    FourierField spectrum, dhat, uhat;
    NSSLineSearch nss;
    bool warm = false;
    bool spectral_state = false;
    std::ostream* absolute_history = nullptr;
    std::vector<GridObservation>* observations = nullptr;
    // Denominator used by the maintained projected-gradient test, per solve.
    double normalization_scale = 1.0;
    using MBESec=secadmm::mbe::SecADMMSolver<4>;
    using PFCSec=secadmm::pfc::SecADMMSolver;
    MBESec mbe_sec;
    PFCSec pfc_sec;
    CellField previous2;
    double coercivity[2]={0,0};
    double s_before=nan,s_raw=nan,s_denom=nan;
    int predict_count=0;
    bool prediction_enabled() const {
        return p.method=="SECADMM" || p.method=="PREDICT";
    }
    template<class K>
    void sec_sweep(K& kernel,Iteration& out,int step) {
        constexpr bool scalar=std::is_same_v<K,PFCSec>;
        using V=typename K::View;
        V x,w,mult,Y,pred;
        if constexpr(scalar) {
            x={u.data()}; w={scalar_v.data()}; mult={scalar_lambda.data()};
            Y={linear.data()}; pred={trial.data()};
        } else {
            x=K::view(Bu); w=K::view(v); mult=K::view(lambda);
            Y=K::view(force); pred=K::view(Btrial);
        }
        auto& z=t.profile;
        auto& opt=kernel.options;
        const auto& variant=p.sec_variant;
        const auto n=u.size();
        const bool initial=!out.k;
        auto tic=Clock::now();
        bool predicted=false;
        predict_count=0;
        if(initial) {
            opt={};
            opt.secant=p.method!="PADMM" && p.method!="PADMM_OPT" && p.method!="PREDICT";
            if(variant=="cold_newton") opt.root=secadmm::Root::cold;
            if(variant=="normalized") opt.root=secadmm::Root::normalized;
            if(variant=="cardano") opt.root=secadmm::Root::analytic;
            if(!scalar) t.grid.B_h(u,Bu);
            double& c=coercivity[t.second];
            if(!c) {
                if constexpr(scalar) c=K::coercivity(t.q);
                else {
                    c=std::numeric_limits<double>::infinity();
                    for(std::size_t i=1;i<n;++i) c=std::min(c,t.q[i]/t.k[i]);
                }
            }
            kernel.begin(c,x,w);
            z.parameters+=seconds(tic);
            tic=Clock::now();
            if(prediction_enabled()){
                const bool window=(p.mode=="window" && !p.restart) || p.mode=="replay";
                const bool safe=p.regularity_safe && !scalar && !window;
                const int available=step+int(window);
                if(available>=2) {
                    predict_count=std::min(3,available-int(safe));
                    predicted=true;
                    ++z.predictions;
                    // B is linear. Extrapolate the accepted scalar arrays first.
#pragma omp parallel for simd schedule(static) num_threads(p.threads) if(n>=2048)
                    for(std::size_t i=0;i<n;++i) {
                        const double a=t.old[i],diff=a-t.older[i];
                        trial[i]=predict_count==3?3*diff+previous2[i]:(predict_count==2?a+diff:a);
                    }
                    if constexpr(!scalar) t.grid.B_h(trial,Btrial);
                } else {
                    for(auto ptr:mult) std::fill_n(ptr,n,0.);
                }
            }
            z.prediction+=seconds(tic);
        }
        if(!predicted) ++z.prox_calls;
        kernel.sweep(x,w,mult,Y,predicted?&pred:nullptr);
        if(predicted) z.secant+=kernel.proximal_seconds;
        else z.proximal+=kernel.proximal_seconds;
        z.secant+=kernel.secant_seconds;
        z.secants+=opt.secant;
        z.clamps+=kernel.clamped;
        z.tiny+=kernel.tiny;
        z.fallbacks+=kernel.fallbacks;
        s_before=kernel.previous_s; s_raw=kernel.raw; s_denom=kernel.denominator;
        out.parameters={kernel.shift,kernel.mu,kernel.L,s_before+kernel.shift,kernel.s,kernel.t,nan};
        if(kernel.t-kernel.s+1e-14*kernel.t<kernel.shift)
            throw std::runtime_error("SecADMM guard failure");
        tic=Clock::now();
        if constexpr(!scalar) {
            t.grid.Bstar_h(force,linear);
            z.adjoint+=seconds(tic);
        }
        t.forward(linear,uhat);
        tic=Clock::now();
        if(variant=="precompute") {
            if(scalar) uhat[0]=n*t.mean;
#pragma omp parallel for simd schedule(static) num_threads(p.threads) if(n>=2048)
            for(std::size_t i=scalar?1:0;i<n;++i) d[i]=t.q[i]+kernel.s*(scalar?1:t.k[i]);
#pragma omp parallel for schedule(static) num_threads(p.threads) if(n>=2048)
            for(std::size_t i=scalar?1:0;i<n;++i) uhat[i]=(t.rhs[i]+uhat[i])/d[i];
        } else if constexpr(scalar) K::solve_modes(uhat,t.q,t.rhs,kernel.s,t.mean,p.threads);
        else {
#pragma omp parallel for schedule(static) num_threads(p.threads) if(n>=2048)
            for(std::size_t i=0;i<n;++i) uhat[i]=(t.rhs[i]+uhat[i])/(t.q[i]+kernel.s*t.k[i]);
        }
        z.fourier+=seconds(tic);
        t.inverse(uhat,u);
        ++z.linear_solves; z.linear_fft+=2;
        if constexpr(!scalar) {
            tic=Clock::now();
            t.grid.B_h(u,Bu);
            z.gradient+=seconds(tic);
        }
    }
    void sec_finish(Iteration& out){
        const auto tic=Clock::now();
        double sum=0;
        const double s=out.parameters.s_lin;
        const auto n=u.size();
#pragma omp parallel for schedule(static) num_threads(p.threads) if(n>=2048) reduction(+:sum)
        for(std::size_t i=0;i<n;++i) {
            if(t.pfc){
                scalar_lambda[i]=s*u[i]-linear[i];
                const double a=u[i]-scalar_v[i]; sum+=a*a;
            }else for(int j=0;j<4;++j){
                lambda[j][i]=s*Bu[j][i]-force[j][i];
                const double a=Bu[j][i]-v[j][i]; sum+=a*a;
            }
        }
        out.primal=std::sqrt(t.grid.get_h2()*sum);
        out.dual=s*out.primal;
        t.profile.multiplier+=seconds(tic);
    }
    Solver(Target& target)
        : t(target), p(t.p), u(t.k.size()), trial(u.size()), d(u.size()), r(u.size()),
          linear(u.size()), scalar_v(u.size()), scalar_lambda(u.size()), trial_lambda(u.size()), direct_r(u.size()),
          Bu(t.grid.make_lifted_field()), Btrial(Bu), Bd(Bu), v(Bu), lambda(Bu), lambda_trial(Bu),
          force(Bu), spectrum(u.size()), dhat(u.size()), uhat(u.size()), nss(t.grid),
          mbe_sec(u.size(),p.threads,p.model=="NSS",p.beta), pfc_sec(u.size(),p.threads),
          previous2(prediction_enabled()?u.size():0) {}
    std::ostream* diagnostic_history = nullptr;

    // One reflected pair, with no ADMM predictor or subsequent relaxation.
    // force/linear hold y, Bd/trial_lambda hold the half-step multiplier.
    bool padmm_sweep(Iteration& out) {
        const double s = out.parameters.s_lin, tp = out.parameters.t_prox;
        const auto n = u.size();
        double error = 0;
        if (t.pfc) {
            mbe::pfc::proximal_quartic(u, scalar_lambda, tp, scalar_v);
#pragma omp parallel for schedule(static) num_threads(p.threads) if (n>2048) reduction(max:error)
            for (std::size_t i=0; i<n; ++i) {
                const double z = scalar_v[i], w = tp*u[i]+scalar_lambda[i];
                const double half = z*z*z;
                trial_lambda[i] = half;
                linear[i] = s*z-half;
                const double err = std::abs(half+tp*z-w)/(1+std::abs(w));
                error = std::isfinite(err) ? std::max(error,err) : 1.;
            }
        } else {
            // Bu is populated at initialization and on every update below.
            NonlinearSolver::proximal_from_gradient(Bu,lambda,tp,v,t.model(),p.beta);
            NonlinearSolver::convex_gradient(v,t.model(),p.beta,Bd);
#pragma omp parallel for schedule(static) num_threads(p.threads) if (n>2048) reduction(max:error)
            for (std::size_t i=0; i<n; ++i)
                for (int j=0; j<4; ++j) {
                    const double z=v[j][i], w=tp*Bu[j][i]+lambda[j][i], half=Bd[j][i];
                    force[j][i] = s*z-half;
                    const double err = std::abs(half+tp*z-w)/(1+std::abs(w));
                    error = std::isfinite(err) ? std::max(error,err) : 1.;
                }
            t.grid.Bstar_h(force,linear);
        }
        if (error>1e-10) return false;
        t.forward(linear,spectrum);
        if (t.pfc) uhat[0]=n*t.mean;
#pragma omp parallel for schedule(static) num_threads(p.threads) if (n>2048)
        for (std::size_t i=t.pfc ? 1 : 0; i<n; ++i)
            uhat[i]=(t.rhs[i]+spectrum[i])/(t.q[i]+s*(t.pfc ? 1 : t.k[i]));
        t.inverse(uhat,u);
        if (!t.pfc) t.grid.B_h(u,Bu);
        double primal=0,dual=0;
#pragma omp parallel for schedule(static) num_threads(p.threads) if (n>2048) reduction(+:primal,dual)
        for (std::size_t i=0; i<n; ++i) {
            for (int j=0; j<(t.pfc ? 1 : 4); ++j) {
                const double x = t.pfc ? u[i] : Bu[j][i];
                const double gap = x-(t.pfc ? scalar_v[i] : v[j][i]);
                const double half = t.pfc ? trial_lambda[i] : Bd[j][i];
                double& lam = t.pfc ? scalar_lambda[i] : lambda[j][i];
                lam = s*x-(t.pfc ? linear[i] : force[j][i]);
                primal += gap*gap;
                dual += (half-lam)*(half-lam);
            }
        }
        out.primal = std::sqrt(primal*t.grid.get_h2());
        out.dual = std::sqrt(dual*t.grid.get_h2());
        return true;
    }

    // Per-solve observer. Do not transfer w between problems or charge it to a method.
    struct Observer {
        CellField previous, kr;
        double last_step = nan, last_norm = nan;
        void record(Solver& a, int step, Iteration& it) {
            const auto start = Clock::now();
            auto& t=a.t;
            const auto& sp=it.parameters;
            double k1=nan,k2=nan,inc=nan,ratio=nan,cx=nan,cv=nan;
            if (t.pfc && a.p.absolute_tolerance>0) {
                t.grid.K_h(a.r,kr); k1=t.norm(kr);
                t.grid.K_h(a.direct_r,kr); k2=t.norm(kr);
            }
            if (a.p.padmm_diagnostics) {
                const auto n=a.u.size();
                if (!it.k) previous.resize((t.pfc?1:4)*n);
                double d2=0,w2=0;
                cx=0;
                if (it.k) cv=0;
                const auto hessian = [&](double r2) {
                    return a.p.model=="NSS" ? a.p.beta+(r2-1)/((1+r2)*(1+r2)) : 3*r2;
                };
                for (std::size_t i=0; i<n; ++i) {
                    double x2=0,v2=0;
                    for (int j=0; j<(t.pfc?1:4); ++j) {
                        double x=t.pfc?a.u[i]:a.Bu[j][i], v=t.pfc?a.scalar_v[i]:a.v[j][i];
                        x2+=x*x; v2+=v*v;
                        double w=sp.t_prox*x+(t.pfc?a.scalar_lambda[i]:a.lambda[j][i]);
                        double& old=previous[n*j+i];
                        d2+=(w-old)*(w-old); w2+=w*w; old=w;
                    }
                    cx=std::max(cx,hessian(x2));
                    if (it.k) cv=std::max(cv,hessian(v2));
                }
                const double wn=std::sqrt(t.grid.get_h2()*w2);
                if (it.k) inc=std::sqrt(t.grid.get_h2()*d2);
                if (it.k>=2 && last_step>1e-11*std::max({1.,last_norm,wn}))
                    ratio=inc/last_step;
                last_step=inc;
                last_norm=wn;
            }
            const double dt=seconds(start);
            it.diagnostic_seconds+=dt;
            *a.diagnostic_history << step << ',' << it.k << ',' << it.absolute.maintained_residual
                << ',' << it.absolute.grid_residual << ',' << k1 << ',' << k2 << ',' << inc << ','
                << ratio << ',' << sp.q_est << ',' << cx << ',' << cv << ',' << sp.L << ','
                << (cx>sp.L || cv>sp.L) << ',' << (ratio>sp.q_est) << ",0," << dt << '\n';
        }
    };
    double search(bool psd, LineSearchResult* diagnostics = nullptr) {
        long double c0 = t.dot(r, d), c1 = 0, c2 = 0, c3 = 0;
        for (std::size_t i = 0; i < dhat.size(); ++i)
            c1 += t.q[i] * std::norm(dhat[i]);
        c1 *= t.grid.get_h2() / dhat.size();
        if (t.pfc) {
            for (std::size_t i = 0; i < u.size(); ++i) {
                long double x = u[i], z = d[i], area = t.grid.get_h2();
                c1 += area * 3 * x * x * z * z;
                c2 += area * 3 * x * z * z * z;
                c3 += area * z * z * z * z;
            }
        } else {
            t.grid.B_h(u, Bu);
            t.grid.B_h(d, Bd);
            if (p.model == "NSS") {
                t.gradient_nonlinear(u, linear);
                double linear0 = c0 - t.dot(linear, d);
                nss.prepare(Bu, Bd, linear0 / t.grid.get_h2(), c1 / t.grid.get_h2(), p.beta);
                const auto chosen = psd ? nss.positive_step() : nss.restricted_step(.1, 1.9);
                if (diagnostics)
                    *diagnostics = chosen;
                return chosen.step;
            }
            for (std::size_t i = 0; i < u.size(); ++i) {
                long double x2 = 0, z2 = 0, xz = 0;
                for (int j = 0; j < 4; ++j) {
                    x2 += (long double)Bu[j][i] * Bu[j][i];
                    z2 += (long double)Bd[j][i] * Bd[j][i];
                    xz += (long double)Bu[j][i] * Bd[j][i];
                }
                long double area = t.grid.get_h2();
                c1 += area * (x2 * z2 + 2 * xz * xz);
                c2 += area * 3 * xz * z2;
                c3 += area * z2 * z2;
            }
        }
        if (psd)
            return mbe::pfc::positive_stationary_point(c0, c1, c2, c3);
        const auto chosen = choose_admm_j_step({c0, c1, c2, c3}, .1, 1.9);
        if (diagnostics)
            *diagnostics = chosen;
        return chosen.step;
    }
    Iteration solve(const CellField& guess,
                    CellField& candidate,
                    int step,
                    std::ostream* history,
                    const CellField* exact = nullptr) {
        const bool track_dr = trace_nss_dr(p);
        NSSIncrement dr;
        if (track_dr) {
            if (!t.second || !history)
                throw std::runtime_error("The NSS DR observer needs a recorded BDF2 solve.");
            for (std::size_t i = 0; i < t.k.size(); ++i)
                dr.kappa = std::max(dr.kappa, t.k[i] / t.q[i]);
        }
        const auto start = Clock::now();
        const double cpu_start = process_cpu_seconds();
        Iteration out;
        const bool sec=p.shifted();
        const bool predicted=sec && prediction_enabled();
        const bool safe=predicted && p.regularity_safe && !t.pfc && step==1 && p.mode=="evolution";
        s_before=s_raw=s_denom=nan; predict_count=0;
        const bool reuse_spectrum = !safe && spectral_state && u == guess;
        const auto copy_start=Clock::now();
        if(safe) std::fill(u.begin(),u.end(),t.mean);
        else u = guess;
        t.profile.copy+=seconds(copy_start);
        const bool psd = p.method == "PSD";
        const bool two_param = !sec && (p.method=="PADMM" || p.method=="PR");
        const bool e11 = (p.study=="E11" || p.study=="E12");
        Observer observer;
        if (two_param) out.parameters=split_parameters(t);
        else if (!psd && !sec) out.parameters.rho=p.rho;
        out.reused = !predicted && !psd && warm && (!p.cold || p.reuse_accepted);
        if (two_param && out.reused && !t.pfc) t.grid.B_h(u,Bu);
        if (!predicted && !(psd && e11) && (!warm || (p.cold && !p.reuse_accepted))) {
            if (t.pfc) {
                scalar_v = u;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.grid.get_cell_count() > 2048)
#endif
                for (std::size_t i = 0; i < u.size(); ++i)
                    scalar_lambda[i] = p.cold ? 0 : u[i] * u[i] * u[i];
            } else {
                t.grid.B_h(u, Bu);
                v = Bu;
                if (p.cold) {
                    for (int j = 0; j < 4; ++j)
                        std::fill(lambda[j].begin(), lambda[j].end(), 0);
                } else
                    NonlinearSolver::convex_gradient(Bu, t.model(), p.beta, lambda);
            }
        }
        warm = false;
        if (!reuse_spectrum) t.forward(u, uhat);
        spectral_state = true;
        auto residual_spectral=[&]{
            const auto tic=Clock::now();
            t.residual_spectral(u,uhat,r);
            t.profile.residual+=seconds(tic);
            t.profile.residual_fft+=2;
        };
        residual_spectral();
        const double denominator = std::max(1.0, t.norm(r));
        normalization_scale = denominator;
        double gamma = t.pfc && (psd || !e11) ? 3 * t.dot(t.old, t.old) / (t.grid.get_lx() * t.grid.get_ly())
                             : (p.model == "NSS" ? p.beta : 1);
        const double exact_objective = exact && history ? t.objective(*exact) : nan;
        const char* alpha_source = "unupdated";
        const char* search_reason = "not_attempted";
        LineSearchResult sweep_search;
        auto publish = [&](double residual_l2) {
            if (!history)
                return;
            const auto f = t.forward_count, inv = t.inverse_count;
            double error = nan, error_inf = nan, gap = nan, joint = nan;
            if (exact) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.grid.get_cell_count() > 2048)
#endif
                for (std::size_t i = 0; i < u.size(); ++i)
                    d[i] = u[i] - (*exact)[i];
                error = t.norm(d);
                error_inf = 0;
                for (double value : d) error_inf = std::max(error_inf, std::abs(value));
                gap = t.objective(u) - exact_objective;
                if (!psd) {
                    long double sum = 0;
                    if (t.pfc) {
                        for (std::size_t i = 0; i < u.size(); ++i) {
                            long double ve = scalar_v[i] - (*exact)[i],
                                        le = scalar_lambda[i] - std::pow((*exact)[i], 3);
                            sum += p.rho * ve * ve + le * le / p.rho;
                        }
                    } else {
                        t.grid.B_h(*exact, Bd);
                        NonlinearSolver::convex_gradient(Bd, t.model(), p.beta, force);
                        for (std::size_t i = 0; i < u.size(); ++i)
                            for (int j = 0; j < 4; ++j) {
                                long double ve = v[j][i] - Bd[j][i],
                                            le = lambda[j][i] - force[j][i];
                                sum += p.rho * ve * ve + le * le / p.rho;
                            }
                    }
                    joint = std::sqrt(static_cast<double>(sum * t.grid.get_h2()));
                }
            }
            // Heavy error/objective diagnostics are excluded from kernel timing and FFT cost.
            t.forward_count = f;
            t.inverse_count = inv;
            *history << step << ',' << out.k << ',' << out.residual << ',' << out.primal << ','
                     << out.dual << ',' << error << ',' << gap << ',' << joint << ',' << out.alpha
                     << ',' << out.elapsed << ',' << f << ',' << inv << ',' << error_inf;
            if (p.sweep_diagnostics) {
                *history << ',' << residual_l2 << ',' << alpha_source << ',' << search_reason << ','
                         << sweep_search.objective_evaluations << ','
                         << sweep_search.derivative_evaluations << ','
                         << (sweep_search.reason == LineSearchReason::upper_endpoint &&
                             out.alpha == 1.9);
            }
            // The row for state k+1 carries the preceding increment D_k.
            if (track_dr)
                *history << ',' << dr.kappa << ',' << dr.dz << ',' << dr.prox << ','
                         << dr.identity_error << ',' << dr.z0 << ',' << dr.z1;
            if(p.study=="E12") *history<<','<<s_before<<','<<out.parameters.t_prox
                <<','<<out.parameters.s_lin<<','<<s_raw<<','<<s_denom<<','<<out.parameters.shift
                <<','<<out.parameters.mu<<','<<out.parameters.L<<','<<predict_count;
            *history << '\n';
        };
        const bool stop_on_grid = p.absolute_tolerance > 0;
        auto publish_absolute = [&]() {
            if (!absolute_history)
                return;
            const auto& a = out.absolute;
            *absolute_history << step << ',' << out.k << ',' << a.maintained_residual << ','
                              << a.grid_residual << ',' << p.absolute_tolerance << ','
                              << (a.grid_residual <= p.absolute_tolerance*(p.grid_normalized?a.scale:1)) << ',' << out.accepted
                              << ',' << t.forward_count << ',' << t.inverse_count << ','
                              << a.forward_fft << ',' << a.inverse_fft << ',' << a.seconds << '\n';
        };
        double excluded = 0, excluded_cpu = 0;
        for (int iteration = 0; iteration <= p.max_iterations; ++iteration) {
            out.k = iteration;
            double maintained_norm = t.norm(r);
            out.residual = maintained_norm / denominator;
            if (e11) out.absolute.maintained_residual=maintained_norm;
            // Observers may request a fresh transform for diagnosis even when
            // acceptance is decided by the normalized maintained residual.
            if (stop_on_grid || observations) {
                const auto verification_start = Clock::now();
                const double verification_cpu_start = process_cpu_seconds();
                const auto forward = t.forward_count, inverse = t.inverse_count;
                // Use a fresh transform of u and the frozen grid load, never uhat.
                // Target::residual also applies the nonlinear gradient and projection on the grid.
                t.residual(u, direct_r);
                auto& a = out.absolute;
                a.maintained_residual = maintained_norm;
                a.grid_residual = t.norm(direct_r);
                out.reconstruction_residual = a.grid_residual / denominator;
                if(!iteration) a.scale=std::max(1.,a.grid_residual);
                t.profile.residual+=seconds(verification_start);
                t.profile.residual_fft+=t.forward_count-forward+t.inverse_count-inverse;
                if (stop_on_grid && a.first_below_tolerance < 0 && a.grid_residual <= p.absolute_tolerance*(p.grid_normalized?a.scale:1))
                    a.first_below_tolerance = iteration;
                a.forward_fft += t.forward_count - forward;
                a.inverse_fft += t.inverse_count - inverse;
                t.forward_count = forward;
                t.inverse_count = inverse;
                const double verification_seconds = seconds(verification_start);
                a.seconds += verification_seconds;
                excluded += verification_seconds;
                const double check_cpu=process_cpu_seconds()-verification_cpu_start;
                excluded_cpu += check_cpu;
                out.verification_cpu += check_cpu;
            }
            if (diagnostic_history) {
                const auto clock=Clock::now();
                const auto cpu=process_cpu_seconds();
                observer.record(*this,step,out);
                excluded += seconds(clock);
                excluded_cpu += process_cpu_seconds()-cpu;
            }
            out.elapsed = seconds(start) - excluded;
            if (observations)
                observations->push_back({out.absolute,t.forward_count,t.inverse_count,out.elapsed});
            bool ordinary_step = false;
            if(sec && iteration && (iteration==p.max_iterations ||
                 (stop_on_grid ? out.absolute.grid_residual<=p.absolute_tolerance*(p.grid_normalized?out.absolute.scale:1)
                               : out.residual<=p.tolerance))) sec_finish(out);
            const bool split =
                psd || (std::isfinite(out.primal) && out.primal <= p.state_tolerance &&
                        out.dual <= p.state_tolerance);
            bool passes = stop_on_grid ? out.absolute.grid_residual <= p.absolute_tolerance*(p.grid_normalized?out.absolute.scale:1)
                                       : out.residual <= p.tolerance;
            if (passes) {
                const auto accept_start=Clock::now();
                const auto before=t.forward_count+t.inverse_count;
                const auto account_acceptance = [&] {
                    out.acceptance_seconds += seconds(accept_start);
                    out.acceptance_fft += t.forward_count+t.inverse_count-before;
                };
                if (!stop_on_grid) {
                    residual_spectral();
                    maintained_norm = t.norm(r);
                    out.residual = maintained_norm / denominator;
                    // The split residual omits Q*u - b + Bstar*lambda. If direct
                    // verification exposes this floating-point defect, reset it
                    // with one ordinary ADMM update before searching again.
                    passes = out.residual <= p.tolerance;
                    ordinary_step = p.method == "ADMM_J" && out.residual > p.tolerance;
                }
                if (passes && out.common_k < 0) {
                    out.common_k = iteration;
                    out.common_seconds = seconds(start) - excluded;
                }
                if (passes && (!p.full_state || split)) {
                    out.energy = t.physical_energy(u);
                    out.modified = t.modified(u, t.old, out.energy);
                    const auto& verified_residual = stop_on_grid ? direct_r : r;
                    out.certificate = p.mode == "algebra"
                                          ? nan
                                          : t.certificate(u, verified_residual, out.energy, out.modified);
                    out.physical = p.mode == "algebra" ? nan : t.physical_residual(u);
                    if (!stop_on_grid) {
                        t.residual(u, direct_r);
                        out.absolute.grid_residual = t.norm(direct_r);
                        out.reconstruction_residual = out.absolute.grid_residual / denominator;
                    }
                    double bound = 4096 * std::numeric_limits<double>::epsilon() *
                                   (1 + std::abs(out.energy) + std::abs(out.modified) +
                                    std::abs(t.physical_energy(t.old)));
                    t.energy_bound=bound;
                    const bool mass = !t.pfc || std::abs(t.grid.cell_mean(u) - t.mean) <= 1e-11;
                    out.accepted = mass && std::isfinite(out.energy) &&
                                   (p.mode == "algebra" ||
                                    (std::isfinite(out.certificate) &&
                                     std::isfinite(out.physical) && out.certificate <= bound));
                    if (out.accepted) {
                        out.stop_reason = "converged";
                        account_acceptance();
                        out.warm = warm = ((e11 && psd)||predicted) ? false : (split || p.reuse_accepted);
                        out.elapsed = seconds(start) - excluded;
                        auto clock = Clock::now();
                        const double cpu_clock = process_cpu_seconds();
                        publish(maintained_norm);
                        publish_absolute();
                        excluded += seconds(clock);
                        excluded_cpu += process_cpu_seconds()-cpu_clock;
                        break;
                    }
                    out.stop_reason = mass ? "energy_certificate" : "mass_constraint";
                }
                account_acceptance();
            }
            {
                auto clock = Clock::now();
                const double cpu_clock = process_cpu_seconds();
                publish(maintained_norm);
                publish_absolute();
                excluded += seconds(clock);
                excluded_cpu += process_cpu_seconds()-cpu_clock;
            }
            if (e11 && !(std::isfinite(maintained_norm) &&
                         (!stop_on_grid || std::isfinite(out.absolute.grid_residual)))) {
                out.stop_reason="nonfinite";
                break;
            }
            if (iteration == p.max_iterations)
                break;
            if (psd) {
                t.forward(r, dhat);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.grid.get_cell_count() > 2048)
#endif
                for (std::size_t i = 0; i < dhat.size(); ++i) {
                    if (i==0 && t.pfc) continue;
                    double penalty = t.pfc ? gamma : gamma * t.k[i];
                    dhat[i] *= -1 / (t.q[i] + penalty);
                }
                if (t.pfc)
                    dhat[0] = 0;
                t.inverse(dhat, d);
                out.alpha = search(true);
                ++out.searches;
                for (std::size_t i = 0; i < u.size(); ++i) {
                    u[i] += out.alpha * d[i];
                    uhat[i] += out.alpha * dhat[i];
                }
            } else if (sec) {
                if(t.pfc) sec_sweep(pfc_sec,out,step);
                else sec_sweep(mbe_sec,out,step);
            } else if (two_param) {
                if (!padmm_sweep(out)) {
                    out.stop_reason="proximal_failure";
                    break;
                }
            } else {
                if (t.pfc) {
                    mbe::pfc::proximal_quartic(u, scalar_lambda, p.rho, scalar_v);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.grid.get_cell_count() > 2048)
#endif
                    for (std::size_t i = 0; i < u.size(); ++i)
                        linear[i] = p.rho * scalar_v[i] - scalar_lambda[i];
                } else {
                    t.grid.B_h(u, Bu);
                    NonlinearSolver::proximal_from_gradient(
                        Bu, lambda, p.rho, v, t.model(), p.beta);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.grid.get_cell_count() > 2048)
#endif
                    for (std::size_t i = 0; i < u.size(); ++i)
                        for (int j = 0; j < 4; ++j)
                            force[j][i] = p.rho * v[j][i] - lambda[j][i];
                    t.grid.Bstar_h(force, linear);
                }
                t.forward(linear, spectrum);
                for (std::size_t i = 0; i < spectrum.size(); ++i)
                    spectrum[i] =
                        (t.rhs[i] + spectrum[i]) / (t.q[i] + p.rho * (t.pfc ? 1 : t.k[i]));
                if (t.pfc)
                    spectrum[0] = u.size() * t.mean;
                t.inverse(spectrum, trial);
                if (t.pfc) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.grid.get_cell_count() > 2048)
#endif
                    for (std::size_t i = 0; i < u.size(); ++i)
                        trial_lambda[i] = scalar_lambda[i] + p.rho * (trial[i] - scalar_v[i]);
                } else {
                    t.grid.B_h(trial, Btrial);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.grid.get_cell_count() > 2048)
#endif
                    for (std::size_t i = 0; i < u.size(); ++i)
                        for (int j = 0; j < 4; ++j)
                            lambda_trial[j][i] = lambda[j][i] + p.rho * (Btrial[j][i] - v[j][i]);
                }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(p.threads) if (t.grid.get_cell_count() > 2048)
#endif
                for (std::size_t i = 0; i < u.size(); ++i) {
                    d[i] = trial[i] - u[i];
                    dhat[i] = spectrum[i] - uhat[i];
                }
                if (track_dr && iteration >= 1) {
                    const auto clock = Clock::now();
                    const double cpu_clock = process_cpu_seconds();
                    dr.measure(t, Bu, Btrial, lambda, lambda_trial, v);
                    excluded += seconds(clock);
                    excluded_cpu += process_cpu_seconds() - cpu_clock;
                }
                const bool use_search = p.method == "ADMM_J" && iteration > 0 && !ordinary_step;
                if (use_search) {
                    out.alpha = search(false, p.sweep_diagnostics ? &sweep_search : nullptr);
                    ++out.searches;
                    if (p.sweep_diagnostics) {
                        alpha_source = out.alpha == 1 ? "search_fallback" : "search";
                        search_reason = line_search_reason_name(sweep_search.reason);
                    }
                } else {
                    out.alpha = p.method == "ADMM" && iteration > 0 ? p.fixed_alpha : 1;
                    if (p.sweep_diagnostics) {
                        alpha_source = iteration == 0 ? "initial" :
                                       (ordinary_step ? "ordinary_correction" : "fixed");
                        search_reason = "not_attempted";
                        sweep_search = {};
                    }
                }
                if (ordinary_step)
                    ++out.ordinary_corrections;
                for (std::size_t i = 0; i < u.size(); ++i) {
                    u[i] = out.alpha == 1 ? trial[i] : u[i] + out.alpha * d[i];
                    uhat[i] = out.alpha == 1 ? spectrum[i] : uhat[i] + out.alpha * dhat[i];
                }
                long double primal = 0, dual = 0;
                if (t.pfc) {
                    for (std::size_t i = 0; i < u.size(); ++i) {
                        scalar_lambda[i] =
                            out.alpha == 1
                                ? trial_lambda[i]
                                : scalar_lambda[i] +
                                      out.alpha * (trial_lambda[i] - scalar_lambda[i]);
                        long double x = u[i] - scalar_v[i],
                                    z = std::pow(scalar_v[i], 3) - scalar_lambda[i];
                        primal += x * x;
                        dual += z * z;
                        r[i] = u[i] * u[i] * u[i] - scalar_lambda[i];
                    }
                } else {
                    t.grid.B_h(u, Bu);
                    NonlinearSolver::convex_gradient(v, t.model(), p.beta, force);
                    for (std::size_t i = 0; i < u.size(); ++i)
                        for (int j = 0; j < 4; ++j) {
                            lambda[j][i] =
                                out.alpha == 1
                                    ? lambda_trial[j][i]
                                    : lambda[j][i] +
                                          out.alpha * (lambda_trial[j][i] - lambda[j][i]);
                            long double x = Bu[j][i] - v[j][i], z = force[j][i] - lambda[j][i];
                            primal += x * x;
                            dual += z * z;
                        }
                    NonlinearSolver::convex_gradient(Bu, t.model(), p.beta, force);
                    for (std::size_t i = 0; i < u.size(); ++i)
                        for (int j = 0; j < 4; ++j)
                            force[j][i] -= lambda[j][i];
                    t.grid.Bstar_h(force, r);
                }
                out.primal = std::sqrt(static_cast<double>(primal * t.grid.get_h2()));
                out.dual = std::sqrt(static_cast<double>(dual * t.grid.get_h2()));
                t.project(r);
            }
            residual_spectral();
        }
        const auto copy_end=Clock::now();
        candidate = u;
        t.profile.copy+=seconds(copy_end);
        out.elapsed = seconds(start) - excluded;
        out.cpu_seconds = process_cpu_seconds()-cpu_start-excluded_cpu;
        return out;
    }
};

template <class T> void put(std::ostream& o, const T& x) {
    o.write(reinterpret_cast<const char*>(&x), sizeof(x));
}
template <class T> void get(std::istream& o, T& x) {
    o.read(reinterpret_cast<char*>(&x), sizeof(x));
}
void put_field(std::ostream& o, const CellField& u) {
    o.write(reinterpret_cast<const char*>(u.data()), u.size() * sizeof(double));
}
void get_field(std::istream& o, CellField& u) {
    o.read(reinterpret_cast<char*>(u.data()), u.size() * sizeof(double));
}
std::vector<double> times(const std::string& list) {
    std::vector<double> result;
    std::istringstream in(list);
    std::string s;
    while (std::getline(in, s, ','))
        if (!s.empty())
            result.push_back(std::stod(s));
    return result;
}
bool selected(double time, const std::string& list, double tau) {
    for (double x : times(list))
        if (std::abs(time - x) < tau * 1e-6)
            return true;
    return false;
}
CellField exact_field(
    const Grid& g, const Parameters& p, double time, double scale = .1, int mx = 1, int my = 1) {
    CellField result(g.get_cell_count());
    for (int i = 0; i < g.get_nx(); ++i)
        for (int j = 0; j < g.get_ny(); ++j)
            result[g.idx_center(i, j)] = p.mean + scale * std::exp(-time) *
                                                      std::sin(mx * g.x_center(i)) *
                                                      std::cos(my * g.y_center(j));
    return result;
}
CellField manufactured_field(const Grid& g, const Parameters& p, double time) {
    if (p.initial != "literature_mms") return exact_field(g, p, time, p.amplitude);
    CellField result(g.get_cell_count());
    for (int i = 0; i < g.get_nx(); ++i)
        for (int j = 0; j < g.get_ny(); ++j)
            result[g.idx_center(i,j)] = std::cos(time) * std::sin(g.x_center(i)) *
                                        std::sin(g.y_center(j));
    return result;
}
CellField psd_algebra_field(const Grid& g, double time, bool initial) {
    CellField result(g.get_cell_count());
    for (int i = 0; i < g.get_nx(); ++i)
        for (int j = 0; j < g.get_ny(); ++j) {
            const double x = g.x_center(i), y = g.y_center(j);
            result[g.idx_center(i,j)] = std::sin(2*pi*x)*std::cos(2*pi*y)*
                                        (initial ? 1.0 : std::cos(time))/(2*pi);
            if (initial)
                result[g.idx_center(i,j)] += time*time*std::sin(4*pi*x)*std::sin(6*pi*y);
        }
    return result;
}
CellField initial_field(const Grid& g, const Parameters& p) {
    if (p.initial == "literature_mms") return manufactured_field(g, p, 0);
    if (p.initial == "psd_algebra") return psd_algebra_field(g, p.final_time/p.steps, true);
    if (p.initial == "literature_random") {
        std::mt19937_64 generator(static_cast<std::uint64_t>(p.seed));
        CellField field(g.get_cell_count());
        for (double& value : field)
            value = p.amplitude*(2*static_cast<double>(generator() >> 11)/9007199254740992.0-1);
        return field;
    }
    if (p.initial == "mms")
        return exact_field(g, p, 0, p.amplitude);
    CellField u(g.get_cell_count(), p.mean);
    if (p.initial == "random") {
        const int n = p.rng_grid;
        Grid base(n, n, p.lx, p.lx);
        FFTSolver base_fft(base);
        CellField noise(base.get_cell_count());
        std::mt19937_64 generator(static_cast<std::uint64_t>(p.seed));
        for (double& x : noise)
            x = p.amplitude * (2 * static_cast<double>(generator() >> 11) / 9007199254740992.0 - 1);
        double m = base.cell_mean(noise);
        for (double& x : noise)
            x -= m;
        if (g.get_nx() == n && g.get_ny() == n)
            return noise;
        FourierField from, to(g.get_cell_count());
        base_fft.forward(noise, from);
        // Same continuous trigonometric interpolant, with split even-grid Nyquist modes.
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                std::vector<int> xs{i <= n / 2 ? i : i - n}, ys{j <= n / 2 ? j : j - n};
                if (n % 2 == 0 && i == n / 2)
                    xs.push_back(-n / 2);
                if (n % 2 == 0 && j == n / 2)
                    ys.push_back(-n / 2);
                for (int x : xs)
                    for (int y : ys) {
                        if (std::abs(x) > g.get_nx() / 2 || std::abs(y) > g.get_ny() / 2)
                            continue;
                        auto index = g.idx_center(x, y);
                        double phase =
                            pi * (static_cast<double>(x) / g.get_nx() +
                                  static_cast<double>(y) / g.get_ny() - static_cast<double>(x) / n -
                                  static_cast<double>(y) / n);
                        to[index] += from[base.idx_center(i, j)] *
                                     std::polar(static_cast<double>(u.size()) / noise.size() /
                                                    xs.size() / ys.size(),
                                                phase);
                    }
            }
        FFTSolver target_fft(g);
        target_fft.inverse(to, u);
        return u;
    }
    for (int i = 0; i < g.get_nx(); ++i)
        for (int j = 0; j < g.get_ny(); ++j) {
            double x = g.x_center(i), y = g.y_center(j), value = p.mean;
            if (p.initial == "two_mode")
                value +=
                    .1 * (std::sin(3 * x) * std::sin(2 * y) + std::sin(5 * x) * std::sin(5 * y));
            if (p.initial == "pfc_smooth")
                value += .1 * std::cos(2 * pi * x / p.lx) * std::cos(2 * pi * y / p.ly);
            if (p.initial == "pfc_li_qiao")
                value = .07 - .02*std::cos(2*pi*(x-12)/32)*std::sin(2*pi*(y-1)/32) +
                        .02*std::pow(std::cos(pi*(x+10)/32),2)*std::pow(std::cos(pi*(y+3)/32),2) -
                        .01*std::pow(std::sin(4*pi*x/32),2)*std::pow(std::sin(4*pi*(y-6)/32),2);
            if (p.initial == "single") {
                double q = std::sqrt(3.) / 2, dx = x - p.lx / 2, dy = y - p.ly / 2,
                       d = std::hypot(dx, dy), r = p.lx / 6;
                double amplitude =
                    .8 * (p.mean + std::sqrt(15 * p.epsilon - 36 * p.mean * p.mean) / 3);
                if (d < r)
                    value += amplitude * std::pow(1 - d * d / (r * r), 2) *
                             (std::cos(q * y / std::sqrt(3.)) * std::cos(q * x) -
                              .5 * std::cos(2 * q * y / std::sqrt(3.)));
            }
            if (p.initial == "multi") {
                const double cx[3] = {32, 96, 64}, cy[3] = {32, 32, 96};
                for (int z = 0; z < 3; ++z) {
                    double angle = z * pi / 12, dx = x - cx[z], dy = y - cy[z],
                           r = std::hypot(dx, dy);
                    if (r >= p.radius)
                        continue;
                    double xx = std::cos(angle) * dx + std::sin(angle) * dy,
                           yy = -std::sin(angle) * dx + std::cos(angle) * dy;
                    value += .446 * std::exp(1 - 1 / (1 - r * r / (p.radius * p.radius))) *
                             (std::cos(.66 * yy / std::sqrt(3.)) * std::cos(.66 * xx) -
                              .5 * std::cos(1.32 * yy / std::sqrt(3.)));
                }
            }
            u[g.idx_center(i, j)] = value;
        }
    return u; // Windowed crystals retain their actual sampled mean.
}
void manufacture(Target& t, double time, CellField& source, CellField& exact) {
    exact = manufactured_field(t.grid, t.p, time);
    source.resize(exact.size());
    if (t.p.source == "semidiscrete") {
        t.grid.K_h(exact, t.work);
        t.grid.K_h(t.work, t.work2);
        if (t.pfc) {
            for (std::size_t i = 0; i < exact.size(); ++i)
                t.work2[i] += exact[i] - 2 * t.work[i] + std::pow(exact[i], 3) - t.c * exact[i];
            t.grid.K_h(t.work2, source);
        } else {
            t.gradient_nonlinear(exact, source);
            for (std::size_t i = 0; i < exact.size(); ++i)
                source[i] += t.p.epsilon * t.p.epsilon * t.work2[i] - t.c * t.work[i];
        }
        for (int i = 0; i < t.grid.get_nx(); ++i)
            for (int j = 0; j < t.grid.get_ny(); ++j) {
                const auto index = t.grid.idx_center(i,j);
                const double derivative = t.p.initial == "literature_mms"
                    ? -std::sin(time)*std::sin(t.grid.x_center(i))*std::sin(t.grid.y_center(j))
                    : -(exact[index] - t.p.mean);
                source[index] = derivative + t.p.mobility*source[index];
            }
    } else {
        const bool cosine = t.p.initial == "literature_mms";
        double a = cosine ? std::cos(time) : t.p.amplitude * std::exp(-time);
        for (int i = 0; i < t.grid.get_nx(); ++i)
            for (int j = 0; j < t.grid.get_ny(); ++j) {
                double x = t.grid.x_center(i), y = t.grid.y_center(j),
                       f = a * std::sin(x) * (cosine ? std::sin(y) : std::cos(y));
                double px = a * std::cos(x) * (cosine ? std::sin(y) : std::cos(y));
                double py = a * std::sin(x) * (cosine ? std::cos(y) : -std::sin(y));
                double hxy = a * std::cos(x) * (cosine ? std::cos(y) : -std::sin(y));
                double q = px * px + py * py,
                       hgg = -f * q + 2*hxy*px*py;
                double value;
                if (t.pfc) {
                    double u = t.p.mean + f;
                    value = 2 * (1 - t.p.epsilon) * f - 6 * u * q + 6 * u * u * f;
                } else if (t.p.model == "NSS")
                    value = 4 * t.p.epsilon * t.p.epsilon * f - 2 * f / (1 + q) -
                            2 * hgg / ((1 + q) * (1 + q));
                else
                    value = (4 * t.p.epsilon * t.p.epsilon - 2) * f + 2 * f * q - 2 * hgg;
                const double derivative = cosine ? -std::sin(time)*std::sin(x)*std::sin(y) : -f;
                source[t.grid.idx_center(i, j)] = derivative + t.p.mobility * value;
            }
    }
    if (t.pfc) {
        double m = t.grid.cell_mean(source);
        for (auto& x : source)
            x -= m;
    }
}

struct Totals {
    int step = 0, max_iterations = 0, failures = 0;
    std::uint64_t iterations = 0;
    double solve = 0, io = 0, cpu = 0;
};
void save_checkpoint(const fs::path& file,
                     const Parameters& p,
                     const Totals& totals,
                     const CellField& u,
                     const CellField& older,
                     const Solver& solver) {
    std::ofstream out(file.string() + ".tmp", std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.write("PFCHK02", 7);
    std::ostringstream text;
    p.write(text);
    std::string signature = text.str();
    put(out, static_cast<std::uint64_t>(signature.size()));
    out.write(signature.data(), signature.size());
    put(out, totals);
    put_field(out, u);
    put_field(out, older);
    if(solver.prediction_enabled()) put_field(out,solver.previous2);
    put(out, solver.warm);
    if (solver.t.pfc) {
        put_field(out, solver.scalar_v);
        put_field(out, solver.scalar_lambda);
    } else
        for (int j = 0; j < 4; ++j) {
            put_field(out, solver.v[j]);
            put_field(out, solver.lambda[j]);
        }
    // Before the first solve there is no cached spectrum yet.
    FourierField saved_hat = solver.uhat;
    if (!solver.spectral_state) solver.t.forward(u, saved_hat);
    out.write(reinterpret_cast<const char*>(saved_hat.data()), saved_hat.size()*sizeof(saved_hat[0]));
    out.close();
    fs::remove(file);
    fs::rename(file.string() + ".tmp", file);
}
// A saved dependency can move from results/runs to results/E*/runs. Keep its
// case, repeat and enclosing results directory in the checkpoint comparison.
fs::path dependency_without_group(const fs::path& path, bool replay) {
    const fs::path repeat = replay ? path.parent_path() : path;
    const fs::path runs = repeat.parent_path().parent_path();
    const fs::path group = runs.parent_path();
    const auto name = group.filename().string();
    if (runs.filename() != "runs" || name.size() != 2 || name[0] != 'E' ||
        name[1] < '1' || name[1] > '7')
        return path;
    auto flat = group.parent_path() / "runs" / repeat.parent_path().filename() / repeat.filename();
    if (replay) flat /= path.filename();
    return flat;
}

bool matching_checkpoint_signature(const std::string& saved, const std::string& expected) {
    if (saved == expected) return true;
    std::istringstream previous(saved), current(expected);
    std::string old_line, new_line;
    while (std::getline(previous, old_line)) {
        if (!std::getline(current, new_line)) return false;
        if (old_line == new_line) continue;
        const auto key = old_line.substr(0, old_line.find('=') + 1);
        if ((key != "reference=" && key != "replay=") || new_line.rfind(key, 0) != 0)
            return false;
        const fs::path old_path(old_line.substr(key.size())), new_path(new_line.substr(key.size()));
        if (old_path != dependency_without_group(new_path, key == "replay=")) return false;
    }
    return !std::getline(current, new_line);
}

Totals load_checkpoint(
    const fs::path& file, const Parameters& p, CellField& u, CellField& older, Solver& solver) {
    std::ifstream in(file, std::ios::binary);
    in.exceptions(std::ios::badbit | std::ios::failbit);
    char magic[7];
    in.read(magic, 7);
    if (std::string(magic, 7) != "PFCHK02")
        throw std::runtime_error("Checkpoint predates the literature engine; use a new result directory.");
    std::uint64_t length;
    get(in, length);
    if (length > 100000)
        throw std::runtime_error("Invalid checkpoint signature.");
    std::string signature(length, '\0');
    in.read(signature.data(), length);
    std::ostringstream expected;
    p.write(expected);
    if (!matching_checkpoint_signature(signature, expected.str()))
        throw std::runtime_error("Checkpoint configuration mismatch.");
    Totals totals;
    get(in, totals);
    get_field(in, u);
    get_field(in, older);
    if(solver.prediction_enabled()) get_field(in,solver.previous2);
    get(in, solver.warm);
    if (solver.t.pfc) {
        get_field(in, solver.scalar_v);
        get_field(in, solver.scalar_lambda);
    } else
        for (int j = 0; j < 4; ++j) {
            get_field(in, solver.v[j]);
            get_field(in, solver.lambda[j]);
        }
    in.read(reinterpret_cast<char*>(solver.uhat.data()),solver.uhat.size()*sizeof(solver.uhat[0]));
    solver.u = u;
    solver.spectral_state = true;
    return totals;
}
void truncate_csv(const fs::path& file, int step) {
    if (!fs::exists(file))
        return;
    std::ifstream in(file);
    std::string line, kept;
    std::getline(in, line);
    for (auto pos = line.find("R_J"); pos != std::string::npos;
         pos = line.find("R_J", pos + 3))
        line.replace(pos, 3, "R_h");
    kept = line + '\n';
    while (std::getline(in, line))
        if (!line.empty() && std::stoi(line.substr(0, line.find(','))) <= step)
            kept += line + '\n';
    in.close();
    std::ofstream out(file);
    out << kept;
}
void trim_binary(const fs::path& file, std::size_t header, std::size_t record, int step) {
    if (!fs::exists(file))
        return;
    std::ifstream in(file, std::ios::binary);
    std::size_t end = header;
    while (end + record <= fs::file_size(file)) {
        in.seekg(end);
        int s;
        get(in, s);
        if (s > step)
            break;
        end += record;
    }
    in.close();
    fs::resize_file(file, end);
}
constexpr std::size_t replay_header_size = 79;
void replay_header(std::ostream& out, const Parameters& p) {
    out.write("PFRPLY2", 7);
    put(out, p.nx);
    put(out, p.ny);
    const int model = p.model == "PFC" ? 2 : (p.model == "NSS" ? 1 : 0);
    put(out, model);
    put(out, p.order);
    for (double value :
         {p.lx, p.ly, p.final_time / p.steps, p.epsilon, p.beta, p.sigma, p.mobility})
        put(out, value);
}
double read_replay_header(std::istream& in, const Parameters& p) {
    char magic[7];
    in.read(magic, 7);
    int nx, ny, model, order;
    get(in, nx);
    get(in, ny);
    get(in, model);
    get(in, order);
    if (std::string(magic, 7) != "PFRPLY2" || nx != p.nx || ny != p.ny || order != p.order ||
        model != (p.model == "PFC" ? 2 : (p.model == "NSS" ? 1 : 0)))
        throw std::runtime_error("Replay grid, model or time scheme mismatch.");
    int component = 0;
    double saved_tau = 0;
    for (double expected :
         {p.lx, p.ly, p.final_time / p.steps, p.epsilon, p.beta, p.sigma, p.mobility}) {
        double value;
        get(in, value);
        if (component == 2)
            saved_tau = value;
        const bool change_step = p.mode == "window" && component == 2;
        ++component;
        if (!change_step && std::abs(value - expected) > 1e-13 * std::max(1.0, std::abs(expected)))
            throw std::runtime_error("Replay physical/time parameters differ from saved target.");
    }
    return saved_tau;
}
void snapshot(std::ostream& out, int step, double time, const CellField& u) {
    put(out, step);
    put(out, time);
    put_field(out, u);
}

int run(Parameters p) {
    const auto invocation_start = Clock::now();
    configure_parallelism(p.threads);
    Grid grid(p.nx, p.ny, p.lx, p.ly, true);
    Target target(grid, p);
    Solver solver(target);
    FourierField accepted_hat(grid.get_cell_count());
    CellField u = initial_field(grid, p), older = u, candidate(u.size()), source(u.size(), 0),
              exact;
    CellField minimum;
    if (p.mode == "algebra") {
        minimum = p.initial == "psd_algebra"
                      ? psd_algebra_field(grid, p.final_time/p.steps, false)
                      : exact_field(grid, p, 0, 1);
        if (p.initial != "psd_algebra") u = exact_field(grid, p, 0, .1, 2, 3);
        older = u;
    }
    int replay_step = 0;
    double frozen_time = 0;
    if (p.mode == "replay" || p.mode == "window") {
        std::ifstream in(p.replay, std::ios::binary);
        in.exceptions(std::ios::badbit | std::ios::failbit);
        const double saved_tau = read_replay_header(in, p);
        if (p.mode == "window" && !p.restart &&
            std::abs(saved_tau-p.final_time/p.steps)>1e-13*std::max(1.0,std::abs(saved_tau)))
            throw std::runtime_error("Changed-step BDF2 continuation requires an explicit BE restart.");
        int wanted = p.history_step;
        bool found = false;
        while (in.peek() != EOF) {
            double time;
            get(in, replay_step);
            get(in, time);
            get_field(in, u);
            get_field(in, older);
            get_field(in, source);
            if (replay_step == wanted) {
                frozen_time = p.mode == "window" ? time - saved_tau : time;
                found = true;
                break;
            }
        }
        if (!found)
            throw std::runtime_error("Requested frozen step not in replay file.");
        if (p.mode == "window" && std::abs(frozen_time-p.start_time) > 1e-9)
            throw std::runtime_error("Segment boundary does not match the saved physical time.");
    }
    const double initial_mean = grid.cell_mean(u);
    const fs::path directory = p.output;
    fs::create_directories(directory);
    Totals totals;
    if (p.resume) {
        totals = load_checkpoint(directory / "checkpoint.bin", p, u, older, solver);
        truncate_csv(directory / "time_history.csv", totals.step);
        truncate_csv(directory / "iteration_history.csv", totals.step);
        if (p.study=="E11" || p.study=="E12") {
            truncate_csv(directory/"e11_steps.csv",totals.step);
            if(p.study=="E12") truncate_csv(directory/"profile.csv",totals.step);
            if (p.role=="E13" || p.role=="E15") truncate_csv(directory/"balance.csv",totals.step);
            else if (p.padmm_diagnostics || (p.model=="PFC" && p.absolute_tolerance>0))
                truncate_csv(directory/"e11_diagnostics.csv",totals.step);
        }
        if (p.absolute_tolerance > 0) {
            truncate_csv(directory / "absolute_history.csv", totals.step);
            truncate_csv(directory / "absolute_summary.csv", totals.step);
        }
        trim_binary(directory / "fields.bin", 15, 12 + 8 * u.size(), totals.step);
        trim_binary(directory / "replay.bin", replay_header_size, 12 + 24 * u.size(), totals.step);
    } else if (fs::exists(directory / "time_history.csv"))
        throw std::runtime_error("Output exists: use resume or a new directory.");
    const bool save_fields = (p.mode == "evolution" || p.mode == "window") &&
                             (p.source == "none" || !p.reference.empty() || p.capture);
    const bool save_history = (p.study=="E11" || p.study=="E12") || p.sweep_diagnostics || p.history_step > 0 || p.mode != "evolution";
    auto mode = p.resume ? std::ios::app : std::ios::out;
    std::ofstream time(directory / "time_history.csv", mode), history, fields, replay;
    std::ofstream e11_steps, e11_diagnostics, profile, balance;
    if (p.study=="E11" || p.study=="E12") {
        auto open_csv = [&](std::ofstream& out,const char* name,const char* header) {
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out.open(directory/name,mode);
            out << std::setprecision(17);
            if (!p.resume) out << header << '\n';
        };
        if(p.study=="E12") open_csv(profile,"profile.csv",SecProfile::header);
        const std::string cols=
                 "step,second,reused,shift,mu,L,rho,s_lin,t_prox,q_est,assembly_seconds,"
                 "iteration_seconds,acceptance_seconds,verification_seconds,total_seconds,"
                 "total_cpu_seconds,solver_fft,verification_fft,acceptance_fft,diagnostic_fft,"
                 "diagnostic_seconds,maintained_residual,grid_residual,first_below,accepted,reason";
        open_csv(e11_steps,"e11_steps.csv",(cols+(p.study=="E12"?",grid_normalized_residual":"")).c_str());
        if (p.role=="E13" || p.role=="E15") {
            open_csv(balance,"balance.csv","step,work,dissipation,bound,previous");
        } else if (p.padmm_diagnostics || (p.model=="PFC" && p.absolute_tolerance>0)) {
            open_csv(e11_diagnostics,"e11_diagnostics.csv",
                     "step,k,maintained_residual,grid_residual,maintained_Kr,grid_Kr,w_increment,"
                     "w_ratio,q_est,curvature_x,curvature_v,L,above_prediction,above_q,"
                     "diagnostic_fft,diagnostic_seconds");
            solver.diagnostic_history=&e11_diagnostics;
        }
    }
    std::ofstream absolute_history, absolute_summary;
    if (p.absolute_tolerance > 0) {
        absolute_history.open(directory / "absolute_history.csv", mode);
        absolute_summary.open(directory / "absolute_summary.csv", mode);
        absolute_history.exceptions(std::ios::badbit | std::ios::failbit);
        absolute_summary.exceptions(std::ios::badbit | std::ios::failbit);
        absolute_history << std::setprecision(17);
        absolute_summary << std::setprecision(17);
        solver.absolute_history = &absolute_history;
        if (!p.resume) {
            absolute_history
                << "step,k,maintained_residual,grid_residual,absolute_tolerance,threshold_reached,"
                   "accepted,solver_forward_fft,solver_inverse_fft,verification_forward_fft,"
                   "verification_inverse_fft,verification_seconds\n";
            absolute_summary
                << "step,first_below_tolerance,final_k,maintained_residual,grid_residual,"
                   "absolute_tolerance,accepted,stop_reason,solver_forward_fft,solver_inverse_fft,"
                   "verification_forward_fft,verification_inverse_fft,verification_seconds\n";
        }
    }
    time.exceptions(std::ios::badbit | std::ios::failbit);
    time << std::setprecision(17);
    if (save_history) {
        history.open(directory / "iteration_history.csv", mode);
        history.exceptions(std::ios::badbit | std::ios::failbit);
        history << std::setprecision(17);
    }
    if (save_fields) {
        fields.open(directory / "fields.bin", mode | std::ios::binary);
        fields.exceptions(std::ios::badbit | std::ios::failbit);
    }
    if (!p.replay_times.empty()) {
        replay.open(directory / "replay.bin", mode | std::ios::binary);
        replay.exceptions(std::ios::badbit | std::ios::failbit);
    }
    if (!p.resume) {
        std::ofstream initial(directory/"initial.bin",std::ios::binary);
        initial.exceptions(std::ios::badbit | std::ios::failbit);
        put_field(initial,u);
        if (!minimum.empty()) {
            std::ofstream known(directory/"known_minimum.bin",std::ios::binary);
            put_field(known,minimum);
        }
        std::ofstream xs(directory/"grid_x.csv"), ys(directory/"grid_y.csv");
        xs << "x\n" << std::setprecision(17);
        ys << "y\n" << std::setprecision(17);
        for (int i=0;i<p.nx;++i) xs << grid.x_center(i) << '\n';
        for (int j=0;j<p.ny;++j) ys << grid.y_center(j) << '\n';
        std::ofstream config(directory / "results.txt");
        p.write(config);
        config
            << "actual_initial_mean=" << std::setprecision(17) << initial_mean
            << "\nactual_initial_mass=" << initial_mean*p.lx*p.ly
            << "\nhx=" << grid.get_hx() << "\nhy=" << grid.get_hy()
            << "\nnu=" << (target.pfc ? 0 : p.epsilon*p.epsilon)
            << "\nboundary=periodic\nresidual_representation=canonical_fourier_original_gradient"
            << "\nphysical_reconstruction_residual=separately_reported"
            << "\nstartup=" << (p.mode == "window" && !p.restart ? "continued_bdf2" : "backward_euler")
            << "\nreference_time_origin=" << frozen_time
            << "\nfft_backend=production_radix2_bluestein\nclock=steady_clock_wall_seconds\ncompiler="
            << __VERSION__ << '\n'
            << "hardware_cpu="
            << (std::getenv("PROCESSOR_IDENTIFIER") ? std::getenv("PROCESSOR_IDENTIFIER")
                                                    : "unknown")
            << '\n'
            << "source_sha256=" << EXPERIMENT_SOURCE_HASH << '\n';
        if (p.absolute_tolerance > 0)
            config << "stopping_residual=" << (p.grid_normalized?"normalized":"unscaled") << "_projected_grid_gradient\n";
        time
            << "step,time,energy,modified_energy,certificate,mass_error,W,S,ell,iterations,common_iterations,common_seconds,solve_seconds,forward_fft,inverse_fft,R_h,primal,dual,physical_residual,searches,error_l2,error_linf,accepted,ordinary_corrections,reconstruction_R_h,stop_reason,solve_cpu_seconds\n";
        if (save_history) {
            history
                << "step,k,R_h,primal,dual,error_u,objective_gap,joint_error,alpha,seconds,forward_fft,inverse_fft,error_linf";
            if (p.sweep_diagnostics)
                history << ",residual_l2,alpha_source,search_reason,objective_evaluations,"
                           "derivative_evaluations,search_upper_hit";
            if(p.study=="E12") history<<",s_old,t,s,s_raw,denom,c,mu,Lp,predictor_layers";
            if (trace_nss_dr(p))
                history << ",kappa_exact,D_previous,D_previous_prox,identity_error,z_before,z_after";
            history << '\n';
        }
        if (save_fields) {
            fields.write("PFFLD01", 7);
            put(fields, p.nx);
            put(fields, p.ny);
            snapshot(fields, 0, p.mode == "window" ? frozen_time : 0, u);
        }
        if (replay.is_open()) {
            replay_header(replay, p);
        }
    }
    if (!p.resume) {
        time.flush();
        if (fields.is_open())
            fields.flush();
        if (replay.is_open())
            replay.flush();
        save_checkpoint(directory / "checkpoint.bin", p, totals, u, older, solver);
    }
    const int count = (p.mode == "evolution" || p.mode == "window") ? p.steps : 1;
    for (int step = totals.step + 1; step <= count; ++step) {
        double physical_time = p.mode == "replay"
                                   ? frozen_time
                                   : (p.mode == "window" ? frozen_time : 0) + step * target.tau;
        const auto start = Clock::now();
        if(profile.is_open()) target.profile.begin();
        const double assembly_cpu_start = process_cpu_seconds();
        const bool had_accepted_spectrum = solver.spectral_state;
        if (had_accepted_spectrum) accepted_hat = solver.uhat;
        target.forward_count = target.inverse_count = 0;
        if (p.source != "none")
            manufacture(target, physical_time, source, exact);
        if (step == 1 && !p.resume && p.source != "none") {
            std::ofstream saved_source(directory/"source_first.bin",std::ios::binary);
            saved_source.exceptions(std::ios::badbit | std::ios::failbit);
            put_field(saved_source,source);
        }
        bool second =
            p.order == 2 && ((p.mode == "algebra" || p.mode == "replay")
                                ? true : (step > 1 || (p.mode == "window" && !p.restart)));
        if (p.mode == "replay")
            second = p.order == 2 && replay_step > 1;
        target.assemble(u, older, source, second);
        if (p.mode == "algebra")
            target.algebra(minimum);
        double assembly = seconds(start);
        const double assembly_cpu = process_cpu_seconds()-assembly_cpu_start;
        const bool observe =
            save_history && ((p.study=="E11" || p.study=="E12") || p.sweep_diagnostics || p.mode != "evolution" || step == p.history_step);
        if (replay.is_open() && selected(physical_time, p.replay_times, target.tau)) {
            put(replay, step);
            put(replay, physical_time);
            put_field(replay, u);
            put_field(replay, older);
            put_field(replay, source);
            replay.flush();
        }
        const auto d = solver.solve(
            u, candidate, step, observe ? &history : nullptr, minimum.empty() ? nullptr : &minimum);
        if(profile.is_open()) {
            target.profile.end();
            target.profile.emit(profile,step);
            profile.flush();
        }
        if (balance.is_open() && d.accepted) {
            balance << step << ',' << target.residual_work << ',' << target.energy_dissipation
                    << ',' << target.energy_bound << ',' << target.previous_energy << '\n';
            balance.flush();
        }
        if (e11_steps.is_open()) {
            const auto& a=d.absolute;
            const auto& z=d.parameters;
            // d.elapsed includes certification, but excludes E9-style grid checks.
            e11_steps << step << ',' << second << ',' << d.reused << ',' << z.shift << ','
                << z.mu << ',' << z.L << ',' << z.rho << ',' << z.s_lin << ',' << z.t_prox << ','
                << z.q_est << ',' << assembly << ',' << d.elapsed-d.acceptance_seconds << ','
                << d.acceptance_seconds << ',' << a.seconds << ',' << assembly+d.elapsed+a.seconds
                << ',' << assembly_cpu+d.cpu_seconds+d.verification_cpu << ','
                << target.forward_count+target.inverse_count-d.acceptance_fft << ','
                << a.forward_fft+a.inverse_fft << ',' << d.acceptance_fft << ",0,"
                << d.diagnostic_seconds << ',' << a.maintained_residual << ',' << a.grid_residual
                << ',' << (p.absolute_tolerance>0 ? a.first_below_tolerance : d.common_k)
                << ',' << d.accepted << ',' << d.stop_reason;
            if(p.study=="E12") e11_steps<<','<<(p.absolute_tolerance>0?a.grid_residual/a.scale:nan);
            e11_steps<<'\n';
            e11_steps.flush();
            if (e11_diagnostics.is_open()) e11_diagnostics.flush();
        }
        double energy = d.energy, modified = d.modified, l2 = nan, linf = nan;
        if (!exact.empty() || !minimum.empty()) {
            const auto& reference = minimum.empty() ? exact : minimum;
            long double sum = 0;
            linf = 0;
            for (std::size_t i = 0; i < u.size(); ++i) {
                double e = candidate[i] - reference[i];
                sum += (long double)e * e;
                linf = std::max(linf, std::abs(e));
            }
            l2 = std::sqrt(static_cast<double>(sum * grid.get_h2()));
        }
        double average = grid.cell_mean(candidate), W = 0, S = 0;
        grid.B_h(candidate, target.slope);
        for (std::size_t i = 0; i < u.size(); ++i) {
            W += (candidate[i] - average) * (candidate[i] - average);
            for (int j = 0; j < 4; ++j)
                S += target.slope[j][i] * target.slope[j][i];
        }
        W = std::sqrt(W / u.size());
        S = std::sqrt(S / u.size());
        time << step << ',' << physical_time << ',' << energy << ',' << modified << ','
             << d.certificate << ',' << std::abs(average - initial_mean) << ',' << W << ',' << S
             << ',' << (S > 0 ? W / S : nan) << ',' << d.k << ',' << d.common_k << ','
             << d.common_seconds << ',' << assembly + d.elapsed << ',' << target.forward_count
             << ',' << target.inverse_count << ',' << d.residual << ',' << d.primal << ',' << d.dual
             << ',' << d.physical << ',' << d.searches << ',' << l2 << ',' << linf << ','
             << d.accepted << ',' << d.ordinary_corrections << ','
             << d.reconstruction_residual << ',' << d.stop_reason << ',' << assembly_cpu+d.cpu_seconds << '\n';
        time.flush();
        if (history.is_open())
            history.flush();
        if (absolute_summary.is_open()) {
            const auto& a = d.absolute;
            absolute_summary
                << step << ',' << a.first_below_tolerance << ',' << d.k << ','
                << a.maintained_residual << ',' << a.grid_residual << ',' << p.absolute_tolerance
                << ',' << d.accepted << ',' << d.stop_reason << ',' << target.forward_count << ','
                << target.inverse_count << ',' << a.forward_fft << ',' << a.inverse_fft << ','
                << a.seconds << '\n';
            absolute_history.flush();
            absolute_summary.flush();
        }
        if (!d.accepted) {
            if (p.absolute_tolerance > 0 || (p.study=="E11" || p.study=="E12")) {
                std::ofstream last(directory / "absolute_failed_field.bin", std::ios::binary);
                last.exceptions(std::ios::badbit | std::ios::failbit);
                put_field(last, candidate);
            }
            ++totals.failures;
            solver.warm = false;
            solver.spectral_state = had_accepted_spectrum;
            solver.u = u;
            if (had_accepted_spectrum) solver.uhat = accepted_hat;
            // Keep the last intact split state after a rejected E11 candidate.
            if (p.study!="E11" && p.study!="E12") save_checkpoint(directory/"checkpoint.bin",p,totals,u,older,solver);
            std::ofstream failed(directory/"results.txt",std::ios::app);
            failed << "\nstatus=failed\nfailed_step=" << step << "\nstop_reason=" << d.stop_reason
                   << ((p.study=="E11" || p.study=="E12") ? "\ncheckpoint_retained=true\n" :
                       "\ncheckpoint_step="+std::to_string(totals.step)+"\ncheckpoint_auxiliary_reset=true\n");
            std::cerr << p.id << " step " << step << " failed: R_h=" << d.residual
                      << ", certificate=" << d.certificate << ", reason=" << d.stop_reason << '\n';
            return 2;
        }
        if(solver.prediction_enabled()) solver.previous2.swap(older);
        older.swap(u);
        u.swap(candidate);
        totals.step = step;
        totals.iterations += d.k;
        totals.max_iterations = std::max(totals.max_iterations, d.k);
        totals.solve += assembly + d.elapsed;
        totals.cpu += assembly_cpu+d.cpu_seconds;
        const auto io_start = Clock::now();
        if (save_fields && (step == count || selected(physical_time, p.snapshots, target.tau)))
            snapshot(fields, step, physical_time, u);
        if (step < count && (step == 1 || step == p.stop_after ||
                             (p.checkpoint_every > 0 && step % p.checkpoint_every == 0))) {
            time.flush();
            if (fields.is_open())
                fields.flush();
            if (replay.is_open())
                replay.flush();
            save_checkpoint(directory / "checkpoint.bin", p, totals, u, older, solver);
        }
        totals.io += seconds(io_start);
        if (step == p.stop_after && step < count) {
            std::cout << "Paused after accepted step " << step << "; resume with --resume true.\n";
            return 0;
        }
        if (step == count || step % 100 == 0)
            std::cout << p.id << ": " << step << '/' << count << ", R_h=" << d.residual << '\n';
    }
    if (replay.is_open() && p.source == "none" && p.mode != "replay") {
        put(replay,count+1);
        put(replay,(p.mode == "window" ? frozen_time : 0)+(count+1)*target.tau);
        put_field(replay,u); put_field(replay,older); put_field(replay,source);
        replay.flush();
    }
    // One final field is retained for cross-solver and reference errors, not every time layer.
    std::ofstream final(directory / "final.bin", std::ios::binary);
    final.exceptions(std::ios::badbit | std::ios::failbit);
    put_field(final, u);
    final.close();
    if (p.capture && p.mode == "algebra" && p.method != "PSD") {
        std::ofstream state(directory / "split_state.bin", std::ios::binary);
        state.exceptions(std::ios::badbit | std::ios::failbit);
        state.write("PFSTATE", 7);
        put(state, p.nx);
        put(state, p.ny);
        const int components = target.pfc ? 1 : 4;
        put(state, components);
        if (target.pfc) {
            put_field(state, solver.scalar_v);
            put_field(state, solver.scalar_lambda);
        } else
            for (int j = 0; j < 4; ++j) {
                put_field(state, solver.v[j]);
                put_field(state, solver.lambda[j]);
            }
    }
    std::ofstream report(directory / "results.txt", std::ios::app);
    report.exceptions(std::ios::badbit | std::ios::failbit);
    report << std::setprecision(17)
           << "\n============================================================\nsolve_seconds="
           << totals.solve << "\nio_seconds=" << totals.io
           << "\naverage_iterations=" << static_cast<double>(totals.iterations) / count
           << "\nmaximum_iterations=" << totals.max_iterations
           << "\nfailed_steps=" << totals.failures << '\n';
    report << "solve_cpu_seconds=" << totals.cpu << '\n';
    if (!p.reference.empty()) {
        if (fs::file_size(fs::path(p.reference)/"final.bin") != u.size()*sizeof(double))
            throw std::runtime_error("Reference field grid size differs from the simulated grid.");
        std::ifstream ref(fs::path(p.reference) / "final.bin", std::ios::binary);
        ref.exceptions(std::ios::badbit | std::ios::failbit);
        get_field(ref, candidate);
        double maximum = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            maximum = std::max(maximum, std::abs(u[i] - candidate[i]));
            candidate[i] = u[i] - candidate[i];
        }
        report << "reference_l2=" << target.norm(candidate) << "\nreference_linf=" << maximum
               << '\n';
    }
    report << "invocation_wall_seconds=" << seconds(invocation_start) << "\nstatus=complete\n";
    report.close();
    fs::remove(directory / "checkpoint.bin");
    return 0;
}

// Numeric stream for the independent small-grid oracle. No cold/warm reset.
int padmm_oracle() {
    Parameters p;
    p.threads=1;
    p.steps=1;
    p.method="PADMM";
    if (!(std::cin>>p.model>>p.nx>>p.ny>>p.lx>>p.ly>>p.epsilon>>p.final_time>>p.beta>>p.sigma))
        throw std::runtime_error("Missing oracle case.");
    p.validate();
    configure_parallelism(1);
    Grid grid(p.nx,p.ny,p.lx,p.ly,true);
    Target target(grid,p);
    Solver solver(target);
    CellField older(target.k.size()), source(older);
    auto read=[](CellField& a) {
        for (auto& v : a) if (!(std::cin>>v)) throw std::runtime_error("Incomplete oracle array.");
    };
    auto write=[](const CellField& a) { for (double v : a) std::cout << v << ' '; };
    read(older); read(solver.u);
    if (target.pfc) read(solver.scalar_lambda);
    else {
        for (int j=0; j<4; ++j) read(solver.lambda[j]);
        grid.B_h(solver.u,solver.Bu);
    }
    target.assemble(solver.u,older,source,true);
    Iteration it;
    it.parameters=split_parameters(target);
    const auto& a=it.parameters;
    std::cout << std::setprecision(17);
    for (int k=0;k<2;++k) {
        if (!solver.padmm_sweep(it)) throw std::runtime_error("Oracle proximal failure.");
        std::cout<<a.shift<<' '<<a.mu<<' '<<a.L<<' '<<a.s_lin<<' '<<a.t_prox<<' ';
        if (target.pfc) {
            write(solver.scalar_v); write(solver.trial_lambda);
        } else {
            for (int j=0; j<4; ++j) write(solver.v[j]);
            for (int j=0; j<4; ++j) write(solver.Bd[j]);
        }
        write(solver.u);
        if (target.pfc) write(solver.scalar_lambda);
        else for (int j=0; j<4; ++j) write(solver.lambda[j]);
        target.residual(solver.u,solver.direct_r);
        write(solver.direct_r);
        std::cout << target.norm(solver.direct_r) << '\n';
    }
    return 0;
}

int self_check() {
    configure_parallelism(2);
    auto require = [](bool ok, const char* message) {
        if (!ok)
            throw std::runtime_error(message);
    };
    for (bool rectangular : {false, true})
    for (const std::string model : {"SS", "NSS", "PFC"})
        for (int order : {1, 2}) {
            Parameters p;
            p.model = model;
            p.nx = p.ny = 12;
            p.lx = p.ly = 2 * pi;
            if (rectangular) { p.ny=10; p.ly=5.5; }
            p.order = order;
            p.steps = 1;
            p.final_time = .07;
            p.mobility = 1.7;
            p.mean = model == "PFC" ? .285 : 0;
            p.epsilon = model == "PFC" ? .25 : .1;
            p.threads = 2;
            p.full_state = true;
            p.cold = true;
            p.mode = "algebra";
            p.tolerance = 1e-10;
            p.state_tolerance = 1e-9;
            Grid grid(p.nx, p.ny, p.lx, p.ly, true);
            auto old = exact_field(grid, p, 0), older = exact_field(grid, p, .1),
                 u = exact_field(grid, p, .3);
            auto direction = exact_field(grid, p, .2, .1, 2, 3);
            for (auto& x : direction)
                x -= p.mean;
            CellField source = direction, r, physical, expected;
            Target target(grid, p);
            LiftedField lifted;
            CellField bb, ku;
            grid.B_h(u,lifted); grid.Bstar_h(lifted,bb); grid.K_h(u,ku);
            for (std::size_t i=0;i<u.size();++i) bb[i]-=ku[i];
            require(grid.cell_l2_norm(bb)<1e-10,"Rectangular Bstar*B differs from K.");
            target.assemble(old, older, source, order == 2);
            target.residual(u, r);
            const double independent = target.physical_residual(u);
            if (model == "PFC") {
                grid.K_h(r, expected);
                for (auto& x : expected)
                    x *= p.mobility;
            } else {
                expected = r;
                for (auto& x : expected)
                    x *= p.mobility;
            }
            require(std::abs(independent - target.norm(expected)) < 1e-8,
                    "Independent PDE/optimization residual mismatch.");
            auto plus = u, minus = u;
            for (std::size_t i = 0; i < u.size(); ++i) {
                plus[i] += 1e-5 * direction[i];
                minus[i] -= 1e-5 * direction[i];
            }
            double derivative = (target.objective(plus) - target.objective(minus)) / 2e-5;
            require(std::abs(derivative - target.dot(r, direction)) < 1e-8,
                    "Objective derivative mismatch.");
            const auto exact = exact_field(grid, p, 0, 1);
            const auto guess = exact_field(grid, p, 0, .1, 2, 3);
            CellField reference;
            for (const std::string method : {"ADMM", "ADMM_J", "PSD", "PADMM"}) {
                p.method = method;
                Target fixed(grid, p);
                fixed.assemble(old, older, source, order == 2);
                fixed.algebra(exact);
                Solver solver(fixed);
                CellField candidate;
                auto result = solver.solve(guess, candidate, 1, nullptr, &exact);
                require(result.accepted, "A solver failed the shared manufactured convex target.");
                CellField error = candidate;
                for (std::size_t i = 0; i < error.size(); ++i)
                    error[i] -= exact[i];
                require(fixed.norm(error) < 1e-7, "Known-minimum error exceeds residual accuracy.");
                if (reference.empty())
                    reference = candidate;
                else {
                    for (std::size_t i = 0; i < error.size(); ++i)
                        error[i] = candidate[i] - reference[i];
                    require(fixed.norm(error) < 1e-7, "Cross-solver solutions differ.");
                }
            }
            std::cout << model << " order " << order << (rectangular ? " rectangular" : " square")
                      << ": shared target, derivative, independent PDE and four solvers passed.\n";
        }
    Parameters p;
    p.initial = "random";
    p.amplitude = .05;
    p.rng_grid = 8;
    p.mean = 0;
    Grid coarse(8, 8, 8, 8), fine(24, 24, 8, 8);
    auto a = initial_field(coarse, p), b = initial_field(fine, p);
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            require(std::abs(a[coarse.idx_center(i, j)] -
                             b[fine.idx_center(3 * i + 1, 3 * j + 1)]) < 1e-12,
                    "Random-field trigonometric interpolation does not preserve shared samples.");
    std::cout << "Seeded random-field resampling passed.\n";
    return 0;
}
} // namespace experiment
