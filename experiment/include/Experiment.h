#pragma once
#include "Grid.h"
#include "NonlinearSolver.h"
#include "lineSearch.h"
#include <filesystem>
#include <map>
#include <string>

namespace experiment {
struct Parameters {
    std::string id = "manual", study = "E4", model = "SS", method = "ADMM_J";
    std::string initial = "two_mode", source = "none", mode = "evolution";
    std::string replay, output = "results/manual", reference;
    std::string benchmark = "manual", notes, reference_scheme = "none", role = "manual";
    int nx = 128, ny = 0, order = 2, steps = 100, threads = 16, max_iterations = 20000;
    int stop_after = 0, checkpoint_every = 100;
    int history_step = 2, repeat = 1, rng_grid = 512;
    double lx = 6.283185307179586, ly = 0, final_time = 1, epsilon = .1, mean = 0;
    double requested_ly = 0;
    double start_time = 0, rho_reference = 0, rho_ratio = 1;
    std::string rho_policy = "fixed_numerical_baseline";
    double amplitude = .1, rho = 1, beta = 2, mobility = 1, sigma = .125;
    double fixed_alpha = 1;
    std::string sec_variant="opt";
    bool regularity_safe=false,grid_normalized=false;
    bool shifted() const {
        return method=="SECADMM" ||
               method=="PREDICT" || method=="SECANT" || method=="PADMM_OPT" ||
               (method=="PADMM" && study=="E12");
    }
    bool sweep_diagnostics = false;
    bool reuse_accepted = false, padmm_diagnostics = false;
    double tolerance = 1e-8, state_tolerance = 1e-8, seed = 2026, radius = 18;
    double absolute_tolerance = 0;
    bool cold = false, full_state = false, capture = false, resume = false, restart = true;
    std::string snapshots = "0,1", replay_times = "";
    void set(const std::string&, const std::string&);
    void validate();
    void write(std::ostream&) const;
};
int run(Parameters parameters);
int self_check();
int padmm_oracle();
}
