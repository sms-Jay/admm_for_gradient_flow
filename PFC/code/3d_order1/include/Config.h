#ifndef PFC_3D_CONFIG_H
#define PFC_3D_CONFIG_H

#include <cstdint>
#include <iosfwd>
#include <string>

namespace mbe::pfc {

struct Config {
    int nx = 32;
    int ny = 32;
    int nz = 32;
    double lx = 16.0 * 3.14159265358979323846;
    double ly = 16.0 * 3.14159265358979323846;
    double lz = 16.0 * 3.14159265358979323846;
    double pfc_epsilon = 0.25;
    double mobility = 1.0;
    double tau = 0.1;
    double final_time = 1.0;
    double mean = -0.25;
    double amplitude = 0.02;
    double rho = 1.0;
    double opt_atol = 1e-10;
    double opt_rtol = 1e-8;
    double mass_tolerance = 1e-12;
    double search_min = 0.1;
    double search_max = 1.9;
    int num_threads = 16;
    int max_iterations = 20000;
    int snapshot_every = 10;
    int inner_history_step = 2;
    std::uint64_t seed = 20261117;
    std::string method = "ADMM_J";
    std::string initial_condition = "smooth";
    std::string source = "none";
    std::string output = "results/run";
    bool resume = false;
    bool frozen_target = false;

    bool secant() const { return method == "SECADMM"; }
    bool preconditioned() const { return method == "PADMM" || secant(); }
    double effective_dt() const {
        return mobility * tau;
    }
    int time_steps() const;
    void set(const std::string &key, const std::string &value);
    void read(const std::string &filename);
    void validate() const;
    void write(std::ostream &out) const;
    std::string signature() const;
};

} // namespace mbe::pfc
#endif
