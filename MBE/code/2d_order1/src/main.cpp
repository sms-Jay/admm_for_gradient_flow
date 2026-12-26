#include "ADMMSolver.h"
#include "Config.h"
#include "Grid.h"
#include "Parallel.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mbe {
// Shared sampling implementation is in InitialCondition.cpp.
CellField make_initial_condition(const Grid& grid,
                                 const Config& config,
                                 double random_amplitude,
                                 bool preserve_initial_mean);
} // namespace mbe

namespace {

namespace fs = std::filesystem;
using mbe::CellField;
using mbe::Config;
using mbe::Grid;
using mbe::StepDiagnostics;

void print_usage() {
    std::cout << "Usage: mbe2d [--config file.cfg] [--name value ...]\n"
              << "       mbe2d --config config.cfg --output results/run1\n\n"
              << "Every configuration key accepts a command-line override, for example:\n"
              << "  --Nx 96 --Ny 64 --Lx 9.42477796076938 --Ly 6.283185307179586\n"
              << "  --tau 0.01 --T 0.1 --rho 1 --warm_start true\n"
              << "  --admm_line_search true --line_search_min 0.5 --line_search_max 1.8\n"
              << "  --method ADMM|ADMM_J|PADMM|SECADMM\n"
              << "  --model NSS --beta 2  (default model: SS)\n"
              << "  --initial_condition smooth_modes --save_inner_history true\n\n"
              << "  --num_threads 16  (0 uses the OpenMP environment)\n\n"
              << "Options are applied after the configuration file, regardless of order.\n"
              << "Without --config, defaults from include/Config.h are used.\n"
              << "This solver uses a common spacing h=Lx/Nx=Ly/Ny.\n"
              << "Every run creates a new run_XXXXXX subdirectory under --output.\n";
}

Config read_configuration(int argc, char* argv[]) {
    std::string config_filename;
    std::vector<std::pair<std::string, std::string>> overrides;
    for (int argument = 1; argument < argc; ++argument) {
        std::string option = argv[argument];
        if (option.rfind("--", 0) != 0) {
            throw std::invalid_argument("Expected --name value, got: " + option);
        }
        option.erase(0, 2);
        const std::size_t separator = option.find('=');
        std::string value;
        if (separator != std::string::npos) {
            value = option.substr(separator + 1);
            option.erase(separator);
        } else {
            if (argument + 1 >= argc || std::string(argv[argument + 1]).rfind("--", 0) == 0) {
                throw std::invalid_argument("Missing value for --" + option);
            }
            value = argv[++argument];
        }
        if (option == "config") {
            if (!config_filename.empty()) {
                throw std::invalid_argument("Specify --config only once.");
            }
            config_filename = value;
        } else {
            overrides.emplace_back(option, value);
        }
    }

    Config config;
#ifdef PHASE_DEFAULT_OUTPUT_DIRECTORY
    config.output_directory = PHASE_DEFAULT_OUTPUT_DIRECTORY;
#endif
    if (!config_filename.empty())
        config.read_file(config_filename);
    for (const auto& option : overrides)
        config.set(option.first, option.second);
    config.validate();
    return config;
}

std::ofstream open_output(const fs::path& filename) {
    std::ofstream output(filename);
    if (!output)
        throw std::runtime_error("Cannot open output file: " + filename.string());
    output.exceptions(std::ios::badbit | std::ios::failbit);
    output << std::setprecision(17);
    return output;
}

void save_snapshot(const fs::path& filename, const Grid& grid, const CellField& u) {
    auto output = open_output(filename);
    output << "x,y,u\n";
    // Export x as the fast coordinate for convenient (ny,nx) plotting.
    // Internal storage remains u[i*ny+j], as in the reference C++ code.
    for (int j = 0; j < grid.get_ny(); ++j) {
        for (int i = 0; i < grid.get_nx(); ++i) {
            output << grid.x_center(i) << ',' << grid.y_center(j) << ',' << u[grid.idx_center(i, j)]
                   << '\n';
        }
    }
    output.flush();
}

fs::path create_run_directory(const fs::path& parent) {
    fs::create_directories(parent);
    std::uint64_t latest_number = 0;
    for (const fs::directory_entry& entry : fs::directory_iterator(parent)) {
        const std::string name = entry.path().filename().string();
        if (!entry.is_directory() || name.rfind("run_", 0) != 0 || name.size() <= 4)
            continue;
        const std::string suffix = name.substr(4);
        if (!std::all_of(suffix.begin(), suffix.end(), [](unsigned char character) {
                return character >= '0' && character <= '9';
            }))
            continue;
        const std::uint64_t number = std::stoull(suffix);
        latest_number = std::max(latest_number, number);
    }
    if (latest_number == std::numeric_limits<std::uint64_t>::max()) {
        throw std::runtime_error("No newer run directory number is available.");
    }
    std::uint64_t number = latest_number + 1;
    for (;;) {
        std::ostringstream name;
        name << "run_" << std::setw(6) << std::setfill('0') << number;
        const fs::path directory = parent / name.str();
        std::error_code error;
        if (fs::create_directory(directory, error))
            return directory;
        if (error && error != std::errc::file_exists) {
            throw fs::filesystem_error("Cannot create run directory", directory, error);
        }
        if (number == std::numeric_limits<std::uint64_t>::max())
            break;
        ++number;
    }
    throw std::runtime_error("No unused run directory name is available.");
}

std::string snapshot_name(int step) {
    std::ostringstream name;
    name << "step_" << std::setw(6) << std::setfill('0') << step << ".csv";
    return name.str();
}

void write_diagnostics(std::ostream& output,
                       int step,
                       double time,
                       double dt,
                       const Grid& grid,
                       const CellField& u,
                       const StepDiagnostics& data,
                       double initial_mean,
                       double initial_mass) {
    const double sum = grid.cell_sum(u);
    const double mean = sum / static_cast<double>(grid.get_cell_count());
    const double mass = grid.get_cell_area() * sum;
    output << step << ',' << time << ',' << dt << ',' << data.energy << ',' << mean << ','
           << std::abs(mean - initial_mean) << ',' << std::abs(mass - initial_mass) << ','
           << data.admm_iterations << ',' << data.primal_norm << ',' << data.dual_norm << ','
           << data.pde_scaled_norm << ',' << data.step_l2 << ',' << data.energy_certificate_defect
           << ',' << (data.accepted ? 1 : 0) << ',' << data.step_seconds << ','
           << data.primal_tolerance << ',' << data.dual_tolerance << ',' << data.pde_tolerance
           << ',' << data.energy_roundoff_tol << '\n';
    output.flush();
}

void save_run_info(const fs::path& filename,
                   const Config& config,
                   const Grid& grid,
                   int accepted_steps,
                   double initial_mean,
                   double initial_mass,
                   const std::string& status,
                   const std::string& message) {
    auto output = open_output(filename);
    output << "status=" << status << '\n'
           << "message=" << message << '\n'
           << "spatial_backend=ccfd_lifted4\n"
           << "internal_index=i*ny+j\n"
           << "lifted_components=x_plus,x_minus,y_plus,y_minus\n"
           << "lifted_gradient_scale=1/sqrt(2)\n"
           << "multiplier=unscaled\n"
           << "update_order=v,u,lambda\n"
           << "h=" << grid.get_h() << '\n'
           << "run_directory=" << fs::absolute(filename.parent_path()).string() << '\n'
           << "requested_num_threads=" << config.num_threads << '\n'
           << "openmp_max_threads=" << mbe::available_thread_count() << '\n'
           << "kernel_thread_budget=" << mbe::parallel_thread_count(grid.get_cell_count()) << '\n'
#ifdef _OPENMP
           << "openmp_enabled=true\n"
#else
           << "openmp_enabled=false\n"
#endif
           << "planned_steps=" << config.time_steps() << '\n'
           << "accepted_steps=" << accepted_steps << '\n'
           << "last_accepted_time=" << accepted_steps * config.tau << '\n'
           << "physical_dt=" << config.tau << '\n'
           << "mobility=" << config.mobility << '\n'
           << "effective_dt=" << config.effective_dt() << '\n'
           << "initial_mean=" << initial_mean << '\n'
           << "initial_mass=" << initial_mass << '\n'
           << (config.is_nss()
                   ? "pde_scaled_norm=norm(u-un+theta*epsilon^2*K_h^2(u)"
                     "+theta*Bstar_h(grad_psi(B_h(u)))-theta*beta*K_h(un)); theta=mobility*tau\n"
                   : "pde_scaled_norm=norm(u-un+theta*epsilon^2*K_h^2(u)"
                     "+theta*Bstar_h(f(B_h(u)))-theta*K_h(un)); theta=mobility*tau\n")
           << "norm_weight=h^2\n"
           << "initial_condition=" << config.initial_condition << '\n';
    if (!config.shifted_method.empty()) output << "method=" << config.shifted_method << '\n';
    if (config.admm_line_search) {
        output << "admm_line_search=true\nline_search_min=" << config.line_search_min
               << "\nline_search_max=" << config.line_search_max << '\n';
    }
    if (config.is_nss()) {
        output << "model=NSS\nbeta=" << config.beta << '\n'
               << "nss_residual=norm(u-un+eta*epsilon^2*K_h^2(u)"
                  "+eta*Bstar_h(grad_psi(B_h(u)))-eta*beta*K_h(un)); eta=mobility*tau\n";
    }
    output.flush();
}

int run_simulation(const Config& config) {
    mbe::configure_parallelism(config.num_threads);
    Grid grid(config.nx, config.ny, config.lx, config.ly);
    mbe::ADMMSolver solver(grid, config);
    CellField u = mbe::make_initial_condition(grid, config, 0.001, false);
    CellField candidate = grid.make_cell_field();
    const double initial_sum = grid.cell_sum(u);
    const double initial_mean = initial_sum / static_cast<double>(grid.get_cell_count());
    const double initial_mass = grid.get_cell_area() * initial_sum;

    StepDiagnostics initial;
    initial.energy = solver.energy(u);
    initial.primal_norm = 0.0;
    initial.dual_norm = 0.0;
    initial.primal_tolerance = 0.0;
    initial.dual_tolerance = 0.0;
    initial.pde_scaled_norm = 0.0;
    initial.pde_tolerance = 0.0;
    initial.step_l2 = 0.0;
    initial.energy_certificate_defect = 0.0;
    initial.energy_roundoff_tol = 0.0;
    initial.step_seconds = 0.0;
    initial.accepted = true;

    const int planned_steps = config.time_steps();
    const fs::path output_directory = create_run_directory(config.output_directory);
    std::ofstream diagnostics;
    std::ofstream snapshot_times;
    std::ofstream inner_history;
    int accepted_steps = 0;
    double accepted_energy = initial.energy;
    std::string status = "running";
    std::string stop_reason = "Time stepping started.";

    std::cout << std::setprecision(10)
              << (config.is_nss() ? "No-slope-selection MBE" : "Slope-selection MBE")
              << ", periodic CCFD with lifted R4 variables\n"
              << "Nx=" << config.nx << ", Ny=" << config.ny << ", h=" << grid.get_h()
              << ", tau=" << config.tau << ", rho=" << config.rho << '\n'
              << "OpenMP maximum threads=" << mbe::available_thread_count()
              << ", kernel thread budget=" << mbe::parallel_thread_count(grid.get_cell_count())
              << '\n'
              << "Initial energy=" << initial.energy << ", mean=" << initial_mean << '\n'
              << "Output: " << fs::absolute(output_directory).string() << '\n';
    if (config.admm_line_search) {
        std::cout << "ADMM J line search interval=[" << config.line_search_min << ','
                  << config.line_search_max << "]\n";
    }

    try {
        fs::create_directory(output_directory / "snapshots");
        {
            auto actual_config = open_output(output_directory / "config_used.cfg");
            config.write(actual_config);
            if (!config.shifted_method.empty())
                actual_config << "method=" << config.shifted_method << '\n';
            actual_config.flush();
        }
        save_run_info(output_directory / "run_info.txt",
                      config,
                      grid,
                      accepted_steps,
                      initial_mean,
                      initial_mass,
                      status,
                      stop_reason);
        save_snapshot(output_directory / "initial.csv", grid, u);

        diagnostics = open_output(output_directory / "diagnostics.csv");
        diagnostics << "step,t,dt,energy,mean,mean_error,mass_error,admm_iterations,"
                       "primal_norm,dual_norm,pde_scaled_norm,step_l2,"
                       "energy_certificate_defect,accepted,step_seconds,primal_tolerance,"
                       "dual_tolerance,pde_tolerance,energy_roundoff_tol\n";
        write_diagnostics(diagnostics, 0, 0.0, 0.0, grid, u, initial, initial_mean, initial_mass);
        snapshot_times = open_output(output_directory / "snapshot_times.csv");
        snapshot_times << "step,t,file\n0,0,initial.csv\n";
        snapshot_times.flush();
        if (config.save_inner_history) {
            inner_history = open_output(output_directory / "inner_history.csv");
            inner_history << "step,iteration,primal_norm,dual_norm,primal_tolerance,"
                             "dual_tolerance,pde_scaled_norm,pde_tolerance,energy,"
                             "energy_roundoff_tol,accepted\n";
        }

        // Zero-based loop avoids overflowing an int after the last allowed step.
        for (int completed_steps = 0; completed_steps < planned_steps; ++completed_steps) {
            const int step = completed_steps + 1;
            const auto step_start = std::chrono::steady_clock::now();
            StepDiagnostics data;
            try {
                data = solver.solve_time_step(
                    u, step, candidate, config.save_inner_history ? &inner_history : nullptr);
            } catch (const std::ios_base::failure&) {
                // An inner-history write failure is an output error, not a rejection.
                throw;
            } catch (const std::exception& error) {
                status = "numerical_error";
                stop_reason = error.what();
                data.energy = accepted_energy;
                data.step_seconds =
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - step_start)
                        .count();
                write_diagnostics(diagnostics,
                                  step,
                                  step * config.tau,
                                  config.tau,
                                  grid,
                                  u,
                                  data,
                                  initial_mean,
                                  initial_mass);
                break;
            }

            if (data.accepted) {
                // Candidate and accepted arrays exchange storage without allocation.
                u.swap(candidate);
                accepted_steps = step;
                accepted_energy = data.energy;
            }
            const CellField& recorded_state = data.accepted ? u : candidate;
            // Exactly one numerical decision per step. Output failures below never
            // append a contradictory accepted=false row after an accepted step.
            write_diagnostics(diagnostics,
                              step,
                              step * config.tau,
                              config.tau,
                              grid,
                              recorded_state,
                              data,
                              initial_mean,
                              initial_mass);
            std::cout << "step " << step << '/' << planned_steps << ", t=" << step * config.tau
                      << ", ADMM=" << data.admm_iterations << ", energy=" << data.energy
                      << ", r=" << data.primal_norm << ", s=" << data.dual_norm
                      << ", R_tau=" << data.pde_scaled_norm
                      << ", accepted=" << (data.accepted ? "true" : "false") << '\n';

            if (!data.accepted) {
                status = "admm_failed";
                stop_reason = "ADMM reached max_admm_iter before all acceptance criteria passed.";
                save_snapshot(output_directory / "failed_candidate.csv", grid, candidate);
                break;
            }
            if (step % config.save_every == 0 || step == planned_steps) {
                const std::string relative_name = "snapshots/" + snapshot_name(step);
                save_snapshot(output_directory / relative_name, grid, u);
                snapshot_times << step << ',' << step * config.tau << ',' << relative_name << '\n';
                snapshot_times.flush();
            }
            if (config.save_inner_history)
                inner_history.flush();
        }
        if (config.save_inner_history)
            inner_history.flush();
        diagnostics.flush();
        snapshot_times.flush();
        if (status == "running") {
            status = "completed";
            stop_reason = "All requested time steps were accepted.";
        }
    } catch (const std::exception& error) {
        if (status != "running" && status != "completed")
            stop_reason += "; ";
        else
            stop_reason.clear();
        stop_reason += std::string("Output failure: ") + error.what();
        status = "output_error";
    }

    // Preserve the last accepted state whenever the filesystem still permits it.
    // A failed write cannot change the mathematical acceptance decision above.
    try {
        save_snapshot(output_directory / "final.csv", grid, u);
    } catch (const std::exception& error) {
        stop_reason += std::string("; final.csv output failure: ") + error.what();
        status = "output_error";
    }
    try {
        save_run_info(output_directory / "run_info.txt",
                      config,
                      grid,
                      accepted_steps,
                      initial_mean,
                      initial_mass,
                      status,
                      stop_reason);
    } catch (const std::exception& error) {
        std::cerr << "Cannot save run_info.txt: " << error.what() << '\n';
        status = "output_error";
    }
    if (status != "completed") {
        std::cerr << "Stopped at the last accepted time t=" << accepted_steps * config.tau << ": "
                  << stop_reason << '\n';
        return status == "output_error" ? 1 : 2;
    }
    std::cout << "Completed " << accepted_steps
              << " accepted steps. Output: " << output_directory.string() << '\n';
    return 0;
}

} // namespace

int main(int argc, char* argv[]) {
    for (int argument = 1; argument < argc; ++argument) {
        if (std::string(argv[argument]) == "--help" || std::string(argv[argument]) == "-h") {
            print_usage();
            return 0;
        }
    }
    try {
        return run_simulation(read_configuration(argc, argv));
    } catch (const std::exception& error) {
        std::cerr << "MBE solver: " << error.what() << '\n';
        return 1;
    }
}
