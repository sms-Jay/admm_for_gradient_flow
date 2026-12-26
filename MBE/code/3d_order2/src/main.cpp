#include "ADMMSolver.h"
#include "BDF2Solver.h"
#include "NonlinearSolver.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mbe {
CellField make_initial_condition(const Grid&, const Config&, double, bool);
}

namespace {
namespace fs = std::filesystem;
using mbe::BDF2Config;
using mbe::CellField;
using mbe::Grid;

std::string trim(const std::string& text) {
    const auto begin = text.find_first_not_of(" \t\r\n");
    return begin == std::string::npos
               ? ""
               : text.substr(begin, text.find_last_not_of(" \t\r\n") - begin + 1);
}

struct RunConfig {
    BDF2Config solver;
    std::string method = "ADMM";
    std::string source = "none";
    fs::path directory = "doc/3d_order2/results/run";
    double random_amplitude = 0.001;
    int checkpoint_every = 100;
    int snapshot_every = 0;
    int inner_history_step = 2;
    int stop_after = 0;
    bool coarsening_diagnostics = false;
    bool resume = false;

    void set(const std::string& key, const std::string& value) {
        if (key == "method")
            method = value;
        else if (key == "source")
            source = value;
        else if (key == "output" || key == "output_directory" || key == "run_directory")
            directory = value;
        else if (key == "random_amplitude")
            random_amplitude = std::stod(value);
        else if (key == "checkpoint_every")
            checkpoint_every = std::stoi(value);
        else if (key == "snapshot_every")
            snapshot_every = std::stoi(value);
        else if (key == "inner_history_step")
            inner_history_step = std::stoi(value);
        else if (key == "stop_after")
            stop_after = std::stoi(value);
        else if (key == "coarsening_diagnostics")
            coarsening_diagnostics = value == "true" || value == "1";
        else if (key == "resume")
            resume = value == "true" || value == "1";
        else
            solver.set(key, value);
    }

    void read_file(const fs::path& path) {
        std::ifstream input(path);
        if (!input)
            throw std::runtime_error("Cannot read configuration file: " + path.string());
        std::string line;
        while (std::getline(input, line)) {
            line = trim(line);
            if (line.empty() || line[0] == '#' || line[0] == ';')
                continue;
            const auto equal = line.find('=');
            if (equal == std::string::npos)
                throw std::invalid_argument("Expected key=value: " + line);
            set(trim(line.substr(0, equal)), trim(line.substr(equal + 1)));
        }
    }

    void validate() {
        if (method == "ADMM-S" || method == "Search")
            method = "ADMM_J";
        if (method == "ADMM" && solver.admm_line_search)
            method = "ADMM_J";
        if (method == "ADMM_J")
            solver.admm_line_search = true;
        if (method == "PSD" && solver.admm_line_search)
            throw std::invalid_argument("PSD cannot use admm_line_search.");
        if (method != "ADMM" && method != "ADMM_J" && method != "PSD" &&
            !secadmm::mbe::shifted(method))
            throw std::invalid_argument("method must be ADMM, ADMM_J, PSD, PADMM or SECADMM.");
        if (source != "none" && source != "mms_semidiscrete" &&
            source != "mms_stationary_continuous")
            throw std::invalid_argument("Unknown manufactured source.");
        if (source != "none" && solver.initial_condition != "mms")
            throw std::invalid_argument("MMS requires initial_condition=mms.");
        if (checkpoint_every < 0 || snapshot_every < 0 || inner_history_step < 0)
            throw std::invalid_argument("Output intervals must be nonnegative.");
        if (stop_after < 0)
            throw std::invalid_argument("stop_after must be nonnegative.");
        if (!std::isfinite(random_amplitude) || random_amplitude < 0)
            throw std::invalid_argument("random_amplitude must be nonnegative.");
        if (secadmm::mbe::shifted(method) && solver.admm_line_search)
            throw std::invalid_argument("Shifted ADMM does not use a line search.");
        solver.validate();
    }

    std::string signature() const {
        std::ostringstream out;
        solver.write(out);
        out << "time_scheme=bdf2_cs_stabilized\nstartup=be_cs\n"
            << std::setprecision(17) << "stabilization_sigma=" << solver.stabilization_sigma << '\n'
            << "method=" << method << "\nsource=" << source << '\n'
            << "random_amplitude=" << random_amplitude << '\n';
        if (coarsening_diagnostics)
            out << "coarsening_diagnostics=true\nsnapshot_every=" << snapshot_every << '\n';
        return out.str();
    }
};

RunConfig parse(int argc, char** argv) {
    RunConfig p;
#ifdef PHASE_DEFAULT_OUTPUT_DIRECTORY
    p.directory = PHASE_DEFAULT_OUTPUT_DIRECTORY;
#endif
    std::string config_file;
    std::vector<std::pair<std::string, std::string>> overrides;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--help") {
            std::cout << "Usage: mbe" << MBE_SPATIAL_DIM
                      << "d_order2 [--config file] [--method ADMM|ADMM_J|PSD|PADMM|SECADMM]"
                         " [--model SS|NSS] [--key value ...]\n";
            std::exit(0);
        }
        if (arg.rfind("--", 0) != 0 || i + 1 >= argc)
            throw std::invalid_argument("Expected --key value.");
        if (arg == "--config")
            config_file = argv[++i];
        else
            overrides.emplace_back(arg.substr(2), argv[++i]);
    }
    if (!config_file.empty())
        p.read_file(config_file);
    for (const auto& [key, value] : overrides)
        p.set(key, value);
    p.validate();
    return p;
}

Grid make_grid(const BDF2Config& c) {
#if MBE_SPATIAL_DIM == 2
    return Grid(c.nx, c.ny, c.lx, c.ly);
#else
    return Grid(c.nx, c.ny, c.nz, c.lx, c.ly, c.lz);
#endif
}

double volume(const Grid& grid) {
#if MBE_SPATIAL_DIM == 2
    return grid.get_cell_area();
#else
    return grid.get_cell_volume();
#endif
}

class ManufacturedSource {
  public:
    ManufacturedSource(const Grid& grid, const BDF2Config& config, const CellField& initial,
                       const std::string& source_kind)
        : grid(grid), config(config), kind(source_kind), shape(initial), K_shape(grid.K_h(shape)),
          KK_shape(grid.K_h(K_shape)), B_shape(grid.B_h(shape)), slope(grid.make_lifted_field()),
          gradient(grid.make_lifted_field()), nonlinear(grid.make_cell_field()),
          stationary_source(grid.make_cell_field()) {
        if (kind != "mms_stationary_continuous")
            return;
        for (int i = 0; i < grid.get_nx(); ++i)
            for (int j = 0; j < grid.get_ny(); ++j) {
#if MBE_SPATIAL_DIM == 3
                for (int k = 0; k < grid.get_nz(); ++k) {
                    const auto index = grid.idx_center(i, j, k);
                    const double sz = std::sin(grid.z_center(k));
                    const double cz = std::cos(grid.z_center(k));
#else
                {
                    const auto index = grid.idx_center(i, j);
                    const double sz = 1.0;
                    const double cz = 0.0;
#endif
                    const double sx = std::sin(grid.x_center(i));
                    const double cx = std::cos(grid.x_center(i));
                    const double sy = std::sin(grid.y_center(j));
                    const double cy = std::cos(grid.y_center(j));
                    const double u = sx * sy * sz;
                    const double px = cx * sy * sz;
                    const double py = sx * cy * sz;
                    const double pz = sx * sy * cz;
                    const double q = px * px + py * py + pz * pz;
                    const double contraction =
                        -u * q + 2.0 * (cx * cy * sz * px * py + cx * sy * cz * px * pz +
                                        sx * cy * cz * py * pz);
                    constexpr double d = MBE_SPATIAL_DIM;
                    const double physical =
                        config.is_nss()
                            ? d * d * config.epsilon * config.epsilon * u - d * u / (1.0 + q) -
                                  2.0 * contraction / ((1.0 + q) * (1.0 + q))
                            : (d * d * config.epsilon * config.epsilon - d) * u + d * u * q -
                                  2.0 * contraction;
                    stationary_source[index] = config.mobility * physical;
                }
            }
    }

    void evaluate(double time, CellField& result) {
        if (kind == "mms_stationary_continuous") {
            result = stationary_source;
            return;
        }
        const double amplitude = std::cos(time);
        for (std::size_t j = 0; j < 2 * MBE_SPATIAL_DIM; ++j)
            for (std::size_t i = 0; i < shape.size(); ++i)
                slope[j][i] = amplitude * B_shape[j][i];
        mbe::NonlinearSolver::convex_gradient(slope, config.model, config.beta, gradient);
        grid.Bstar_h(gradient, nonlinear);
        result.resize(shape.size());
        const double c = config.explicit_slope_coefficient();
        for (std::size_t i = 0; i < shape.size(); ++i)
            result[i] =
                -std::sin(time) * shape[i] +
                config.mobility *
                    (amplitude * (config.epsilon * config.epsilon * KK_shape[i] - c * K_shape[i]) +
                     nonlinear[i]);
    }

    std::pair<double, double> errors(const CellField& u, double time) const {
        long double sum = 0;
        double maximum = 0;
        const double a = kind == "mms_stationary_continuous" ? 1.0 : std::cos(time);
        for (std::size_t i = 0; i < u.size(); ++i) {
            const long double e = u[i] - a * shape[i];
            sum += e * e;
            maximum = std::max(maximum, static_cast<double>(std::abs(e)));
        }
        return {std::sqrt(static_cast<double>(volume(grid) * sum)), maximum};
    }

  private:
    const Grid& grid;
    BDF2Config config;
    std::string kind;
    CellField shape, K_shape, KK_shape;
    mbe::LiftedField B_shape, slope, gradient;
    CellField nonlinear;
    CellField stationary_source;
};

template <typename T> void write_scalar(std::ostream& out, const T& value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}
template <typename T> void read_scalar(std::istream& in, T& value) {
    in.read(reinterpret_cast<char*>(&value), sizeof(value));
}
void write_field(std::ostream& out, const CellField& u) {
    out.write(reinterpret_cast<const char*>(u.data()),
              static_cast<std::streamsize>(u.size() * sizeof(double)));
}
void read_field(std::istream& in, CellField& u) {
    in.read(reinterpret_cast<char*>(u.data()),
            static_cast<std::streamsize>(u.size() * sizeof(double)));
}

constexpr std::uintmax_t snapshot_header_bytes =
    7 + sizeof(std::uint32_t) + MBE_SPATIAL_DIM * sizeof(int);

double read_initial_mean(const fs::path& path, const Grid& grid) {
    std::ifstream in(path, std::ios::binary);
    in.exceptions(std::ios::badbit | std::ios::failbit);
    in.seekg(snapshot_header_bytes);
    int step = -1;
    double time = -1;
    read_scalar(in, step);
    read_scalar(in, time);
    if (step != 0 || time != 0)
        throw std::runtime_error("Missing initial snapshot for the mean drift baseline.");
    auto initial = grid.make_cell_field();
    read_field(in, initial);
    return grid.cell_mean(initial);
}

double roughness(const CellField& u, double mean) {
    double variance = 0.0;
    [[maybe_unused]] const int threads = mbe::parallel_thread_count(u.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : variance)
#endif
    for (std::size_t i = 0; i < u.size(); ++i) {
        const double centered = u[i] - mean;
        variance += centered * centered;
    }
    return std::sqrt(variance / u.size());
}

void save_checkpoint(const RunConfig& p, int step, const CellField& u_nm1, const CellField& u_n,
                     const mbe::BDF2Solver& solver) {
    const fs::path path = p.directory / "checkpoint.bin";
    const fs::path temporary = p.directory / "checkpoint.tmp";
    std::ofstream out(temporary, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    const std::string signature = p.signature();
    out.write("MBEBDF2", 7);
    const std::uint64_t length = signature.size();
    write_scalar(out, length);
    out.write(signature.data(), static_cast<std::streamsize>(length));
    write_scalar(out, step);
    write_field(out, u_nm1);
    write_field(out, u_n);
    const auto state = solver.export_state();
    const std::uint8_t warm = state.has_warm_start ? 1 : 0;
    write_scalar(out, warm);
    if (p.method != "PSD") {
        for (std::size_t j = 0; j < 2 * MBE_SPATIAL_DIM; ++j)
            write_field(out, state.v[j]);
        for (std::size_t j = 0; j < 2 * MBE_SPATIAL_DIM; ++j)
            write_field(out, state.lambda[j]);
        if (p.method == "SECADMM")
            state.prediction_history.write(out);
    }
    out.close();
    fs::rename(temporary, path);
}

int load_checkpoint(const RunConfig& p, CellField& u_nm1, CellField& u_n, mbe::BDF2Solver& solver) {
    std::ifstream in(p.directory / "checkpoint.bin", std::ios::binary);
    in.exceptions(std::ios::badbit | std::ios::failbit);
    char magic[7];
    in.read(magic, 7);
    if (std::string(magic, 7) != "MBEBDF2")
        throw std::runtime_error("Checkpoint format mismatch.");
    std::uint64_t length = 0;
    read_scalar(in, length);
    if (length > 100000)
        throw std::runtime_error("Checkpoint signature is invalid.");
    std::string signature(length, '\0');
    in.read(signature.data(), static_cast<std::streamsize>(length));
    if (signature != p.signature())
        throw std::runtime_error("Checkpoint parameters differ.");
    int step = 0;
    read_scalar(in, step);
    read_field(in, u_nm1);
    read_field(in, u_n);
    std::uint8_t warm = 0;
    read_scalar(in, warm);
    if (p.method != "PSD") {
        auto state = solver.export_state();
        state.has_warm_start = warm != 0;
        for (std::size_t j = 0; j < 2 * MBE_SPATIAL_DIM; ++j) {
            state.v[j].resize(u_n.size());
            state.lambda[j].resize(u_n.size());
            read_field(in, state.v[j]);
        }
        for (std::size_t j = 0; j < 2 * MBE_SPATIAL_DIM; ++j)
            read_field(in, state.lambda[j]);
        if (p.method == "SECADMM")
            state.prediction_history.read(in, u_n.size(), true, step);
        solver.import_state(state);
    }
    return step;
}

void truncate_csv(const fs::path& path, int completed) {
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("Missing CSV for checkpoint resume: " + path.string());
    std::vector<std::string> lines;
    std::string line;
    if (std::getline(input, line))
        lines.push_back(line);
    while (std::getline(input, line)) {
        const auto comma = line.find(',');
        if (comma == std::string::npos)
            break;
        if (std::stoi(line.substr(0, comma)) <= completed)
            lines.push_back(line);
    }
    input.close();
    std::ofstream output(path, std::ios::trunc);
    for (const auto& kept : lines)
        output << kept << '\n';
}

void truncate_fields(const fs::path& path, const Grid& grid, int completed) {
    const std::uintmax_t record_bytes =
        sizeof(int) + sizeof(double) + grid.get_cell_count() * sizeof(double);
    std::ifstream input(path, std::ios::binary);
    if (!input)
        throw std::runtime_error("Missing fields for checkpoint resume.");
    std::uintmax_t keep = snapshot_header_bytes;
    const auto length = fs::file_size(path);
    while (keep + record_bytes <= length) {
        input.seekg(static_cast<std::streamoff>(keep));
        int step = 0;
        read_scalar(input, step);
        if (step > completed)
            break;
        keep += record_bytes;
    }
    input.close();
    fs::resize_file(path, keep);
}

void snapshot(std::ostream& out, int step, double time, const CellField& u) {
    write_scalar(out, step);
    write_scalar(out, time);
    write_field(out, u);
    out.flush();
}

int run(const RunConfig& p) {
    fs::create_directories(p.directory);
    const Grid grid = make_grid(p.solver);
    mbe::configure_parallelism(p.solver.num_threads);
    const auto method = p.method == "PADMM" ? mbe::BDF2Method::padmm
                       : p.method == "SECADMM" ? mbe::BDF2Method::secadmm
                       : p.method == "PSD" ? mbe::BDF2Method::psd
                       : p.method == "ADMM_J" ? mbe::BDF2Method::admm_search
                       : mbe::BDF2Method::admm;
    mbe::BDF2Solver solver(grid, p.solver, method);
    CellField u_nm1 = grid.make_cell_field(), u_n = grid.make_cell_field();
    CellField candidate = grid.make_cell_field(), forcing;
    const int steps = p.solver.time_steps();
    const int last_step = p.stop_after ? std::min(steps, p.stop_after) : steps;
    const auto fields_path = p.directory / "fields.bin";
    int completed = 0;
    double initial_mean = 0.0;
    if (p.resume) {
        completed = load_checkpoint(p, u_nm1, u_n, solver);
        if (completed < 1 || completed > steps)
            throw std::runtime_error("Invalid step in the BDF2 checkpoint.");
        if (p.coarsening_diagnostics)
            initial_mean = read_initial_mean(fields_path, grid);
        truncate_csv(p.directory / "diagnostics.csv", completed);
        truncate_csv(p.directory / "inner_history.csv", completed);
        truncate_fields(fields_path, grid, completed);
    } else {
        if (fs::exists(p.directory / "diagnostics.csv"))
            throw std::runtime_error("Output already exists; use --resume true.");
        u_n = mbe::make_initial_condition(grid, p.solver, p.random_amplitude, true);
        u_nm1 = u_n;
        if (p.coarsening_diagnostics)
            initial_mean = grid.cell_mean(u_n);
    }
    std::optional<ManufacturedSource> manufactured;
    if (p.source != "none")
        manufactured.emplace(grid, p.solver,
                             mbe::make_initial_condition(grid, p.solver, p.random_amplitude, true),
                             p.source);
    std::ofstream report(p.directory / "diagnostics.csv", p.resume ? std::ios::app : std::ios::out);
    std::ofstream inner(p.directory / "inner_history.csv",
                        p.resume ? std::ios::app : std::ios::out);
    std::ofstream fields(fields_path, std::ios::binary | (p.resume ? std::ios::app : std::ios::out));
    report.exceptions(std::ios::badbit | std::ios::failbit);
    inner.exceptions(std::ios::badbit | std::ios::failbit);
    fields.exceptions(std::ios::badbit | std::ios::failbit);
    report << std::setprecision(17);
    inner << std::setprecision(17);
    if (!p.resume) {
        std::ofstream config_file(p.directory / "config_used.cfg");
        config_file.exceptions(std::ios::badbit | std::ios::failbit);
        config_file << p.signature() << "checkpoint_every=" << p.checkpoint_every << '\n';
        if (!p.coarsening_diagnostics)
            config_file << "snapshot_every=" << p.snapshot_every << '\n';
        report << "step,stage,time,energy,modified_energy,certificate_defect,"
                  "mean,mean_defect,pde_scaled_norm,pde_tolerance,primal_norm,dual_norm,"
                  "iterations,fft_count,step_seconds,error_l2,error_linf,accepted";
        if (p.coarsening_diagnostics)
            report << ",mean_drift,W";
        report << '\n';
        inner << "step,k,pde_scaled_norm,pde_tolerance,primal_norm,dual_norm,"
                 "line_search_step,accepted\n";
        fields.write("MBEBDF2", 7);
        const std::uint32_t dimension = MBE_SPATIAL_DIM;
        write_scalar(fields, dimension);
        write_scalar(fields, p.solver.nx);
        write_scalar(fields, p.solver.ny);
#if MBE_SPATIAL_DIM == 3
        write_scalar(fields, p.solver.nz);
#endif
    }
    auto record = [&](int step, const std::string& stage, const mbe::BDF2Diagnostics& d,
                      double mean_defect) {
        const double time = step * p.solver.tau;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const auto error = manufactured ? manufactured->errors(u_n, time) : std::make_pair(nan, nan);
        const double mean = grid.cell_mean(u_n);
        report << step << ',' << stage << ',' << time << ',' << d.energy << ','
               << d.modified_energy << ',' << d.certificate_defect << ',' << mean
               << ',' << mean_defect << ',' << d.pde_scaled_norm << ',' << d.pde_tolerance << ','
               << d.primal_norm << ',' << d.dual_norm << ',' << d.iterations << ',' << d.fft_count
               << ',' << d.seconds << ',' << error.first << ',' << error.second << ',' << d.accepted;
        if (p.coarsening_diagnostics)
            report << ',' << (mean - initial_mean) << ',' << roughness(u_n, mean);
        report << '\n';
        report.flush();
        if (step == 0 || step == steps || (p.snapshot_every > 0 && step % p.snapshot_every == 0))
            snapshot(fields, step, time, u_n);
    };
    auto record_summary = [&](const char* status) {
        if (!p.coarsening_diagnostics)
            return;
        std::ofstream summary(p.directory / "results.txt");
        summary.exceptions(std::ios::badbit | std::ios::failbit);
        summary << std::setprecision(17) << "status=" << status << "\ncompleted_steps=" << completed
                << "\ntotal_steps=" << steps << "\ninitial_mean=" << initial_mean
                << "\nepsilon_squared=" << p.solver.epsilon * p.solver.epsilon << '\n';
    };
    if (!p.resume) {
        mbe::BDF2Diagnostics d0;
        d0.energy = solver.target().energy(u_n);
        if (p.coarsening_diagnostics)
            d0.modified_energy = d0.energy;
        d0.accepted = true;
        record(0, "initial", d0, 0.0);
        mbe::Config startup_config = p.solver;
        startup_config.admm_line_search = false;
        if (secadmm::mbe::shifted(p.method)) startup_config.shifted_method = p.method;
        mbe::ADMMSolver startup(grid, startup_config);
        mbe::SolveOptions options;
        if (manufactured) {
            manufactured->evaluate(p.solver.tau, forcing);
            options.source = &forcing;
        }
        const auto first = startup.solve_time_step(u_n, 1, candidate, options);
        if (!first.accepted) {
            record_summary("failed");
            throw std::runtime_error("First-order convex-split startup failed.");
        if (p.method == "PADMM" && p.solver.warm_start) {
            auto accepted = startup.export_state();
            solver.import_state({std::move(accepted.v), std::move(accepted.lambda),
                                 accepted.has_warm_start, {}});
        }
        }
        u_nm1.swap(u_n);
        u_n.swap(candidate);
        completed = 1;
        mbe::BDF2Diagnostics d1;
        d1.energy = first.energy;
        d1.modified_energy = solver.target().modified_energy(u_n, u_nm1);
        d1.pde_scaled_norm = first.pde_scaled_norm;
        d1.pde_tolerance = first.pde_tolerance;
        d1.primal_norm = first.primal_norm;
        d1.dual_norm = first.dual_norm;
        d1.iterations = first.admm_iterations;
        d1.fft_count = first.fft_count;
        d1.seconds = first.step_seconds;
        d1.accepted = true;
        record(1, "be_startup", d1,
               grid.cell_mean(u_n) - grid.cell_mean(u_nm1) -
                   (options.source ? p.solver.tau * grid.cell_mean(forcing) : 0.0));
        if (p.checkpoint_every > 0 || (p.stop_after > 0 && last_step == 1))
            save_checkpoint(p, 1, u_nm1, u_n, solver);
    }
    for (int step = completed + 1; step <= last_step; ++step) {
        mbe::BDF2SolveOptions options;
        if (manufactured) {
            manufactured->evaluate(step * p.solver.tau, forcing);
            options.source = &forcing;
        }
        if (step == p.inner_history_step) {
            options.observer = [&](int k, const CellField&, const mbe::BDF2Diagnostics& d) {
                inner << step << ',' << k << ',' << d.pde_scaled_norm << ',' << d.pde_tolerance
                      << ',' << d.primal_norm << ',' << d.dual_norm << ',' << d.line_search_step
                      << ',' << d.accepted << '\n';
            };
        }
        const double expected_mean =
            (4.0 * grid.cell_mean(u_n) - grid.cell_mean(u_nm1) +
             (options.source ? 2.0 * p.solver.tau * grid.cell_mean(forcing) : 0.0)) /
            3.0;
        const auto d = solver.solve_time_step(u_n, u_nm1, candidate, options);
        if (!d.accepted) {
            std::cerr << "BDF2 step " << step << " failed: PDE residual " << d.pde_scaled_norm
                      << ", tolerance " << d.pde_tolerance << ", certificate "
                      << d.certificate_defect << '\n';
            record_summary("failed");
            return 2;
        }
        u_nm1.swap(u_n);
        u_n.swap(candidate);
        completed = step;
        record(step, "bdf2", d, grid.cell_mean(u_n) - expected_mean);
        if ((p.checkpoint_every > 0 && (step % p.checkpoint_every == 0 || step == steps)) ||
            (p.stop_after > 0 && step == last_step))
            save_checkpoint(p, step, u_nm1, u_n, solver);
        std::cout << "step " << step << '/' << steps << ", iterations=" << d.iterations
                  << ", residual=" << d.pde_scaled_norm << '\n';
    }
    record_summary(completed == steps ? "complete" : "paused");
    const std::string method_name = p.method == "ADMM_J" ? "ADMM-S" : p.method;
    std::cout << (completed == steps ? "Completed" : "Paused") << " BDF2 " << method_name
              << " at " << completed << '/' << steps << " in " << p.directory << '\n';
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    try {
        return run(parse(argc, argv));
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
