#include "ADMMSolver.h"
#include "NonlinearSolver.h"
#include "PSDSolver.h"
#include "Parallel.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace mbe {
CellField make_initial_condition(const Grid&, const Config&, double, bool);
}

namespace {
namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;
using mbe::CellField;
constexpr double pi = 3.141592653589793238462643383279502884;
constexpr std::uint64_t checkpoint_magic = 0x4d42453344435031ULL;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

std::string trim(std::string value) {
    const auto first = value.find_first_not_of(" \t\r\n");
    return first == std::string::npos
               ? ""
               : value.substr(first, value.find_last_not_of(" \t\r\n") - first + 1);
}

std::string quote(const std::string& value) {
    std::string output = "\"";
    for (const char c : value) {
        if (c == '\\' || c == '"') {
            output += '\\';
            output += c;
        } else if (c == '\n')
            output += "\\n";
        else if (c == '\r')
            output += "\\r";
        else if (c == '\t')
            output += "\\t";
        else if (static_cast<unsigned char>(c) < 32) {
            constexpr char hex[] = "0123456789abcdef";
            output += "\\u00";
            output += hex[(static_cast<unsigned char>(c) >> 4) & 15];
            output += hex[static_cast<unsigned char>(c) & 15];
        } else
            output += c;
    }
    return output + '"';
}

void number(std::ostream& out, double value) {
    if (std::isfinite(value))
        out << value;
    else
        out << "null";
}

struct Parameters {
    mbe::Config solver;
    std::string method = "ADMM", source = "none", run_id = "custom", study = "custom";
    std::string initial_file;
    std::string initial_identity;
    fs::path directory = "results/run";
    double random_amplitude = 0.001;
    bool preserve_initial_mean = true;
    int checkpoint_every = 100, inner_history_step = 2;
    std::vector<double> snapshot_times;

    void set(const std::string& name, const std::string& text) {
        std::string value = trim(text);
        if (value.size() >= 2 && ((value.front() == '"' && value.back() == '"') ||
                                  (value.front() == '\'' && value.back() == '\'')))
            value = value.substr(1, value.size() - 2);
        if (name == "method")
            method = value;
        else if (name == "source")
            source = value;
        else if (name == "run_id")
            run_id = value;
        else if (name == "study" || name == "study_id")
            study = value;
        else if (name == "initial_file")
            initial_file = value;
        else if (name == "run_directory" || name == "output" || name == "output_directory")
            directory = value;
        else if (name == "random_amplitude")
            random_amplitude = std::stod(value);
        else if (name == "preserve_initial_mean") {
            if (value != "true" && value != "false")
                throw std::invalid_argument("Expected true/false.");
            preserve_initial_mean = value == "true";
        } else if (name == "checkpoint_every" || name == "inner_history_step") {
            const double integer = std::stod(value);
            if (!std::isfinite(integer) || integer < 0 || integer != std::floor(integer) ||
                integer > 1000000000)
                throw std::invalid_argument("Expected a nonnegative integer: " + name);
            if (name == "checkpoint_every")
                checkpoint_every = static_cast<int>(integer);
            else
                inner_history_step = static_cast<int>(integer);
        } else if (name == "snapshot_times") {
            snapshot_times.clear();
            std::istringstream in(value);
            std::string item;
            while (std::getline(in, item, ','))
                snapshot_times.push_back(std::stod(item));
        } else
            solver.set(name, value);
    }

    void read(const fs::path& path) {
        std::ifstream input(path);
        if (!input)
            throw std::runtime_error("Cannot read config: " + path.string());
        std::string line;
        bool first = true;
        while (std::getline(input, line)) {
            if (first && line.compare(0, 3, "\xef\xbb\xbf") == 0)
                line.erase(0, 3);
            first = false;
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
        if (method == "ADMM_J")
            solver.admm_line_search = true;
        if (method == "ADMM" && solver.admm_line_search)
            method = "ADMM_J";
        if (method != "ADMM" && method != "ADMM_J" && method != "PSD" &&
            !secadmm::mbe::shifted(method))
            throw std::invalid_argument("method must be ADMM, ADMM_J, PSD, PADMM or SECADMM.");
        if (method == "PSD" && solver.admm_line_search)
            throw std::invalid_argument("PSD cannot use the ADMM line-search flag.");
        if (secadmm::mbe::shifted(method)) solver.shifted_method = method;
        solver.validate();
        const double steps = solver.final_time / solver.tau;
        if (steps < 1 || steps > 1000000000 ||
            std::abs(steps - std::round(steps)) > 1e-10 * std::max(1.0, steps))
            throw std::invalid_argument("T must be a positive integer multiple of tau.");
        if (source != "none" && source != "mms_semidiscrete" && source != "mms_continuous" &&
            source != "mms_space")
            throw std::invalid_argument("Unknown manufactured source.");
        if (source != "none") {
            if (solver.initial_condition != "mms" || solver.mean_height != 0)
                throw std::invalid_argument("Manufactured sources require mms and mean_height=0.");
            for (double length : {solver.lx, solver.ly, solver.lz})
                if (std::abs(length - 2 * pi) > 1e-12)
                    throw std::invalid_argument(
                        "Manufactured sources require the periodic (0,2pi)^3 domain.");
        }
        if (!std::isfinite(random_amplitude) || random_amplitude < 0)
            throw std::invalid_argument("Invalid random amplitude.");
        if (snapshot_times.empty())
            snapshot_times = {0, solver.final_time};
        snapshot_times.push_back(0);
        snapshot_times.push_back(solver.final_time);
        std::sort(snapshot_times.begin(), snapshot_times.end());
        snapshot_times.erase(std::unique(snapshot_times.begin(), snapshot_times.end()),
                             snapshot_times.end());
        for (double time : snapshot_times) {
            const double k = time / solver.tau;
            if (!std::isfinite(time) || time < 0 || time > solver.final_time ||
                std::abs(k - std::round(k)) > 1e-9)
                throw std::invalid_argument(
                    "Snapshot times must be physical time levels within [0,T].");
        }
        if (!initial_file.empty()) {
            std::ifstream input(initial_file, std::ios::binary);
            if (!input)
                throw std::invalid_argument("Cannot read the initial binary field.");
            std::uint64_t hash = 14695981039346656037ULL;
            char buffer[65536];
            while (input.read(buffer, sizeof(buffer)) || input.gcount())
                for (std::streamsize n = 0; n < input.gcount(); ++n) {
                    hash ^= static_cast<unsigned char>(buffer[n]);
                    hash *= 1099511628211ULL;
                }
            if (!input.eof())
                throw std::runtime_error("Failed to fingerprint the initial binary field.");
            initial_identity =
                std::to_string(fs::file_size(initial_file)) + ":" + std::to_string(hash);
        }
    }

    std::string signature() const {
        std::ostringstream out;
        solver.write(out);
        out << "method=" << method << "\nsource=" << source << '\n'
            << "initial_identity=" << initial_identity << '\n'
            << std::setprecision(17) << "random_amplitude=" << random_amplitude << '\n'
            << "preserve_initial_mean=" << preserve_initial_mean << '\n'
            << "inner_history_step=" << inner_history_step << '\n'
            << "snapshot_times=";
        for (double time : snapshot_times)
            out << time << ',';
        out << '\n';
        return out.str();
    }
};

struct ManufacturedSource {
    const mbe::Grid& grid;
    const mbe::Config& config;
    std::string kind;
    CellField shape, q, contraction, cubic, linear, force;
    mbe::LiftedField shape_slope, current_slope, gradient;

    ManufacturedSource(const mbe::Grid& g, const Parameters& p)
        : grid(g), config(p.solver), kind(p.source) {
        if (kind == "none")
            return;
        shape = grid.make_cell_field();
        q = shape;
        contraction = shape;
        cubic = shape;
        for (int i = 0; i < grid.get_nx(); ++i)
            for (int j = 0; j < grid.get_ny(); ++j)
                for (int k = 0; k < grid.get_nz(); ++k) {
                    const auto n = grid.idx_center(i, j, k);
                    const double sx = std::sin(grid.x_center(i)), cx = std::cos(grid.x_center(i));
                    const double sy = std::sin(grid.y_center(j)), cy = std::cos(grid.y_center(j));
                    const double sz = std::sin(grid.z_center(k)), cz = std::cos(grid.z_center(k));
                    const double s = sx * sy * sz, px = cx * sy * sz, py = sx * cy * sz,
                                 pz = sx * sy * cz;
                    shape[n] = s;
                    q[n] = px * px + py * py + pz * pz;
                    contraction[n] =
                        -s * q[n] + 2 * (cx * cy * sz * px * py + cx * sy * cz * px * pz +
                                         sx * cy * cz * py * pz);
                    cubic[n] = 3 * s * q[n] - 2 * contraction[n];
                }
        if (kind == "mms_semidiscrete") {
            const auto K = grid.K_h(shape);
            const auto KK = grid.K_h(K);
            linear = shape;
            for (std::size_t n = 0; n < shape.size(); ++n)
                linear[n] = config.epsilon * config.epsilon * KK[n] -
                            config.explicit_slope_coefficient() * K[n];
            shape_slope = grid.B_h(shape);
            current_slope = grid.make_lifted_field();
            gradient = grid.make_lifted_field();
            force = shape;
        }
    }

    void evaluate(double time, CellField& result) {
        if (kind == "none")
            throw std::logic_error("No manufactured source.");
        result.resize(shape.size());
        const double a = std::cos(time), a3 = a * a * a;
        [[maybe_unused]] const int threads = mbe::parallel_thread_count(shape.size());
        if (kind == "mms_semidiscrete") {
            for (std::size_t c = 0; c < 6; ++c) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
                for (std::size_t n = 0; n < shape.size(); ++n)
                    current_slope[c][n] = a * shape_slope[c][n];
            }
            mbe::NonlinearSolver::convex_gradient(current_slope, config.model, config.beta,
                                                  gradient);
            grid.Bstar_h(gradient, force);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
            for (std::size_t n = 0; n < shape.size(); ++n)
                result[n] =
                    -std::sin(time) * shape[n] + config.mobility * (a * linear[n] + force[n]);
            return;
        }
        double temporal = -std::sin(time);
        if (kind == "mms_space") {
            const double difference =
                -2 * std::sin(time - config.tau / 2) * std::sin(config.tau / 2);
            temporal = difference / config.tau +
                       3 * config.mobility * config.explicit_slope_coefficient() * difference;
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
        for (std::size_t n = 0; n < shape.size(); ++n) {
            double physical = 0;
            if (config.is_nss()) {
                const double d = 1 + a * a * q[n];
                physical = 9 * config.epsilon * config.epsilon * a * shape[n] -
                           3 * a * shape[n] / d - 2 * a3 * contraction[n] / (d * d);
            } else
                physical = (9 * config.epsilon * config.epsilon - 3) * a * shape[n] + a3 * cubic[n];
            result[n] = temporal * shape[n] + config.mobility * physical;
        }
    }
};

template <class T> void write_value(std::ostream& out, const T& value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}
template <class T> void read_value(std::istream& in, T& value) {
    in.read(reinterpret_cast<char*>(&value), sizeof(value));
}
void write_field(std::ostream& out, const CellField& field) {
    out.write(reinterpret_cast<const char*>(field.data()),
              static_cast<std::streamsize>(field.size() * sizeof(double)));
}
void read_field(std::istream& in, CellField& field) {
    in.read(reinterpret_cast<char*>(field.data()),
            static_cast<std::streamsize>(field.size() * sizeof(double)));
}

struct Totals {
    int step = 0, maximum = 0;
    std::uint64_t iterations = 0;
    double wall = 0, kernel = 0, max_error = 0, initial_mean = 0;
};

void checkpoint(const Parameters& p, const CellField& u, const mbe::ADMMState* state,
                const Totals& totals) {
    const fs::path path =
        p.directory /
        ("checkpoint_" + std::to_string((totals.step / std::max(1, p.checkpoint_every)) % 2) +
         ".bin");
    const fs::path temp = path.string() + ".tmp";
    std::ofstream out(temp, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    const auto signature = p.signature();
    const std::uint64_t size = signature.size();
    write_value(out, checkpoint_magic);
    write_value(out, size);
    out.write(signature.data(), static_cast<std::streamsize>(size));
    write_value(out, totals.step);
    write_value(out, totals.maximum);
    write_value(out, totals.iterations);
    write_value(out, totals.wall);
    write_value(out, totals.kernel);
    write_value(out, totals.max_error);
    write_value(out, totals.initial_mean);
    write_field(out, u);
    const std::uint8_t has_state = state ? 1 : 0;
    write_value(out, has_state);
    if (state) {
        const std::uint8_t warm = state->has_warm_start ? 1 : 0;
        write_value(out, warm);
        for (std::size_t c = 0; c < 6; ++c)
            write_field(out, state->v[c]);
        for (std::size_t c = 0; c < 6; ++c)
            write_field(out, state->lambda[c]);
        if (p.method == "SECADMM")
            state->prediction_history.write(out);
    }
    out.close();
    if (fs::exists(path))
        fs::remove(path);
    fs::rename(temp, path);
}

bool restore(const Parameters& p, CellField& u, mbe::ADMMSolver* solver, Totals& totals) {
    bool restored = false;
    for (int slot = 0; slot < 2; ++slot) {
        const fs::path path = p.directory / ("checkpoint_" + std::to_string(slot) + ".bin");
        if (!fs::exists(path))
            continue;
        try {
            std::ifstream in(path, std::ios::binary);
            in.exceptions(std::ios::badbit | std::ios::failbit);
            std::uint64_t magic = 0, size = 0;
            read_value(in, magic);
            read_value(in, size);
            if (magic != checkpoint_magic || size > 1000000)
                continue;
            std::string signature(static_cast<std::size_t>(size), '\0');
            in.read(signature.data(), static_cast<std::streamsize>(size));
            if (signature != p.signature())
                throw std::invalid_argument("Checkpoint parameters differ.");
            Totals candidate;
            read_value(in, candidate.step);
            read_value(in, candidate.maximum);
            read_value(in, candidate.iterations);
            read_value(in, candidate.wall);
            read_value(in, candidate.kernel);
            read_value(in, candidate.max_error);
            read_value(in, candidate.initial_mean);
            CellField height(u.size());
            read_field(in, height);
            std::uint8_t has_state = 0;
            read_value(in, has_state);
            mbe::ADMMState state;
            if (has_state) {
                std::uint8_t warm = 0;
                read_value(in, warm);
                state.has_warm_start = warm != 0;
                for (std::size_t c = 0; c < 6; ++c) {
                    state.v[c].resize(u.size());
                    read_field(in, state.v[c]);
                }
                for (std::size_t c = 0; c < 6; ++c) {
                    state.lambda[c].resize(u.size());
                    read_field(in, state.lambda[c]);
                }
                if (p.method == "SECADMM")
                    state.prediction_history.read(in, u.size(), false, candidate.step);
            }
            if (has_state != static_cast<std::uint8_t>(solver != nullptr))
                throw std::invalid_argument("Checkpoint solver differs.");
            if (!restored || candidate.step > totals.step) {
                totals = candidate;
                u.swap(height);
                if (solver)
                    solver->import_state(state);
                restored = true;
            }
        } catch (const std::ios_base::failure&) { /* Keep the other complete slot. */
        }
    }
    return restored;
}

class SnapshotFile {
  public:
    SnapshotFile(const fs::path& path, const mbe::Grid& grid, bool resume, double maximum_time)
        : path(path), count(grid.get_cell_count()) {
        const std::uint32_t nx = static_cast<std::uint32_t>(grid.get_nx()),
                            ny = static_cast<std::uint32_t>(grid.get_ny()),
                            nz = static_cast<std::uint32_t>(grid.get_nz());
        if (!resume) {
            std::ofstream out(path, std::ios::binary);
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out.write("MBE3DF1\0", 8);
            write_value(out, nx);
            write_value(out, ny);
            write_value(out, nz);
        } else {
            std::ifstream in(path, std::ios::binary);
            in.exceptions(std::ios::badbit | std::ios::failbit);
            std::array<char, 8> magic{};
            in.read(magic.data(), 8);
            std::uint32_t x = 0, y = 0, z = 0;
            read_value(in, x);
            read_value(in, y);
            read_value(in, z);
            if (std::string(magic.data(), 7) != "MBE3DF1" || x != nx || y != ny || z != nz)
                throw std::runtime_error("Invalid snapshot header.");
            const std::uintmax_t bytes = 8 + 4 * count * sizeof(double),
                                 length = fs::file_size(path);
            std::uintmax_t keep = 20;
            while (keep + bytes <= length) {
                in.seekg(static_cast<std::streamoff>(keep));
                double time = 0;
                read_value(in, time);
                if (!std::isfinite(time) || time > maximum_time + 1e-12)
                    break;
                last_time = time;
                keep += bytes;
            }
            in.close();
            fs::resize_file(path, keep);
        }
    }
    void append(double time, const CellField& u, const CellField& laplacian,
                const CellField& density, const CellField& slope_squared) {
        if (time <= last_time + 1e-12)
            return;
        std::ofstream out(path, std::ios::binary | std::ios::app);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        write_value(out, time);
        write_field(out, u);
        write_field(out, laplacian);
        write_field(out, density);
        write_field(out, slope_squared);
        out.flush();
        last_time = time;
    }

  private:
    fs::path path;
    std::size_t count;
    double last_time = -1;
};

void truncate_csv(const fs::path& path, int step) {
    if (!fs::exists(path))
        return;
    std::ifstream in(path);
    std::vector<std::string> lines;
    std::string line;
    if (std::getline(in, line))
        lines.push_back(line);
    while (std::getline(in, line)) {
        const auto comma = line.find(',');
        if (comma == std::string::npos)
            break;
        try {
            if (std::stoi(line.substr(0, comma)) <= step)
                lines.push_back(line);
        } catch (const std::exception&) {
            break;
        }
    }
    in.close();
    std::ofstream out(path);
    for (const auto& saved : lines)
        out << saved << '\n';
}

int run(Parameters p, bool resume) {
    const auto start = Clock::now();
    p.validate();
    fs::create_directories(p.directory);
    if (!resume &&
        (fs::exists(p.directory / "diagnostics.csv") || fs::exists(p.directory / "fields.bin") ||
         fs::exists(p.directory / "checkpoint_0.bin") ||
         fs::exists(p.directory / "checkpoint_1.bin")))
        throw std::invalid_argument(
            "The run directory already contains numerical data; use --resume or a new directory.");
    mbe::configure_parallelism(p.solver.num_threads);
    const auto& c = p.solver;
    mbe::Grid grid(c.nx, c.ny, c.nz, c.lx, c.ly, c.lz);
    std::unique_ptr<mbe::ADMMSolver> admm;
    std::unique_ptr<mbe::PSDSolver> psd;
    if (p.method == "PSD")
        psd = std::make_unique<mbe::PSDSolver>(grid, c);
    else
        admm = std::make_unique<mbe::ADMMSolver>(grid, c);
    ManufacturedSource source(grid, p);
    CellField u = grid.make_cell_field(), candidate = grid.make_cell_field(), forcing,
              K = grid.make_cell_field(), density = K, slope_squared = K;
    Totals totals;
    if (resume) {
        if (!restore(p, u, admm.get(), totals))
            throw std::runtime_error("No complete matching checkpoint.");
        truncate_csv(p.directory / "diagnostics.csv", totals.step);
        truncate_csv(p.directory / "inner_history.csv", totals.step);
    } else if (!p.initial_file.empty()) {
        if (fs::file_size(p.initial_file) != u.size() * sizeof(double))
            throw std::invalid_argument("Initial binary field has the wrong size.");
        std::ifstream in(p.initial_file, std::ios::binary);
        in.exceptions(std::ios::badbit | std::ios::failbit);
        read_field(in, u);
        for (double value : u)
            if (!std::isfinite(value))
                throw std::invalid_argument("Nonfinite initial field.");
        if (!p.preserve_initial_mean) {
            const double shift = c.mean_height - grid.cell_mean(u);
            for (double& value : u)
                value += shift;
        }
    } else
        u = mbe::make_initial_condition(grid, c, p.random_amplitude, p.preserve_initial_mean);
    if (!resume)
        totals.initial_mean = grid.cell_mean(u);
    const double initial_mean = totals.initial_mean, prior_wall = totals.wall;
    const int steps = static_cast<int>(std::llround(c.final_time / c.tau));
    auto slope = grid.make_lifted_field();
    std::ofstream diagnostics(p.directory / "diagnostics.csv",
                              resume ? std::ios::app : std::ios::out);
    std::ofstream history(p.directory / "inner_history.csv",
                          resume ? std::ios::app : std::ios::out);
    diagnostics.exceptions(std::ios::badbit | std::ios::failbit);
    history.exceptions(std::ios::badbit | std::ios::failbit);
    diagnostics << std::setprecision(17);
    history << std::setprecision(17);
    if (!resume) {
        diagnostics << "step,t,dt,energy,roughness,slope_l2_mean,mean,mean_error,nonlinear_"
                       "iterations,primal_norm,dual_norm,primal_tolerance,dual_tolerance,pde_"
                       "scaled_norm,pde_tolerance,energy_roundoff_tol,accepted,step_seconds,kernel_"
                       "seconds,error_l2,error_linf\n";
        history << "physical_step,k,physical_time,dt,equation_residual_norm,pde_scaled_norm,pde_"
                   "tolerance,primal_norm,dual_norm,accepted,line_search_step,line_search_"
                   "evaluations\n";
        std::ofstream config(p.directory / "config_used.cfg");
        config << std::setprecision(17);
        c.write(config);
        config << "method=" << p.method << "\nsource=" << p.source << '\n';
    }
    SnapshotFile snapshots(p.directory / "fields.bin", grid, resume, totals.step * c.tau);
    double error_l2 = 0, error_linf = 0;
    if (resume && p.source != "none") {
        long double sum = 0;
        const double a = std::cos(totals.step * c.tau);
        for (std::size_t n = 0; n < u.size(); ++n) {
            const double error = u[n] - a * source.shape[n];
            sum += static_cast<long double>(error) * error;
            error_linf = std::max(error_linf, std::abs(error));
        }
        error_l2 = std::sqrt(static_cast<double>(sum * grid.get_cell_volume()));
    }
    auto record = [&](int step, const mbe::StepDiagnostics& d) {
        grid.B_h(u, slope);
        long double sum = 0, variance = 0, slope_sum = 0, error_sum = 0;
        double max_error = 0;
        const double exact_amplitude = std::cos(step * c.tau);
        [[maybe_unused]] const int threads = mbe::parallel_thread_count(u.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if(threads>1) reduction(+:sum,variance,slope_sum,error_sum) reduction(max:max_error)
#endif
        for (std::size_t n = 0; n < u.size(); ++n) {
            long double q = 0;
            for (std::size_t component = 0; component < 6; ++component)
                q += static_cast<long double>(slope[component][n]) * slope[component][n];
            slope_squared[n] = static_cast<double>(q);
            sum += u[n];
            const long double centered = u[n] - initial_mean;
            variance += centered * centered;
            slope_sum += q;
            if (p.source != "none") {
                const double error = u[n] - exact_amplitude * source.shape[n];
                error_sum += static_cast<long double>(error) * error;
                max_error = std::max(max_error, std::abs(error));
            }
        }
        const double mean = static_cast<double>(sum / u.size());
        error_l2 = std::sqrt(static_cast<double>(error_sum * grid.get_cell_volume()));
        error_linf = max_error;
        totals.max_error = std::max(totals.max_error, error_l2);
        diagnostics << step << ',' << step * c.tau << ',' << c.tau << ',' << d.energy << ','
                    << std::sqrt(static_cast<double>(variance / u.size())) << ','
                    << static_cast<double>(slope_sum / u.size()) << ',' << mean << ','
                    << mean - initial_mean << ',' << d.nonlinear_iterations() << ','
                    << d.primal_norm << ',' << d.dual_norm << ',' << d.primal_tolerance << ','
                    << d.dual_tolerance << ',' << d.pde_scaled_norm << ',' << d.pde_tolerance << ','
                    << d.energy_roundoff_tol << ',' << (d.accepted ? 1 : 0) << ',' << d.step_seconds
                    << ',' << d.kernel_seconds << ',' << error_l2 << ',' << error_linf << '\n';
        diagnostics.flush();
        const double time = step * c.tau;
        if (std::any_of(p.snapshot_times.begin(), p.snapshot_times.end(),
                        [&](double target) { return std::abs(time - target) < 1e-10; })) {
            grid.K_h(u, K);
            for (std::size_t n = 0; n < u.size(); ++n)
                density[n] = 0.5 * c.epsilon * c.epsilon * K[n] * K[n] +
                             static_cast<double>(mbe::NonlinearSolver::physical_slope_density(
                                 slope_squared[n], c.model));
            for (double& value : K)
                value = -value;
            snapshots.append(time, u, K, density, slope_squared);
        }
    };
    if (!resume) {
        mbe::StepDiagnostics d;
        d.energy = admm ? admm->energy(u) : psd->energy(u);
        d.accepted = true;
        record(0, d);
    }
    bool failed = false;
    int failed_step = 0;
    mbe::StepDiagnostics last_candidate;
    std::string message = "All requested steps accepted.";
    for (int step = totals.step + 1; step <= steps; ++step) {
        mbe::SolveOptions options;
        mbe::PSDSolveOptions psd_options;
        if (p.source != "none") {
            source.evaluate(step * c.tau, forcing);
            options.source = &forcing;
            psd_options.source = &forcing;
        }
        auto observe = [&](int k, const mbe::StepDiagnostics& d) {
            history << step << ',' << k << ',' << step * c.tau << ',' << c.tau << ','
                    << d.pde_scaled_norm / c.tau << ',' << d.pde_scaled_norm << ','
                    << d.pde_tolerance << ',' << d.primal_norm << ',' << d.dual_norm << ','
                    << (d.accepted ? 1 : 0) << ',' << d.line_search_step << ','
                    << d.line_search_evaluations << '\n';
            history.flush();
        };
        if (step == p.inner_history_step) {
            options.observer = [&](const mbe::ADMMIterationView& view) {
                observe(view.k, view.diagnostics);
            };
            psd_options.observer = [&](const mbe::PSDIterationView& view) {
                observe(view.k, view.diagnostics);
            };
        }
        mbe::StepDiagnostics d;
        last_candidate = mbe::StepDiagnostics{};
        try {
            d = admm ? admm->solve_time_step(u, step, candidate, options)
                     : psd->solve_time_step(u, step, candidate, psd_options);
        } catch (const std::ios_base::failure&) {
            throw;
        } catch (const std::exception& error) {
            failed = true;
            failed_step = step;
            message = error.what();
            break;
        }
        last_candidate = d;
        if (!d.accepted) {
            failed = true;
            failed_step = step;
            message = "A physical time step failed its stopping or energy checks.";
            break;
        }
        u.swap(candidate);
        totals.step = step;
        totals.iterations += static_cast<std::uint64_t>(d.nonlinear_iterations());
        totals.maximum = std::max(totals.maximum, d.nonlinear_iterations());
        totals.kernel += d.kernel_seconds;
        record(step, d);
        if (p.checkpoint_every > 0 && (step % p.checkpoint_every == 0 || step == steps)) {
            totals.wall = prior_wall + elapsed(start);
            if (admm) {
                const auto state = admm->export_state();
                checkpoint(p, u, &state, totals);
            } else
                checkpoint(p, u, nullptr, totals);
        }
    }
    totals.wall = prior_wall + elapsed(start);
    std::ofstream summary(p.directory / "summary.json");
    summary << std::setprecision(17);
    summary << "{\n\"run_id\":" << quote(p.run_id)
            << ",\n\"model\":" << quote(c.is_nss() ? "NSS" : "SS")
            << ",\n\"method\":" << quote(p.method)
            << ",\n\"status\":" << quote(failed ? "failed" : "completed")
            << ",\n\"message\":" << quote(message) << ",\n\"cpu_seconds\":" << totals.wall
            << ",\n\"kernel_seconds\":" << totals.kernel << ",\n\"accepted_steps\":" << totals.step
            << ",\n\"last_accepted_time\":" << totals.step * c.tau
            << ",\n\"nonlinear_iterations_mean\":"
            << (totals.step ? static_cast<double>(totals.iterations) / totals.step : 0)
            << ",\n\"nonlinear_iterations_max\":" << totals.maximum << ",\n\"error_l2\":";
    number(summary, p.source == "none" ? std::numeric_limits<double>::quiet_NaN() : error_l2);
    summary << ",\n\"error_linf\":";
    number(summary, p.source == "none" ? std::numeric_limits<double>::quiet_NaN() : error_linf);
    summary << ",\n\"max_error_l2\":";
    number(summary,
           p.source == "none" ? std::numeric_limits<double>::quiet_NaN() : totals.max_error);
    summary << ",\n\"failed_physical_step\":" << failed_step
            << ",\n\"last_candidate_pde_scaled_norm\":";
    number(summary, last_candidate.pde_scaled_norm);
    summary << ",\n\"last_candidate_pde_tolerance\":";
    number(summary, last_candidate.pde_tolerance);
    summary << ",\n\"last_candidate_primal_norm\":";
    number(summary, last_candidate.primal_norm);
    summary << ",\n\"last_candidate_dual_norm\":";
    number(summary, last_candidate.dual_norm);
    summary << ",\n\"timing_clock\":\"steady_clock_wall_seconds\"\n}\n";
    summary.close();
    std::cout << p.run_id << ": " << (failed ? "failed" : "completed") << "; accepted "
              << totals.step << '/' << steps << '\n';
    return failed ? 2 : 0;
}
} // namespace

int main(int argc, char** argv) {
    try {
        Parameters p;
#ifdef PHASE_DEFAULT_OUTPUT_DIRECTORY
    p.directory = PHASE_DEFAULT_OUTPUT_DIRECTORY;
#endif
        bool resume = false;
        for (int i = 1; i < argc; ++i) {
            std::string key = argv[i];
            if (key == "--help") {
                std::cout << "mbe3d --config case.cfg --run-directory build/run [--resume]\n"
                          << "Or supply --Nx/--Ny/--Nz, --Lx/--Ly/--Lz, --model SS|NSS, --method "
                             "ADMM|ADMM_J|PSD|PADMM|SECADMM, --tau, --T.\n";
                return 0;
            }
            if (key == "--resume") {
                resume = true;
                continue;
            }
            if (key.rfind("--", 0) != 0 || i + 1 >= argc)
                throw std::invalid_argument("Expected --key value.");
            key = key.substr(2);
            std::replace(key.begin(), key.end(), '-', '_');
            const std::string value = argv[++i];
            if (key == "config")
                p.read(value);
            else
                p.set(key, value);
        }
        return run(std::move(p), resume);
    } catch (const std::exception& error) {
        std::cerr << "mbe3d: " << error.what() << '\n';
        return 1;
    }
}
