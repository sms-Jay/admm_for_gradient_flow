#include "ADMMSolver.h"
#include "PFCSecantDriver.h"
#include "PSDSolver.h"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>

namespace fs = std::filesystem;
using namespace mbe;
using namespace mbe::pfc;

namespace {
template <class T> void write_value(std::ostream &out, const T &value) {
    out.write(reinterpret_cast<const char *>(&value), sizeof(value));
}
template <class T> void read_value(std::istream &in, T &value) {
    in.read(reinterpret_cast<char *>(&value), sizeof(value));
}
void write_field(std::ostream &out, const CellField &values) {
    out.write(reinterpret_cast<const char *>(values.data()),
              static_cast<std::streamsize>(values.size() * sizeof(double)));
}
void read_field(std::istream &in, CellField &values) {
    in.read(reinterpret_cast<char *>(values.data()),
            static_cast<std::streamsize>(values.size() * sizeof(double)));
}

CellField initial_field(const Grid &grid, const Config &config, CellField &phi) {
    const double pi = std::acos(-1.0);
    CellField result(grid.get_cell_count(), config.mean);
    phi.resize(result.size());
    const int mode_x = std::max(1, static_cast<int>(std::round(grid.get_lx() / (2 * pi))));
    const int mode_y = std::max(1, static_cast<int>(std::round(grid.get_ly() / (2 * pi))));
    if ((config.initial_condition == "smooth" || config.initial_condition == "random_modes") &&
        (2 * (mode_x + 1) >= grid.get_nx() || 2 * (mode_y + 1) >= grid.get_ny()))
        throw std::invalid_argument(
            "Initial Fourier modes require a finer grid or smaller domain.");
    std::mt19937_64 random(config.seed);
    double phase[6], coefficient[6];
    for (int mode = 0; mode < 6; ++mode) {
        phase[mode] = 2 * pi * static_cast<double>(random() >> 11) / 9007199254740992.0;
        coefficient[mode] = 2 * static_cast<double>(random() >> 11) / 9007199254740992.0 - 1;
    }
    const int px[6] = {mode_x, 0, mode_x, mode_x, 1, mode_x + 1};
    const int py[6] = {0, mode_y, 1, -1, mode_y, 1};
    for (int i = 0; i < grid.get_nx(); ++i) {
        for (int j = 0; j < grid.get_ny(); ++j) {
            const auto index = grid.idx_center(i, j);
            const double x = 2 * pi * grid.x_center(i) / grid.get_lx();
            const double y = 2 * pi * grid.y_center(j) / grid.get_ly();
            phi[index] = std::sin(x) * std::sin(y);
            if (config.initial_condition == "mms")
                result[index] += config.amplitude * phi[index];
            else if (config.initial_condition == "smooth")
                result[index] += config.amplitude * (std::cos(mode_x * x) + std::cos(mode_y * y));
            else if (config.initial_condition == "random_modes") {
                for (int mode = 0; mode < 6; ++mode)
                    result[index] += config.amplitude * coefficient[mode] *
                                     std::cos(px[mode] * x + py[mode] * y + phase[mode]) /
                                     std::sqrt(6.0);
            }
        }
    }
    const double phi_mean = grid.cell_mean(phi);
    const double correction = config.mean - grid.cell_mean(result);
    for (std::size_t i = 0; i < result.size(); ++i) {
        phi[i] -= phi_mean;
        result[i] += correction; // Initial sampling correction only.
    }
    return result;
}

struct Progress {
    int step = 0;
    double seconds = 0;
    double io_seconds = 0;
    double full_solve_seconds = 0;
    double observer_seconds = 0;
    std::uint64_t iteration_sum = 0;
    int iteration_max = 0;
};

void checkpoint(const fs::path &path, const Config &config, const Progress &progress,
                const CellField &u, const CellField &older, const CellField &oldest,
                const CellField &lambda, bool warm) {
    const auto temporary = path.string() + ".tmp";
    std::ofstream out(temporary, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.write("PFCBD02", 7);
    const auto signature = config.signature();
    const std::uint64_t length = signature.size();
    write_value(out, length);
    out.write(signature.data(), static_cast<std::streamsize>(length));
    write_value(out, progress.step);
    write_value(out, progress.seconds);
    write_value(out, progress.io_seconds);
    write_value(out, progress.full_solve_seconds);
    write_value(out, progress.observer_seconds);
    write_value(out, progress.iteration_sum);
    write_value(out, progress.iteration_max);
    write_field(out, u);
    write_field(out, older);
    write_value(out, static_cast<std::uint8_t>(warm));
    if (config.secant()) {
        write_field(out, oldest);
    } else {
        write_field(out, lambda);
    }
    out.close();
    if (fs::exists(path))
        fs::remove(path);
    fs::rename(temporary, path);
}

Progress restore(const fs::path &path, const Config &config, CellField &u, CellField &older,
                 CellField &oldest, CellField &lambda, bool &warm) {
    std::ifstream in(path, std::ios::binary);
    in.exceptions(std::ios::badbit | std::ios::failbit);
    char magic[7];
    in.read(magic, 7);
    if (std::string(magic, 7) != "PFCBD02")
        throw std::runtime_error("Invalid PFC checkpoint.");
    std::uint64_t length = 0;
    read_value(in, length);
    if (length > 100000)
        throw std::runtime_error("Invalid PFC checkpoint signature length.");
    std::string signature(length, '\0');
    in.read(signature.data(), static_cast<std::streamsize>(length));
    if (signature != config.signature())
        throw std::runtime_error("Checkpoint parameters differ from this run.");
    Progress progress;
    read_value(in, progress.step);
    read_value(in, progress.seconds);
    read_value(in, progress.io_seconds);
    read_value(in, progress.full_solve_seconds);
    read_value(in, progress.observer_seconds);
    read_value(in, progress.iteration_sum);
    read_value(in, progress.iteration_max);
    read_field(in, u);
    read_field(in, older);
    std::uint8_t warm_flag = 0;
    read_value(in, warm_flag);
    if (warm_flag > 1)
        throw std::runtime_error("Invalid checkpoint warm-start flag.");
    warm = warm_flag != 0;
    if (config.secant()) {
        read_field(in, oldest);
    } else {
        read_field(in, lambda);
    }
    if (progress.step < 0 || progress.step > config.time_steps())
        throw std::runtime_error("Invalid checkpoint step.");
    return progress;
}

void truncate_csv(const fs::path &path, int completed) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Missing restart CSV: " + path.string());
    std::string line, kept;
    if (std::getline(in, line))
        kept = line + '\n';
    while (std::getline(in, line)) {
        if (!line.empty() && std::stoi(line.substr(0, line.find(','))) <= completed)
            kept += line + '\n';
    }
    in.close();
    std::ofstream out(path, std::ios::trunc);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << kept;
}

void truncate_snapshots(const fs::path &path, std::size_t count, int completed) {
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Missing restart snapshots.");
    constexpr std::uintmax_t header = 7 + 2 * sizeof(std::int32_t) + 2 * sizeof(double);
    const std::uintmax_t record = sizeof(std::int32_t) + sizeof(double) + count * sizeof(double);
    std::uintmax_t kept = header;
    while (kept + record <= fs::file_size(path)) {
        in.seekg(static_cast<std::streamoff>(kept));
        std::int32_t step = 0;
        read_value(in, step);
        if (step > completed)
            break;
        kept += record;
    }
    in.close();
    fs::resize_file(path, kept);
}
} // namespace

int main(int argc, char **argv) {
    try {
        Config config;
#ifdef PHASE_DEFAULT_OUTPUT_DIRECTORY
        config.output = PHASE_DEFAULT_OUTPUT_DIRECTORY;
#endif
        int stop_after_step = 0;
        for (int i = 1; i < argc; i += 2) {
            const std::string key = argv[i];
            if (key == "--help") {
                std::cout
                    << "pfc2d_order2 --config configs/default.cfg [--method ADMM|ADMM_J|PSD|PADMM|SECADMM]\n"
                       "       [--output results/name] [--resume true] [--stop_after N]\n";
                return 0;
            }
            if (i + 1 == argc || key.rfind("--", 0) != 0)
                throw std::invalid_argument("Arguments require --key value.");
            if (key == "--config")
                config.read(argv[i + 1]);
            else if (key == "--stop_after_step" || key == "--stop_after") {
                std::size_t used = 0;
                const std::string value = argv[i + 1];
                stop_after_step = std::stoi(value, &used);
                if (used != value.size() || stop_after_step < 1)
                    throw std::invalid_argument("stop_after_step must be a positive integer.");
            } else
                config.set(key.substr(2), argv[i + 1]);
        }
        config.validate();
        if (stop_after_step > config.time_steps())
            throw std::invalid_argument("stop_after_step exceeds final step.");
        configure_parallelism(config.num_threads);
        Grid grid(config.nx, config.ny, config.lx, config.ly);
        StepTarget target(grid, config);
        std::unique_ptr<ADMMSolver> admm;
        std::unique_ptr<PSDSolver> psd;
        std::unique_ptr<SecADMMSolver> shifted;
        if (config.method == "PSD")
            psd = std::make_unique<PSDSolver>(grid, config);
        else if (config.preconditioned())
            shifted = std::make_unique<SecADMMSolver>(grid, target.parameters());
        else
            admm = std::make_unique<ADMMSolver>(grid, config);
        // Every solver comparison uses an identical first-step history
        // generated by ordinary ADMM. Benchmark only the second frozen step.
        std::unique_ptr<ADMMSolver> baseline;
        if (config.frozen_target) {
            Config baseline_config = config;
            baseline_config.method = "ADMM";
            baseline = std::make_unique<ADMMSolver>(grid, baseline_config);
        }
        CellField phi, u = initial_field(grid, config, phi);
        CellField older = u;
        bool warm = false;
        CellField oldest(config.secant() ? u.size() : 0);
        CellField candidate(u.size()), source(u.size()), exact(u.size());
        CellField ku(u.size()), chemical(u.size()), multiplier(config.secant() ? 0 : u.size());
        const fs::path directory(config.output);
        fs::create_directories(directory);
        const bool save_fields = config.source != "mms" && !config.frozen_target;
        const bool save_history = config.inner_history_step > 0 && config.source != "mms" &&
                                  config.initial_condition != "random_modes";
        auto wants_snapshot = [&](int step) {
            if (!save_fields)
                return false;
            if (config.initial_condition != "random_modes")
                return step % config.snapshot_every == 0 || step == config.time_steps();
            const double time = step * config.tau;
            return step == 0 || step == config.time_steps() || std::abs(time - 1) < 1e-10 ||
                   std::abs(time - 10) < 1e-10;
        };
        Progress progress;
        if (config.resume) {
            progress = restore(directory / "checkpoint.bin", config, u, older, oldest, multiplier, warm);
            if (admm && warm)
                admm->import_multiplier(multiplier);
            if (shifted && warm)
                shifted->import_multiplier(multiplier);
            truncate_csv(directory / "diagnostics.csv", progress.step);
            if (shifted)
                truncate_csv(directory / "shift_stats.csv", progress.step);
            if (save_history)
                truncate_csv(directory / "inner_history.csv", progress.step);
            if (save_fields)
                truncate_snapshots(directory / "fields.bin", u.size(), progress.step);
        } else if (fs::exists(directory / "diagnostics.csv")) {
            throw std::runtime_error(
                "Output already exists; choose --resume true or a new output directory.");
        }
        const auto mode = config.resume ? std::ios::app : std::ios::out;
        std::ofstream diagnostics(directory / "diagnostics.csv", mode);
        std::ofstream shift_stats;
        if (shifted) {
            shift_stats.exceptions(std::ios::badbit | std::ios::failbit);
            shift_stats.open(directory / "shift_stats.csv", mode);
            if (!config.resume)
                SecantStats::write_header(shift_stats);
        }
        std::ofstream history, fields;
        if (save_history) {
            history.open(directory / "inner_history.csv", mode);
            history.exceptions(std::ios::badbit | std::ios::failbit);
        }
        if (save_fields) {
            fields.open(directory / "fields.bin", mode | std::ios::binary);
            fields.exceptions(std::ios::badbit | std::ios::failbit);
        }
        diagnostics.exceptions(std::ios::badbit | std::ios::failbit);
        diagnostics << std::setprecision(17);
        history << std::setprecision(17);
        auto snapshot = [&](int step) {
            if (!wants_snapshot(step))
                return;
            write_value(fields, static_cast<std::int32_t>(step));
            write_value(fields, step * config.tau);
            write_field(fields, u);
            fields.flush();
        };
        if (!config.resume) {
            std::ofstream used(directory / "results.txt");
            used.exceptions(std::ios::badbit | std::ios::failbit);
            used << "PFC run parameters (run not yet complete)\n";
            config.write(used);
            diagnostics
                << "step,time,energy,mass_error,opt_norm,opt_tolerance,phys_norm,certificate,"
                   "iterations,step_seconds,error_l2,error_linf,accepted,time_order,startup_step,"
                   "modified_energy,observer_seconds\n";
            if (save_history)
                history << "step,k,opt_norm,opt_tolerance,primal_norm,multiplier_norm,alpha,"
                           "predicted_change,root_iterations,reason,seconds,accepted\n";
            if (save_fields) {
                fields.write("PFCFLD1", 7);
                write_value(fields, static_cast<std::int32_t>(config.nx));
                write_value(fields, static_cast<std::int32_t>(config.ny));
                write_value(fields, config.lx);
                write_value(fields, config.ly);
            }
            diagnostics << "0,0," << target.energy(u)
                        << ",0,nan,nan,nan,nan,0,0,nan,nan,1,0,0,nan,0\n";
            snapshot(0);
            if (admm)
                for (std::size_t i = 0; i < u.size(); ++i)
                    multiplier[i] = u[i] * u[i] * u[i];
            checkpoint(directory / "checkpoint.bin", config, progress, u, older, oldest, multiplier, warm);
        }
        const auto elapsed = [](auto start) {
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        };
        StepDiagnostics last;
        for (int step = progress.step + 1; step <= config.time_steps(); ++step) {
            const auto start = std::chrono::steady_clock::now();
            if (config.source == "mms") {
                const double time = step * config.tau;
                for (std::size_t i = 0; i < u.size(); ++i)
                    exact[i] = config.mean + config.amplitude * std::cos(time) * phi[i];
                grid.K_h(exact, ku);
                grid.K_h(ku, chemical);
                for (std::size_t i = 0; i < u.size(); ++i)
                    chemical[i] += exact[i] - 2 * ku[i] + exact[i] * exact[i] * exact[i] -
                                   config.pfc_epsilon * exact[i];
                grid.K_h(chemical, source);
                for (std::size_t i = 0; i < u.size(); ++i)
                    source[i] =
                        config.mobility * source[i] - config.amplitude * std::sin(time) * phi[i];
                target.project_zero_mean(source);
            }
            target.assemble(u, config.source == "mms" ? &source : nullptr,
                            step > 1 ? &older : nullptr);
            double observer_seconds = 0;
            IterationObserver observer;
            if (save_history && step == config.inner_history_step) {
                observer = [&](const StepDiagnostics &d) {
                    const auto observer_start = std::chrono::steady_clock::now();
                    history << step << ',' << d.iterations << ',' << d.opt_norm << ','
                            << d.opt_tolerance << ',' << d.primal_norm << ',' << d.multiplier_norm
                            << ',' << d.line_search_step << ',' << d.predicted_change << ','
                            << d.search_root_iterations << ',' << d.search_reason << ','
                            << d.step_seconds << ',' << d.accepted << '\n';
                    observer_seconds += elapsed(observer_start);
                };
            }
            if (config.frozen_target && step == 1) {
                last = baseline->solve_time_step(target, candidate);
                baseline.reset();
            } else if (shifted) {
                last = shifted->solve_time_step(target, candidate, observer,
                    step >= 2 ? &older : nullptr, step >= 3 ? &oldest : nullptr);
            } else {
                last = config.method == "PSD" ? psd->solve_time_step(target, candidate, observer)
                                              : admm->solve_time_step(target, candidate, observer);
            }
            last.step_seconds =
                elapsed(start) - observer_seconds; // Assembly and verification included.
            double error_l2 = std::numeric_limits<double>::quiet_NaN();
            double error_linf = error_l2;
            if (config.source == "mms") {
                error_linf = 0;
                for (std::size_t i = 0; i < u.size(); ++i) {
                    ku[i] = candidate[i] - exact[i];
                    error_linf = std::max(error_linf, std::abs(ku[i]));
                }
                error_l2 = grid.cell_l2_norm(ku);
            }
            if (shifted && !(config.frozen_target && step == 1))
                shifted->stats().write(shift_stats, step, last);
            diagnostics << step << ',' << step * config.tau << ',' << last.energy << ','
                        << last.mass_error << ',' << last.opt_norm << ',' << last.opt_tolerance
                        << ',' << last.phys_norm << ',' << last.certificate << ','
                        << last.iterations << ',' << last.step_seconds << ',' << error_l2 << ','
                        << error_linf << ',' << last.accepted << ',' << last.time_order << ','
                        << (step == 1) << ',' << last.modified_energy << ',' << observer_seconds
                        << '\n';
            diagnostics.flush();
            if (save_history)
                history.flush();
            if (!last.accepted)
                throw std::runtime_error(
                    "Step " + std::to_string(step) +
                    " failed independent acceptance; accepted checkpoint retained.");
            if (config.secant())
                oldest.swap(older);
            older.swap(u);
            u.swap(candidate);
            progress.step = step;
            progress.full_solve_seconds += last.step_seconds;
            progress.observer_seconds += observer_seconds;
            if (!config.frozen_target || step == 2) {
                progress.seconds += last.step_seconds;
                progress.iteration_sum += last.iterations;
                progress.iteration_max = std::max(progress.iteration_max, last.iterations);
            }
            if (step % config.snapshot_every == 0 || step == config.time_steps() ||
                step == stop_after_step || wants_snapshot(step)) {
                const auto io_start = std::chrono::steady_clock::now();
                snapshot(step);
                if (config.method == "PADMM") {
                    multiplier = shifted->multiplier();
                    warm = shifted->has_warm_start();
                } else if (admm) {
                    if (config.frozen_target && step == 1) {
                        for (std::size_t i = 0; i < u.size(); ++i)
                            multiplier[i] = u[i] * u[i] * u[i];
                    } else {
                        multiplier = admm->multiplier();
                        warm = admm->has_warm_start();
                    }
                }
                progress.io_seconds += elapsed(io_start);
                if (step < config.time_steps())
                    checkpoint(directory / "checkpoint.bin", config, progress, u, older, oldest, multiplier,
                               warm);
                std::cout << "step " << step << '/' << config.time_steps()
                          << ", t=" << step * config.tau << ", iterations=" << last.iterations
                          << ", opt=" << last.opt_norm << '\n';
            }
            if (step == stop_after_step && step < config.time_steps()) {
                std::cout << "Paused after accepted step " << step << "; use --resume true.\n";
                return 0;
            }
        }
        std::ofstream report(directory / "results.txt");
        report.exceptions(std::ios::badbit | std::ios::failbit);
        report << "============================================================\n"
               << "Standard PFC: second-order stabilized BDF2 (BE startup), " << config.method
               << '\n'
               << "============================================================\n";
        config.write(report);
        report << std::setprecision(10) << "\nTiming scope: "
               << (config.frozen_target ? "common frozen second step" : "full evolution")
               << "\nTotal solve seconds (assembly and verification included): " << progress.seconds
               << "\nMean nonlinear iterations: "
               << static_cast<double>(progress.iteration_sum) /
                      (config.frozen_target ? 1 : progress.step)
               << "\nFull trajectory solve seconds (BE startup included): "
               << progress.full_solve_seconds
               << "\nObserver output seconds: " << progress.observer_seconds
               << "\nMaximum nonlinear iterations: " << progress.iteration_max
               << "\nMass error: " << std::abs(grid.cell_mean(u) - config.mean) << '\n';
        report.close();
        // Only a successfully completed run drops restart-only and duplicate files.
        fs::remove(directory / "checkpoint.bin");
        fs::remove(directory / "config_used.cfg");
        if (!save_history)
            fs::remove(directory / "inner_history.csv");
        if (!save_fields)
            fs::remove(directory / "fields.bin");
        std::cout << "Completed: " << directory.string() << '\n';
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "PFC: " << error.what() << '\n';
        return 1;
    }
}
