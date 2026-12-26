#include "ADMMSolver.h"
#include "Config.h"
#include "Grid.h"
#include "NonlinearSolver.h"
#include "Parallel.h"
#include "PSDSolver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <set>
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

namespace mbe {

// Experiment metadata remains separate from the numerical kernel parameters.
struct ExperimentConfig {
    Config solver;
    std::string run_id = "custom";
    std::string case_id = "custom";
    std::string study_id = "custom";
    std::string variant = "baseline";
    std::string method = "ADMM";
    std::string experiment_mode = "physical";
    std::string source = "none";
    std::string initial_file;
    bool preserve_initial_mean = true;
    bool compact_output = true;
    double random_amplitude = 0.001;
    int checkpoint_every = 1000;
    int checkpoint_keep = 1;
    int inner_history_step = 0;
    std::vector<double> snapshot_times;

    static std::string trim(const std::string& value) {
        const auto first = value.find_first_not_of(" \t\r\n");
        if (first == std::string::npos)
            return {};
        return value.substr(first, value.find_last_not_of(" \t\r\n") - first + 1);
    }
    void read_file(const std::string& filename) {
        std::ifstream input(filename);
        if (!input)
            throw std::runtime_error("Cannot read experiment config: " + filename);
        std::string line;
        int line_number = 0;
        while (std::getline(input, line)) {
            ++line_number;
            if (line_number == 1 && line.compare(0, 3, "\xEF\xBB\xBF") == 0)
                line.erase(0, 3);
            line = trim(line);
            if (line.empty() || line[0] == '#' || line[0] == ';')
                continue;
            const auto separator = line.find('=');
            if (separator == std::string::npos)
                throw std::invalid_argument("Expected key=value: " + line);
            std::string key = trim(line.substr(0, separator));
            std::string value = trim(line.substr(separator + 1));
            if (value.size() >= 2 && value.front() == '"' && value.back() == '"')
                value = value.substr(1, value.size() - 2);
            std::transform(key.begin(), key.end(), key.begin(), [](unsigned char c) {
                return c == '-' ? '_' : static_cast<char>(std::tolower(c));
            });
            if (key == "run_id")
                run_id = value;
            else if (key == "case_id")
                case_id = value;
            else if (key == "study_id")
                study_id = value;
            else if (key == "variant")
                variant = value;
            else if (key == "method")
                method = value;
            else if (key == "experiment_mode")
                experiment_mode = value;
            else if (key == "source")
                source = value;
            else if (key == "initial_file")
                initial_file = value;
            else if (key == "compact_output") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Expected true/false.");
                compact_output = value == "true";
            } else if (key == "preserve_initial_mean") {
                if (value != "true" && value != "false")
                    throw std::invalid_argument("Expected true/false.");
                preserve_initial_mean = value == "true";
            } else if (key == "random_amplitude")
                random_amplitude = number(value);
            else if (key == "inner_history_step") {
                const double step = number(value);
                if (step < 0 || step > std::numeric_limits<int>::max() || std::floor(step) != step)
                    throw std::invalid_argument(
                        "inner_history_step must be a nonnegative integer.");
                inner_history_step = static_cast<int>(step);
            } else if (key == "checkpoint_every" || key == "checkpoint_keep") {
                const double count = number(value);
                if (count < 1 || count > std::numeric_limits<int>::max() ||
                    std::floor(count) != count)
                    throw std::invalid_argument(key + " must be a positive integer.");
                if (key == "checkpoint_every")
                    checkpoint_every = static_cast<int>(count);
                else
                    checkpoint_keep = static_cast<int>(count);
            } else if (key == "snapshot_times") {
                std::istringstream values(value);
                std::string time;
                snapshot_times.clear();
                while (std::getline(values, time, ','))
                    snapshot_times.push_back(number(trim(time)));
            } else
                solver.set(key, value);
        }
        if (input.bad())
            throw std::runtime_error("Failed while reading experiment config.");
        if (method == "ADMM_J")
            solver.admm_line_search = true;
        else if (method == "ADMM" && solver.admm_line_search)
            method = "ADMM_J";
        if (secadmm::mbe::shifted(method)) solver.shifted_method = method;
        validate();
    }
    void validate() const {
        solver.validate();
        if (method != "ADMM" && method != "ADMM_J" && method != "PSD" &&
            !secadmm::mbe::shifted(method))
            throw std::invalid_argument("Method must be ADMM, ADMM_J, PSD, PADMM or SECADMM.");
        if (method == "PSD" && solver.admm_line_search)
            throw std::invalid_argument("ADMM line search cannot be enabled for PSD.");
        if (method == "PSD" && experiment_mode != "physical")
            throw std::invalid_argument("PSD comparisons use physical time stepping.");
        if (solver.is_nss() && experiment_mode == "frozen")
            throw std::invalid_argument(
                "The registered frozen reference problem is SS-only; NSS uses physical time stepping.");
        if (checkpoint_every < 1 || checkpoint_keep < 1)
            throw std::invalid_argument("Checkpoint interval and retention must be positive.");
        if (inner_history_step < 0)
            throw std::invalid_argument("inner_history_step must be nonnegative.");
        if (experiment_mode != "physical" && experiment_mode != "frozen")
            throw std::invalid_argument("experiment_mode must be physical or frozen.");
        if (source != "none" && source != "mms_continuous" && source != "mms_semidiscrete" &&
            source != "mms_space")
            throw std::invalid_argument("Unknown manufactured source.");
        if (source != "none" && solver.initial_condition != "mms")
            throw std::invalid_argument("Manufactured sources require initial_condition=mms.");
        if (source != "none" && (solver.mean_height != 0.0 || !initial_file.empty()))
            throw std::invalid_argument("MMS uses the unshifted exact initial function.");
        if (source != "none" && !preserve_initial_mean)
            throw std::invalid_argument("MMS samples must be preserved without a mean shift.");
        const double pi = std::acos(-1.0);
        if ((source != "none" || solver.initial_condition == "literature_two_mode") &&
            (std::abs(solver.lx - 2 * pi) > 1e-13 || std::abs(solver.ly - 2 * pi) > 1e-13))
            throw std::invalid_argument("This MMS/two-mode definition requires Lx=Ly=2*pi.");
        if (experiment_mode == "frozen" &&
            (solver.lx != 1.0 || solver.ly != 1.0 || source != "none"))
            throw std::invalid_argument("The E6 frozen problem requires (0,1)^2 and no source.");
        if (!std::isfinite(random_amplitude) || random_amplitude < 0)
            throw std::invalid_argument("random_amplitude must be finite and nonnegative.");
        for (const std::string* name : {&run_id, &case_id, &study_id, &variant}) {
            if (name->empty() ||
                name->find_first_not_of(
                    "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-") !=
                    std::string::npos)
                throw std::invalid_argument(
                    "Experiment identifiers must use letters, digits, _, -, or .");
        }
        for (double time : snapshot_times) {
            if (!std::isfinite(time) || time < 0 || time > solver.final_time + 1e-12)
                throw std::invalid_argument("Snapshot time lies outside this run.");
            const double step = time / solver.tau;
            if (std::abs(step - std::round(step)) >
                64 * std::numeric_limits<double>::epsilon() * std::max(1.0, step))
                throw std::invalid_argument(
                    "Snapshot time must coincide with a physical time step.");
        }
    }
    void write(std::ostream& output, bool include_output_options = true) const {
        solver.write(output);
        output << "run_id=" << run_id << "\ncase_id=" << case_id << "\nstudy_id=" << study_id
               << "\nvariant=" << variant << "\nmethod=" << method
               << "\nexperiment_mode=" << experiment_mode << "\nsource=" << source
               << "\ninitial_file=" << initial_file
               << "\npreserve_initial_mean=" << (preserve_initial_mean ? "true" : "false")
               << "\nrandom_amplitude=" << random_amplitude
               << "\ncheckpoint_every=" << checkpoint_every
               << "\ncheckpoint_keep=" << checkpoint_keep << "\nsnapshot_times=";
        for (std::size_t i = 0; i < snapshot_times.size(); ++i)
            output << (i ? "," : "") << snapshot_times[i];
        output << '\n';
        if (include_output_options)
            output << "compact_output=" << (compact_output ? "true" : "false")
                   << "\ninner_history_step=" << inner_history_step << '\n';
    }
    // T, output cadence and thread count may change when continuing a checkpoint.
    // All parameters affecting the accepted numerical trajectory remain fixed.
    std::string checkpoint_signature() const {
        ExperimentConfig normalized = *this;
        normalized.solver.final_time = normalized.solver.tau;
        normalized.solver.num_threads = 0;
        normalized.solver.save_every = 1;
        normalized.solver.output_directory.clear();
        normalized.snapshot_times.clear();
        normalized.checkpoint_every = 1;
        normalized.checkpoint_keep = 2;
        normalized.inner_history_step = 0;
        std::ostringstream text;
        normalized.write(text, false);
        return text.str();
    }

  private:
    static double number(const std::string& value) {
        std::size_t used = 0;
        double result = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(result))
            throw std::invalid_argument("Invalid number: " + value);
        return result;
    }
};

} // namespace mbe

namespace mbe {
namespace experiment_io {
namespace fs = std::filesystem;

inline std::ofstream open_output(const fs::path& path, bool append = false) {
    std::ofstream out(path, append ? std::ios::app : std::ios::trunc);
    if (!out)
        throw std::ios_base::failure("Cannot open " + path.string());
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(17);
    return out;
}
inline std::string json_string(const std::string& text) {
    std::ostringstream out;
    out << '"';
    for (unsigned char c : text) {
        if (c == '"' || c == '\\')
            out << '\\' << c;
        else if (c < 32)
            out << "\\u" << std::hex << std::setw(4) << std::setfill('0') << static_cast<int>(c)
                << std::dec;
        else
            out << c;
    }
    out << '"';
    return out.str();
}
inline std::string json_number(double number) {
    if (!std::isfinite(number))
        return "null";
    std::ostringstream out;
    out << std::setprecision(17) << number;
    return out.str();
}
inline constexpr const char* line_search_csv_header =
    ",line_search_step,line_search_root_iterations,line_search_predicted_change,"
    "line_search_seconds,line_search_applied,line_search_reason";

inline void write_line_search_columns(std::ostream& out, const StepDiagnostics& diagnostics) {
    out << ',' << diagnostics.line_search_step << ',' << diagnostics.line_search_root_iterations
        << ',' << diagnostics.line_search_predicted_change << ',' << diagnostics.line_search_seconds
        << ',' << (diagnostics.line_search_applied ? 1 : 0) << ','
        << static_cast<int>(diagnostics.line_search_reason);
}
inline std::string step_name(int step, const std::string& extension) {
    std::ostringstream name;
    name << "step_" << std::setw(9) << std::setfill('0') << step << extension;
    return name.str();
}

// Only accepted physical states are checkpointed. Incomplete .tmp writes are
// ignored on restart. Keep a bounded number of finished states to avoid
// accumulating hundreds of full 9N-field copies in long coarsening runs.
struct Checkpoint {
    int step = 0;
    double initial_mean = 0, kernel_seconds = 0, diagnostics_seconds = 0, io_seconds = 0;
    double initialization_seconds = 0, previous_wall_seconds = 0, max_error_l2 = 0;
    std::uint64_t fft_count = 0, total_iterations = 0;
    int max_iterations = 0;
    CellField u;
    ADMMState state;
};
template <class T> void write_value(std::ostream& out, const T& value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(T));
}
template <class T> void read_value(std::istream& in, T& value) {
    in.read(reinterpret_cast<char*>(&value), sizeof(T));
}
inline void write_field(std::ostream& out, const CellField& field) {
    out.write(reinterpret_cast<const char*>(field.data()),
              static_cast<std::streamsize>(field.size() * sizeof(double)));
}
inline void read_field(std::istream& in, CellField& field, std::size_t count) {
    field.resize(count);
    in.read(reinterpret_cast<char*>(field.data()),
            static_cast<std::streamsize>(count * sizeof(double)));
    if (std::any_of(field.begin(), field.end(), [](double x) { return !std::isfinite(x); }))
        throw std::runtime_error("Checkpoint contains a nonfinite field.");
}
inline void
save_checkpoint(const fs::path& directory, const ExperimentConfig& config, const Checkpoint& data) {
    fs::create_directories(directory);
    const fs::path finished = directory / step_name(data.step, ".bin");
    if (fs::exists(finished))
        return;
    const fs::path temporary = directory / step_name(data.step, ".tmp");
    std::ofstream out(temporary, std::ios::binary | std::ios::trunc);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    const std::uint64_t magic = 0x4D42453244435032ULL; // MBE2DCP2; native little endian binary64.
    const std::string signature = config.checkpoint_signature();
    const std::uint64_t length = signature.size();
    write_value(out, magic);
    write_value(out, length);
    out.write(signature.data(), static_cast<std::streamsize>(length));
    write_value(out, data.step);
    write_value(out, data.initial_mean);
    write_value(out, data.kernel_seconds);
    write_value(out, data.diagnostics_seconds);
    write_value(out, data.io_seconds);
    write_value(out, data.initialization_seconds);
    write_value(out, data.previous_wall_seconds);
    write_value(out, data.max_error_l2);
    write_value(out, data.fft_count);
    write_value(out, data.total_iterations);
    write_value(out, data.max_iterations);
    const std::uint8_t warm = data.state.has_warm_start ? 1 : 0;
    write_value(out, warm);
    write_field(out, data.u);
    for (std::size_t c = 0; c < 4; ++c)
        write_field(out, data.state.v[c]);
    for (std::size_t c = 0; c < 4; ++c)
        write_field(out, data.state.lambda[c]);
    if (config.method == "SECADMM")
        data.state.prediction_history.write(out);
    out.flush();
    out.close();
    fs::rename(temporary, finished);
    std::vector<fs::path> completed;
    const fs::path checkpoint_root = fs::weakly_canonical(directory);
    for (const auto& entry : fs::directory_iterator(directory)) {
        const std::string name = entry.path().filename().string();
        if (!fs::is_symlink(entry.symlink_status()) && entry.is_regular_file() &&
            name.size() == 18 && name.rfind("step_", 0) == 0 && name.substr(14) == ".bin" &&
            name.find_first_not_of("0123456789", 5) > 13)
            completed.push_back(entry.path());
    }
    std::sort(completed.begin(), completed.end());
    const std::size_t keep = static_cast<std::size_t>(config.checkpoint_keep);
    for (std::size_t i = 0; i + keep < completed.size(); ++i) {
        // Only remove old generated checkpoint files from this exact run folder.
        if (fs::weakly_canonical(completed[i].parent_path()) != checkpoint_root)
            throw std::runtime_error("Checkpoint retention path escaped its run folder.");
        fs::remove(completed[i]);
    }
}
inline Checkpoint
load_checkpoint(const fs::path& directory, const ExperimentConfig& config, std::size_t cell_count) {
    fs::path latest;
    if (fs::exists(directory)) {
        for (const auto& entry : fs::directory_iterator(directory)) {
            const std::string name = entry.path().filename().string();
            if (entry.is_regular_file() && name.size() == 18 && name.rfind("step_", 0) == 0 &&
                name.substr(14) == ".bin" && name.find_first_not_of("0123456789", 5) > 13 &&
                (latest.empty() || name > latest.filename().string()))
                latest = entry.path();
        }
    }
    if (latest.empty())
        throw std::runtime_error("No completed checkpoint found.");
    std::ifstream in(latest, std::ios::binary);
    in.exceptions(std::ios::badbit | std::ios::failbit);
    std::uint64_t magic = 0, length = 0;
    read_value(in, magic);
    read_value(in, length);
    if (magic != 0x4D42453244435032ULL || length > 1024 * 1024)
        throw std::runtime_error("Invalid checkpoint header.");
    std::string signature(static_cast<std::size_t>(length), '\0');
    in.read(signature.data(), static_cast<std::streamsize>(length));
    if (signature != config.checkpoint_signature())
        throw std::runtime_error("Checkpoint/config parameters differ.");
    Checkpoint data;
    read_value(in, data.step);
    read_value(in, data.initial_mean);
    read_value(in, data.kernel_seconds);
    read_value(in, data.diagnostics_seconds);
    read_value(in, data.io_seconds);
    read_value(in, data.initialization_seconds);
    read_value(in, data.previous_wall_seconds);
    read_value(in, data.max_error_l2);
    read_value(in, data.fft_count);
    read_value(in, data.total_iterations);
    read_value(in, data.max_iterations);
    std::uint8_t warm = 0;
    read_value(in, warm);
    data.state.has_warm_start = warm != 0;
    read_field(in, data.u, cell_count);
    for (std::size_t c = 0; c < 4; ++c)
        read_field(in, data.state.v[c], cell_count);
    for (std::size_t c = 0; c < 4; ++c)
        read_field(in, data.state.lambda[c], cell_count);
    if (config.method == "SECADMM")
        data.state.prediction_history.read(in, cell_count, false, data.step);
    if (data.step < 0 || data.step > config.solver.time_steps() || warm > 1 ||
        !std::isfinite(data.initial_mean))
        throw std::runtime_error("Checkpoint step/mean is invalid for this continuation.");
    if (in.peek() != std::char_traits<char>::eof())
        throw std::runtime_error("Checkpoint has unexpected trailing bytes.");
    return data;
}

// Roll back only tabular records newer than the last durable checkpoint.
// Snapshot files remain on disk; unreferenced files are excluded from MAT export.
inline void truncate_csv_after_step(const fs::path& filename, int accepted_step) {
    std::ifstream in(filename);
    if (!in)
        throw std::runtime_error("Missing checkpoint-associated table: " + filename.string());
    std::vector<std::string> rows;
    std::string line;
    if (std::getline(in, line))
        rows.push_back(line);
    while (std::getline(in, line)) {
        const auto comma = line.find(',');
        if (comma == std::string::npos)
            break; // A final partial row may result from interruption.
        try {
            if (std::stoi(line.substr(0, comma)) <= accepted_step)
                rows.push_back(line);
        } catch (const std::exception&) {
            break;
        }
    }
    if (in.bad())
        throw std::runtime_error("Cannot read table for checkpoint rollback.");
    in.close();
    auto out = open_output(filename);
    for (const auto& row : rows)
        out << row << '\n';
    out.flush();
}

inline StepDiagnostics read_last_diagnostics(const fs::path& filename) {
    std::ifstream in(filename);
    std::string header, line, last;
    std::getline(in, header);
    while (std::getline(in, line))
        if (!ExperimentConfig::trim(line).empty())
            last = line;
    if (in.bad() || last.empty())
        throw std::runtime_error("Cannot restore accepted diagnostic row.");
    std::istringstream names(header), values(last);
    std::string key, value;
    std::map<std::string, double> fields;
    while (std::getline(names, key, ',') && std::getline(values, value, ','))
        fields[ExperimentConfig::trim(key)] = std::stod(ExperimentConfig::trim(value));
    StepDiagnostics result;
    result.accepted = fields.at("accepted") == 1;
    if (!result.accepted)
        throw std::runtime_error("Checkpoint-associated diagnostic row is not accepted.");
    const auto iterations = fields.at("admm_iterations");
    result.admm_iterations = std::isfinite(iterations) ? static_cast<int>(iterations) : 0;
    const auto psd_iterations = fields.find("psd_iterations");
    if (psd_iterations != fields.end() && std::isfinite(psd_iterations->second))
        result.psd_iterations = static_cast<int>(psd_iterations->second);
    result.energy = fields.at("energy");
    result.pde_scaled_norm = fields.at("pde_scaled_norm");
    result.pde_scale = fields.at("pde_scale");
    result.pde_tolerance = fields.at("pde_tolerance");
    const auto line_search_step = fields.find("line_search_step");
    if (line_search_step != fields.end()) {
        result.line_search_step = line_search_step->second;
        result.line_search_root_iterations =
            static_cast<int>(fields.at("line_search_root_iterations"));
        result.line_search_predicted_change = fields.at("line_search_predicted_change");
        result.line_search_seconds = fields.at("line_search_seconds");
        result.line_search_applied = fields.at("line_search_applied") == 1;
        result.line_search_reason =
            static_cast<LineSearchReason>(static_cast<int>(fields.at("line_search_reason")));
    }
    const auto evaluations = fields.find("line_search_evaluations");
    if (evaluations != fields.end())
        result.line_search_evaluations = static_cast<int>(evaluations->second);
    return result;
}

inline CellField read_initial_csv(const fs::path& filename, const Grid& grid) {
    std::ifstream in(filename);
    if (!in)
        throw std::runtime_error("Cannot read initial field: " + filename.string());
    std::string line;
    std::getline(in, line);
    if (!line.empty() && line.back() == '\r')
        line.pop_back();
    if (line.rfind("x,y,u", 0) != 0)
        throw std::runtime_error("Initial CSV must begin x,y,u.");
    CellField u = grid.make_cell_field();
    for (int j = 0; j < grid.get_ny(); ++j)
        for (int i = 0; i < grid.get_nx(); ++i) {
            if (!std::getline(in, line))
                throw std::runtime_error("Initial CSV has too few rows.");
            std::istringstream row(line);
            std::string item;
            double values[3];
            for (double& value : values) {
                if (!std::getline(row, item, ','))
                    throw std::runtime_error("Invalid initial CSV row.");
                item = ExperimentConfig::trim(item);
                std::size_t used = 0;
                value = std::stod(item, &used);
                if (used != item.size() || !std::isfinite(value))
                    throw std::runtime_error("Invalid initial CSV number.");
            }
            if (std::abs(values[0] - grid.x_center(i)) > 1e-12 * std::max(1.0, grid.get_lx()) ||
                std::abs(values[1] - grid.y_center(j)) > 1e-12 * std::max(1.0, grid.get_ly()))
                throw std::runtime_error(
                    "Initial CSV grid/order differs; require j outer, i inner.");
            u[static_cast<std::size_t>(i) * grid.get_ny() + j] = values[2];
        }
    while (std::getline(in, line))
        if (!ExperimentConfig::trim(line).empty())
            throw std::runtime_error("Initial CSV has too many rows.");
    return u;
}
} // namespace experiment_io
} // namespace mbe

namespace mbe {

// All sources use the same cell-centered samples as the evolution kernel.
// Semidiscrete spatial factors are cached once, using this Grid's operators.
class ManufacturedSource {
  public:
    ManufacturedSource(const Grid& grid, const Config& config, const std::string& kind);
    void exact_solution(double time, CellField& result) const;
    void evaluate(double time, CellField& result) const;
    bool enabled() const {
        return kind != "none";
    }

  private:
    const Grid& grid;
    Config config;
    std::string kind;
    CellField shape;
    CellField linear_factor;
    CellField cubic_factor;
    LiftedField shape_slope;
    mutable LiftedField current_slope, nonlinear_force;
    mutable CellField nonlinear_factor;
};

struct FieldMetrics {
    double roughness, slope_l2_mean, u_min, u_max, mean, mean_error, mass_error;
};

// Reused diagnostics buffers; snapshot DeltaU is the negative of K_h u.
class ExperimentFields {
  public:
    explicit ExperimentFields(const Grid& grid);
    FieldMetrics measure(const CellField& u, double initial_mean);
    void write_csv(const std::string& filename,
                   const CellField& u,
                   double epsilon,
                   MBEModel model = MBEModel::slope_selection);

  private:
    const Grid& grid;
    CellField negative_laplacian;
    LiftedField slope;
};

// One frozen optimization problem. This class supplies diagnostics only;
// every ADMM update still takes place inside the production ADMMSolver.
class FrozenProblem {
  public:
    FrozenProblem(const Grid& grid, const Config& config);
    const CellField& previous_solution() const {
        return frozen_previous;
    }
    const CellField& initial_guess() const {
        return guess;
    }
    const CellField& exact_solution() const {
        return exact;
    }
    double reconstruction_residual() const {
        return reconstruction_norm;
    }
    double reference_residual() const {
        return reference_norm;
    }
    double error_floor() const {
        return estimated_error_floor;
    }
    void write_history(std::ostream& out,
                       const std::string& problem_id,
                       const ADMMIterationView& iteration);

  private:
    const Grid& grid;
    Config config;
    CellField exact, guess, rhs, frozen_previous, exact_K;
    CellField error, K_error, K_u;
    LiftedField exact_slope, exact_multiplier, error_slope, actual_slope;
    double reconstruction_norm = 0;
    double reference_norm = 0;
    double estimated_error_floor = 0;
    long double exact_objective = 0;
};

} // namespace mbe

namespace mbe {
namespace {
constexpr double pi = 3.141592653589793238462643383279502884;
inline long double squared_magnitude(const LiftedField& v, std::size_t i) {
    return static_cast<long double>(v.x_plus[i]) * v.x_plus[i] +
           static_cast<long double>(v.x_minus[i]) * v.x_minus[i] +
           static_cast<long double>(v.y_plus[i]) * v.y_plus[i] +
           static_cast<long double>(v.y_minus[i]) * v.y_minus[i];
}
}

ManufacturedSource::ManufacturedSource(const Grid& grid,
                                       const Config& config,
                                       const std::string& kind)
    : grid(grid), config(config), kind(kind) {
    if (!enabled())
        return;
    shape = grid.make_cell_field();
    linear_factor = grid.make_cell_field();
    cubic_factor = grid.make_cell_field();
    for (int i = 0; i < grid.get_nx(); ++i) {
        const double sx = std::sin(grid.x_center(i)), cx = std::cos(grid.x_center(i));
        for (int j = 0; j < grid.get_ny(); ++j) {
            const double sy = std::sin(grid.y_center(j)), cy = std::cos(grid.y_center(j));
            const std::size_t index = static_cast<std::size_t>(i) * grid.get_ny() + j;
            const double s = sx * sy, px = cx * sy, py = sx * cy;
            shape[index] = s;
            linear_factor[index] = (4 * config.epsilon * config.epsilon - 2) * s;
            // Negative cubic part of div((|grad u|^2-1)grad u), at a=1.
            cubic_factor[index] = 4 * s * (px * px + py * py) - 4 * cx * cy * px * py;
            if (config.is_nss() && (kind == "mms_continuous" || kind == "mms_space")) {
                linear_factor[index] = px * px + py * py;
                cubic_factor[index] = -s * linear_factor[index] + 2 * cx * cy * px * py;
            }
        }
    }
    if (kind == "mms_semidiscrete") {
        const CellField K_shape = grid.K_h(shape);
        const CellField K_squared_shape = grid.K_h(K_shape);
        if (config.is_nss()) {
            shape_slope = grid.B_h(shape);
            current_slope = grid.make_lifted_field();
            nonlinear_force = grid.make_lifted_field();
            nonlinear_factor = grid.make_cell_field();
        } else {
            const auto force = NonlinearSolver::quartic_gradient(grid.B_h(shape));
            grid.Bstar_h(force, cubic_factor);
        }
        for (std::size_t i = 0; i < shape.size(); ++i)
            linear_factor[i] = config.epsilon * config.epsilon * K_squared_shape[i] -
                               config.explicit_slope_coefficient() * K_shape[i];
    }
}

void ManufacturedSource::exact_solution(double time, CellField& result) const {
    if (!enabled())
        throw std::logic_error("No manufactured solution for source=none.");
    result.resize(shape.size());
    const double amplitude = std::cos(time);
    [[maybe_unused]] const int threads = parallel_thread_count(shape.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < shape.size(); ++i)
        result[i] = amplitude * shape[i];
}

void ManufacturedSource::evaluate(double time, CellField& result) const {
    if (!enabled())
        throw std::logic_error("No source to evaluate.");
    result.resize(shape.size());
    const double amplitude = std::cos(time), derivative = -std::sin(time);
    const double cubic_amplitude = amplitude * amplitude * amplitude;
    double temporal_factor = derivative;
    if (kind == "mms_space") {
        // This continuous-space forcing exactly satisfies the convex-splitting
        // time step. A fixed tau therefore leaves only spatial truncation error.
        const double amplitude_increment =
            -2.0 * std::sin(time - 0.5 * config.tau) * std::sin(0.5 * config.tau);
        temporal_factor =
            amplitude_increment / config.tau +
            2.0 * config.mobility * config.explicit_slope_coefficient() * amplitude_increment;
    }
    if (config.is_nss()) {
        [[maybe_unused]] const int nss_threads = parallel_thread_count(shape.size());
        if (kind == "mms_semidiscrete") {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nss_threads) if (nss_threads > 1)
#endif
            for (std::size_t i = 0; i < shape.size(); ++i) {
                current_slope.x_plus[i] = amplitude * shape_slope.x_plus[i];
                current_slope.x_minus[i] = amplitude * shape_slope.x_minus[i];
                current_slope.y_plus[i] = amplitude * shape_slope.y_plus[i];
                current_slope.y_minus[i] = amplitude * shape_slope.y_minus[i];
            }
            NonlinearSolver::convex_gradient(
                current_slope, config.model, config.beta, nonlinear_force);
            grid.Bstar_h(nonlinear_force, nonlinear_factor);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nss_threads) if (nss_threads > 1)
#endif
            for (std::size_t i = 0; i < shape.size(); ++i)
                result[i] = temporal_factor * shape[i] +
                            config.mobility * (amplitude * linear_factor[i] + nonlinear_factor[i]);
        } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nss_threads) if (nss_threads > 1)
#endif
            for (std::size_t i = 0; i < shape.size(); ++i) {
                const double denominator = 1 + amplitude * amplitude * linear_factor[i];
                const double divergence =
                    -2 * amplitude * shape[i] / denominator -
                    2 * cubic_amplitude * cubic_factor[i] / (denominator * denominator);
                result[i] =
                    temporal_factor * shape[i] +
                    config.mobility *
                        (4 * config.epsilon * config.epsilon * amplitude * shape[i] + divergence);
            }
        }
        return;
    }
    [[maybe_unused]] const int threads = parallel_thread_count(shape.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (std::size_t i = 0; i < shape.size(); ++i)
        result[i] = temporal_factor * shape[i] +
                    config.mobility *
                        (amplitude * linear_factor[i] + cubic_amplitude * cubic_factor[i]);
}

ExperimentFields::ExperimentFields(const Grid& grid)
    : grid(grid), negative_laplacian(grid.make_cell_field()), slope(grid.make_lifted_field()) {}

FieldMetrics ExperimentFields::measure(const CellField& u, double initial_mean) {
    grid.B_h(u, slope);
    long double height_sum = 0, roughness_squared_sum = 0, slope_squared_sum = 0;
    double minimum = std::numeric_limits<double>::infinity(), maximum = -minimum;
    [[maybe_unused]] const int threads = parallel_thread_count(u.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : height_sum, roughness_squared_sum, slope_squared_sum) reduction(min : minimum)   \
    reduction(max : maximum)
#endif
    for (std::size_t i = 0; i < u.size(); ++i) {
        const long double deviation = static_cast<long double>(u[i]) - initial_mean;
        height_sum += u[i];
        roughness_squared_sum += deviation * deviation;
        slope_squared_sum += squared_magnitude(slope, i);
        minimum = std::min(minimum, u[i]);
        maximum = std::max(maximum, u[i]);
    }
    const long double count = u.size();
    const double mean = static_cast<double>(height_sum / count);
    const double mean_error = std::abs(mean - initial_mean);
    return {static_cast<double>(std::sqrt(roughness_squared_sum / count)),
            static_cast<double>(slope_squared_sum / count),
            minimum,
            maximum,
            mean,
            mean_error,
            mean_error * grid.get_lx() * grid.get_ly()};
}

void ExperimentFields::write_csv(const std::string& filename,
                                 const CellField& u,
                                 double epsilon,
                                 MBEModel model) {
    grid.K_h(u, negative_laplacian);
    grid.B_h(u, slope);
    std::ofstream output(filename);
    output.exceptions(std::ios::badbit | std::ios::failbit);
    output << std::setprecision(17) << "x,y,u,delta_u,energy_density,slope_sq\n";
    for (int j = 0; j < grid.get_ny(); ++j) {
        for (int i = 0; i < grid.get_nx(); ++i) {
            const auto index = static_cast<std::size_t>(i) * grid.get_ny() + j;
            const long double s = squared_magnitude(slope, index), defect = s - 1;
            const long double density =
                0.5L * epsilon * epsilon * negative_laplacian[index] * negative_laplacian[index] +
                (model == MBEModel::no_slope_selection
                     ? NonlinearSolver::physical_slope_density(s, model)
                     : 0.25L * defect * defect);
            output << grid.x_center(i) << ',' << grid.y_center(j) << ',' << u[index] << ','
                   << -negative_laplacian[index] << ',' << static_cast<double>(density) << ','
                   << static_cast<double>(s) << '\n';
        }
    }
    output.flush();
}

FrozenProblem::FrozenProblem(const Grid& grid, const Config& config)
    : grid(grid), config(config), exact(grid.make_cell_field()), guess(grid.make_cell_field()),
      rhs(grid.make_cell_field()), frozen_previous(grid.make_cell_field()),
      exact_K(grid.make_cell_field()), error(grid.make_cell_field()),
      K_error(grid.make_cell_field()), K_u(grid.make_cell_field()),
      exact_slope(grid.make_lifted_field()), exact_multiplier(grid.make_lifted_field()),
      error_slope(grid.make_lifted_field()), actual_slope(grid.make_lifted_field()) {
    const double theta = config.effective_dt();
    for (int i = 0; i < grid.get_nx(); ++i) {
        const double x = grid.x_center(i);
        for (int j = 0; j < grid.get_ny(); ++j) {
            const double y = grid.y_center(j);
            const auto index = static_cast<std::size_t>(i) * grid.get_ny() + j;
            exact[index] = std::sin(2 * pi * x) * std::cos(2 * pi * y) / (2 * pi);
            guess[index] = exact[index] + 0.05 * std::sin(4 * pi * x) * std::sin(6 * pi * y);
        }
    }
    grid.B_h(exact, exact_slope);
    NonlinearSolver::quartic_gradient(exact_slope, exact_multiplier);
    grid.K_h(exact, exact_K);
    const auto K_squared = grid.K_h(exact_K), nonlinear = grid.Bstar_h(exact_multiplier);
    for (std::size_t i = 0; i < exact.size(); ++i)
        rhs[i] = exact[i] + theta * (config.epsilon * config.epsilon * K_squared[i] + nonlinear[i]);
    FFTSolver fft(grid, theta, config.epsilon, config.rho);
    fft.solve_shifted_laplacian(rhs, theta, frozen_previous);
    const auto K_previous = grid.K_h(frozen_previous);
    long double reconstruction_squared = 0, reference_squared = 0;
    for (std::size_t i = 0; i < exact.size(); ++i) {
        const long double reconstructed =
            static_cast<long double>(frozen_previous[i]) + theta * K_previous[i];
        const long double mismatch = reconstructed - rhs[i];
        reconstruction_squared += mismatch * mismatch;
        const double actual_residual = exact[i] - frozen_previous[i] +
                                       theta * config.epsilon * config.epsilon * K_squared[i] +
                                       theta * nonlinear[i] - theta * K_previous[i];
        reference_squared += static_cast<long double>(actual_residual) * actual_residual;
        const long double s = squared_magnitude(exact_slope, i);
        exact_objective += static_cast<long double>(exact[i]) * exact[i] / (2 * theta) +
                           0.5L * config.epsilon * config.epsilon * exact_K[i] * exact_K[i] +
                           0.25L * s * s - static_cast<long double>(rhs[i]) * exact[i] / theta;
    }
    reconstruction_norm =
        static_cast<double>(std::sqrt(grid.get_cell_area() * reconstruction_squared));
    reference_norm = static_cast<double>(std::sqrt(grid.get_cell_area() * reference_squared));
    exact_objective *= grid.get_cell_area();
    // Strong monotonicity of N_h bounds solution perturbations by RHS errors.
    // This is an independently computed roundoff scale, not an observed plateau.
    estimated_error_floor = std::max(reconstruction_norm, reference_norm) +
                            32 * std::numeric_limits<double>::epsilon() * grid.cell_l2_norm(exact);
}

void FrozenProblem::write_history(std::ostream& out,
                                  const std::string& problem_id,
                                  const ADMMIterationView& iteration) {
    const auto& u = iteration.u;
    const auto& v = iteration.v;
    const auto& lambda = iteration.lambda;
    const double theta = config.effective_dt();
    for (std::size_t i = 0; i < u.size(); ++i)
        error[i] = u[i] - exact[i];
    grid.B_h(error, error_slope);
    grid.B_h(u, actual_slope);
    grid.K_h(error, K_error);
    grid.K_h(u, K_u);
    long double eu = 0, ev = 0, el = 0, be = 0, gap = 0, objective = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(u.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)                    \
    reduction(+ : eu, ev, el, be, gap, objective)
#endif
    for (std::size_t i = 0; i < u.size(); ++i) {
        const long double e = error[i], d2 = squared_magnitude(error_slope, i);
        const long double w2 = squared_magnitude(exact_slope, i);
        long double wd = 0;
        for (std::size_t c = 0; c < 4; ++c) {
            const long double ve = static_cast<long double>(v[c][i]) - exact_slope[c][i];
            const long double le = static_cast<long double>(lambda[c][i]) - exact_multiplier[c][i];
            ev += ve * ve;
            el += le * le;
            wd += static_cast<long double>(exact_slope[c][i]) * error_slope[c][i];
        }
        eu += e * e;
        be += d2;
        const long double term = wd + 0.5L * d2;
        gap += e * e / (2 * theta) +
               0.5L * config.epsilon * config.epsilon * K_error[i] * K_error[i] + 0.5L * w2 * d2 +
               term * term;
        const long double s = squared_magnitude(actual_slope, i);
        objective += static_cast<long double>(u[i]) * u[i] / (2 * theta) +
                     0.5L * config.epsilon * config.epsilon * K_u[i] * K_u[i] + 0.25L * s * s -
                     static_cast<long double>(rhs[i]) * u[i] / theta;
    }
    const long double area = grid.get_cell_area();
    const auto& d = iteration.diagnostics;
    out << std::setprecision(17) << problem_id << ",1," << iteration.k << ','
        << static_cast<double>(std::sqrt(area * eu)) << ','
        << static_cast<double>(std::sqrt(area * ev)) << ','
        << static_cast<double>(std::sqrt(area * el)) << ','
        << static_cast<double>(area * (config.rho * be + el / config.rho)) << ','
        << static_cast<double>(area * objective - exact_objective) << ','
        << static_cast<double>(area * gap) << ',' << d.primal_norm << ',' << d.dual_norm << ','
        << d.pde_scaled_norm << ',' << std::abs(grid.cell_mean(error)) << ','
        << iteration.kernel_seconds_cumulative << ',' << iteration.fft_count_cumulative << ','
        << estimated_error_floor << ',' << d.proximal_norm << ',' << d.linear_subproblem_norm;
    if (config.admm_line_search || config.is_nss())
        experiment_io::write_line_search_columns(out, d);
    if (config.is_nss())
        out << ',' << d.line_search_evaluations;
    out << '\n';
    if (!out)
        throw std::ios_base::failure("Failed to write frozen inner history.");
}

} // namespace mbe

namespace {
namespace fs = std::filesystem;
namespace io = mbe::experiment_io;
using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}
constexpr double nan = std::numeric_limits<double>::quiet_NaN();

const char* diagnostics_header =
    "step,t,dt,effective_dt,energy,roughness,slope_l2_mean,u_min,u_max,mean,mean_error,mass_error,"
    "admm_iterations,primal_norm,dual_norm,pde_scaled_norm,pde_scaled_relative,step_l2,"
    "energy_certificate_defect,accepted,step_seconds,diagnostics_seconds,fft_count,"
    "pde_scale,primal_tolerance,dual_tolerance,pde_tolerance,energy_roundoff_tol,kernel_seconds,"
    "error_l2,error_linf,nonlinear_iterations,psd_iterations";

void write_diagnostics(std::ostream& out,
                       int step,
                       double time,
                       const mbe::Config& config,
                       const mbe::FieldMetrics& m,
                       const mbe::StepDiagnostics& d,
                       double diagnostic_seconds,
                       double error_l2,
                       double error_linf) {
    out << step << ',' << time << ',' << (step ? config.tau : 0) << ','
        << (step ? config.effective_dt() : 0) << ',' << d.energy << ',' << m.roughness << ','
        << m.slope_l2_mean << ',' << m.u_min << ',' << m.u_max << ',' << m.mean << ','
        << m.mean_error << ',' << m.mass_error << ',';
    if (step && d.admm_iterations > 0)
        out << d.admm_iterations;
    else
        out << "NaN";
    out << ',' << d.primal_norm << ',' << d.dual_norm << ',' << d.pde_scaled_norm << ','
        << (d.pde_scale > 0 ? d.pde_scaled_norm / d.pde_scale : nan) << ',' << d.step_l2 << ','
        << d.energy_certificate_defect << ',' << (d.accepted ? 1 : 0) << ',' << d.step_seconds
        << ',' << diagnostic_seconds << ',' << d.fft_count << ',' << d.pde_scale << ','
        << d.primal_tolerance << ',' << d.dual_tolerance << ',' << d.pde_tolerance << ','
        << d.energy_roundoff_tol << ',' << d.kernel_seconds << ',' << error_l2 << ',' << error_linf
        << ',' << (step ? io::json_number(d.nonlinear_iterations()) : "NaN") << ','
        << (step && d.psd_iterations > 0 ? io::json_number(d.psd_iterations) : "NaN");
    if (config.admm_line_search || config.is_nss())
        io::write_line_search_columns(out, d);
    if (config.is_nss())
        out << ',' << d.line_search_evaluations;
    out << '\n';
    out.flush();
}

struct RunStatistics {
    double initialization_seconds = 0, kernel_seconds = 0, diagnostics_seconds = 0, io_seconds = 0;
    double previous_wall_seconds = 0, error_l2 = nan, error_linf = nan, max_error_l2 = 0;
    std::uint64_t total_iterations = 0, fft_count = 0;
    int max_iterations = 0, accepted_steps = 0;
    bool incomplete_solver_timing = false;
    std::string status = "failed", message;
    mbe::StepDiagnostics last;
};

void save_summary(const fs::path& directory,
                  const mbe::ExperimentConfig& config,
                  const RunStatistics& stats,
                  double wall_seconds,
                  double reference_residual = nan,
                  double reconstruction_residual = nan,
                  double error_floor = nan) {
    std::ostringstream configuration;
    config.write(configuration);
    const int attempted_steps =
        stats.accepted_steps +
        (!stats.last.accepted && stats.last.nonlinear_iterations() > 0 ? 1 : 0);
    const std::string iteration_mean =
        attempted_steps
            ? io::json_number(static_cast<double>(stats.total_iterations) / attempted_steps)
            : "null";
    auto out = io::open_output(directory / "summary.json");
    out << "{\n  \"run_id\": " << io::json_string(config.run_id)
        << ",\n  \"method\": " << io::json_string(config.method)
        << ",\n  \"status\": " << io::json_string(stats.status)
        << ",\n  \"message\": " << io::json_string(stats.message)
        << ",\n  \"cpu_seconds\": " << io::json_number(wall_seconds)
        << ",\n  \"timing_clock\": \"steady_clock_wall_seconds\""
        << ",\n  \"incomplete_solver_timing\": "
        << (stats.incomplete_solver_timing ? "true" : "false")
        << ",\n  \"initialization_seconds\": " << io::json_number(stats.initialization_seconds)
        << ",\n  \"kernel_seconds\": " << io::json_number(stats.kernel_seconds)
        << ",\n  \"diagnostics_seconds\": " << io::json_number(stats.diagnostics_seconds)
        << ",\n  \"io_seconds\": " << io::json_number(stats.io_seconds)
        << ",\n  \"accepted_steps\": " << stats.accepted_steps << ",\n  \"last_accepted_time\": "
        << io::json_number(stats.accepted_steps * config.solver.tau)
        << ",\n  \"fft_count\": " << stats.fft_count
        << ",\n  \"nonlinear_iterations_total\": " << stats.total_iterations
        << ",\n  \"nonlinear_iterations_max\": " << stats.max_iterations
        << ",\n  \"nonlinear_iterations_mean\": " << iteration_mean
        << ",\n  \"admm_iterations_total\": "
        << (config.method != "PSD" ? std::to_string(stats.total_iterations) : "null")
        << ",\n  \"admm_iterations_max\": "
        << (config.method != "PSD" ? std::to_string(stats.max_iterations) : "null")
        << ",\n  \"admm_iterations_mean\": " << (config.method != "PSD" ? iteration_mean : "null")
        << ",\n  \"psd_iterations_total\": "
        << (config.method == "PSD" ? std::to_string(stats.total_iterations) : "null")
        << ",\n  \"psd_iterations_max\": "
        << (config.method == "PSD" ? std::to_string(stats.max_iterations) : "null")
        << ",\n  \"psd_iterations_mean\": " << (config.method == "PSD" ? iteration_mean : "null")
        << ",\n  \"iteration_mean_denominator\": \"attempted_steps_with_returned_diagnostics\""
        << ",\n  \"error_l2\": " << io::json_number(stats.error_l2)
        << ",\n  \"error_linf\": " << io::json_number(stats.error_linf) << ",\n  \"max_error_l2\": "
        << (config.source != "none" ? io::json_number(stats.max_error_l2) : "null")
        << ",\n  \"reference_residual\": " << io::json_number(reference_residual)
        << ",\n  \"reconstruction_residual\": " << io::json_number(reconstruction_residual)
        << ",\n  \"u_error_floor\": " << io::json_number(error_floor)
        << ",\n  \"pde_scaled_norm\": " << io::json_number(stats.last.pde_scaled_norm)
        << ",\n  \"pde_scale\": " << io::json_number(stats.last.pde_scale)
        << ",\n  \"pde_tolerance\": " << io::json_number(stats.last.pde_tolerance)
        << ",\n  \"compact_output\": " << (config.compact_output ? "true" : "false");
    if (config.solver.is_nss()) {
        out << ",\n  \"model\": \"NSS\""
            << ",\n  \"beta\": " << io::json_number(config.solver.beta)
            << ",\n  \"preconditioner_slope_coefficient\": "
            << (config.method == "PSD" ? io::json_number(config.solver.beta) : "null")
            << ",\n  \"line_search_evaluations_last_iteration\": "
            << stats.last.line_search_evaluations
            << ",\n  \"search_step\": " << io::json_number(stats.last.line_search_step);
    }
    if (config.solver.admm_line_search) {
        const auto& last = stats.last;
        out << ",\n  \"admm_line_search\": true"
            << ",\n  \"line_search_min\": " << io::json_number(config.solver.line_search_min)
            << ",\n  \"line_search_max\": " << io::json_number(config.solver.line_search_max)
            << ",\n  \"line_search_step\": " << io::json_number(last.line_search_step)
            << ",\n  \"line_search_root_iterations\": " << last.line_search_root_iterations
            << ",\n  \"line_search_predicted_change\": "
            << io::json_number(last.line_search_predicted_change)
            << ",\n  \"line_search_seconds_last_step\": "
            << io::json_number(last.line_search_seconds)
            << ",\n  \"line_search_applied\": " << (last.line_search_applied ? "true" : "false")
            << ",\n  \"line_search_reason\": " << static_cast<int>(last.line_search_reason)
            << ",\n  \"line_search_reason_name\": "
            << io::json_string(mbe::line_search_reason_name(last.line_search_reason));
    }
    out << ",\n  \"configuration_text\": " << io::json_string(configuration.str()) << "\n}\n";
    out.flush();
}

void save_build_info(const fs::path& directory, const mbe::Config& config, const mbe::Grid& grid) {
    auto out = io::open_output(directory / "build_info.json");
    out << "{\n\"compiler\":"
        << io::json_string(
#ifdef __VERSION__
               __VERSION__
#elif defined(_MSC_VER)
               "MSVC " + std::to_string(_MSC_VER)
#else
               "unknown"
#endif
               )
        << ",\n\"cpp_standard\":" << __cplusplus
        << ",\n\"fft_backend\":\"builtin_radix2_bluestein_ccfd\""
        << ",\n\"fft_count_definition\":\"actual_forward_or_inverse_2d_transforms\""
        << ",\n\"openmp_version\":"
#ifdef _OPENMP
        << _OPENMP
#else
        << 0
#endif
        << ",\n\"requested_threads\":" << config.num_threads
        << ",\n\"max_threads\":" << mbe::available_thread_count()
        << ",\n\"kernel_thread_budget\":" << mbe::parallel_thread_count(grid.get_cell_count())
        << ",\n\"physical_dt\":" << config.tau << ",\n\"effective_dt\":" << config.effective_dt()
        << ",\n\"initial_generator\":\"mt19937_64/std::uniform_real_distribution when not file-supplied\""
        << ",\n\"checkpoint_format\":\"MBE2DCP2 native binary64, same architecture\"\n}\n";
    out.flush();
}

void save_configuration_if_missing(const fs::path& directory, const mbe::ExperimentConfig& config) {
    // The batch driver supplies richer provenance. Direct C++ invocations
    // still retain a JSON configuration and the exact complete key=value text.
    if (fs::exists(directory / "config.json"))
        return;
    const auto& p = config.solver;
    std::ostringstream text;
    config.write(text);
    auto out = io::open_output(directory / "config.json");
    out << "{\n\"run_id\":" << io::json_string(config.run_id)
        << ",\n\"case_id\":" << io::json_string(config.case_id)
        << ",\n\"study_id\":" << io::json_string(config.study_id)
        << ",\n\"method\":" << io::json_string(config.method)
        << ",\n\"variant\":" << io::json_string(config.variant) << ",\n\"Nx\":" << p.nx
        << ",\n\"Ny\":" << p.ny << ",\n\"Lx\":" << p.lx << ",\n\"Ly\":" << p.ly
        << ",\n\"epsilon\":" << p.epsilon << ",\n\"epsilon_squared\":" << p.epsilon * p.epsilon
        << ",\n\"mobility\":" << p.mobility << ",\n\"dt\":" << p.tau
        << ",\n\"effective_dt\":" << p.effective_dt() << ",\n\"T\":" << p.final_time
        << ",\n\"rho\":" << p.rho << ",\n\"alpha\":" << p.alpha
        << ",\n\"source\":" << io::json_string(config.source)
        << ",\n\"configuration_text\":" << io::json_string(text.str()) << "\n}\n";
    out.flush();
}

int run_experiment(const mbe::ExperimentConfig& config, const fs::path& directory, bool resume) {
    const auto start = Clock::now();
    const auto& parameters = config.solver;
    if (resume && config.experiment_mode == "frozen")
        throw std::invalid_argument(
            "A frozen history must be one uninterrupted run; choose a new run_id.");
    if (!resume &&
        (fs::exists(directory / "diagnostics.csv") || fs::exists(directory / "summary.json")))
        throw std::invalid_argument(
            "Run output already exists. Choose another run_id or --resume.");
    fs::create_directories(directory / "snapshots");
    // Fine-step reference runs need recovery even when physical T is small.
    const bool checkpoint_enabled = config.experiment_mode != "frozen" &&
                                    (!config.compact_output || parameters.final_time >= 50.0 ||
                                     parameters.time_steps() >= config.checkpoint_every || resume);
    if (checkpoint_enabled)
        fs::create_directories(directory / "checkpoint");
    mbe::configure_parallelism(parameters.num_threads);
    const mbe::Grid grid(parameters.nx, parameters.ny, parameters.lx, parameters.ly);
    std::unique_ptr<mbe::ADMMSolver> admm_solver;
    std::unique_ptr<mbe::PSDSolver> psd_solver;
    if (config.method == "PSD")
        psd_solver = std::make_unique<mbe::PSDSolver>(grid, parameters);
    else
        admm_solver = std::make_unique<mbe::ADMMSolver>(grid, parameters);
    mbe::ManufacturedSource source(grid, parameters, config.source);
    mbe::ExperimentFields fields(grid);
    std::unique_ptr<mbe::FrozenProblem> frozen;
    if (config.experiment_mode == "frozen")
        frozen = std::make_unique<mbe::FrozenProblem>(grid, parameters);
    const int planned_steps = frozen ? 1 : parameters.time_steps();
    RunStatistics stats;
    mbe::CellField u, candidate = grid.make_cell_field(), forcing, exact;
    double initial_mean = 0;
    bool final_snapshot_written = false;
    auto save_snapshot = [&](int step, const mbe::CellField& value, std::ostream& index) {
        const auto io_start = Clock::now();
        std::string filename;
        if (config.compact_output && step == 0) {
            // The unchanged initial field already exists at the run root.
            filename = "initial.csv";
        } else if (config.compact_output && !checkpoint_enabled && step == planned_steps) {
            filename = "final.csv";
            fields.write_csv(
                (directory / filename).string(), value, parameters.epsilon, parameters.model);
            final_snapshot_written = true;
        } else {
            // Checkpointed runs may later extend T, so each saved physical
            // time keeps its own file instead of aliasing a mutable final.csv.
            filename = io::step_name(step, ".csv");
            fields.write_csv((directory / "snapshots" / filename).string(),
                             value,
                             parameters.epsilon,
                             parameters.model);
        }
        index << step << ',' << step * parameters.tau << ',' << filename << '\n';
        index.flush();
        stats.io_seconds += seconds(io_start);
    };
    if (resume) {
        auto checkpoint =
            io::load_checkpoint(directory / "checkpoint", config, grid.get_cell_count());
        u = std::move(checkpoint.u);
        if (admm_solver)
            admm_solver->import_state(checkpoint.state);
        initial_mean = checkpoint.initial_mean;
        stats.accepted_steps = checkpoint.step;
        stats.initialization_seconds = checkpoint.initialization_seconds;
        stats.kernel_seconds = checkpoint.kernel_seconds;
        stats.diagnostics_seconds = checkpoint.diagnostics_seconds;
        stats.io_seconds = checkpoint.io_seconds;
        stats.previous_wall_seconds = checkpoint.previous_wall_seconds;
        stats.max_error_l2 = checkpoint.max_error_l2;
        stats.fft_count = checkpoint.fft_count;
        stats.total_iterations = checkpoint.total_iterations;
        stats.max_iterations = checkpoint.max_iterations;
        io::truncate_csv_after_step(directory / "diagnostics.csv", checkpoint.step);
        io::truncate_csv_after_step(directory / "snapshots" / "index.csv", checkpoint.step);
        stats.last = io::read_last_diagnostics(directory / "diagnostics.csv");
        if (!fs::exists(directory / "initial.csv"))
            throw std::runtime_error("Missing actual initial.csv for continuation.");
    } else {
        if (frozen)
            u = frozen->previous_solution();
        else if (!config.initial_file.empty())
            u = io::read_initial_csv(config.initial_file, grid);
        else
            u = mbe::make_initial_condition(
                grid, parameters, config.random_amplitude, config.preserve_initial_mean);
        if (!config.initial_file.empty() && !config.preserve_initial_mean) {
            const double shift = parameters.mean_height - grid.cell_mean(u);
            for (double& value : u)
                value += shift;
        }
        initial_mean = grid.cell_mean(u);
    }
    stats.initialization_seconds += seconds(start);
    auto diagnostics = io::open_output(directory / "diagnostics.csv", resume);
    auto snapshot_index = io::open_output(directory / "snapshots" / "index.csv", resume);
    if (!resume) {
        diagnostics << diagnostics_header;
        if (parameters.admm_line_search || parameters.is_nss())
            diagnostics << io::line_search_csv_header;
        if (parameters.is_nss())
            diagnostics << ",line_search_evaluations";
        diagnostics << '\n';
        snapshot_index << "step,t,file\n";
    }
    {
        const auto io_start = Clock::now();
        if (!config.compact_output) {
            auto out = io::open_output(directory / "config_used.cfg");
            config.write(out);
            out.flush();
            save_configuration_if_missing(directory, config);
            save_build_info(directory, parameters, grid);
        }
        if (!resume)
            fields.write_csv(
                (directory / "initial.csv").string(), u, parameters.epsilon, parameters.model);
        if (frozen) {
            fields.write_csv((directory / "optimization_initial_guess.csv").string(),
                             frozen->initial_guess(),
                             parameters.epsilon,
                             parameters.model);
            fields.write_csv((directory / "exact_solution.csv").string(),
                             frozen->exact_solution(),
                             parameters.epsilon,
                             parameters.model);
        }
        stats.io_seconds += seconds(io_start);
    }
    std::set<int> snapshot_steps;
    for (double time : config.snapshot_times)
        snapshot_steps.insert(static_cast<int>(std::llround(time / parameters.tau)));
    snapshot_steps.insert(parameters.time_steps());
    if (frozen) {
        snapshot_steps.clear();
        snapshot_steps.insert(1);
    }

    auto measure_error = [&](const mbe::CellField& value, double time, bool accepted_value = true) {
        if (frozen)
            exact = frozen->exact_solution();
        else if (source.enabled())
            source.exact_solution(time, exact);
        else {
            stats.error_l2 = stats.error_linf = nan;
            return;
        }
        long double sum = 0;
        double maximum = 0;
        for (std::size_t i = 0; i < value.size(); ++i) {
            const double error = value[i] - exact[i];
            sum += static_cast<long double>(error) * error;
            maximum = std::max(maximum, std::abs(error));
        }
        stats.error_l2 = static_cast<double>(std::sqrt(grid.get_cell_area() * sum));
        stats.error_linf = maximum;
        if (accepted_value)
            stats.max_error_l2 = std::max(stats.max_error_l2, stats.error_l2);
    };
    auto checkpoint = [&]() {
        const auto io_start = Clock::now();
        io::Checkpoint data;
        data.step = stats.accepted_steps;
        data.initial_mean = initial_mean;
        data.kernel_seconds = stats.kernel_seconds;
        data.diagnostics_seconds = stats.diagnostics_seconds;
        data.io_seconds = stats.io_seconds;
        data.initialization_seconds = stats.initialization_seconds;
        data.previous_wall_seconds = stats.previous_wall_seconds + seconds(start);
        data.max_error_l2 = stats.max_error_l2;
        data.fft_count = stats.fft_count;
        data.total_iterations = stats.total_iterations;
        data.max_iterations = stats.max_iterations;
        data.u = u;
        data.state =
            admm_solver ? admm_solver->export_state()
                        : mbe::ADMMState{grid.make_lifted_field(), grid.make_lifted_field(), false};
        io::save_checkpoint(directory / "checkpoint", config, data);
        stats.io_seconds += seconds(io_start);
    };

    if (!resume) {
        const auto diagnostic_start = Clock::now();
        const auto metrics = fields.measure(u, initial_mean);
        mbe::StepDiagnostics initial;
        initial.energy = admm_solver ? admm_solver->energy(u) : psd_solver->energy(u);
        initial.accepted = true;
        initial.fft_count = 0;
        measure_error(u, 0);
        const double diagnostic_elapsed = seconds(diagnostic_start);
        stats.diagnostics_seconds += diagnostic_elapsed;
        const auto io_start = Clock::now();
        write_diagnostics(diagnostics,
                          0,
                          0,
                          parameters,
                          metrics,
                          initial,
                          diagnostic_elapsed,
                          stats.error_l2,
                          stats.error_linf);
        stats.io_seconds += seconds(io_start);
        save_snapshot(0, u, snapshot_index);
        if (checkpoint_enabled)
            checkpoint();
    }
    std::ofstream history;
    double observer_io_seconds = 0;
    mbe::SolveOptions options;
    mbe::PSDSolveOptions psd_options;
    if (frozen) {
        history = io::open_output(directory / "inner_history.csv");
        history
            << "problem_id,physical_step,k,u_error_l2,v_error_l2,lambda_error_l2,weighted_error_sq,"
               "objective_gap_raw,objective_gap_stable,r_norm,s_norm,pde_scaled_norm,mean_error,"
               "inner_seconds_cumulative,fft_count_cumulative,u_error_floor,"
               "proximal_norm,linear_subproblem_norm";
        if (parameters.admm_line_search || parameters.is_nss())
            history << io::line_search_csv_header;
        if (parameters.is_nss())
            history << ",line_search_evaluations";
        history << '\n';
        options.initial_guess = &frozen->initial_guess();
        options.observer = [&](const mbe::ADMMIterationView& view) {
            // Formatting goes to memory; only the write/flush is counted as I/O.
            std::ostringstream row;
            frozen->write_history(row, config.run_id, view);
            const auto io_start = Clock::now();
            history << row.str();
            history.flush();
            observer_io_seconds += seconds(io_start);
        };
    } else if (config.inner_history_step > stats.accepted_steps) {
        // A restarted attempt must replace its selected physical-step history,
        // never append another k=0 sequence to a previous attempt.
        history = io::open_output(directory / "inner_history.csv");
        history << "problem_id,physical_step,k,physical_time,dt,effective_dt,pde_scaled_norm,"
                   "equation_residual_norm,pde_scale,pde_tolerance,primal_norm,dual_norm,energy,"
                   "inner_seconds_cumulative,fft_count_cumulative,accepted";
        if (parameters.admm_line_search || parameters.is_nss())
            history << io::line_search_csv_header;
        if (parameters.is_nss())
            history << ",line_search_evaluations";
        history << '\n';
        history.flush();
    }
    bool accepted = true;
    try {
        for (int completed_steps = stats.accepted_steps; completed_steps < planned_steps;
             ++completed_steps) {
            const int step = completed_steps + 1;
            const double time = step * parameters.tau;
            if (!frozen) {
                options.observer = {};
                psd_options.observer = {};
                if (step == config.inner_history_step) {
                    const auto record_iteration = [&, step, time](int iteration,
                                                                  const mbe::StepDiagnostics& d,
                                                                  double kernel_seconds,
                                                                  std::uint64_t fft_count) {
                        // The solver evaluates the original convex-splitting
                        // equation at every observed u^k using its true B_h u^k.
                        // Divide the existing scaled norm by tau, without
                        // repeating any spatial operators or saving whole fields.
                        const auto io_start = Clock::now();
                        history << config.run_id << ',' << step << ',' << iteration << ',' << time
                                << ',' << parameters.tau << ',' << parameters.effective_dt() << ','
                                << d.pde_scaled_norm << ',' << d.pde_scaled_norm / parameters.tau
                                << ',' << d.pde_scale << ',' << d.pde_tolerance << ','
                                << d.primal_norm << ',' << d.dual_norm << ',' << d.energy << ','
                                << kernel_seconds << ',' << fft_count << ','
                                << (d.accepted ? 1 : 0);
                        if (parameters.admm_line_search || parameters.is_nss())
                            io::write_line_search_columns(history, d);
                        if (parameters.is_nss())
                            history << ',' << d.line_search_evaluations;
                        history << '\n';
                        history.flush();
                        observer_io_seconds += seconds(io_start);
                    };
                    options.observer = [record_iteration](const mbe::ADMMIterationView& view) {
                        record_iteration(view.k,
                                         view.diagnostics,
                                         view.kernel_seconds_cumulative,
                                         view.fft_count_cumulative);
                    };
                    psd_options.observer = [record_iteration](const mbe::PSDIterationView& view) {
                        record_iteration(view.k,
                                         view.diagnostics,
                                         view.kernel_seconds_cumulative,
                                         view.fft_count_cumulative);
                    };
                }
            }
            if (source.enabled()) {
                const auto source_start = Clock::now();
                source.evaluate(time, forcing);
                options.source = &forcing;
                psd_options.source = &forcing;
                stats.initialization_seconds += seconds(source_start);
            }
            observer_io_seconds = 0;
            mbe::StepDiagnostics result;
            const auto solve_start = Clock::now();
            try {
                result = admm_solver ? admm_solver->solve_time_step(u, step, candidate, options)
                                     : psd_solver->solve_time_step(u, step, candidate, psd_options);
            } catch (const std::ios_base::failure&) {
                throw; // A failed history write is an output failure.
            } catch (const std::exception& error) {
                accepted = false;
                stats.status = "failed";
                stats.message =
                    std::string("Solver exception; unavailable candidate diagnostics are NaN: ") +
                    error.what();
                stats.incomplete_solver_timing = true;
                result.step_seconds = seconds(solve_start);
                stats.last = result;
                const mbe::FieldMetrics missing{nan, nan, nan, nan, nan, nan, nan};
                const auto io_start = Clock::now();
                write_diagnostics(
                    diagnostics, step, time, parameters, missing, result, nan, nan, nan);
                stats.io_seconds += observer_io_seconds + seconds(io_start);
                break;
            }
            stats.last = result;
            stats.kernel_seconds += result.kernel_seconds;
            stats.diagnostics_seconds +=
                std::max(0.0, result.diagnostics_seconds - observer_io_seconds);
            stats.io_seconds += observer_io_seconds;
            stats.fft_count += result.fft_count;
            stats.total_iterations += result.nonlinear_iterations();
            stats.max_iterations = std::max(stats.max_iterations, result.nonlinear_iterations());
            accepted = result.accepted;
            if (accepted) {
                u.swap(candidate);
                stats.accepted_steps = step;
            }
            const auto& recorded = accepted ? u : candidate;
            const auto diagnostic_start = Clock::now();
            const auto metrics = fields.measure(recorded, initial_mean);
            measure_error(recorded, time, accepted);
            const double additional_diagnostic_time = seconds(diagnostic_start);
            stats.diagnostics_seconds += additional_diagnostic_time;
            const auto io_start = Clock::now();
            write_diagnostics(diagnostics,
                              step,
                              time,
                              parameters,
                              metrics,
                              result,
                              std::max(0.0, result.diagnostics_seconds - observer_io_seconds) +
                                  additional_diagnostic_time,
                              stats.error_l2,
                              stats.error_linf);
            stats.io_seconds += seconds(io_start);
            if (!accepted) {
                fields.write_csv((directory / "failed_candidate.csv").string(),
                                 candidate,
                                 parameters.epsilon,
                                 parameters.model);
                stats.status = "failed";
                stats.message =
                    config.method + " iteration limit; physical state was not advanced.";
                if (frozen && frozen->reference_residual() > result.pde_tolerance &&
                    result.primal_norm <= result.primal_tolerance &&
                    result.dual_norm <= result.dual_tolerance &&
                    result.pde_scaled_norm <= 10 * frozen->reference_residual()) {
                    stats.status = "roundoff_limited";
                    stats.message =
                        "Requested equation residual is below independently measured reference roundoff.";
                }
                break;
            }
            if (snapshot_steps.count(step))
                save_snapshot(step, u, snapshot_index);
            if (checkpoint_enabled &&
                (step % config.checkpoint_every == 0 || step == planned_steps))
                checkpoint();
        }
        if (accepted) {
            stats.status = "completed";
            stats.message = "All requested steps accepted.";
        }
    } catch (const std::exception& error) {
        stats.status = "failed";
        stats.message = error.what();
    }
    // final.csv always contains the last accepted physical state. The failed
    // candidate and its diagnostic row remain separate and cannot be advanced.
    {
        const auto diagnostic_start = Clock::now();
        measure_error(u, stats.accepted_steps * parameters.tau);
        stats.diagnostics_seconds += seconds(diagnostic_start);
    }
    const auto io_start = Clock::now();
    if (!final_snapshot_written)
        fields.write_csv(
            (directory / "final.csv").string(), u, parameters.epsilon, parameters.model);
    if (history.is_open())
        history.flush();
    diagnostics.flush();
    snapshot_index.flush();
    stats.io_seconds += seconds(io_start);
    save_summary(directory,
                 config,
                 stats,
                 stats.previous_wall_seconds + seconds(start),
                 frozen ? frozen->reference_residual() : nan,
                 frozen ? frozen->reconstruction_residual() : nan,
                 frozen ? frozen->error_floor() : nan);
    std::cout << config.run_id << ": " << stats.status << "; accepted " << stats.accepted_steps
              << '/' << planned_steps << "; " << stats.message << '\n';
    return stats.status == "completed" ? 0 : 2;
}
}

int main(int argc, char* argv[]) {
    fs::path directory;
    mbe::ExperimentConfig config;
    try {
        std::string filename;
        bool resume = false;
        for (int i = 1; i < argc; ++i) {
            const std::string option = argv[i];
            if (option == "--help") {
                std::cout
                    << "mbe2d_experiments --config case.cfg --run-directory directory [--resume]\n";
                return 0;
            }
            if (option == "--resume") {
                resume = true;
                continue;
            }
            if (i + 1 >= argc)
                throw std::invalid_argument("Missing option value: " + option);
            if (option == "--config")
                filename = argv[++i];
            else if (option == "--run-directory")
                directory = argv[++i];
            else
                throw std::invalid_argument("Unknown option: " + option);
        }
        if (filename.empty() || directory.empty())
            throw std::invalid_argument("--config and --run-directory are required.");
        config.read_file(filename);
        return run_experiment(config, fs::absolute(directory), resume);
    } catch (const std::exception& error) {
        std::cerr << "Experiment failed: " << error.what() << '\n';
        // Do not replace an existing run's summary when a duplicate invocation
        // was rejected. The orchestrator also records launch failures.
        if (!directory.empty() && fs::exists(directory) &&
            !fs::exists(directory / "summary.json")) {
            try {
                RunStatistics stats;
                stats.message = error.what();
                save_summary(directory, config, stats, 0);
            } catch (...) {
            }
        }
        return 1;
    }
}
