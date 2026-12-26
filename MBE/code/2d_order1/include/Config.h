#ifndef MBE_2D_CONFIG_H
#define MBE_2D_CONFIG_H

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>

namespace mbe {

enum class MBEModel { slope_selection, no_slope_selection };

// Defaults for the slope-selection MBE model. Configuration files use key=value.
// CLI overrides and configuration files use the same keys as write() below.
struct Config {
    MBEModel model = MBEModel::slope_selection;
    double beta = 2.0;
    int nx = 64;
    int ny = 64;
    double lx = 6.283185307179586;
    double ly = 6.283185307179586;
    double epsilon = 0.1;
    double tau = 0.01;
    double mobility = 1.0;
    double final_time = 0.1;
    double rho = 1.0;
    double alpha = 1.0;
    bool admm_line_search = false;
    std::string shifted_method; // empty for the original ADMM/ADMM_J/PSD paths
    double line_search_min = 0.5;
    double line_search_max = 1.8;

    double admm_atol = 1e-10;
    double admm_rtol = 1e-8;
    double pde_atol = 1e-10;
    double pde_rtol = 1e-8;
    int max_admm_iter = 5000;
    double energy_roundoff_factor = 500.0;
    bool warm_start = true;

    std::string spatial_backend = "ccfd_lifted4";
    std::string initial_condition = "smooth_modes";
    double mean_height = 0.0;
    std::uint64_t seed = 20261027;
    int save_every = 1;
    bool save_inner_history = false;
    int num_threads = 0;
    std::string output_directory = "results";

    void set(const std::string& name, const std::string& text) {
        std::string key = trim(name);
        std::transform(key.begin(), key.end(), key.begin(), [](unsigned char letter) {
            return letter == '-' ? '_' : static_cast<char>(std::tolower(letter));
        });
        std::string value = trim(text);
        if (value.size() >= 2 && ((value.front() == '"' && value.back() == '"') ||
                                  (value.front() == '\'' && value.back() == '\''))) {
            value = value.substr(1, value.size() - 2);
        }

        if (key == "method") {
            if (value == "ADMM" || value == "ADMM_J") {
                shifted_method.clear();
                admm_line_search = value == "ADMM_J";
            } else if (value == "PADMM" || value == "SECADMM") {
                shifted_method = value;
            } else {
                throw std::invalid_argument("Unknown BE method: " + value);
            }
        } else if (key == "model") {
            std::transform(value.begin(), value.end(), value.begin(), [](unsigned char letter) {
                return static_cast<char>(std::tolower(letter));
            });
            if (value == "ss" || value == "slope_selection")
                model = MBEModel::slope_selection;
            else if (value == "nss" || value == "no_slope_selection")
                model = MBEModel::no_slope_selection;
            else
                throw std::invalid_argument("Model must be SS or NSS.");
        } else if (key == "beta")
            beta = parse_double(value);
        else if (key == "nx")
            nx = parse_int(value);
        else if (key == "ny")
            ny = parse_int(value);
        else if (key == "lx")
            lx = parse_double(value);
        else if (key == "ly")
            ly = parse_double(value);
        else if (key == "epsilon")
            epsilon = parse_double(value);
        else if (key == "tau")
            tau = parse_double(value);
        else if (key == "mobility")
            mobility = parse_double(value);
        else if (key == "t" || key == "final_time")
            final_time = parse_double(value);
        else if (key == "rho")
            rho = parse_double(value);
        else if (key == "alpha")
            alpha = parse_double(value);
        else if (key == "admm_line_search")
            admm_line_search = parse_bool(value);
        else if (key == "line_search_min")
            line_search_min = parse_double(value);
        else if (key == "line_search_max")
            line_search_max = parse_double(value);
        else if (key == "admm_atol")
            admm_atol = parse_double(value);
        else if (key == "admm_rtol")
            admm_rtol = parse_double(value);
        else if (key == "pde_atol")
            pde_atol = parse_double(value);
        else if (key == "pde_rtol")
            pde_rtol = parse_double(value);
        else if (key == "max_admm_iter")
            max_admm_iter = parse_int(value);
        else if (key == "energy_roundoff_factor")
            energy_roundoff_factor = parse_double(value);
        else if (key == "warm_start")
            warm_start = parse_bool(value);
        else if (key == "spatial_backend")
            spatial_backend = value;
        else if (key == "initial_condition")
            initial_condition = value;
        else if (key == "mean_height")
            mean_height = parse_double(value);
        else if (key == "seed") {
            std::size_t parsed = 0;
            if (value.empty() || value.front() == '-') {
                throw std::invalid_argument("seed must be a nonnegative integer.");
            }
            seed = std::stoull(value, &parsed);
            if (parsed != value.size())
                throw std::invalid_argument("Invalid seed: " + value);
        } else if (key == "save_every")
            save_every = parse_int(value);
        else if (key == "save_inner_history")
            save_inner_history = parse_bool(value);
        else if (key == "num_threads" || key == "threads")
            num_threads = parse_int(value);
        else if (key == "output" || key == "output_directory")
            output_directory = value;
        else
            throw std::invalid_argument("Unknown configuration key: " + name);
    }

    void read_file(const std::string& filename) {
        std::ifstream input(filename);
        if (!input)
            throw std::runtime_error("Cannot open configuration file: " + filename);

        std::string line;
        int line_number = 0;
        while (std::getline(input, line)) {
            ++line_number;
            if (line_number == 1 && line.compare(0, 3, "\xEF\xBB\xBF") == 0) {
                line.erase(0, 3); // Accept UTF-8 files saved with a BOM.
            }
            line = trim(line);
            if (line.empty() || line.front() == '#' || line.front() == ';')
                continue;
            const std::size_t separator = line.find('=');
            if (separator == std::string::npos) {
                throw std::invalid_argument(filename + ":" + std::to_string(line_number) +
                                            ": expected key=value.");
            }
            try {
                set(line.substr(0, separator), line.substr(separator + 1));
            } catch (const std::exception& error) {
                throw std::invalid_argument(filename + ":" + std::to_string(line_number) + ": " +
                                            error.what());
            }
        }
        if (input.bad())
            throw std::runtime_error("Failed to read configuration: " + filename);
    }

    void validate() const {
        if (!shifted_method.empty() && admm_line_search)
            throw std::invalid_argument("Shifted ADMM does not use a line search.");
        if (model != MBEModel::slope_selection && model != MBEModel::no_slope_selection)
            throw std::invalid_argument("Invalid MBE model.");
        if (!std::isfinite(beta) || beta < 1.0)
            throw std::invalid_argument("The convex-splitting beta must be finite and at least 1.");
        if (nx < 3 || ny < 3)
            throw std::invalid_argument("Nx and Ny must be at least 3.");
        require_positive(lx, "Lx");
        require_positive(ly, "Ly");
        require_positive(epsilon, "epsilon");
        require_positive(tau, "tau");
        require_positive(mobility, "mobility");
        require_positive(effective_dt(), "mobility*tau");
        require_positive(final_time, "T");
        require_positive(rho, "rho");
        if (alpha != 1.0)
            throw std::invalid_argument("This implementation requires alpha=1.");
        if (!std::isfinite(line_search_min) || !std::isfinite(line_search_max) ||
            line_search_min <= 0.0 || line_search_min >= 1.0 || line_search_max <= 1.0 ||
            line_search_max >= 2.0) {
            throw std::invalid_argument(
                "Line search requires 0 < line_search_min < 1 < line_search_max < 2.");
        }

        const double spacing_x = lx / nx;
        const double spacing_y = ly / ny;
        const double spacing_tolerance =
            32.0 * std::numeric_limits<double>::epsilon() * std::max(spacing_x, spacing_y);
        if (std::abs(spacing_x - spacing_y) > spacing_tolerance) {
            throw std::invalid_argument("The common spacing h requires Lx/Nx = Ly/Ny.");
        }

        const double number_of_steps = final_time / tau;
        const double nearest_integer = std::round(number_of_steps);
        if (!std::isfinite(number_of_steps) || nearest_integer < 1.0 ||
            nearest_integer > static_cast<double>(std::numeric_limits<int>::max()) ||
            std::abs(number_of_steps - nearest_integer) >
                64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, number_of_steps)) {
            throw std::invalid_argument("T/tau must be a positive integer within roundoff.");
        }

        require_nonnegative(admm_atol, "admm_atol");
        require_nonnegative(admm_rtol, "admm_rtol");
        require_nonnegative(pde_atol, "pde_atol");
        require_nonnegative(pde_rtol, "pde_rtol");
        if (admm_atol == 0.0 && admm_rtol == 0.0) {
            throw std::invalid_argument("At least one ADMM tolerance must be positive.");
        }
        if (pde_atol == 0.0 && pde_rtol == 0.0) {
            throw std::invalid_argument("At least one PDE tolerance must be positive.");
        }
        require_nonnegative(energy_roundoff_factor, "energy_roundoff_factor");
        if (max_admm_iter < 1)
            throw std::invalid_argument("max_admm_iter must be positive.");
        if (save_every < 1)
            throw std::invalid_argument("save_every must be positive.");
        if (num_threads < 0)
            throw std::invalid_argument("num_threads must be nonnegative.");
        if (!std::isfinite(mean_height))
            throw std::invalid_argument("mean_height must be finite.");
        if (spatial_backend != "ccfd_lifted4") {
            throw std::invalid_argument("spatial_backend must be ccfd_lifted4.");
        }
        if (initial_condition != "smooth_modes" && initial_condition != "constant" &&
            initial_condition != "smooth_random" && initial_condition != "literature_two_mode" &&
            initial_condition != "cauchy_smooth" && initial_condition != "uniform_random" &&
            initial_condition != "mms") {
            throw std::invalid_argument("Unknown initial_condition: " + initial_condition);
        }
        if (output_directory.empty())
            throw std::invalid_argument("Output directory is empty.");
    }

    int time_steps() const {
        return static_cast<int>(std::round(final_time / tau));
    }

    double effective_dt() const {
        return mobility * tau;
    }

    bool is_nss() const noexcept {
        return model == MBEModel::no_slope_selection;
    }

    double explicit_slope_coefficient() const noexcept {
        return is_nss() ? beta : 1.0;
    }

    void write(std::ostream& output) const {
        output << std::setprecision(17) << "spatial_backend=" << spatial_backend << '\n'
               << "Nx=" << nx << "\nNy=" << ny << "\nLx=" << lx << "\nLy=" << ly
               << "\nepsilon=" << epsilon << "\ntau=" << tau << "\nmobility=" << mobility
               << "\nT=" << final_time << "\nrho=" << rho << "\nalpha=" << alpha
               << "\nadmm_atol=" << admm_atol << "\nadmm_rtol=" << admm_rtol
               << "\npde_atol=" << pde_atol << "\npde_rtol=" << pde_rtol
               << "\nmax_admm_iter=" << max_admm_iter
               << "\nenergy_roundoff_factor=" << energy_roundoff_factor
               << "\nwarm_start=" << (warm_start ? "true" : "false")
               << "\ninitial_condition=" << initial_condition << "\nmean_height=" << mean_height
               << "\nseed=" << seed << "\nsave_every=" << save_every
               << "\nsave_inner_history=" << (save_inner_history ? "true" : "false")
               << "\nnum_threads=" << num_threads << "\noutput_directory=" << output_directory
               << '\n';
        // Preserve the ordinary ADMM serialization and its checkpoint signature.
        if (admm_line_search) {
            output << "admm_line_search=true\nline_search_min=" << line_search_min
                   << "\nline_search_max=" << line_search_max << '\n';
        }
        // Keep every pre-existing SS checkpoint signature unchanged.
        if (is_nss())
            output << "model=NSS\nbeta=" << beta << '\n';
    }

  private:
    static std::string trim(const std::string& text) {
        const std::size_t first = text.find_first_not_of(" \t\r\n");
        if (first == std::string::npos)
            return "";
        const std::size_t last = text.find_last_not_of(" \t\r\n");
        return text.substr(first, last - first + 1);
    }

    static double parse_double(const std::string& value) {
        std::size_t parsed = 0;
        const double number = std::stod(value, &parsed);
        if (parsed != value.size())
            throw std::invalid_argument("Invalid number: " + value);
        return number;
    }

    static int parse_int(const std::string& value) {
        std::size_t parsed = 0;
        const long long number = std::stoll(value, &parsed);
        if (parsed != value.size() || number < std::numeric_limits<int>::min() ||
            number > std::numeric_limits<int>::max()) {
            throw std::invalid_argument("Invalid integer: " + value);
        }
        return static_cast<int>(number);
    }

    static bool parse_bool(std::string value) {
        std::transform(value.begin(), value.end(), value.begin(), [](unsigned char letter) {
            return static_cast<char>(std::tolower(letter));
        });
        if (value == "true" || value == "1")
            return true;
        if (value == "false" || value == "0")
            return false;
        throw std::invalid_argument("Expected true or false, got: " + value);
    }

    static void require_positive(double value, const char* name) {
        if (!std::isfinite(value) || value <= 0.0) {
            throw std::invalid_argument(std::string(name) + " must be finite and positive.");
        }
    }

    static void require_nonnegative(double value, const char* name) {
        if (!std::isfinite(value) || value < 0.0) {
            throw std::invalid_argument(std::string(name) + " must be finite and nonnegative.");
        }
    }
};

} // namespace mbe

#endif // MBE_2D_CONFIG_H
