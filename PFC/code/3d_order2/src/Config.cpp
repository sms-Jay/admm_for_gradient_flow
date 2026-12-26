#include "Config.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace mbe::pfc {
namespace {
std::string trim(const std::string &text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}

double number(const std::string &text) {
    std::size_t used = 0;
    const double value = std::stod(text, &used);
    if (used != text.size() || !std::isfinite(value))
        throw std::invalid_argument("Invalid finite number: " + text);
    return value;
}

int integer(const std::string &text) {
    const double value = number(text);
    if (value != std::floor(value) || value < std::numeric_limits<int>::min() ||
        value > std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid integer: " + text);
    return static_cast<int>(value);
}

std::vector<double> numbers(const std::string &text) {
    std::istringstream in(text);
    std::string item;
    std::vector<double> values;
    while (std::getline(in, item, ','))
        values.push_back(number(trim(item)));
    return values;
}

int step_at_time(double time, double tau, int last_step, const char *label) {
    const double index = time / tau;
    const double rounded = std::round(index);
    if (!std::isfinite(index) || index < 0 || rounded > last_step ||
        std::abs(index - rounded) > 1e-10)
        throw std::invalid_argument(std::string(label) + " must lie on the time grid.");
    return static_cast<int>(rounded);
}
} // namespace

int Config::time_steps() const {
    const double steps = final_time / tau;
    if (!std::isfinite(steps) || steps < 1 || steps > std::numeric_limits<int>::max() ||
        std::abs(steps - std::round(steps)) > 1e-10 * std::max(1.0, steps))
        throw std::invalid_argument("T must be a positive integer multiple of tau.");
    return static_cast<int>(std::round(steps));
}

std::vector<int> Config::snapshot_steps() const {
    std::vector<int> steps;
    const int last_step = time_steps();
    for (double time : snapshot_times)
        steps.push_back(step_at_time(time, tau, last_step, "Each snapshot time"));
    std::sort(steps.begin(), steps.end());
    steps.erase(std::unique(steps.begin(), steps.end()), steps.end());
    return steps;
}

int Config::residual_history_step() const {
    return step_at_time(residual_history_time, tau, time_steps(), "Residual history time");
}

void Config::set(const std::string &key, const std::string &value) {
    if (key == "nx")
        nx = integer(value);
    else if (key == "ny")
        ny = integer(value);
    else if (key == "nz")
        nz = integer(value);
    else if (key == "lz")
        lz = number(value);
    else if (key == "lx")
        lx = number(value);
    else if (key == "ly")
        ly = number(value);
    else if (key == "pfc_epsilon")
        pfc_epsilon = number(value);
    else if (key == "time_scheme") {
        if (value != "bdf2_cs_stabilized")
            throw std::invalid_argument("This executable requires bdf2_cs_stabilized.");
    } else if (key == "startup") {
        if (value != "be_cs")
            throw std::invalid_argument("BDF2 requires be_cs startup.");
    } else if (key == "stabilization_sigma")
        stabilization_sigma = number(value);
    else if (key == "mobility")
        mobility = number(value);
    else if (key == "tau")
        tau = number(value);
    else if (key == "T")
        final_time = number(value);
    else if (key == "mean")
        mean = number(value);
    else if (key == "amplitude")
        amplitude = number(value);
    else if (key == "rho")
        rho = number(value);
    else if (key == "opt_atol")
        opt_atol = number(value);
    else if (key == "opt_rtol")
        opt_rtol = number(value);
    else if (key == "mass_tolerance")
        mass_tolerance = number(value);
    else if (key == "search_min")
        search_min = number(value);
    else if (key == "search_max")
        search_max = number(value);
    else if (key == "num_threads")
        num_threads = integer(value);
    else if (key == "max_iterations")
        max_iterations = integer(value);
    else if (key == "snapshot_every")
        snapshot_every = integer(value);
    else if (key == "checkpoint_every")
        checkpoint_every = integer(value);
    else if (key == "snapshot_times")
        snapshot_times = numbers(value);
    else if (key == "bcc_center_1" || key == "bcc_center_2") {
        const auto center = numbers(value);
        if (center.size() != 3)
            throw std::invalid_argument(key + " requires three coordinates.");
        std::copy(center.begin(), center.end(), bcc_centers[key.back() - '1'].begin());
    } else if (key == "bcc_angle_1" || key == "bcc_angle_2")
        bcc_angles[key.back() - '1'] = number(value);
    else if (key == "bcc_inner_radius")
        bcc_inner_radius = number(value);
    else if (key == "bcc_outer_radius")
        bcc_outer_radius = number(value);
    else if (key == "inner_history_step")
        inner_history_step = integer(value);
    else if (key == "residual_history_time")
        residual_history_time = number(value);
    else if (key == "seed") {
        std::size_t used = 0;
        if (value.empty() || value[0] == '-')
            throw std::invalid_argument("seed must be unsigned.");
        seed = std::stoull(value, &used);
        if (used != value.size())
            throw std::invalid_argument("Invalid seed.");
    } else if (key == "method")
        method = value;
    else if (key == "initial_condition")
        initial_condition = value;
    else if (key == "source")
        source = value;
    else if (key == "output")
        output = value;
    else if (key == "resume" || key == "frozen_target") {
        if (value != "true" && value != "false")
            throw std::invalid_argument("resume requires true or false.");
        if (key == "resume")
            resume = value == "true";
        else
            frozen_target = value == "true";
    } else {
        throw std::invalid_argument("Unknown PFC configuration key: " + key);
    }
}

void Config::read(const std::string &filename) {
    std::ifstream in(filename);
    if (!in)
        throw std::runtime_error("Cannot open configuration: " + filename);
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line.substr(0, line.find('#')));
        if (line.empty())
            continue;
        const auto split = line.find('=');
        if (split == std::string::npos)
            throw std::invalid_argument("Expected key=value: " + line);
        set(trim(line.substr(0, split)), trim(line.substr(split + 1)));
    }
}

void Config::validate() const {
    for (double value : {lx, ly, lz, mobility, tau, final_time, rho, mass_tolerance})
        if (!std::isfinite(value) || value <= 0)
            throw std::invalid_argument("Lengths, mobility, time and rho must be positive.");
    for (double value : {pfc_epsilon, amplitude, opt_atol, opt_rtol})
        if (!std::isfinite(value) || value < 0)
            throw std::invalid_argument("epsilon, amplitude and tolerances must be nonnegative.");
    if (!std::isfinite(mean) || !std::isfinite(effective_dt()) || nx < 2 || ny < 2 || nz < 2 ||
        num_threads < 0 || max_iterations < 1 || snapshot_every < 1 || checkpoint_every < 0 ||
        inner_history_step < 0 ||
        opt_atol + opt_rtol == 0)
        throw std::invalid_argument("Invalid PFC configuration.");
    if (!(search_min > 0 && search_min < 1 && search_max > 1 && search_max < 2))
        throw std::invalid_argument("Search requires 0 < min < 1 < max < 2.");
    if (method != "ADMM" && method != "ADMM_J" && method != "PSD" && !preconditioned())
        throw std::invalid_argument("method must be ADMM, ADMM_J, PSD, PADMM or SECADMM.");
    if (initial_condition != "smooth" && initial_condition != "random_modes" &&
        initial_condition != "constant" && initial_condition != "mms" && !crystal_growth())
        throw std::invalid_argument("Unknown initial condition.");
    if (source != "none" && source != "mms")
        throw std::invalid_argument("source must be none or mms.");
    if ((source == "mms") != (initial_condition == "mms"))
        throw std::invalid_argument("MMS initial data and source must be selected together.");
    if (frozen_target && time_steps() != 2)
        throw std::invalid_argument("Frozen-target comparisons require T=2*tau.");
    if (residual_history_time != 0 && (!crystal_growth() || residual_history_step() == 0))
        throw std::invalid_argument("Residual history requires a positive crystal growth time step.");
    if (crystal_growth()) {
        const auto steps = snapshot_steps();
        if (source != "none" || frozen_target || method == "PSD" ||
            steps.empty() || steps.front() != 0 || steps.back() != time_steps())
            throw std::invalid_argument(
                "BCC growth requires unforced ADMM-family evolution and snapshots at 0 and T.");
    }
    if (dual_bcc()) {
        const std::array<double, 3> lengths{lx, ly, lz};
        if (!(bcc_inner_radius > 0 && bcc_outer_radius > bcc_inner_radius &&
              bcc_outer_radius <= 0.5 * std::min({lx, ly, lz})))
            throw std::invalid_argument("BCC radii require 0 < inner < outer <= half the shortest side.");
        for (const auto &center : bcc_centers)
            for (std::size_t axis = 0; axis < lengths.size(); ++axis)
                if (!(center[axis] >= 0 && center[axis] < lengths[axis]))
                    throw std::invalid_argument("BCC centers must lie inside the periodic box.");
        if (bcc_centers[0] == bcc_centers[1])
            throw std::invalid_argument("BCC growth requires two distinct centers.");
    }
    if (!std::isfinite(stabilization_sigma) || stabilization_sigma < 0.0625)
        throw std::invalid_argument("stabilization_sigma must be at least 1/16.");
    time_steps();
}

void Config::write(std::ostream &out) const {
    out << std::setprecision(17) << "nx=" << nx << "\nny=" << ny << "\nlx=" << lx << "\nly=" << ly
        << "\nnz=" << nz << "\nlz=" << lz
        << "\ntime_scheme=bdf2_cs_stabilized\nstartup=be_cs\nstabilization_sigma="
        << stabilization_sigma << "\npfc_epsilon=" << pfc_epsilon << "\nmobility=" << mobility
        << "\ntau=" << tau << "\nT=" << final_time << "\nmean=" << mean
        << "\namplitude=" << amplitude << "\nrho=" << rho << "\nopt_atol=" << opt_atol
        << "\nopt_rtol=" << opt_rtol << "\nmass_tolerance=" << mass_tolerance
        << "\nsearch_min=" << search_min << "\nsearch_max=" << search_max
        << "\nnum_threads=" << num_threads << "\nmax_iterations=" << max_iterations
        << "\nsnapshot_every=" << snapshot_every << "\ninner_history_step=" << inner_history_step
        << "\nseed=" << seed << "\nmethod=" << method << "\ninitial_condition=" << initial_condition
        << "\nsource=" << source << "\nfrozen_target=" << (frozen_target ? "true" : "false")
        << '\n';
    if (checkpoint_every > 0)
        out << "checkpoint_every=" << checkpoint_every << '\n';
    if (residual_history_time > 0)
        out << "residual_history_time=" << residual_history_time << '\n';
    if (!snapshot_times.empty()) {
        out << "snapshot_times=" << snapshot_times.front();
        for (std::size_t i = 1; i < snapshot_times.size(); ++i)
            out << ',' << snapshot_times[i];
        out << '\n';
    }
    if (dual_bcc()) {
        for (std::size_t i = 0; i < bcc_centers.size(); ++i) {
            const auto &center = bcc_centers[i];
            out << "bcc_center_" << i + 1 << '=' << center[0] << ',' << center[1] << ','
                << center[2] << '\n'
                << "bcc_angle_" << i + 1 << '=' << bcc_angles[i] << '\n';
        }
        out << "bcc_inner_radius=" << bcc_inner_radius << '\n'
            << "bcc_outer_radius=" << bcc_outer_radius << '\n';
    }
}

std::string Config::signature() const {
    std::ostringstream out;
    write(out);
    return out.str();
}
} // namespace mbe::pfc
