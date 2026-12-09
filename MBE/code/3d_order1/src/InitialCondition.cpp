#include "Config.h"
#include "Grid.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <random>
#include <utility>
#include <vector>

namespace mbe {
namespace {
constexpr double pi = 3.141592653589793238462643383279502884;
}

CellField make_initial_condition(const Grid& grid, const Config& config, double random_amplitude,
                                 bool preserve_initial_mean) {
    if (!std::isfinite(random_amplitude) || random_amplitude < 0.0)
        throw std::invalid_argument("random_amplitude must be finite and nonnegative.");
    CellField u = grid.make_cell_field(config.mean_height);
    if (config.initial_condition == "constant")
        return u;
    const int nx = grid.get_nx();
    const int ny = grid.get_ny();
    const int nz = grid.get_nz();
    [[maybe_unused]] const int threads = parallel_thread_count(grid.get_cell_count());

    if (config.initial_condition == "uniform_random") {
        // Initialization is serial so the seeded field is independent of the
        // OpenMP worker count. The generated mean is preserved by default.
        std::mt19937_64 generator(config.seed);
        std::uniform_real_distribution<double> uniform(-random_amplitude, random_amplitude);
        for (double& value : u)
            value = config.mean_height + uniform(generator);
    } else if (config.initial_condition == "mms" ||
               config.initial_condition == "literature_two_mode" ||
               config.initial_condition == "cauchy_smooth" ||
               config.initial_condition == "smooth_modes") {
#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(static) if (threads > 1) num_threads(threads)
#endif
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                for (int k = 0; k < nz; ++k) {
                    const double x = grid.x_center(i);
                    const double y = grid.y_center(j);
                    const double z = grid.z_center(k);
                    const double px = 2.0 * pi * x / config.lx;
                    const double py = 2.0 * pi * y / config.ly;
                    const double pz = 2.0 * pi * z / config.lz;
                    double value = 0.0;
                    if (config.initial_condition == "mms") {
                        value = std::sin(x) * std::sin(y) * std::sin(z);
                    } else if (config.initial_condition == "literature_two_mode") {
                        value = 0.1 * (std::sin(3.0 * x) * std::sin(2.0 * y) * std::sin(z) +
                                       std::sin(5.0 * x) * std::sin(5.0 * y) * std::sin(3.0 * z));
                    } else if (config.initial_condition == "cauchy_smooth") {
                        const double sx = std::sin(px);
                        value = (0.1 * sx * sx * std::sin(4.0 * pi * (y - 1.4) / config.ly) -
                                 0.1 * std::cos(2.0 * pi * (x - 2.0) / config.lx) * std::sin(py)) *
                                std::cos(pz);
                    } else {
                        value = 0.01 * std::cos(px) * std::cos(py) * std::cos(pz) +
                                0.005 * std::sin(2.0 * px) * std::cos(3.0 * py) * std::sin(pz);
                    }
                    u[(static_cast<std::size_t>(i) * ny + j) * nz + k] = config.mean_height + value;
                }
            }
        }
    } else if (config.initial_condition == "smooth_random") {
        struct SmoothMode {
            double coefficient;
            CellField x, y, z;
        };
        std::mt19937_64 generator(config.seed);
        std::uniform_real_distribution<double> amplitude(-1.0, 1.0);
        std::uniform_real_distribution<double> phase(0.0, 2.0 * pi);
        std::vector<SmoothMode> modes;
        double amplitude_sum = 0.0;
        const int modes_x = std::min(3, (nx - 1) / 2);
        const int modes_y = std::min(3, (ny - 1) / 2);
        const int modes_z = std::min(3, (nz - 1) / 2);
        for (int a = 1; a <= modes_x; ++a) {
            for (int b = 1; b <= modes_y; ++b) {
                for (int c = 1; c <= modes_z; ++c) {
                    const double coefficient = amplitude(generator) / (a * a + b * b + c * c);
                    const double phase_x = phase(generator);
                    const double phase_y = phase(generator);
                    const double phase_z = phase(generator);
                    SmoothMode mode{coefficient, CellField(nx), CellField(ny), CellField(nz)};
                    for (int i = 0; i < nx; ++i)
                        mode.x[i] = std::cos(2.0 * pi * a * grid.x_center(i) / config.lx + phase_x);
                    for (int j = 0; j < ny; ++j)
                        mode.y[j] = std::cos(2.0 * pi * b * grid.y_center(j) / config.ly + phase_y);
                    for (int k = 0; k < nz; ++k)
                        mode.z[k] = std::cos(2.0 * pi * c * grid.z_center(k) / config.lz + phase_z);
                    modes.push_back(std::move(mode));
                    amplitude_sum += std::abs(coefficient);
                }
            }
        }
        const double normalization = amplitude_sum > 0.0 ? 0.01 / amplitude_sum : 0.0;
#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(static) if (threads > 1) num_threads(threads)
#endif
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                for (int k = 0; k < nz; ++k) {
                    double value = 0.0;
                    for (const SmoothMode& mode : modes)
                        value += mode.coefficient * mode.x[i] * mode.y[j] * mode.z[k];
                    u[(static_cast<std::size_t>(i) * ny + j) * nz + k] =
                        config.mean_height + normalization * value;
                }
            }
        }
    } else {
        throw std::invalid_argument("Unknown initial_condition: " + config.initial_condition);
    }

    if (!preserve_initial_mean) {
        const double shift = config.mean_height - grid.cell_mean(u);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads)
#endif
        for (std::size_t index = 0; index < u.size(); ++index)
            u[index] += shift;
    }
    return u;
}

} // namespace mbe
