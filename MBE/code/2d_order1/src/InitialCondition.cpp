#include "Config.h"
#include "Grid.h"
#include "Parallel.h"
#include <algorithm>
#include <cmath>
#include <random>
#include <vector>
#include <utility>

namespace mbe {
namespace {
constexpr double pi = 3.141592653589793238462643383279502884;
}

CellField make_initial_condition(const Grid& grid,
                                 const Config& config,
                                 double random_amplitude,
                                 bool preserve_initial_mean) {
    if (!std::isfinite(random_amplitude) || random_amplitude < 0)
        throw std::invalid_argument("random_amplitude must be finite and nonnegative.");
    CellField u = grid.make_cell_field(config.mean_height);
    if (config.initial_condition == "constant")
        return u;
    const int nx = grid.get_nx();
    const int ny = grid.get_ny();
    [[maybe_unused]] const int threads = mbe::parallel_thread_count(grid.get_cell_count());

    if (config.initial_condition == "uniform_random") {
        // The standard-library generator is recorded with the actual initial CSV/MAT.
        std::mt19937_64 generator(config.seed);
        std::uniform_real_distribution<double> uniform(-random_amplitude, random_amplitude);
        for (double& value : u)
            value = config.mean_height + uniform(generator);
    } else if (config.initial_condition == "literature_two_mode" ||
               config.initial_condition == "cauchy_smooth" || config.initial_condition == "mms") {
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                const double x = grid.x_center(i);
                const double y = grid.y_center(j);
                double value = 0.0;
                if (config.initial_condition == "literature_two_mode") {
                    value = 0.1 *
                            (std::sin(3 * x) * std::sin(2 * y) + std::sin(5 * x) * std::sin(5 * y));
                } else if (config.initial_condition == "mms") {
                    value = std::sin(x) * std::sin(y);
                } else {
                    const double sx = std::sin(2 * pi * x / config.lx);
                    value = 0.1 * sx * sx * std::sin(4 * pi * (y - 1.4) / config.ly) -
                            0.1 * std::cos(2 * pi * (x - 2.0) / config.lx) *
                                std::sin(2 * pi * y / config.ly);
                }
                u[static_cast<std::size_t>(i) * ny + j] = config.mean_height + value;
            }
        }
    } else if (config.initial_condition == "smooth_modes") {
        CellField cosine_x(nx), sine_x(nx), cosine_y(ny), third_cosine_y(ny);
        for (int i = 0; i < nx; ++i) {
            const double x = grid.x_center(i);
            cosine_x[i] = std::cos(2.0 * pi * x / config.lx);
            sine_x[i] = std::sin(4.0 * pi * x / config.lx);
        }
        for (int j = 0; j < ny; ++j) {
            const double y = grid.y_center(j);
            cosine_y[j] = std::cos(2.0 * pi * y / config.ly);
            third_cosine_y[j] = std::cos(6.0 * pi * y / config.ly);
        }
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                const std::size_t index = static_cast<std::size_t>(i) * ny + j;
                u[index] = config.mean_height + 0.01 * cosine_x[i] * cosine_y[j] +
                           0.005 * sine_x[i] * third_cosine_y[j];
            }
        }
    } else {
        // A finite sum of low-frequency modes; no filtering in the time loop.
        std::mt19937_64 generator(config.seed);
        std::uniform_real_distribution<double> amplitude(-1.0, 1.0);
        std::uniform_real_distribution<double> phase(0.0, 2.0 * pi);
        struct SmoothMode {
            double coefficient;
            CellField values_x;
            CellField values_y;
        };
        std::vector<SmoothMode> modes;
        double amplitude_sum = 0.0;
        const int modes_x = std::min(3, (grid.get_nx() - 1) / 2);
        const int modes_y = std::min(3, (grid.get_ny() - 1) / 2);
        for (int frequency_x = 1; frequency_x <= modes_x; ++frequency_x) {
            for (int frequency_y = 1; frequency_y <= modes_y; ++frequency_y) {
                const double coefficient =
                    amplitude(generator) / (frequency_x * frequency_x + frequency_y * frequency_y);
                const double phase_x = phase(generator);
                const double phase_y = phase(generator);
                SmoothMode mode{coefficient, CellField(nx), CellField(ny)};
                for (int i = 0; i < nx; ++i) {
                    mode.values_x[i] =
                        std::cos(2.0 * pi * frequency_x * grid.x_center(i) / config.lx + phase_x);
                }
                for (int j = 0; j < ny; ++j) {
                    mode.values_y[j] =
                        std::cos(2.0 * pi * frequency_y * grid.y_center(j) / config.ly + phase_y);
                }
                modes.push_back(std::move(mode));
                amplitude_sum += std::abs(coefficient);
            }
        }
        const double normalization = amplitude_sum > 0.0 ? 0.01 / amplitude_sum : 0.0;
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                double perturbation = 0.0;
                for (const SmoothMode& mode : modes) {
                    perturbation += mode.coefficient * mode.values_x[i] * mode.values_y[j];
                }
                u[static_cast<std::size_t>(i) * ny + j] =
                    config.mean_height + normalization * perturbation;
            }
        }
    }

    // Set the requested discrete mean once, when constructing the initial data.
    // Accepted time steps preserve the FFT zero mode without mean correction.
    if (preserve_initial_mean)
        return u;
    const double initial_shift = config.mean_height - grid.cell_mean(u);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (std::size_t index = 0; index < u.size(); ++index)
        u[index] += initial_shift;
    return u;
}

} // namespace mbe
