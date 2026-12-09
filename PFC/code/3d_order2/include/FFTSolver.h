#ifndef PFC_3D_ORDER2_FFT_SOLVER_H
#define PFC_3D_ORDER2_FFT_SOLVER_H

#include "Grid.h"
#include "Parallel.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <vector>

namespace mbe::pfc {

using Complex = std::complex<double>;
using FourierField = std::vector<Complex>;

// Full three-dimensional complex FFT, with the same plans, normalization and thread workspaces
// as MBE. This class has no model-specific denominator.
class FFTSolver {
  public:
    explicit FFTSolver(const Grid &grid)
        : nx(grid.get_nx()), ny(grid.get_ny()), nz(grid.get_nz()),
          cell_count(grid.get_cell_count()), plan_x(nx), plan_y(ny), plan_z(nz),
          frequency(cell_count), worker_count(0) {
        const long double depth = 1 + std::log2(plan_x.get_work_length()) +
                                  std::log2(plan_y.get_work_length()) +
                                  std::log2(plan_z.get_work_length());
        imaginary_roundoff_factor = 256 * std::numeric_limits<double>::epsilon() * depth;
        prepare_work_buffers();
    }

    void forward(const CellField &u, FourierField &result) {
        prepare_work_buffers();
        load_real_field(u);
        transform_in_place(false);
        // A real field has an exactly Hermitian transform. Restore this
        // symmetry after floating-point Bluestein/radix arithmetic so that
        // cancellation in a near-zero residual does not expose imaginary noise.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(worker_count) if (worker_count > 1)
#endif
        for (std::size_t i = 0; i < nx; ++i) {
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t k = 0; k < nz; ++k) {
                    const auto index = (i * ny + j) * nz + k;
                    const auto partner =
                        (((nx - i) % nx) * ny + (ny - j) % ny) * nz + (nz - k) % nz;
                    if (index <= partner) {
                        const Complex average =
                            0.5 * (frequency[index] + std::conj(frequency[partner]));
                        frequency[index] = average;
                        frequency[partner] = std::conj(average);
                    }
                }
            }
        }
        result = frequency;
    }

    void inverse(const FourierField &input, CellField &result) {
        if (input.size() != cell_count)
            throw std::invalid_argument("FFTSolver: wrong Fourier field size.");
        prepare_work_buffers();
        frequency = input;
        long double scale = 0;
        for (const auto &value : input)
            scale += std::abs(value);
        transform_in_place(true);
        copy_real_if_roundoff_small(scale / cell_count, result);
    }

    std::uint64_t fft_count() const noexcept {
        return transform_count;
    }

  private:
    class RadixTwoPlan {
      public:
        explicit RadixTwoPlan(std::size_t length)
            : length(length), inverse_length(1.0 / static_cast<double>(length)),
              reversed_indices(length), roots(length / 2) {
            if (length == 0 || (length & (length - 1)) != 0) {
                throw std::invalid_argument("FFTSolver: invalid radix-2 plan length.");
            }

            for (std::size_t index = 1; index < length; ++index) {
                reversed_indices[index] =
                    (reversed_indices[index >> 1] >> 1) | ((index & 1) != 0 ? length >> 1 : 0);
            }
            const double pi = std::acos(-1.0);
            for (std::size_t index = 0; index < roots.size(); ++index) {
                const double angle =
                    -2.0 * pi * static_cast<double>(index) / static_cast<double>(length);
                roots[index] = Complex(std::cos(angle), std::sin(angle));
            }
        }

        // Buffer sizes are established before entering any parallel region.
        void transform(Complex *values, bool inverse) const noexcept {
            for (std::size_t index = 0; index < length; ++index) {
                if (index < reversed_indices[index]) {
                    std::swap(values[index], values[reversed_indices[index]]);
                }
            }

            for (std::size_t span = 2; span <= length;) {
                const std::size_t half_span = span / 2;
                const std::size_t root_stride = length / span;
                for (std::size_t start = 0; start < length; start += span) {
                    for (std::size_t offset = 0; offset < half_span; ++offset) {
                        Complex root = roots[offset * root_stride];
                        if (inverse) {
                            root = std::conj(root);
                        }
                        const Complex even = values[start + offset];
                        const Complex odd = root * values[start + offset + half_span];
                        values[start + offset] = even + odd;
                        values[start + offset + half_span] = even - odd;
                    }
                }
                if (span == length) {
                    break;
                }
                span *= 2;
            }

            if (inverse) {
                for (std::size_t index = 0; index < length; ++index) {
                    values[index] *= inverse_length;
                }
            }
        }

      private:
        std::size_t length;
        double inverse_length;
        std::vector<std::size_t> reversed_indices;
        FourierField roots;
    };

    class FourierPlan {
      public:
        explicit FourierPlan(std::size_t length)
            : length(length), inverse_length(1.0 / static_cast<double>(length)),
              radix_two(is_power_of_two(length)), work_length(choose_work_length(length)),
              radix_plan(work_length) {
            if (radix_two) {
                return;
            }

            chirp.resize(length);
            convolution_kernel_hat.assign(work_length, Complex(0.0, 0.0));
            const double pi = std::acos(-1.0);
            const std::uint64_t modulus = 2 * static_cast<std::uint64_t>(length);
            for (std::size_t index = 0; index < length; ++index) {
                // Grid dimensions are positive int values, so this square
                // fits uint64_t. Reducing modulo 2*n avoids large phases.
                const std::uint64_t integer_index = static_cast<std::uint64_t>(index);
                const std::uint64_t square_modulo = (integer_index * integer_index) % modulus;
                const double angle =
                    pi * static_cast<double>(square_modulo) / static_cast<double>(length);
                chirp[index] = Complex(std::cos(angle), -std::sin(angle));
                const Complex kernel_value = std::conj(chirp[index]);
                convolution_kernel_hat[index] = kernel_value;
                if (index != 0) {
                    convolution_kernel_hat[work_length - index] = kernel_value;
                }
            }
            radix_plan.transform(convolution_kernel_hat.data(), false);
        }

        void transform(Complex *values, bool inverse, Complex *workspace) const noexcept {
            if (radix_two) {
                radix_plan.transform(values, inverse);
                return;
            }

            // The inverse follows conj(FFT(conj(values)))/n, allowing the
            // forward Bluestein chirp and kernel to serve both directions.
            if (inverse) {
                for (std::size_t index = 0; index < length; ++index) {
                    values[index] = std::conj(values[index]);
                }
            }
            forward_bluestein(values, workspace);
            if (inverse) {
                for (std::size_t index = 0; index < length; ++index) {
                    values[index] = std::conj(values[index]) * inverse_length;
                }
            }
        }

        std::size_t get_work_length() const noexcept {
            return work_length;
        }

      private:
        static bool is_power_of_two(std::size_t length) noexcept {
            return length != 0 && (length & (length - 1)) == 0;
        }

        static std::size_t choose_work_length(std::size_t length) {
            if (length == 0) {
                throw std::invalid_argument("FFTSolver: FFT lengths must be positive.");
            }
            if (is_power_of_two(length)) {
                return length;
            }
            if (length > std::numeric_limits<std::size_t>::max() / 2) {
                throw std::length_error("FFTSolver: Bluestein convolution is too large.");
            }
            const std::size_t required_length = 2 * length - 1;
            std::size_t planned_length = 1;
            while (planned_length < required_length) {
                if (planned_length > std::numeric_limits<std::size_t>::max() / 2) {
                    throw std::length_error("FFTSolver: Bluestein convolution is too large.");
                }
                planned_length *= 2;
            }
            return planned_length;
        }

        void forward_bluestein(Complex *values, Complex *workspace) const noexcept {
            std::fill(workspace + length, workspace + work_length, Complex(0.0, 0.0));
            for (std::size_t index = 0; index < length; ++index) {
                workspace[index] = values[index] * chirp[index];
            }
            radix_plan.transform(workspace, false);
            for (std::size_t index = 0; index < work_length; ++index) {
                workspace[index] *= convolution_kernel_hat[index];
            }
            radix_plan.transform(workspace, true);
            for (std::size_t index = 0; index < length; ++index) {
                values[index] = workspace[index] * chirp[index];
            }
        }

        std::size_t length;
        double inverse_length;
        bool radix_two;
        std::size_t work_length;
        RadixTwoPlan radix_plan;
        FourierField chirp;
        FourierField convolution_kernel_hat;
    };

    struct ThreadBuffers {
        FourierField line;
        FourierField workspace;
    };

    static bool is_finite_complex(const Complex &value) noexcept {
        return std::isfinite(value.real()) && std::isfinite(value.imag());
    }

    void prepare_work_buffers() {
        const int requested_workers = parallel_thread_count(cell_count);
        if (requested_workers == worker_count &&
            thread_buffers.size() >= static_cast<std::size_t>(requested_workers)) {
            return;
        }
        if (thread_buffers.size() < static_cast<std::size_t>(requested_workers)) {
            thread_buffers.resize(static_cast<std::size_t>(requested_workers));
        }
        const std::size_t line_length = std::max({nx, ny, nz});
        const std::size_t workspace_length = std::max(
            {plan_x.get_work_length(), plan_y.get_work_length(), plan_z.get_work_length()});
        for (int worker = 0; worker < requested_workers; ++worker) {
            ThreadBuffers &buffers = thread_buffers[static_cast<std::size_t>(worker)];
            if (buffers.line.size() < line_length)
                buffers.line.resize(line_length);
            if (buffers.workspace.size() < workspace_length) {
                buffers.workspace.resize(workspace_length);
            }
        }
        worker_count = requested_workers;
    }

    void load_real_field(const CellField &input) {
        if (input.size() != cell_count) {
            throw std::invalid_argument("FFTSolver: a cell field must contain Nx*Ny*Nz values.");
        }
        int invalid_input = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(worker_count) if (worker_count > 1) schedule(static)          \
    reduction(|                                                                                    \
              : invalid_input)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            invalid_input |= !std::isfinite(input[index]);
            frequency[index] = Complex(input[index], 0.0);
        }
        if (invalid_input) {
            throw std::invalid_argument("FFTSolver: the input field is not finite.");
        }
    }

    void transform_in_place(bool inverse) {
        ++transform_count;
        int invalid_coefficient = 0;
#ifdef _OPENMP
#pragma omp parallel num_threads(worker_count) if (worker_count > 1)                               \
    reduction(|                                                                                    \
              : invalid_coefficient)
#endif
        {
            ThreadBuffers &buffers =
                thread_buffers[static_cast<std::size_t>(current_thread_index())];
            Complex *line = buffers.line.data();
            Complex *workspace = buffers.workspace.data();
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
            for (std::size_t i = 0; i < nx; ++i) {
                for (std::size_t j = 0; j < ny; ++j) {
                    const std::size_t start = (i * ny + j) * nz;
                    Complex *contiguous_line = frequency.data() + start;
                    plan_z.transform(contiguous_line, inverse, workspace);
                    for (std::size_t k = 0; k < nz; ++k) {
                        invalid_coefficient |= !is_finite_complex(contiguous_line[k]);
                    }
                }
            }
            // Each omp-for barrier completes the current axis before the next.
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
            for (std::size_t i = 0; i < nx; ++i) {
                for (std::size_t k = 0; k < nz; ++k) {
                    for (std::size_t j = 0; j < ny; ++j)
                        line[j] = frequency[(i * ny + j) * nz + k];
                    plan_y.transform(line, inverse, workspace);
                    for (std::size_t j = 0; j < ny; ++j) {
                        invalid_coefficient |= !is_finite_complex(line[j]);
                        frequency[(i * ny + j) * nz + k] = line[j];
                    }
                }
            }
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t k = 0; k < nz; ++k) {
                    for (std::size_t i = 0; i < nx; ++i)
                        line[i] = frequency[(i * ny + j) * nz + k];
                    plan_x.transform(line, inverse, workspace);
                    for (std::size_t i = 0; i < nx; ++i) {
                        invalid_coefficient |= !is_finite_complex(line[i]);
                        frequency[(i * ny + j) * nz + k] = line[i];
                    }
                }
            }
        }
        if (invalid_coefficient)
            throw std::overflow_error(
                "FFTSolver: a transformed Fourier coefficient is not finite.");
    }

    void copy_real_if_roundoff_small(long double arithmetic_scale, CellField &u) const {
        double largest_real = 0.0;
        double largest_imaginary = 0.0;
        int invalid_coefficient = 0;
        u.resize(cell_count);
#ifdef _OPENMP
#pragma omp parallel for num_threads(worker_count) if (worker_count > 1) schedule(static)          \
    reduction(max                                                                                  \
              : largest_real, largest_imaginary) reduction(|                                       \
                                                           : invalid_coefficient)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            invalid_coefficient |= !is_finite_complex(frequency[index]);
            largest_real = std::max(largest_real, std::abs(frequency[index].real()));
            largest_imaginary = std::max(largest_imaginary, std::abs(frequency[index].imag()));
            u[index] = frequency[index].real();
        }
        if (invalid_coefficient || !std::isfinite(arithmetic_scale)) {
            throw std::overflow_error("FFTSolver: the inverse transform is not finite.");
        }

        // The scale accounts for the terms before cancellation in the
        // spectral right-hand side, and the factor grows with FFT depth.
        const long double scale =
            std::max(arithmetic_scale, static_cast<long double>(largest_real));
        const long double allowed_imaginary =
            imaginary_roundoff_factor * scale + 32.0L * std::numeric_limits<double>::denorm_min();
        if (static_cast<long double>(largest_imaginary) > allowed_imaginary) {
            throw std::runtime_error(
                "FFTSolver: inverse FFT has an imaginary part larger than roundoff.");
        }
    }

    std::size_t nx, ny, nz, cell_count;
    FourierPlan plan_x, plan_y, plan_z;
    FourierField frequency;
    long double imaginary_roundoff_factor;
    int worker_count;
    std::vector<ThreadBuffers> thread_buffers;
    std::uint64_t transform_count = 0;
};

} // namespace mbe::pfc
#endif
