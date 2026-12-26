#ifndef MBE_3D_FFT_SOLVER_H
#define MBE_3D_FFT_SOLVER_H

#include "Grid.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace mbe {

// FFT is used only to diagonalize the periodic finite-difference operator.
// Storage follows Grid: index(i,j,k) = (i*ny+j)*nz+k; z is contiguous.
// The one-dimensional plans support every positive length. Power-of-two
// lengths use radix-2 FFT, and other lengths use Bluestein convolution.
// The mutable work buffers are reused by every solve. A single FFTSolver
// instance must not be called concurrently from multiple caller threads.
class FFTSolver {
  public:
    FFTSolver(const Grid& grid, double tau, double epsilon, double rho,
              double explicit_slope_coefficient = 1.0)
        : nx(static_cast<std::size_t>(grid.get_nx())), ny(static_cast<std::size_t>(grid.get_ny())),
          nz(static_cast<std::size_t>(grid.get_nz())), cell_count(grid.get_cell_count()),
          plan_x(nx), plan_y(ny), plan_z(nz), base_factor(cell_count),
          correction_factor(cell_count), inverse_denominator(cell_count),
          laplacian_symbol(cell_count), base_solution_hat(cell_count), frequency(cell_count),
          previous_zero_frequency(0.0, 0.0), base_absolute_sum(0.0L),
          inverse_cell_count(1.0L / static_cast<long double>(cell_count)),
          imaginary_roundoff_factor(0.0L), worker_count(0), time_step_prepared(false) {
        const double h = grid.get_h();
        if (!std::isfinite(h) || h <= 0.0 || !std::isfinite(tau) || tau <= 0.0 ||
            !std::isfinite(epsilon) || epsilon <= 0.0 || !std::isfinite(rho) || rho <= 0.0 ||
            !std::isfinite(explicit_slope_coefficient) || explicit_slope_coefficient <= 0.0) {
            throw std::invalid_argument(
                "FFTSolver: h, tau, epsilon and rho must be finite and positive.");
        }

        const double inverse_h = 1.0 / h;
        const double pi = std::acos(-1.0);
        const double difference_factor = 4.0 * inverse_h * inverse_h;
        std::vector<double> direction_symbol_x(nx);
        std::vector<double> direction_symbol_y(ny);
        std::vector<double> direction_symbol_z(nz);
        for (std::size_t i = 0; i < nx; ++i) {
            const std::size_t mode = std::min(i, nx - i);
            const double sine_x =
                std::sin(pi * static_cast<double>(mode) / static_cast<double>(nx));
            direction_symbol_x[i] = difference_factor * sine_x * sine_x;
        }
        for (std::size_t j = 0; j < ny; ++j) {
            const std::size_t mode = std::min(j, ny - j);
            const double sine_y =
                std::sin(pi * static_cast<double>(mode) / static_cast<double>(ny));
            direction_symbol_y[j] = difference_factor * sine_y * sine_y;
        }
        for (std::size_t k = 0; k < nz; ++k) {
            const std::size_t mode = std::min(k, nz - k);
            const double sine = std::sin(pi * static_cast<double>(mode) / static_cast<double>(nz));
            direction_symbol_z[k] = difference_factor * sine * sine;
        }
        for (std::size_t i = 0; i < nx; ++i) {
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t k = 0; k < nz; ++k) {
                    const std::size_t index = (i * ny + j) * nz + k;
                    const double symbol =
                        direction_symbol_x[i] + direction_symbol_y[j] + direction_symbol_z[k];
                    const double value =
                        1.0 + tau * epsilon * epsilon * symbol * symbol + tau * rho * symbol;
                    if (!std::isfinite(symbol) || !std::isfinite(value) || value <= 0.0)
                        throw std::overflow_error(
                            "FFTSolver: invalid three-dimensional Fourier denominator.");
                    inverse_denominator[index] = 1.0 / value;
                    laplacian_symbol[index] = symbol;
                    correction_factor[index] = tau * inverse_denominator[index];
                    base_factor[index] =
                        inverse_denominator[index] +
                        correction_factor[index] * (explicit_slope_coefficient * symbol);
                    if (!std::isfinite(correction_factor[index]) ||
                        !std::isfinite(base_factor[index]))
                        throw std::overflow_error(
                            "FFTSolver: cached Fourier solution factor is not finite.");
                }
            }
        }
        const long double depth = 1.0L +
                                  std::log2(static_cast<long double>(plan_x.get_work_length())) +
                                  std::log2(static_cast<long double>(plan_y.get_work_length())) +
                                  std::log2(static_cast<long double>(plan_z.get_work_length()));
        imaginary_roundoff_factor = 256.0L * std::numeric_limits<double>::epsilon() * depth;
        prepare_work_buffers();
    }

    // Freeze the previous physical time level. This is called once per time
    // step, not once per ADMM iteration.
    // source is the physical g^{n+1}; physical_dt multiplies it, whereas
    // the constructor step length is theta=M*physical_dt.
    void prepare_time_step(const CellField& u_previous, const CellField* source = nullptr,
                           double physical_dt = 0.0) {
        if (source && (!std::isfinite(physical_dt) || physical_dt <= 0.0)) {
            throw std::invalid_argument("FFTSolver: the source needs a positive physical step.");
        }
        time_step_prepared = false;
        prepare_work_buffers();
        load_real_field(u_previous);
        transform_in_place(false);
        previous_zero_frequency = frequency[0];
        long double absolute_sum = 0.0L;
        int invalid_coefficient = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(worker_count) if (worker_count > 1) schedule(static)          \
    reduction(+ : absolute_sum) reduction(| : invalid_coefficient)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            base_solution_hat[index] = base_factor[index] * frequency[index];
            invalid_coefficient |= !is_finite_complex(base_solution_hat[index]);
            absolute_sum += static_cast<long double>(std::abs(base_solution_hat[index]));
        }
        if (invalid_coefficient || !std::isfinite(absolute_sum)) {
            throw std::overflow_error("FFTSolver: the frozen Fourier base is not finite.");
        }
        if (source) {
            load_real_field(*source);
            transform_in_place(false);
            previous_zero_frequency += physical_dt * frequency[0];
#ifdef _OPENMP
#pragma omp parallel for num_threads(worker_count) if (worker_count > 1) schedule(static)          \
    reduction(+ : absolute_sum) reduction(| : invalid_coefficient)
#endif
            for (std::size_t index = 0; index < cell_count; ++index) {
                const Complex source_term =
                    physical_dt * inverse_denominator[index] * frequency[index];
                base_solution_hat[index] += source_term;
                absolute_sum += static_cast<long double>(std::abs(source_term));
                invalid_coefficient |= !is_finite_complex(base_solution_hat[index]);
            }
            if (invalid_coefficient || !std::isfinite(absolute_sum) ||
                !is_finite_complex(previous_zero_frequency)) {
                throw std::overflow_error("FFTSolver: the source Fourier base is not finite.");
            }
        }
        base_absolute_sum = absolute_sum;
        time_step_prepared = true;
    }

    // Solve
    //   (I_h + tau*epsilon^2*K_h^2 + tau*rho*K_h) u
    //       = (I_h + tau*explicit_slope_coefficient*K_h) u_previous
    //         + tau*adjoint_correction,
    // where adjoint_correction = Bstar_h(rho*v_new - lam).
    void solve(const CellField& adjoint_correction, CellField& u) {
        solve_scaled(adjoint_correction, u, [](std::size_t) { return 1.0; });
    }

    // Rescale the entire modal solution for a sweep-dependent diagonal.
    template<class Scale>
    void solve_scaled(const CellField& adjoint_correction, CellField& u, Scale scale) {
        if (!time_step_prepared) {
            throw std::logic_error("FFTSolver: call prepare_time_step before solving "
                                   "an ADMM subproblem.");
        }

        prepare_work_buffers();
        load_real_field(adjoint_correction);
        transform_in_place(false);
        long double correction_absolute_sum = 0.0L;
        int invalid_coefficient = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(worker_count) if (worker_count > 1) schedule(static)          \
    reduction(+ : correction_absolute_sum) reduction(| : invalid_coefficient)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            const Complex correction_term = correction_factor[index] * frequency[index];
            frequency[index] = scale(index) * (base_solution_hat[index] + correction_term);
            invalid_coefficient |= !is_finite_complex(frequency[index]);
            correction_absolute_sum += static_cast<long double>(std::abs(correction_term));
        }
        if (invalid_coefficient || !std::isfinite(correction_absolute_sum)) {
            throw std::overflow_error("FFTSolver: a Fourier solution coefficient is not finite.");
        }

        // The FFT is unnormalized in the forward direction, so this is the
        // previous sum of heights, not the previous mean itself.
        frequency[0] = previous_zero_frequency;
        transform_in_place(true);
        const long double arithmetic_scale =
            (base_absolute_sum + correction_absolute_sum) * inverse_cell_count;
        copy_real_if_roundoff_small(arithmetic_scale, u);
    }

    CellField solve(const CellField& adjoint_correction) {
        CellField u(cell_count);
        solve(adjoint_correction, u);
        return u;
    }

    // Apply the inverse of the constructor's constant-coefficient operator
    // directly to rhs. Unlike solve(), this includes neither a frozen base
    // nor an additional tau factor and does not overwrite the zero mode.
    // PSD constructs this operator with rho=1 to obtain its search metric.
    void apply_inverse(const CellField& rhs, CellField& result) {
        prepare_work_buffers();
        load_real_field(rhs);
        transform_in_place(false);
        long double absolute_sum = 0.0L;
        int invalid_coefficient = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(worker_count) if (worker_count > 1) schedule(static)          \
    reduction(+ : absolute_sum) reduction(| : invalid_coefficient)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            frequency[index] *= inverse_denominator[index];
            invalid_coefficient |= !is_finite_complex(frequency[index]);
            absolute_sum += static_cast<long double>(std::abs(frequency[index]));
        }
        if (invalid_coefficient || !std::isfinite(absolute_sum)) {
            throw std::overflow_error("FFTSolver: inverse application is not finite.");
        }
        transform_in_place(true);
        copy_real_if_roundoff_small(absolute_sum * inverse_cell_count, result);
    }

    // Reuse the same plans and work buffers for the E6 reconstruction
    // (I_h + coefficient*K_h)u=rhs. Does not change the frozen ADMM base.
    void solve_shifted_laplacian(const CellField& rhs, double coefficient, CellField& u) {
        if (!std::isfinite(coefficient) || coefficient < 0.0) {
            throw std::invalid_argument("FFTSolver: shifted coefficient must be nonnegative.");
        }
        prepare_work_buffers();
        load_real_field(rhs);
        transform_in_place(false);
        long double absolute_sum = 0.0L;
        int invalid_coefficient = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(worker_count) if (worker_count > 1) schedule(static)          \
    reduction(+ : absolute_sum) reduction(| : invalid_coefficient)
#endif
        for (std::size_t index = 0; index < cell_count; ++index) {
            const double denominator = 1.0 + coefficient * laplacian_symbol[index];
            if (!std::isfinite(denominator))
                invalid_coefficient = 1;
            frequency[index] /= denominator;
            invalid_coefficient |= !is_finite_complex(frequency[index]);
            absolute_sum += static_cast<long double>(std::abs(frequency[index]));
        }
        if (invalid_coefficient || !std::isfinite(absolute_sum)) {
            throw std::overflow_error("FFTSolver: shifted inverse is not finite.");
        }
        transform_in_place(true);
        copy_real_if_roundoff_small(absolute_sum * inverse_cell_count, u);
    }

    // Number of actual three-dimensional transforms entered, forward or inverse.
    // The one-dimensional radix/Bluestein work inside a transform is not
    // counted separately. No assumed transforms-per-iteration estimate is used.
    std::uint64_t fft_count() const noexcept {
        return transform_count;
    }

  private:
    using Complex = std::complex<double>;
    using FourierField = std::vector<Complex>;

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
        void transform(Complex* values, bool inverse) const noexcept {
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

        void transform(Complex* values, bool inverse, Complex* workspace) const noexcept {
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

        void forward_bluestein(Complex* values, Complex* workspace) const noexcept {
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

    static bool is_finite_complex(const Complex& value) noexcept {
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
            ThreadBuffers& buffers = thread_buffers[static_cast<std::size_t>(worker)];
            if (buffers.line.size() < line_length)
                buffers.line.resize(line_length);
            if (buffers.workspace.size() < workspace_length) {
                buffers.workspace.resize(workspace_length);
            }
        }
        worker_count = requested_workers;
    }

    void load_real_field(const CellField& input) {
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
            ThreadBuffers& buffers =
                thread_buffers[static_cast<std::size_t>(current_thread_index())];
            Complex* line = buffers.line.data();
            Complex* workspace = buffers.workspace.data();
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
            for (std::size_t i = 0; i < nx; ++i) {
                for (std::size_t j = 0; j < ny; ++j) {
                    const std::size_t start = (i * ny + j) * nz;
                    Complex* contiguous_line = frequency.data() + start;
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

    void copy_real_if_roundoff_small(long double arithmetic_scale, CellField& u) const {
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

    std::size_t nx;
    std::size_t ny;
    std::size_t nz;
    std::size_t cell_count;
    FourierPlan plan_x;
    FourierPlan plan_y;
    FourierPlan plan_z;
    std::vector<double> base_factor;
    std::vector<double> correction_factor;
    std::vector<double> inverse_denominator;
    std::vector<double> laplacian_symbol;
    FourierField base_solution_hat;
    FourierField frequency;
    Complex previous_zero_frequency;
    long double base_absolute_sum;
    long double inverse_cell_count;
    long double imaginary_roundoff_factor;
    int worker_count;
    std::vector<ThreadBuffers> thread_buffers;
    bool time_step_prepared;
    std::uint64_t transform_count = 0;
};

} // namespace mbe

#endif // MBE_3D_FFT_SOLVER_H
