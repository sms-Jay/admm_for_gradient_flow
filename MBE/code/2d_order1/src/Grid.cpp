#include "Grid.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mbe {

Grid::Grid(int nx, int ny, double lx, double ly, bool rectangular_cells)
    : nx(nx), ny(ny), lx(lx), ly(ly), h(0.0), h2(0.0), inv_h(0.0), inv_h2(0.0), scaled_inv_h(0.0),
      cell_count(0) {
    if (nx <= 0 || ny <= 0) {
        throw std::invalid_argument("Grid: Nx and Ny must be positive.");
    }
    if (!std::isfinite(lx) || !std::isfinite(ly) || lx <= 0.0 || ly <= 0.0) {
        throw std::invalid_argument("Grid: Lx and Ly must be finite and positive.");
    }
    const std::size_t size_x = static_cast<std::size_t>(nx);
    const std::size_t size_y = static_cast<std::size_t>(ny);
    if (size_x > std::numeric_limits<std::size_t>::max() / size_y) {
        throw std::length_error("Grid: Nx*Ny exceeds the index range.");
    }

    h = lx / nx;
    const double spacing_y = ly / ny;
    const double tolerance = 32.0 * std::numeric_limits<double>::epsilon() * std::max(h, spacing_y);
    if (!rectangular_cells && std::abs(h - spacing_y) > tolerance) {
        throw std::invalid_argument("Grid: equal spacing requires Lx/Nx = Ly/Ny.");
    }
    cell_count = size_x * size_y;
    hy = spacing_y;
    h2 = h * hy;
    inv_h = 1.0 / h;
    inv_h2 = inv_h * inv_h;
    scaled_inv_h = inv_h / std::sqrt(2.0);
    inv_hy = 1.0 / hy;
    inv_hy2 = inv_hy * inv_hy;
    scaled_inv_hy = inv_hy / std::sqrt(2.0);

    // Cache periodic neighbors once. Stencil kernels only use valid offsets;
    // the public idx_* functions retain wrapping for arbitrary caller indices.
    row_start.resize(size_x);
    row_left.resize(size_x);
    row_right.resize(size_x);
    column_down.resize(size_y);
    column_up.resize(size_y);
    for (int i = 0; i < nx; ++i) {
        row_start[i] = static_cast<std::size_t>(i) * size_y;
        row_left[i] = static_cast<std::size_t>(i == 0 ? nx - 1 : i - 1) * size_y;
        row_right[i] = static_cast<std::size_t>(i + 1 == nx ? 0 : i + 1) * size_y;
    }
    for (int j = 0; j < ny; ++j) {
        column_down[j] = static_cast<std::size_t>(j == 0 ? ny - 1 : j - 1);
        column_up[j] = static_cast<std::size_t>(j + 1 == ny ? 0 : j + 1);
    }
}

int Grid::wrap_index(int index, int count) noexcept {
    const int wrapped = index % count;
    return wrapped < 0 ? wrapped + count : wrapped;
}

std::size_t Grid::periodic_index(int i, int j) const noexcept {
    return static_cast<std::size_t>(wrap_index(i, nx)) * static_cast<std::size_t>(ny) +
           static_cast<std::size_t>(wrap_index(j, ny));
}

std::size_t Grid::idx_center(int i, int j) const noexcept {
    return periodic_index(i, j);
}

std::size_t Grid::idx_x_face(int i, int j) const noexcept {
    return periodic_index(i, j);
}

std::size_t Grid::idx_y_face(int i, int j) const noexcept {
    return periodic_index(i, j);
}

double Grid::x_center(int i) const noexcept {
    return (static_cast<double>(i) + 0.5) * h;
}

double Grid::y_center(int j) const noexcept {
    return (static_cast<double>(j) + 0.5) * hy;
}

double Grid::x_face(int i) const noexcept {
    return static_cast<double>(i) * h;
}

double Grid::y_face(int j) const noexcept {
    return static_cast<double>(j) * hy;
}

CellField Grid::make_cell_field(double value) const {
    return CellField(cell_count, value);
}

FaceField Grid::make_face_field(double value) const {
    return FaceField{CellField(cell_count, value), CellField(cell_count, value)};
}

LiftedField Grid::make_lifted_field(double value) const {
    return LiftedField{CellField(cell_count, value),
                       CellField(cell_count, value),
                       CellField(cell_count, value),
                       CellField(cell_count, value)};
}

void Grid::require_cell_field(const CellField& field) const {
    if (field.size() != cell_count) {
        throw std::invalid_argument("Grid: a cell field must contain Nx*Ny values.");
    }
}

void Grid::require_face_field(const FaceField& field) const {
    if (field.x.size() != cell_count || field.y.size() != cell_count) {
        throw std::invalid_argument("Grid: each face component must contain Nx*Ny values.");
    }
}

void Grid::require_lifted_field(const LiftedField& field) const {
    if (field.x_plus.size() != cell_count || field.x_minus.size() != cell_count ||
        field.y_plus.size() != cell_count || field.y_minus.size() != cell_count) {
        throw std::invalid_argument("Grid: each lifted component must contain Nx*Ny values.");
    }
}

CellField Grid::Dxp_h(const CellField& u) const {
    require_cell_field(u);
    CellField difference(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t center = row_start[i] + j;
            difference[center] = (u[row_right[i] + j] - u[center]) * inv_h;
        }
    }
    return difference;
}

CellField Grid::Dxm_h(const CellField& u) const {
    require_cell_field(u);
    CellField difference(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t center = row_start[i] + j;
            difference[center] = (u[center] - u[row_left[i] + j]) * inv_h;
        }
    }
    return difference;
}

CellField Grid::Dyp_h(const CellField& u) const {
    require_cell_field(u);
    CellField difference(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = row_start[i];
            const std::size_t center = row + j;
            difference[center] = (u[row + column_up[j]] - u[center]) * inv_hy;
        }
    }
    return difference;
}

CellField Grid::Dym_h(const CellField& u) const {
    require_cell_field(u);
    CellField difference(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = row_start[i];
            const std::size_t center = row + j;
            difference[center] = (u[center] - u[row + column_down[j]]) * inv_hy;
        }
    }
    return difference;
}

void Grid::apply_K_stencil(const CellField& u, CellField& result, double coefficient) const {
    require_cell_field(u);
    if (&u == &result) {
        throw std::invalid_argument("Grid: a Laplace stencil requires distinct input and output.");
    }
    result.resize(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = row_start[i];
            const std::size_t center = row + j;
            const double value = u[center];
            // Direct negative five-point stencil; coefficient=-1/h^2 also
            // supplies the positive Laplacian without a separate negation pass.
            const double x = (value - u[row_right[i] + j]) + (value - u[row_left[i] + j]);
            const double y = (value - u[row + column_up[j]]) + (value - u[row + column_down[j]]);
            result[center] = x * coefficient + y * (coefficient / inv_h2) * inv_hy2;
        }
    }
}

CellField Grid::K_h(const CellField& u) const {
    CellField result;
    K_h(u, result);
    return result;
}

void Grid::K_h(const CellField& u, CellField& result) const {
    apply_K_stencil(u, result, inv_h2);
}

LiftedField Grid::B_h(const CellField& u) const {
    LiftedField result;
    B_h(u, result);
    return result;
}

void Grid::B_h(const CellField& u, LiftedField& result) const {
    require_cell_field(u);
    if (&u == &result.x_plus || &u == &result.x_minus || &u == &result.y_plus ||
        &u == &result.y_minus) {
        throw std::invalid_argument("Grid: B_h requires distinct input and output arrays.");
    }
    result.x_plus.resize(cell_count);
    result.x_minus.resize(cell_count);
    result.y_plus.resize(cell_count);
    result.y_minus.resize(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = row_start[i];
            const std::size_t center = row + j;
            const double value = u[center];
            result.x_plus[center] = (u[row_right[i] + j] - value) * scaled_inv_h;
            result.x_minus[center] = (value - u[row_left[i] + j]) * scaled_inv_h;
            result.y_plus[center] = (u[row + column_up[j]] - value) * scaled_inv_hy;
            result.y_minus[center] = (value - u[row + column_down[j]]) * scaled_inv_hy;
        }
    }
}

CellField Grid::Bstar_h(const LiftedField& v) const {
    CellField result;
    Bstar_h(v, result);
    return result;
}

void Grid::Bstar_h(const LiftedField& v, CellField& result) const {
    require_lifted_field(v);
    if (&result == &v.x_plus || &result == &v.x_minus || &result == &v.y_plus ||
        &result == &v.y_minus) {
        throw std::invalid_argument("Grid: Bstar_h requires distinct input and output arrays.");
    }
    result.resize(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = row_start[i];
            const std::size_t center = row + j;
            // Bstar_h is the NEGATIVE lifted divergence.
            result[center] = -scaled_inv_h * (v.x_plus[center] - v.x_plus[row_left[i] + j] +
                                              v.x_minus[row_right[i] + j] - v.x_minus[center]) -
                             scaled_inv_hy * (v.y_plus[center] - v.y_plus[row + column_down[j]] +
                                              v.y_minus[row + column_up[j]] - v.y_minus[center]);
        }
    }
}

FaceField Grid::compute_gradient(const CellField& u_center) const {
    require_cell_field(u_center);
    FaceField gradient{CellField(cell_count), CellField(cell_count)};
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = row_start[i];
            const std::size_t center = row + j;
            gradient.x[center] = (u_center[center] - u_center[row_left[i] + j]) * inv_h;
            gradient.y[center] = (u_center[center] - u_center[row + column_down[j]]) * inv_hy;
        }
    }
    return gradient;
}

void Grid::apply_divergence_stencil(const FaceField& v,
                                    CellField& result,
                                    double coefficient) const {
    require_face_field(v);
    if (&result == &v.x || &result == &v.y) {
        throw std::invalid_argument("Grid: divergence requires distinct input and output arrays.");
    }
    result.resize(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if (threads > 1) num_threads(threads)
#endif
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = row_start[i];
            const std::size_t center = row + j;
            result[center] =
                (v.x[row_right[i] + j] - v.x[center]) * coefficient +
                (v.y[row + column_up[j]] - v.y[center]) * (coefficient / inv_h) * inv_hy;
        }
    }
}

CellField Grid::compute_divergence(const FaceField& v_face) const {
    CellField result;
    apply_divergence_stencil(v_face, result, inv_h);
    return result;
}

CellField Grid::compute_negative_divergence(const FaceField& v_face) const {
    CellField result;
    apply_divergence_stencil(v_face, result, -inv_h);
    return result;
}

CellField Grid::compute_laplacian(const CellField& u_center) const {
    CellField result;
    apply_K_stencil(u_center, result, -inv_h2);
    return result;
}

CellField Grid::compute_negative_laplacian(const CellField& u_center) const {
    return K_h(u_center);
}

double Grid::cell_inner_product(const CellField& a, const CellField& b) const {
    require_cell_field(a);
    require_cell_field(b);
    double sum = 0.0;
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads) reduction(+ : sum)
#endif
    for (std::size_t index = 0; index < cell_count; ++index) {
        sum += a[index] * b[index];
    }
    return h2 * sum;
}

double Grid::face_inner_product(const FaceField& a, const FaceField& b) const {
    require_face_field(a);
    require_face_field(b);
    double sum = 0.0;
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads) reduction(+ : sum)
#endif
    for (std::size_t index = 0; index < cell_count; ++index) {
        sum += a.x[index] * b.x[index] + a.y[index] * b.y[index];
    }
    return h2 * sum;
}

double Grid::lifted_inner_product(const LiftedField& a, const LiftedField& b) const {
    require_lifted_field(a);
    require_lifted_field(b);
    double sum = 0.0;
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads) reduction(+ : sum)
#endif
    for (std::size_t index = 0; index < cell_count; ++index) {
        sum += a.x_plus[index] * b.x_plus[index] + a.x_minus[index] * b.x_minus[index] +
               a.y_plus[index] * b.y_plus[index] + a.y_minus[index] * b.y_minus[index];
    }
    return h2 * sum;
}

double Grid::cell_l2_norm(const CellField& u_center) const {
    return std::sqrt(cell_inner_product(u_center, u_center));
}

double Grid::face_l2_norm(const FaceField& v_face) const {
    return std::sqrt(face_inner_product(v_face, v_face));
}

double Grid::lifted_l2_norm(const LiftedField& v) const {
    return std::sqrt(lifted_inner_product(v, v));
}

double Grid::cell_sum(const CellField& u_center) const {
    require_cell_field(u_center);
    double sum = 0.0;
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (threads > 1) num_threads(threads) reduction(+ : sum)
#endif
    for (std::size_t index = 0; index < cell_count; ++index) {
        sum += u_center[index];
    }
    return sum;
}

double Grid::cell_integral(const CellField& u_center) const {
    return h2 * cell_sum(u_center);
}

double Grid::cell_mean(const CellField& u_center) const {
    return cell_sum(u_center) / static_cast<double>(cell_count);
}

} // namespace mbe
