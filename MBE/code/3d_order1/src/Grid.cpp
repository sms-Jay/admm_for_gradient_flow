#include "Grid.h"
#include "Parallel.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mbe {

Grid::Grid(int nx, int ny, int nz, double lx, double ly, double lz)
    : nx(nx), ny(ny), nz(nz), lx(lx), ly(ly), lz(lz), h(0), h2(0), h3(0), inv_h(0), inv_h2(0),
      scaled_inv_h(0), cell_count(0) {
    if (nx <= 0 || ny <= 0 || nz <= 0)
        throw std::invalid_argument("Grid: Nx, Ny and Nz must be positive.");
    if (!std::isfinite(lx) || !std::isfinite(ly) || !std::isfinite(lz) || lx <= 0 || ly <= 0 ||
        lz <= 0)
        throw std::invalid_argument("Grid: all domain lengths must be finite and positive.");
    const auto size_x = static_cast<std::size_t>(nx);
    const auto size_y = static_cast<std::size_t>(ny);
    const auto size_z = static_cast<std::size_t>(nz);
    const auto largest = std::numeric_limits<std::size_t>::max();
    if (size_x > largest / size_y || size_x * size_y > largest / size_z)
        throw std::length_error("Grid: Nx*Ny*Nz exceeds the index range.");
    cell_count = size_x * size_y * size_z;
    h = lx / nx;
    const double spacing_y = ly / ny, spacing_z = lz / nz;
    const double tolerance =
        32 * std::numeric_limits<double>::epsilon() * std::max({h, spacing_y, spacing_z});
    if (std::abs(h - spacing_y) > tolerance || std::abs(h - spacing_z) > tolerance)
        throw std::invalid_argument("Grid: equal spacing requires Lx/Nx=Ly/Ny=Lz/Nz.");
    h2 = h * h;
    h3 = h2 * h;
    inv_h = 1 / h;
    inv_h2 = inv_h * inv_h;
    scaled_inv_h = inv_h / std::sqrt(2.0);
    if (!std::isfinite(h3) || h3 <= 0 || !std::isfinite(inv_h2))
        throw std::invalid_argument("Grid: spacing or cell volume is outside the numeric range.");
    plane_start.resize(size_x);
    plane_left.resize(size_x);
    plane_right.resize(size_x);
    row_start.resize(size_y);
    row_down.resize(size_y);
    row_up.resize(size_y);
    column_back.resize(size_z);
    column_front.resize(size_z);
    const auto plane_size = size_y * size_z;
    for (int i = 0; i < nx; ++i) {
        plane_start[i] = static_cast<std::size_t>(i) * plane_size;
        plane_left[i] = static_cast<std::size_t>(i == 0 ? nx - 1 : i - 1) * plane_size;
        plane_right[i] = static_cast<std::size_t>(i + 1 == nx ? 0 : i + 1) * plane_size;
    }
    for (int j = 0; j < ny; ++j) {
        row_start[j] = static_cast<std::size_t>(j) * size_z;
        row_down[j] = static_cast<std::size_t>(j == 0 ? ny - 1 : j - 1) * size_z;
        row_up[j] = static_cast<std::size_t>(j + 1 == ny ? 0 : j + 1) * size_z;
    }
    for (int k = 0; k < nz; ++k) {
        column_back[k] = static_cast<std::size_t>(k == 0 ? nz - 1 : k - 1);
        column_front[k] = static_cast<std::size_t>(k + 1 == nz ? 0 : k + 1);
    }
}

int Grid::wrap_index(int index, int count) noexcept {
    const int wrapped = index % count;
    return wrapped < 0 ? wrapped + count : wrapped;
}

std::size_t Grid::periodic_index(int i, int j, int k) const noexcept {
    return (static_cast<std::size_t>(wrap_index(i, nx)) * static_cast<std::size_t>(ny) +
            static_cast<std::size_t>(wrap_index(j, ny))) *
               static_cast<std::size_t>(nz) +
           static_cast<std::size_t>(wrap_index(k, nz));
}

std::size_t Grid::idx_center(int i, int j, int k) const noexcept {
    return periodic_index(i, j, k);
}
std::size_t Grid::idx_x_face(int i, int j, int k) const noexcept {
    return periodic_index(i, j, k);
}
std::size_t Grid::idx_y_face(int i, int j, int k) const noexcept {
    return periodic_index(i, j, k);
}
std::size_t Grid::idx_z_face(int i, int j, int k) const noexcept {
    return periodic_index(i, j, k);
}
double Grid::x_center(int i) const noexcept {
    return (i + 0.5) * h;
}
double Grid::y_center(int j) const noexcept {
    return (j + 0.5) * h;
}
double Grid::z_center(int k) const noexcept {
    return (k + 0.5) * h;
}
double Grid::x_face(int i) const noexcept {
    return i * h;
}
double Grid::y_face(int j) const noexcept {
    return j * h;
}
double Grid::z_face(int k) const noexcept {
    return k * h;
}

CellField Grid::make_cell_field(double value) const {
    return CellField(cell_count, value);
}
FaceField Grid::make_face_field(double value) const {
    return {CellField(cell_count, value), CellField(cell_count, value),
            CellField(cell_count, value)};
}
LiftedField Grid::make_lifted_field(double value) const {
    return {CellField(cell_count, value), CellField(cell_count, value),
            CellField(cell_count, value), CellField(cell_count, value),
            CellField(cell_count, value), CellField(cell_count, value)};
}

void Grid::require_cell_field(const CellField& field) const {
    if (field.size() != cell_count)
        throw std::invalid_argument("Grid: a cell field must contain Nx*Ny*Nz values.");
}
void Grid::require_face_field(const FaceField& field) const {
    require_cell_field(field.x);
    require_cell_field(field.y);
    require_cell_field(field.z);
}
void Grid::require_lifted_field(const LiftedField& field) const {
    for (std::size_t component = 0; component < 6; ++component)
        require_cell_field(field[component]);
}

CellField Grid::difference(const CellField& u, int axis, bool forward) const {
    require_cell_field(u);
    CellField result(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                const auto center = plane_start[i] + row_start[j] + static_cast<std::size_t>(k);
                std::size_t neighbor;
                if (axis == 0)
                    neighbor = (forward ? plane_right[i] : plane_left[i]) + row_start[j] + k;
                else if (axis == 1)
                    neighbor = plane_start[i] + (forward ? row_up[j] : row_down[j]) + k;
                else
                    neighbor = plane_start[i] + row_start[j] +
                               (forward ? column_front[k] : column_back[k]);
                result[center] =
                    (forward ? u[neighbor] - u[center] : u[center] - u[neighbor]) * inv_h;
            }
    return result;
}
CellField Grid::Dxp_h(const CellField& u) const {
    return difference(u, 0, true);
}
CellField Grid::Dxm_h(const CellField& u) const {
    return difference(u, 0, false);
}
CellField Grid::Dyp_h(const CellField& u) const {
    return difference(u, 1, true);
}
CellField Grid::Dym_h(const CellField& u) const {
    return difference(u, 1, false);
}
CellField Grid::Dzp_h(const CellField& u) const {
    return difference(u, 2, true);
}
CellField Grid::Dzm_h(const CellField& u) const {
    return difference(u, 2, false);
}

void Grid::apply_K_stencil(const CellField& u, CellField& result, double coefficient) const {
    require_cell_field(u);
    if (&u == &result)
        throw std::invalid_argument("Grid: Laplacian input and output must differ.");
    result.resize(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                const auto row = plane_start[i] + row_start[j];
                const auto center = row + static_cast<std::size_t>(k);
                const double value = u[center];
                result[center] =
                    ((value - u[plane_right[i] + row_start[j] + k]) +
                     (value - u[plane_left[i] + row_start[j] + k]) +
                     (value - u[plane_start[i] + row_up[j] + k]) +
                     (value - u[plane_start[i] + row_down[j] + k]) +
                     (value - u[row + column_front[k]]) + (value - u[row + column_back[k]])) *
                    coefficient;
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
    for (std::size_t component = 0; component < 6; ++component) {
        if (&u == &result[component])
            throw std::invalid_argument("Grid: B_h input must not alias an output component.");
    }
    for (std::size_t component = 0; component < 6; ++component)
        result[component].resize(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                const auto row = plane_start[i] + row_start[j];
                const auto center = row + static_cast<std::size_t>(k);
                const double value = u[center];
                result.x_plus[center] =
                    (u[plane_right[i] + row_start[j] + k] - value) * scaled_inv_h;
                result.x_minus[center] =
                    (value - u[plane_left[i] + row_start[j] + k]) * scaled_inv_h;
                result.y_plus[center] = (u[plane_start[i] + row_up[j] + k] - value) * scaled_inv_h;
                result.y_minus[center] =
                    (value - u[plane_start[i] + row_down[j] + k]) * scaled_inv_h;
                result.z_plus[center] = (u[row + column_front[k]] - value) * scaled_inv_h;
                result.z_minus[center] = (value - u[row + column_back[k]]) * scaled_inv_h;
            }
}
CellField Grid::Bstar_h(const LiftedField& v) const {
    CellField result;
    Bstar_h(v, result);
    return result;
}
void Grid::Bstar_h(const LiftedField& v, CellField& result) const {
    require_lifted_field(v);
    for (std::size_t component = 0; component < 6; ++component)
        if (&result == &v[component])
            throw std::invalid_argument("Grid: Bstar_h output must not alias an input component.");
    result.resize(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                const auto row = plane_start[i] + row_start[j];
                const auto center = row + static_cast<std::size_t>(k);
                result[center] = -scaled_inv_h *
                                 (v.x_plus[center] - v.x_plus[plane_left[i] + row_start[j] + k] +
                                  v.x_minus[plane_right[i] + row_start[j] + k] - v.x_minus[center] +
                                  v.y_plus[center] - v.y_plus[plane_start[i] + row_down[j] + k] +
                                  v.y_minus[plane_start[i] + row_up[j] + k] - v.y_minus[center] +
                                  v.z_plus[center] - v.z_plus[row + column_back[k]] +
                                  v.z_minus[row + column_front[k]] - v.z_minus[center]);
            }
}

FaceField Grid::compute_gradient(const CellField& u) const {
    require_cell_field(u);
    FaceField result = make_face_field();
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                const auto row = plane_start[i] + row_start[j];
                const auto center = row + static_cast<std::size_t>(k);
                result.x[center] = (u[center] - u[plane_left[i] + row_start[j] + k]) * inv_h;
                result.y[center] = (u[center] - u[plane_start[i] + row_down[j] + k]) * inv_h;
                result.z[center] = (u[center] - u[row + column_back[k]]) * inv_h;
            }
    return result;
}
void Grid::apply_divergence_stencil(const FaceField& v, CellField& result,
                                    double coefficient) const {
    require_face_field(v);
    if (&result == &v.x || &result == &v.y || &result == &v.z)
        throw std::invalid_argument("Grid: divergence output must not alias an input component.");
    result.resize(cell_count);
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(static) num_threads(threads) if (threads > 1)
#endif
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                const auto row = plane_start[i] + row_start[j];
                const auto center = row + static_cast<std::size_t>(k);
                result[center] = ((v.x[plane_right[i] + row_start[j] + k] - v.x[center]) +
                                  (v.y[plane_start[i] + row_up[j] + k] - v.y[center]) +
                                  (v.z[row + column_front[k]] - v.z[center])) *
                                 coefficient;
            }
}
CellField Grid::compute_divergence(const FaceField& v) const {
    CellField result;
    apply_divergence_stencil(v, result, inv_h);
    return result;
}
CellField Grid::compute_negative_divergence(const FaceField& v) const {
    CellField result;
    apply_divergence_stencil(v, result, -inv_h);
    return result;
}
CellField Grid::compute_laplacian(const CellField& u) const {
    CellField result;
    apply_K_stencil(u, result, -inv_h2);
    return result;
}
CellField Grid::compute_negative_laplacian(const CellField& u) const {
    return K_h(u);
}

double Grid::cell_inner_product(const CellField& a, const CellField& b) const {
    require_cell_field(a);
    require_cell_field(b);
    long double sum = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : sum)
#endif
    for (std::size_t i = 0; i < cell_count; ++i)
        sum += static_cast<long double>(a[i]) * b[i];
    return static_cast<double>(h3 * sum);
}
double Grid::face_inner_product(const FaceField& a, const FaceField& b) const {
    require_face_field(a);
    require_face_field(b);
    long double sum = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : sum)
#endif
    for (std::size_t i = 0; i < cell_count; ++i)
        sum += static_cast<long double>(a.x[i]) * b.x[i] +
               static_cast<long double>(a.y[i]) * b.y[i] +
               static_cast<long double>(a.z[i]) * b.z[i];
    return static_cast<double>(h3 * sum);
}
double Grid::lifted_inner_product(const LiftedField& a, const LiftedField& b) const {
    require_lifted_field(a);
    require_lifted_field(b);
    long double sum = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : sum)
#endif
    for (std::size_t i = 0; i < cell_count; ++i)
        for (std::size_t component = 0; component < 6; ++component)
            sum += static_cast<long double>(a[component][i]) * b[component][i];
    return static_cast<double>(h3 * sum);
}
double Grid::cell_l2_norm(const CellField& u) const {
    return std::sqrt(cell_inner_product(u, u));
}
double Grid::face_l2_norm(const FaceField& v) const {
    return std::sqrt(face_inner_product(v, v));
}
double Grid::lifted_l2_norm(const LiftedField& v) const {
    return std::sqrt(lifted_inner_product(v, v));
}
double Grid::cell_sum(const CellField& u) const {
    require_cell_field(u);
    long double sum = 0;
    [[maybe_unused]] const int threads = parallel_thread_count(cell_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1) reduction(+ : sum)
#endif
    for (std::size_t i = 0; i < cell_count; ++i)
        sum += u[i];
    return static_cast<double>(sum);
}
double Grid::cell_integral(const CellField& u) const {
    return h3 * cell_sum(u);
}
double Grid::cell_mean(const CellField& u) const {
    return cell_sum(u) / static_cast<double>(cell_count);
}

} // namespace mbe
