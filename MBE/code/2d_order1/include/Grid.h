#ifndef MBE_2D_GRID_H
#define MBE_2D_GRID_H

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace mbe {

// C_h: cell-centered scalar fields, including u, Delta_h u and div_h v.
using CellField = std::vector<double>;

// E_h = E_h^x x E_h^y. The two components are stored at different locations.
struct FaceField {
    std::vector<double> x;
    std::vector<double> y;
};

// Four independent values per cell, ordered x_plus, x_minus, y_plus, y_minus.
// These are lifted variables, not four arrays sharing the physical face values.
struct LiftedField {
    CellField x_plus;
    CellField x_minus;
    CellField y_plus;
    CellField y_minus;

    CellField& operator[](std::size_t component) {
        switch (component) {
        case 0:
            return x_plus;
        case 1:
            return x_minus;
        case 2:
            return y_plus;
        case 3:
            return y_minus;
        default:
            throw std::out_of_range("LiftedField: component must be 0, 1, 2 or 3.");
        }
    }
    const CellField& operator[](std::size_t component) const {
        switch (component) {
        case 0:
            return x_plus;
        case 1:
            return x_minus;
        case 2:
            return y_plus;
        case 3:
            return y_minus;
        default:
            throw std::out_of_range("LiftedField: component must be 0, 1, 2 or 3.");
        }
    }
};

// Periodic CCFD grid on (0, Lx) x (0, Ly), with h = Lx/Nx = Ly/Ny.
// Both directions use the same spacing; Nx and Ny need not be equal.
//
// For 0 <= i < Nx, 0 <= j < Ny:
//   C_h   : ((i + 1/2) h, (j + 1/2) h), u and scalar operator results;
//   E_h^x : (i h,         (j + 1/2) h), x component of grad_h u or v;
//   E_h^y : ((i + 1/2) h, j h),         y component of grad_h u or v.
//
// Each space stores Nx*Ny independent values in the order i*Ny + j.
// The periodic faces at x=Lx and y=Ly share storage with x=0 and y=0.
// No duplicate boundary values or ghost cells need to be synchronized.
class Grid {
  public:
    // Existing callers retain the equal-spacing check. The experiment engine
    // opts into rectangular cells and uses the directional spacing accessors.
    Grid(int nx, int ny, double lx, double ly, bool rectangular_cells = false);

    int get_nx() const noexcept {
        return nx;
    }
    int get_ny() const noexcept {
        return ny;
    }
    double get_lx() const noexcept {
        return lx;
    }
    double get_ly() const noexcept {
        return ly;
    }
    double get_h() const noexcept {
        return h;
    }
    double get_hx() const noexcept { return h; }
    double get_hy() const noexcept { return hy; }
    // Historical name; the quadrature weight is hx*hy.
    double get_h2() const noexcept {
        return h2;
    }
    double get_cell_area() const noexcept {
        return h2;
    }
    std::size_t get_cell_count() const noexcept {
        return cell_count;
    }

    // All indices, including negative indices, are wrapped periodically.
    std::size_t idx_center(int i, int j) const noexcept;
    std::size_t idx_x_face(int i, int j) const noexcept;
    std::size_t idx_y_face(int i, int j) const noexcept;

    // Physical coordinates are not wrapped: x_face(get_nx()) equals Lx.
    double x_center(int i) const noexcept;
    double y_center(int j) const noexcept;
    double x_face(int i) const noexcept;
    double y_face(int j) const noexcept;

    CellField make_cell_field(double value = 0.0) const;
    FaceField make_face_field(double value = 0.0) const;
    LiftedField make_lifted_field(double value = 0.0) const;

    // Forward/backward differences, all pointing in the positive coordinate
    // direction. In particular, Dxm_h is not an outward normal derivative.
    CellField Dxp_h(const CellField& u) const;
    CellField Dxm_h(const CellField& u) const;
    CellField Dyp_h(const CellField& u) const;
    CellField Dym_h(const CellField& u) const;

    // K_h = -Delta_h: the positive semidefinite negative Laplacian.
    // Output overloads for K_h, B_h and Bstar_h reuse resized buffers. Their
    // outputs must not alias any input component; such calls throw before
    // entering the parallel stencil kernel.
    CellField K_h(const CellField& u) const;
    void K_h(const CellField& u, CellField& result) const;

    // B_h u = (Dxp_h u, Dxm_h u, Dyp_h u, Dym_h u) / sqrt(2).
    // Its squared cellwise Euclidean norm is the symmetric average of the
    // four face-gradient squares used in the MBE energy.
    LiftedField B_h(const CellField& u) const;
    void B_h(const CellField& u, LiftedField& result) const;

    // Bstar_h is the NEGATIVE lifted divergence:
    // -(Dxm_h v.x_plus + Dxp_h v.x_minus
    //   + Dym_h v.y_plus + Dyp_h v.y_minus) / sqrt(2).
    // Under the h^2-weighted inner products, Bstar_h * B_h = K_h.
    CellField Bstar_h(const LiftedField& v) const;
    void Bstar_h(const LiftedField& v, CellField& result) const;

    // grad_h: C_h -> E_h, with the usual (positive) gradient convention.
    //   (grad_h u).x[i,j] = (u[i,j] - u[i-1,j]) / h;
    //   (grad_h u).y[i,j] = (u[i,j] - u[i,j-1]) / h.
    FaceField compute_gradient(const CellField& u_center) const;

    // div_h: E_h -> C_h, with the usual (positive) divergence convention.
    //   div_h v[i,j] = (v.x[i+1,j] - v.x[i,j]) / h
    //                + (v.y[i,j+1] - v.y[i,j]) / h.
    CellField compute_divergence(const FaceField& v_face) const;

    // -div_h = (grad_h)^*: the adjoint under the discrete inner products.
    CellField compute_negative_divergence(const FaceField& v_face) const;

    // Delta_h = div_h grad_h: the negative semidefinite Laplacian.
    //   Delta_h u[i,j] = (u[i+1,j] - 2u[i,j] + u[i-1,j]) / h^2
    //                  + (u[i,j+1] - 2u[i,j] + u[i,j-1]) / h^2.
    CellField compute_laplacian(const CellField& u_center) const;

    // -Delta_h: the positive semidefinite negative Laplacian.
    CellField compute_negative_laplacian(const CellField& u_center) const;

    // Discrete L2 inner products. Each periodic degree of freedom is counted
    // once, with weight h^2 in C_h, E_h^x and E_h^y.
    double cell_inner_product(const CellField& a, const CellField& b) const;
    double face_inner_product(const FaceField& a, const FaceField& b) const;
    double lifted_inner_product(const LiftedField& a, const LiftedField& b) const;
    double cell_l2_norm(const CellField& u_center) const;
    double face_l2_norm(const FaceField& v_face) const;
    double lifted_l2_norm(const LiftedField& v) const;

    double cell_sum(const CellField& u_center) const;
    double cell_integral(const CellField& u_center) const;
    double cell_mean(const CellField& u_center) const;

  private:
    static int wrap_index(int index, int count) noexcept;
    std::size_t periodic_index(int i, int j) const noexcept;
    void require_cell_field(const CellField& field) const;
    void require_face_field(const FaceField& field) const;
    void require_lifted_field(const LiftedField& field) const;
    void apply_K_stencil(const CellField& u, CellField& result, double coefficient) const;
    void apply_divergence_stencil(const FaceField& v, CellField& result, double coefficient) const;

    int nx;
    int ny;
    double lx;
    double ly;
    double h;
    double h2;
    double inv_h;
    double inv_h2;
    double scaled_inv_h;
    double hy, inv_hy, inv_hy2, scaled_inv_hy;
    std::size_t cell_count;
    std::vector<std::size_t> row_start;
    std::vector<std::size_t> row_left;
    std::vector<std::size_t> row_right;
    std::vector<std::size_t> column_down;
    std::vector<std::size_t> column_up;
};

} // namespace mbe

#endif // MBE_2D_GRID_H
