#ifndef MBE_3D_GRID_H
#define MBE_3D_GRID_H

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace mbe {

using CellField = std::vector<double>;

// Three staggered face spaces, with one periodic degree of freedom per cell.
struct FaceField {
    CellField x;
    CellField y;
    CellField z;
};

// Six independent lifted values per cell; opposite differences are not aliased.
struct LiftedField {
    CellField x_plus;
    CellField x_minus;
    CellField y_plus;
    CellField y_minus;
    CellField z_plus;
    CellField z_minus;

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
        case 4:
            return z_plus;
        case 5:
            return z_minus;
        default:
            throw std::out_of_range("LiftedField: component must be in [0,5].");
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
        case 4:
            return z_plus;
        case 5:
            return z_minus;
        default:
            throw std::out_of_range("LiftedField: component must be in [0,5].");
        }
    }
};

// Periodic CCFD grid on (0,Lx)x(0,Ly)x(0,Lz), h=Lx/Nx=Ly/Ny=Lz/Nz.
// Scalar data lie at ((i+1/2)h,(j+1/2)h,(k+1/2)h).
// Face x/y/z data replace their own centered coordinate by i*h/j*h/k*h.
// Storage index is (i*Ny+j)*Nz+k; z is contiguous. Boundary faces are shared
// periodically, so neither duplicate boundary values nor ghost cells are
// stored.
class Grid {
  public:
    Grid(int nx, int ny, int nz, double lx, double ly, double lz);

    int get_nx() const noexcept {
        return nx;
    }
    int get_ny() const noexcept {
        return ny;
    }
    int get_nz() const noexcept {
        return nz;
    }
    double get_lx() const noexcept {
        return lx;
    }
    double get_ly() const noexcept {
        return ly;
    }
    double get_lz() const noexcept {
        return lz;
    }
    double get_h() const noexcept {
        return h;
    }
    double get_h2() const noexcept {
        return h2;
    }
    double get_h3() const noexcept {
        return h3;
    }
    double get_cell_volume() const noexcept {
        return h3;
    }
    std::size_t get_cell_count() const noexcept {
        return cell_count;
    }

    std::size_t idx_center(int i, int j, int k) const noexcept;
    std::size_t idx_x_face(int i, int j, int k) const noexcept;
    std::size_t idx_y_face(int i, int j, int k) const noexcept;
    std::size_t idx_z_face(int i, int j, int k) const noexcept;
    double x_center(int i) const noexcept;
    double y_center(int j) const noexcept;
    double z_center(int k) const noexcept;
    double x_face(int i) const noexcept;
    double y_face(int j) const noexcept;
    double z_face(int k) const noexcept;

    CellField make_cell_field(double value = 0.0) const;
    FaceField make_face_field(double value = 0.0) const;
    LiftedField make_lifted_field(double value = 0.0) const;

    // All D^- and D^+ point in the positive coordinate direction.
    CellField Dxp_h(const CellField& u) const;
    CellField Dxm_h(const CellField& u) const;
    CellField Dyp_h(const CellField& u) const;
    CellField Dym_h(const CellField& u) const;
    CellField Dzp_h(const CellField& u) const;
    CellField Dzm_h(const CellField& u) const;

    // K_h=-Delta_h is the positive semidefinite seven-point Laplacian.
    CellField K_h(const CellField& u) const;
    void K_h(const CellField& u, CellField& result) const;

    // B_h=(D_x^+,D_x^-,D_y^+,D_y^-,D_z^+,D_z^-)/sqrt(2).
    // The normalization remains sqrt(2) in 3D: B_h^* B_h=K_h.
    LiftedField B_h(const CellField& u) const;
    void B_h(const CellField& u, LiftedField& result) const;
    // Negative lifted divergence, the adjoint under h^3-weighted products.
    CellField Bstar_h(const LiftedField& v) const;
    void Bstar_h(const LiftedField& v, CellField& result) const;

    FaceField compute_gradient(const CellField& u_center) const;
    CellField compute_divergence(const FaceField& v_face) const;
    CellField compute_negative_divergence(const FaceField& v_face) const;
    CellField compute_laplacian(const CellField& u_center) const;
    CellField compute_negative_laplacian(const CellField& u_center) const;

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
    std::size_t periodic_index(int i, int j, int k) const noexcept;
    void require_cell_field(const CellField& field) const;
    void require_face_field(const FaceField& field) const;
    void require_lifted_field(const LiftedField& field) const;
    CellField difference(const CellField& u, int axis, bool forward) const;
    void apply_K_stencil(const CellField& u, CellField& result, double coefficient) const;
    void apply_divergence_stencil(const FaceField& v, CellField& result, double coefficient) const;

    int nx;
    int ny;
    int nz;
    double lx;
    double ly;
    double lz;
    double h;
    double h2;
    double h3;
    double inv_h;
    double inv_h2;
    double scaled_inv_h;
    std::size_t cell_count;
    std::vector<std::size_t> plane_start, plane_left, plane_right;
    std::vector<std::size_t> row_start, row_down, row_up;
    std::vector<std::size_t> column_back, column_front;
};

} // namespace mbe

#endif // MBE_3D_GRID_H
