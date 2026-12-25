#ifndef SOLID_CURRENTS_H
#define SOLID_CURRENTS_H

#include <array>
#include <complex>
#include <vector>

// Currents that an alternating field induces in solid metals, on the bricks of solid.h. The field is H = Tc + T - grad(W): Tc is the known
// one of each coil, W exists everywhere, and T only in a box around each metal. The current is the curl of T, so it never leaves the box. The air
// inside of the box, such as the hole of a ring, is a very bad conductor: like this the current can go around a hole without a special equation
class SolidCurrents {
public:
    using Complex = std::complex<double>;
    // sigma: conductivity of each brick in S/m, or 0. h: sizes of the bricks, in metres
    SolidCurrents(const int (&points)[3], const std::vector<double> (&h)[3], const std::vector<float>& sigma, double omega);
    bool empty() const { return edges_ == 0; }
    int unknowns() const { return total_; }
    // side: permeance of each side of the bricks. border: of the points, to the infinity
    void prepare(const std::vector<double> (&side)[3], const std::vector<double>& border);
    // given: magnetic voltage of the coil along each side, with 1 A. x: starts with the last solution. Returns the steps, or -1 when it did not converge
    int solve(const std::vector<float>* const (&given)[3], std::vector<Complex>& x, double tolerance) const;
    // Magnetic voltage of a side that is not the one of the coil
    Complex voltage(const std::vector<Complex>& x, int d, int point) const {
        const int e = edge_[d][point];
        return (e < 0 ? Complex(0) : x[e]) + x[node_[point]] - x[node_[point + stride_[d]]];
    }
    // In each brick: density of current in A/m2, and the watts that it becomes
    void results(const std::vector<Complex>& x, std::vector<float> (&re)[3], std::vector<float> (&im)[3], std::vector<double>& watts) const;

private:
    int n_[3], c_[3], stride_[3], total_ = 0, edges_ = 0;
    double omega_;
    std::vector<double> h_[3];
    std::vector<float> sigma_;                   // with the air of the boxes. -: it is air
    std::vector<int> edge_[3], node_;            // position of each unknown
    std::vector<int> row_, column_;              // the half under the diagonal
    std::vector<Complex> value_, diagonal_, factor_, inverse_;
    std::vector<double> scale_;
    const std::vector<double>* side_[3] = {};
    // Each face with a current: its resistance, and its four sides
    struct Face { int side[4]; double ohms; };
    std::vector<Face> faces_;
    int cell(int i, int j, int k) const { return i + c_[0] * (j + c_[1] * k); }
};

#endif // SOLID_CURRENTS_H
