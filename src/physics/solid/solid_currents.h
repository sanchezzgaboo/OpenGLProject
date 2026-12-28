#ifndef SOLID_CURRENTS_H
#define SOLID_CURRENTS_H

#include <array>
#include <complex>
#include <vector>

// Currents that an alternating field induces in solid metals, on the bricks of solid.h. The field is H = Tc + T - grad(W): Tc is the known
// one of each coil, W exists everywhere, and T only in a box around each metal. The current is the curl of T, so it never leaves the box. The air
// inside of the box, such as the hole of a ring, is a very bad conductor: like this the current can go around a hole without a special equation.
// Number is complex for one frequency, and real for a step in time: the equations are the same, with another "slowness"
template <class Number> class SolidCurrentsOf {
public:
    // sigma: conductivity of each brick in S/m, or 0. h: sizes of the bricks, in metres. slowness: a flux divided by how fast it changes, in seconds.
    // 1 / (j omega) for one frequency
    SolidCurrentsOf(const int (&points)[3], const std::vector<double> (&h)[3], const std::vector<float>& sigma, Number slowness);
    void slow(Number slowness) { slowness_ = slowness; }     // and then prepare
    bool empty() const { return edges_ == 0; }
    int unknowns() const { return total_; }
    int edge(int d, int point) const { return edge_[d][point]; }
    int node(int point) const { return node_[point]; }
    // side: permeance of each side of the bricks. border: of the points, to the infinity
    void prepare(const std::vector<double> (&side)[3], const std::vector<double>& border);
    // given: magnetic voltage of the coil along each side, with 1 A. x: starts with the last solution. Returns the steps, or -1 when it did not converge
    int solve(const std::vector<float>* const (&given)[3], std::vector<Number>& x, double tolerance) const;
    // The same for any right side. least: size of a rest that is also small enough
    int gradients(std::vector<Number> right, std::vector<Number>& x, double tolerance, double least = 0) const;
    void times(const std::vector<Number>& x, std::vector<Number>& y) const;  // the matrix by x
    double sizeOf(std::vector<Number> right) const;          // of a right side, for "least"
    void resist(const std::vector<Number>& x, std::vector<Number>& right) const;     // takes the voltage of the currents from it
    // Magnetic voltage of a side that is not the one of the coil
    Number voltage(const std::vector<Number>& x, int d, int point) const {
        const int e = edge_[d][point];
        return (e < 0 ? Number(0) : x[e]) + x[node_[point]] - x[node_[point + stride_[d]]];
    }
    // In each brick: density of current in A/m2, and the watts that it becomes
    void results(const std::vector<Number>& x, std::vector<float> (&re)[3], std::vector<float> (&im)[3], std::vector<double>& watts) const;

private:
    int n_[3], c_[3], stride_[3], total_ = 0, edges_ = 0;
    Number slowness_;
    std::vector<double> h_[3];
    std::vector<float> sigma_;                   // with the air of the boxes. -: it is air
    std::vector<int> edge_[3], node_;            // position of each unknown
    std::vector<int> row_, column_;              // the half under the diagonal
    std::vector<Number> value_, diagonal_, factor_, inverse_;
    std::vector<double> scale_;
    void forward(std::vector<Number>& v) const;
    double size(const std::vector<Number>& v) const;
    const std::vector<double>* side_[3] = {};
    // Each face with a current: its resistance, and its four sides
    struct Face { int side[4]; double ohms; };
    std::vector<Face> faces_;
    int cell(int i, int j, int k) const { return i + c_[0] * (j + c_[1] * k); }
};
using SolidCurrents = SolidCurrentsOf<std::complex<double>>;
using SolidSteps = SolidCurrentsOf<double>;

#endif // SOLID_CURRENTS_H
