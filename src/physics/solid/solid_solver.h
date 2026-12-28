// The equations of the magnetic field in 3D, for solid.cpp (constant, or at one frequency), solid_time.cpp and solid_results.cpp
#ifndef SOLID_SOLVER_H
#define SOLID_SOLVER_H

#include "physics/solid/solid.h"
#include "physics/solid/solid_currents.h"
#include "physics/solid/solid_matrix.h"

#include <array>
#include <cmath>

struct Iron {                                    // B = mu0 H + a atan(c H), or mu0 mu H
    static constexpr double MU0 = 4e-7 * 3.14159265358979323846;
    double a = 0, c = 0, mu = 1;
    explicit Iron(const FemMaterial& m) : mu(m.mu) {
        if (m.saturation > 0 && m.mu > 1) { a = 2 * m.saturation / 3.14159265358979323846; c = MU0 * (m.mu - 1) / a; }
    }
    double permeability(double h) const { return a > 0 ? MU0 + (c * h > 1e-6 ? a * std::atan(c * h) / h : a * c) : MU0 * mu; }
};

struct Solids {
    using Complex = std::complex<double>;
    SolidSolution s;
    const std::vector<BuildPart>& parts;
    FemProblem& problem;
    double unit = 1, omega = 0;
    double fast = 0;                             // radians for each second of what changes, to know how deep the currents go
    double span = 0, high = 0;                   // size of all the parts, and of the largest brick inside of them
    std::vector<double> depth, turns, cold;      // of each part. cold: its conductivity at 20 degrees
    bool induces = false, saturates = false, converges = true;
    int n[3] = {}, c[3] = {}, cells = 0;         // points and bricks
    std::vector<double> h[3];                    // metres of the bricks
    SolidMatrix m;
    std::vector<float> fraction;                 // part of each brick that is of its material
    std::vector<int> cut;                        // position in "quarters", or -1 when all of it is equal
    std::vector<std::array<float, 12>> quarters;
    std::vector<Iron> iron;                      // of each part
    int coils = 0, sources = 0;                  // when there are magnets, they are the last source
    std::vector<std::vector<float>> given[3];    // magnetic voltage of each coil with 1 A, along each side
    std::vector<double> border;                  // from each point to the infinity
    std::vector<float> metal[3];                 // permeability of the material of each brick, without the air of the round ones
    std::vector<double> brought[3];              // flux of the magnets through each side
    std::vector<float> sigma, strong;            // strong: the square of H in each brick
    std::vector<float> joint, eased;             // of a brick with the contact of two halves of a core: the part of its height that is air, and H of its iron by the one of all of it. Or empty
    std::vector<int> steps;
    std::vector<std::vector<double>> w;          // solutions without induced currents, and with them
    std::vector<std::vector<Complex>> x;
    std::unique_ptr<SolidCurrents> metals;
    std::vector<Complex> amperes, inductance;
    // Wires that lose energy with the field of the others. For each part, i and j coils: the losses are omega / 2 near I_i conj(I_j)
    std::vector<int> wounds;                     // bricks of these coils
    std::vector<std::vector<Complex>> near;
    double exact = 1e-5;                         // tolerance of the inductances
    std::vector<double> total;                   // of Newton
    double follow = 0;                           // it starts from the last solution by this number, instead of from nothing

    explicit Solids(const MaterialRequest& request);
    void warm(const std::vector<double>& degrees);           // before prepare
    bool prepare(int bricks);                    // the bricks and the coils. False when there is nothing more to do
    void solve(bool again = false);              // again: from the last solution, when some metals are warmer
    void rewarm(const std::vector<double>& degrees);         // the same solution with another resistance
    void reset();                                // the results, before they are calculated again

    bool magnets() const { return sources > coils; }
    int node(int i, int j, int k) const { return i + n[0] * (j + n[1] * k); }
    int cell(int i, int j, int k) const { return i + c[0] * (j + c[1] * k); }
    glm::dvec3 middle(int i, int j, int k) const { return glm::dvec3(s.lines[0][i] + s.lines[0][i + 1], s.lines[1][j] + s.lines[1][j + 1], s.lines[2][k] + s.lines[2][k + 1]) / 2.0; }
    float filled(int q, int d, int e) const { return cut[q] < 0 ? s.part[q] >= 0 ? 1.0f : 0.0f : quarters[cut[q]][d * 4 + e]; }
    template <class Work> void around(int d, const Work& work) const {       // each brick with the four sides that it has along d
        const int e = (d + 1) % 3, f = (d + 2) % 3, a = m.stride[e], b = m.stride[f];
        int i[3];
        for (i[2] = 0; i[2] < c[2]; i[2]++) for (i[1] = 0; i[1] < c[1]; i[1]++) for (i[0] = 0; i[0] < c[0]; i[0]++) {
            const int q = node(i[0], i[1], i[2]);
            work(cell(i[0], i[1], i[2]), h[d][i[d]], h[e][i[e]] * h[f][i[f]], std::array<int, 4>{q, q + a, q + b, q + a + b});
        }
    }
    void resist();                               // resistance of the coils
    void conduct();                              // conductivity of the bricks
    void build(bool inverse = true);             // permeance of each side, from the bricks around it
    void potential(int source, double tolerance);
    void respond(int source, double tolerance);
    Complex voltage(int source, int d, int q) const;
    void linkages();
    void circuits();
    void combine();                              // the field of all the currents
    void magnetize();                            // the permeability that the iron has with this field
    void steepen();
    double coenergy() const;
    void newton();
    void coilResults();
    void results(const std::function<void(std::vector<double>&)>& flows);
};

#endif // SOLID_SOLVER_H
