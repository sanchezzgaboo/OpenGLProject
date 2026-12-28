#ifndef QUANTUM_H
#define QUANTUM_H

#include "base/newest.h"
#include "language/tape.h"

#include <glm/glm.hpp>

#include <complex>
#include <string>
#include <vector>

// The equation of Schrodinger for one particle: -K laplacian(u) + V u = E u, with K = hbar^2 / (2 m).
//
// In a line or in a square, the particle cannot leave it: u = 0 at the ends. An atom has V(r), and its functions are u(r) / r by
// spherical harmonics. All the states are found together, so anything that changes with time is a sum of them, without error of time.
// Only a packet in a square goes step by step, because it would need too many states.

struct QuantumOptions {
    enum Space { Line, Plane, Atom };
    int space = Line;
    bool nano = false;                           // nm, eV and fs. If not, the atomic units: hbar = m = e = 1
    int show = 0;                                // 0: the function, 1: probability
    int count = 0;                               // of states. 0: automatic
    int state = -1, mix = -1;                    // the chosen ones, from 0. In a line, -1: all of them
    int m = 0, mixM = 0;                         // of an atom
    bool packet = false;                         // something that moves
    double opacity = 0.5;
    std::string mass, low, high, place, width, speed, rate, charge;
    std::string placeY, speedY, time, detector;                   // of a packet in a square
    // Calculated from the texts
    double y0 = 0, waveY = 0, span = 0, screen = 0;             // span: 0: automatic. screen: x where the pattern is measured
    double heavy = 1, from = -10, to = 10, x0 = 0, sigma = 1, wave = 0, seconds = 0, protons = 1, reach = 0;      // wave: 1 / length. seconds, reach: 0: automatic

    std::string text() const;                    // for the file, only what is not normal
    void set(const std::string& name, const std::string& value);
    double kinetic() const { return (nano ? 0.0380998212 : 0.5) / heavy; }       // hbar^2 / (2 m)
    double action() const { return nano ? 0.6582119569 : 1; }                    // hbar
    double attraction() const { return nano ? 1.43996455 : 1; }                  // e^2 / (4 pi epsilon0)
};

struct QuantumRequest {
    QuantumOptions options;
    std::shared_ptr<const Tape> potential;       // null: 0, or the one of a nucleus
    std::string content;
    std::string key() const;
};

struct QuantumPicture {
    using Complex = std::complex<double>;
    struct State {
        double energy = 0;
        std::vector<double> values;              // at each point, with the integral of the square equal to 1
        int n = 0, l = 0;                        // of an atom
        double mean = 0, spread = 0;             // of x or r
    };
    QuantumRequest request;
    std::string error;
    int size = 0;                                // points along each side, with the ends
    double from = 0, step = 0;
    std::vector<State> states;                   // from the lowest energy. In a plane the values go by rows
    std::vector<double> potential;               // at the same points
    std::vector<Complex> parts;                  // of the packet, for each state
    double captured = 1;                         // part of the packet that they can write

    // A packet in a square
    struct Frame {
        double time = 0, x = 0, y = 0, sum = 1, right = 0, high = 1;     // right: probability of x > 0. high: largest size
        std::vector<std::complex<float>> values;                         // side x side
        std::vector<float> marks;                                        // at each y, the probability by the time that it was at the screen
    };
    std::vector<std::shared_ptr<const Frame>> film;
    int side = 0;
    double apart = 0, total = 0, mean = 0;       // between the points of a frame, whole time, and energy
    std::vector<float> cover;                    // the potential for the drawing: 1 is a wall

    std::vector<Complex> packet(double time) const;      // at each point
    double energy() const;                       // of the packet
};

void solveQuantum(const QuantumRequest& request, const std::function<void(QuantumPicture)>& send);
void solvePacket(QuantumPicture& p, const std::function<void(QuantumPicture)>& send);      // in packet.cpp
using QuantumSolver = Newest<QuantumRequest, QuantumPicture>;

double harmonic(int l, int m, const glm::dvec3& way);    // real spherical harmonic. way has length 1
std::string orbitalName(int n, int l, int m);            // 2p x
// Value of a state of an atom at a place
double orbital(const QuantumPicture& p, int state, int m, const glm::dvec3& place);

#endif // QUANTUM_H
