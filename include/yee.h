#ifndef YEE_H
#define YEE_H

#include <complex>
#include <functional>
#include <glm/glm.hpp>
#include <vector>

// Electromagnetic waves in 3D, of one frequency, with the grid of K. Yee (1966): E is at the sides of the cubes and H at the center of their
// faces, and each one changes the other in small steps of time. The outside is a layer that absorbs (CPML of Roden and Gedney, 2000).
// The sources start slowly, and it goes on until two turns are equal. When a wave arrives, only what the bodies add to it is
// calculated, so the wave itself is exact. See docs/FEM.md
struct YeeProblem {
    struct Matter { double epsilon = 1, conductivity = 0, mu = 1; bool metal = false; };       // metal: E is 0 inside, and its surface goes to the nearest points of the grid
    // A current from one place to another along x, y or z, in amperes, or a coil by its vector potential in amperes / metre
    struct Source { std::complex<double> amperes = 1; int axis = -1; std::function<bool(const glm::dvec3&)> inside; std::function<glm::dvec3(const glm::dvec3&)> potential;
        glm::dvec3 low{-1e300}, high{1e300}; int samples = 27; };     // of the potential: it is 0 outside, and how many are taken in each cube
    double frequency = 1e9, step = 0.01;         // metres
    glm::ivec3 low{0}, high{0};                  // first and last point, in steps from the origin. The layer that absorbs is outside of them
    std::vector<Matter> matter;                  // matter[0] is the one where nothing is
    std::function<int(const glm::dvec3&)> at;    // position in "matter" of a place in metres
    std::vector<Source> sources;
    double arrives = 0;                          // V/m of a flat wave
    glm::dvec3 towards{1, 0, 0}, electric{0, 0, 1};       // directions of it, and of its electric field
    double tolerance = 0.01;                     // difference between two turns
    int turns = 40;                              // the most of them
};
struct YeeResult {
    using Complex = std::complex<double>;
    int size[3] = {};                            // points, from "low" to "high"
    std::vector<float> re[3], im[3];             // E in V/m, at the sides that go from each point along x, y and z. All of it
    double radiated = 0, absorbed = 0;           // watts. radiated: only what the bodies and the sources send
    double directivity = 0;                      // the largest one, and where
    glm::dvec3 best{0, 0, 1};
    double shadow = 0, radar = 0;                // m2 of the arriving wave with the power that is scattered, and the radar cross section
    std::vector<Complex> volts;                  // at the ends of each source
    int steps = 0, turns = 0;
    double difference = 0;                       // between the last two turns
    bool steady = false;
};
YeeResult solveYee(const YeeProblem& problem);

#endif // YEE_H
