#ifndef FEM_H
#define FEM_H

#include "physics/fem/mesh.h"
#include "physics/solid/wire.h"

#include <complex>
#include <functional>
#include <map>
#include <string>

// Finite elements in the plane: magnetic fields, electric fields and heat, for a section that is the same along z, or for a shape
// that turns around the axis y. The triangles are of second order, with curved sides. The space around has no end: at the circle
// where the triangles stop, the field is a sum of the ones that vanish far away, so nothing is reflected or cut there.
// Everything here is in metres, amperes, volts, watts and teslas. Alternating values are the largest ones, with e^(j w t).

struct FemMaterial {
    double mu = 1;                               // relative permeability, with little field
    double saturation = 0;                       // tesla that the iron can add. 0: it does not saturate
    double conductivity = 0;                     // S/m
    double epsilon = 1;                          // relative permittivity
    double heat = 1;                             // W/(m K)
    glm::dvec2 remanence{0};                     // of a magnet, in tesla
    double warmer = 0;                           // the resistivity grows this part for each degree, from 20
    double capacity = 2e6;                       // J/(m3 K), to heat it
    double lossK = 0, lossF = 1, lossB = 2;      // W/m3 of an alternating field: K f^F B^B (Steinmetz), for sheets and ferrites
};
struct FemPart {
    FemMaterial material;                        // of a coil with a gauge: of its wires and their enamel together
    Gauge wire;
    double fill = 0;                             // part of its section that is metal. 0: no gauge was written
    Wound wound;
    // Magnetic field
    double amperes = 0;                          // through all its section: turns by current
    double turns = 1;
    bool driven = false;                         // it has a current, also when it is 0
    bool solid = false;                          // currents can be induced in it. If not, it is made of thin wires or sheets
    // Electric field. A metal has the same voltage everywhere
    bool metal = false, floating = false;        // floating: its charge is known, and not its voltage
    double volts = 0, charge = 0;
    // Heat
    double watts = 0;                            // that appear in it, also from its currents
    bool fixed = false;
    double temperature = 0;
    double phase = 0;                            // of its current, in radians
    int winding = -1;                            // position in "windings". Then its current is calculated
    double sense = 1;                            // -1: the side where the current of the winding returns
    // When it changes with time. If this is empty, the current is amperes cos(2 pi f t + phase)
    std::function<double(double)> amperesAt;
    double start = NAN;                          // temperature at the beginning. NAN: the one of the air
    std::complex<double> all(bool alternating) const { return alternating ? std::polar(1.0, phase) * amperes : amperes; }
};
// A coil in a circuit: a source, a resistance and a capacitor in series with all its parts
struct FemWinding {
    int number = 1;                              // its name
    bool open = true;                            // nothing is connected to it
    double volts = 0, ohms = 0, farads = 0;      // farads: 0 without a capacitor
    double phase = 0;                            // of its source, in radians
    std::function<double(double)> voltsAt, ohmsAt;       // when they change with time
};
struct FemProblem {
    enum Kind { Magnetic, Electric, Heat, Wave, Air, Gas, Solid };       // Air: only in 3D, see flow.h. Gas: smoke, see gas_room.h. Solid: what bends, see bend.h
    int kind = Magnetic;
    bool axial = false;                          // it turns around the axis y
    double unit = 1;                             // metres of 1 in the mesh
    double depth = 1;                            // along z, when it does not turn
    double frequency = 0;
    glm::dvec2 outside{0};                       // uniform field that already existed, in tesla or V/m
    // Waves: one that arrives, in V/m, and the direction where it goes, in radians. flat: E is in the plane, and H along z.
    // Then the currents are magnetic ones, in volts, and the value of each point is 377 ohm by H, so both have V/m
    double arrives = 0, angle = 0;
    bool flat = false;
    double air = 20, exchange = 10;              // temperature, and W/(m2 K) that each surface loses
    std::vector<FemPart> parts;                  // one for each region of the mesh
    std::vector<FemWinding> windings;
};

struct FemSolution {
    using Complex = std::complex<double>;
    std::shared_ptr<const Mesh> mesh;
    FemProblem problem;
    std::string error, warning;
    std::vector<Complex> value;                  // of each point: vector potential in Wb/m, volts or degrees
    std::vector<Complex> rate;                   // with steps in time: how fast each one changes, for each second
    std::vector<Complex> flux;                   // the same, or 2 pi r A when it turns: its curves are the lines of the field
    // The field (B, E or the flow of heat), continuous inside of each region. The corners and middles of triangle t are at 6 t
    struct Field { Complex x, y; };
    std::vector<Field> field;
    std::vector<int> smooth;                     // position in "field" for each corner and middle of each triangle
    std::vector<double> wrong;                   // error of each triangle, as part of all the energy
    double error2 = 0;                           // of all of them
    double energy = 0, coenergy = 0;             // joules. Of alternating fields, the average
    double lost = 0, core = 0;                   // watts. core: the part of the sheets and grains, see FemMaterial::lossK
    int unknowns = 0, steps = 0;                 // steps: of Newton, when something saturates
    struct Part {
        double area = 0, volume = 0;
        glm::dvec2 force{0};                     // N, of it and all that touches it
        double torque = 0;                       // N m around the origin
        glm::dvec2 push{0};                      // N, only of the field over its current
        int body = -1;                           // the ones that touch have the same number
        bool alone = true;
        Complex linkage = 0;                     // Wb: flux through all its turns
        Complex volts = 0, amperes = 0;          // of a solid one: the voltage along it, and its current
        double lost = 0, core = 0, near = 0;     // W. "lost" has all. near: in the wires of a coil, from the field of all its turns
        double charge = 0;                       // C
        double highest = 0, mean = 0;            // field, or temperature
        double coldest = 0, hottest = 0;
    };
    std::vector<Part> parts;
    struct Winding {
        Complex amperes = 0, volts = 0;          // volts: at its ends, after the resistance and the capacitor of outside
        double resistance = 0;                   // of its wire, in ohms
        double gives = 0, load = 0;              // watts of its source, and of the resistance of outside
    };
    std::vector<Winding> windings;               // the ones of the problem
    std::vector<Complex> inductance;             // henries, by rows. The imaginary part is what the other metals absorb. Empty without a frequency
    double highest = 0;                          // largest field

    // Values at a place of the mesh. False when it is outside
    bool at(const glm::dvec2& place, Complex& value, Field& field, int& region, Complex* rate = nullptr) const;
    Complex current(const glm::dvec2& place, int region, Complex value, Complex rate = 0) const;      // A/m2
    // The same outside of the mesh. Heat does not leave the solids
    void outside(const glm::dvec2& place, Complex& value, Field& field) const;
    std::vector<Complex> waveCircle(double radius, int count, double from, double step) const;       // values at some angles
    void waveOutside(const glm::dvec2& place, Complex& value, Field& field) const;
    std::vector<Complex> far;                    // the part of each function that vanishes far away
    // Of a wave, in watts for each metre of depth
    double entered = 0, radiated = 0, absorbed = 0;      // from the currents, that go away, and that stay in the materials
    std::vector<Complex> beam;                   // see pattern
    double pattern(double angle) const;          // power in each direction, compared with the same one in all of them
    Complex net = 0;                             // current that leaves through the circle

    std::vector<int> cells, first;               // triangles near each place, for at()
    int side = 0;
};

// One mesh. before: a solution of another one of the same problem, to find the state of the iron in fewer steps
std::shared_ptr<FemSolution> solveFem(const FemProblem& problem, std::shared_ptr<const Mesh> mesh, const FemSolution* before = nullptr);
// The mesh gets smaller where the error is larger, until the energy has this error or there are too many triangles
std::shared_ptr<FemSolution> solveFem(const FemProblem& problem, Mesher& mesher, double error, int most, const std::function<void(std::shared_ptr<FemSolution>)>& each = {});

// What changes with time. The magnetic fields start without currents, and the heat with the temperature of the air
struct FemFrame {
    double time = 0, energy = 0, coenergy = 0, lost = 0, highest = 0, net = 0;
    std::vector<float> value, rate;
    std::vector<glm::vec2> field;
    std::vector<FemSolution::Part> parts;
    std::vector<FemSolution::Winding> windings;
    std::vector<double> far, amperes;            // amperes: of each part
};
struct FemMovie {
    std::shared_ptr<const FemSolution> base;     // the mesh and the problem
    double seconds = 0;
    int steps = 0, tries = 0;                    // tries: of Newton, when something saturates
    bool finished = false;
    std::string error, warning;
    std::vector<std::shared_ptr<const FemFrame>> frames;     // equally separated
    std::vector<double> times;                               // all the steps
    std::vector<std::vector<double>> amperes, volts;         // of each winding, in all the steps
    std::shared_ptr<FemSolution> at(int frame) const;
    int nearest(double time) const;
};
// steps: of the same size. Each one is of second order (BDF2). heats: gives the watts of each part from their mean temperatures, when they change
using FemWatts = std::function<bool(const std::vector<double>& degrees, std::vector<double>& watts)>;
void moveFem(const FemProblem& problem, std::shared_ptr<const Mesh> mesh, double seconds, int steps, int frames, const FemWatts& heats, const std::function<void(const FemMovie&)>& send);

std::shared_ptr<FemSolution> solveWave(const FemProblem& problem, std::shared_ptr<const Mesh> mesh);      // called by solveFem. See waves.cpp
bool reflects(const FemMaterial& m);             // a metal that a wave cannot enter
std::complex<double> waveIndex(const FemMaterial& m, double frequency, std::complex<double>* epsilon = nullptr);

// H for each B of a material that saturates, in A/m, and its slope
void magnetize(const FemMaterial& m, double b, double& h, double& slope);

#endif // FEM_H
