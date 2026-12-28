#ifndef BEND_H
#define BEND_H

#include "physics/fem/fem.h"

// Solids that bend, in the plane: how much they move, their stresses, how they vibrate, and their movement with the time.
// The triangles are the same ones of fem.h, of second order, with two unknowns in each point: where it goes in x and in y.
//
// The strain can be the usual one, for small movements, or the one of Green and Lagrange, with which a piece can turn or bend
// without a limit. In time each step is the one of Simo and Tarnow (1992): it comes from the energies of the solid, as the
// equation of Euler and Lagrange, and it does not add or lose energy, also with large turns.
// Everything here is in metres, newtons, pascals, kilograms and seconds.

struct BendMaterial {
    double young = 1e9;                          // Pa
    double poisson = 0.3;
    double density = 1000;                       // kg/m3
    double expands = 0;                          // for each degree
    double strength = 0;                         // Pa: where it starts to stay bent, or to break. 0: not known
};
struct BendPart {
    bool solid = true;                           // if not, air or a liquid, that only pushes with its pressure
    BendMaterial material;
    double stays[2] = {NAN, NAN};                // something holds all of it, and moves it this much in x and in y. NAN: it is free
    glm::dvec2 force{0};                         // N, in all its volume
    double pressure = 0;                         // Pa. Of a fluid: on all the solids that it touches. Of a solid: from outside, where it touches the air
    double warmer = 0;                           // degrees over the ones without stress, when "warmer" of the problem is empty
    std::function<double(double)> forceX, forceY, pressureAt;    // when they change with the time
};
struct BendProblem {
    enum Shape { Thin, Thick, Round };           // Thin: a plate, free along z. Thick: long, and it cannot move along z. Round: it turns around the axis y
    int shape = Thin;
    double unit = 1, depth = 1;                  // as in FemProblem
    glm::dvec2 falls{0};                         // m/s2, of its weight
    bool large = false;                          // movements that are not small
    std::vector<BendPart> parts;
    std::vector<double> warmer;                  // degrees, of each point of the mesh
    std::vector<glm::dvec2> push;                // N on each point, such as the ones of a magnetic field
    std::function<void(double, std::vector<glm::dvec2>&)> pushAt;        // when they change with the time
    double damping = 0;                          // part of the critical one, of the first way to vibrate. 0.02 is 2 %
    double floor = NAN;                          // y of a floor without friction, in metres. Only with the time
};

struct BendSolution {
    std::shared_ptr<const Mesh> mesh;            // without its movement
    BendProblem problem;
    std::string error, warning;
    std::vector<glm::dvec2> moved;               // m, of each point
    struct Stress { double x, y, xy, z; double mises() const; void main(double& high, double& low, double& angle) const; };
    std::vector<Stress> stress;                // continuous in each part. The corners and middles of triangle t are smooth[6 t + i]
    std::vector<int> smooth;                     // -1: it is not a solid
    std::vector<double> wrong;                   // error of each triangle, as part of all the energy
    double error2 = 0, energy = 0;               // J
    double highest = 0, farthest = 0;            // Pa of von Mises, and metres
    int unknowns = 0, tries = 0;                 // tries: of Newton
    struct Part {
        double mass = 0, volume = 0;
        glm::dvec2 holds{0};                     // N, that something has to do to hold it. Only of what stays
        double torque = 0;                       // N m around its middle, that it needs too
        bool held = false;
        int body = -1;                           // the ones that touch are only one, as if they were glued
        double highest = 0, farthest = 0;
        glm::dvec2 where{0};                     // of the highest one, in the units of the mesh
        glm::dvec2 mean{0};                      // m, of its movement
    };
    std::vector<Part> parts;
    int loose = 0;                               // ways to move without bending, because nothing holds it
    struct Mode { double hertz = 0; std::vector<glm::dvec2> moved; };     // the farthest point moves 1
    std::vector<Mode> modes;

    // A solution of kind FemProblem::Solid, where each point moved this many times more, with the tools of fem.h for the mouse and the drawing.
    // value: how much it moved, x + j y. field.x: stress x + j y, field.y: xy + j z
    std::shared_ptr<FemSolution> seen(double times, const std::vector<glm::dvec2>* another = nullptr) const;
};

std::shared_ptr<BendSolution> solveBend(const BendProblem& problem, std::shared_ptr<const Mesh> mesh, int modes = 0);
// fill: writes what depends on the mesh (the heat and the field) before each try
std::shared_ptr<BendSolution> solveBend(BendProblem problem, Mesher& mesher, double error, int most, int modes, const std::function<std::string(BendProblem&, std::shared_ptr<const Mesh>)>& fill = {},
    const std::function<void(std::shared_ptr<BendSolution>)>& each = {});

struct BendMovie {
    std::shared_ptr<const BendSolution> base;    // the mesh and the problem, at the beginning
    double seconds = 0, first = 0;               // first: Hz of its first way to vibrate, or 0
    int steps = 0, tries = 0;
    bool finished = false;
    std::string error, warning;
    std::vector<double> frames;                  // their times
    std::vector<std::vector<glm::vec2>> moved;   // of each frame, in metres
    std::vector<double> times, kinetic, elastic, work, lost;     // of all the steps, in J. work: of the forces and the weight. lost: in the material
    std::vector<std::vector<glm::vec2>> means;   // of each part, in all the steps
    std::shared_ptr<BendSolution> at(int frame) const;
    int nearest(double time) const;
};
// It starts without movement and without stress, and all the forces appear at once. seconds: 0 for some turns of its first way to vibrate
void moveBend(const BendProblem& problem, std::shared_ptr<const Mesh> mesh, double seconds, int steps, int frames, const std::function<void(const BendMovie&)>& send);

// N on each point of the mesh, of a magnetic or an electric field on everything that it has (Coulomb, 1983). The mean one, when it alternates
std::vector<glm::dvec2> pushOf(const FemSolution& field);

#endif // BEND_H
