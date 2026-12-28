#ifndef SOLID_H
#define SOLID_H

// The parts in 3D: their magnetic field, and what is drawn of any study of them

#include "physics/fields/magnetic.h"
#include "physics/fem/materials.h"

// Grid of one direction: from the faces of the parts, some steps between them, and longer and longer ones for a distance under and over them. See solid.cpp
std::vector<double> gridOf(const std::vector<double>& faces, const std::vector<double>& thin, const std::vector<double>& edge, const std::vector<int>& least, double step, double span, double under, double over);

// Magnetic field of the parts of build.h, in 3D, with finite elements. The elements are bricks of eight points, whose sides follow
// the faces of the parts, and their integrals use the corners. The unknown is the scalar potential: H = T - grad(W), where T is the
// known vector potential of the current of each coil, that only exists in its hole and in its wire. So the currents are exact around
// any closed path, and there is only one unknown for each point. The currents that are induced in the metals are in solid_currents.h. See docs/FEM.md
struct SolidSolution {
    std::vector<double> lines[3];                // of the grid, in the unit of the graph
    int size[3] = {};                            // of them
    std::vector<float> h[3], hi[3];              // A/m at the sides of the bricks. hi: the other part of an alternating field, or empty
    std::vector<float> mu[3];                    // of each brick, in H/m, for each direction
    std::vector<float> own[3];                   // remanence of each brick, or empty
    std::vector<short> part;                     // of each brick, or -1
    MaterialRequest request;
    FemProblem problem;                          // the same parts, with their materials and circuits
    std::string error, warning;
    struct Part { double volume = 0, mean = 0, highest = 0, core = 0, lost = 0, dense = 0, coldest = 0, hottest = 0, warm = 0; glm::dvec3 force{0}; double gives = 0, room = 0, breathes = 0, indoors = 0, breeze = 0, radiates = 0, sun = 0, blows = 0, pressure = 0, age = 0; bool alone = true, body = false, solid = false; };      // lost: watts of its currents. dense: its largest one, in A/m2. solid: they are induced. warm: its mean temperature. gives: watts to the air. Of the air of a room: its m3, the m3/s that enter, its mean temperature and its mean speed
    std::vector<Part> parts;                     // of the request
    // A coil, or several that are joined in series
    struct Coil { int winding = -1; std::vector<int> parts; std::complex<double> amperes = 0, volts = 0, linkage = 0; double resistance = 0, load = 0, gives = 0, direct = 0, near = 0; };      // direct: its resistance for a constant current. near: watts that the field of all the turns makes in its wires
    std::vector<Coil> coils;
    std::vector<double> inductance;              // of them, by rows
    std::vector<double> nearby;                  // of each part, and by rows of two coils: ohms. The watts are half of ohms I_i conj(I_j). Or empty
    std::vector<float> j[3], ji[3];              // A/m2 that are induced in each brick, with the phase of h and hi. Or empty
    std::vector<float> heat;                     // W/m3 of them, on average
    double densest = 0;                          // moment when they are the largest ones
    double induced = 0, dense = 0;               // watts of them, and the largest density
    // Of the study of heat: the temperature of each brick, or NAN out of the parts
    std::vector<float> degrees, filled;          // filled: part of each brick that is of its material
    double coldest = 0, hottest = 0, watts = 0, cooled = 0;  // watts: all the heat. cooled: the part that the air takes, and not something with a fixed temperature
    double energy = 0, core = 0, lost = 0, highest = 0;       // the energy is the largest one of each turn
    double phase = 0;                            // moment of h, after the one when the sources of phase 0 are the largest ones
    double change = NAN;                         // of the energy, from the calculation with larger bricks
    int unknowns = 0, steps = 0, rounds = 0;     // rounds: of the iron, or turns of a wave
    // Of a wave: then h is the electric field in V/m, mu is 1, and "at" gives E. See YeeResult
    bool wave = false;
    double radiated = 0, absorbed = 0, directivity = 0, shadow = 0, radar = 0, cube = 0;
    glm::dvec3 best{0};
    std::vector<std::complex<double>> impedance;              // of each part with a current
    // Of the air: then h is its velocity in m/s, mu is 1, and "at" gives it. Its bricks also have a temperature
    bool air = false;
    std::vector<BuildPart> rooms;                // of a house. The lines of the air start in them
    std::vector<float> pressure;                 // Pa of each brick, or NAN
    double lowest = 0, pushes = 0;               // limits of it
    std::vector<float> age;                      // seconds since the air of each brick entered in its room, or NAN. Or empty
    double oldest = 0, radiates = 0, sun = 0;    // radiates: watts of all the parts, inside of "cooled". sun: the ones that they take from it
    glm::dvec3 force{0}, torque{0}, balance{0};  // N and N m of all the parts, around the origin, and their center of mass in the graph
    glm::dvec3 partsLow{0}, partsHigh{0};        // the box of the solid ones
    double mass = 0;                             // kg
    bool finished = false;

    // What is drawn: the field, the density of the induced currents, the temperature, or the pressure or the age of the air
    enum Quantity { Field, Current, Heat, Pressure, Age };
    glm::dvec3 current(const glm::dvec3& p, double turn = 0) const;       // A/m2
    double value(Quantity q, const glm::dvec3& p, double turn = NAN) const;   // its strength. NAN where there is nothing
    double most(Quantity q) const { return q == Age ? oldest : q == Pressure ? pushes : q == Heat ? hottest : q == Current ? dense : highest; }
    double least(Quantity q) const { return q == Pressure ? lowest : q == Heat ? coldest : 0; }
    bool alternating() const { return !hi[0].empty(); }
    // In teslas. The place is in the unit of the graph. of an alternating field: at the moment of its largest energy
    glm::dvec3 at(const glm::dvec3& p) const;
    glm::dvec3 at(const glm::dvec3& p, double turn) const;    // at another moment of the turn, in radians
    glm::dvec3 sizes(const glm::dvec3& p) const;              // the largest one of each part of the field
    double strength(const glm::dvec3& p) const;  // the largest one of each turn
    int partAt(const glm::dvec3& p) const;       // or -1
    glm::dvec3 low() const { return {lines[0].front(), lines[1].front(), lines[2].front()}; }
    glm::dvec3 high() const { return {lines[0].back(), lines[1].back(), lines[2].back()}; }

private:
    bool around(const glm::dvec3& p, const std::function<void(int, double)>& add, glm::dvec3& a, glm::dvec3& b) const;
    void both(const glm::dvec3& p, glm::dvec3& re, glm::dvec3& im) const;
};
// Something that changes with time. A moment only has what is different
struct SolidFrame {
    double time = 0;
    std::vector<float> h[3], j[3], mu, heat;     // j, mu and heat: of the bricks of "cells"
    std::vector<float> degrees, pressure;        // the same
    std::vector<SolidSolution::Part> parts;
    std::vector<SolidSolution::Coil> coils;
    double induced = 0, dense = 0, coldest = 0, hottest = 0, watts = 0, cooled = 0, energy = 0, core = 0, lost = 0, highest = 0, lowest = 0, pushes = 0;
};
struct SolidMovie {
    std::shared_ptr<const SolidSolution> base;   // the bricks and the problem
    std::vector<int> cells;                      // the ones that have something more than H
    double seconds = 0;
    int steps = 0;
    bool finished = false;
    std::vector<std::shared_ptr<const SolidFrame>> frames;   // equally separated
    std::vector<double> times;                               // all the steps
    std::vector<std::vector<double>> amperes, volts;         // of each coil, in all the steps
    std::shared_ptr<SolidSolution> at(int frame) const;
    int nearest(double time) const;
    double most(SolidSolution::Quantity q) const, least(SolidSolution::Quantity q) const;     // of all the moments
};
struct SolidPicture { std::shared_ptr<const SolidSolution> solution; std::string error; std::shared_ptr<const SolidMovie> movie = nullptr; };

// degrees: temperature of each part, that changes its resistance, or empty
SolidSolution solveSolid(const MaterialRequest& request, int bricks, const std::vector<double>& degrees = {});
SolidSolution solveSolidHeat(const MaterialRequest& request, int bricks, std::vector<double>& degrees);       // both, until they agree. degrees: where it starts, and where it ends
void solveSolidWaves(const MaterialRequest& request, const std::function<void(SolidPicture)>& send);   // called by the last one. See solid_waves.cpp
struct FlowProblem airProblem(const MaterialRequest& request, int bricks, int gaps);      // its bricks, see flow.h. gaps: the least of them between two fins
void solveSolidAir(const MaterialRequest& request, const std::function<void(SolidPicture)>& send);     // the same, see solid_air.cpp
void moveSolids(const MaterialRequest& request, const std::function<void(SolidPicture)>& send, int bricks = 0, int steps = 0);        // the same, see solid_time.cpp. 0: the usual ones
void solveSolids(const MaterialRequest& request, const std::function<void(SolidPicture)>& send);       // from larger bricks to smaller ones
using SolidSolver = Newest<MaterialRequest, SolidPicture>;

// The slice, the lines, the arrows and the whole field, for the same drawing as the field of the wires. turn: a moment, or NAN for the largest values
std::shared_ptr<FieldPicture> pictureOf(const std::shared_ptr<const SolidSolution>& solution, const FieldOptions& options, double range, double turn = NAN, SolidSolution::Quantity quantity = SolidSolution::Field);

#endif // SOLID_H
