#ifndef RADIATION_H
#define RADIATION_H

#include <vector>

// Heat that goes from one surface to another one as light that is not seen. How much each face of the bricks sees of the others comes from many rays,
// and what a pair of faces exchanges is the same in both directions, so no heat is lost and nothing becomes hotter than its source. The surfaces are
// gray: they take a part of what arrives, the same for all the wavelengths, and give back the rest in all directions. See docs/FLOW.md
class Radiation {
public:
    enum Out { Shines, Mirrors };                // the outside: as a black body with some temperature, or a mirror
    struct Side { int kind = Shines; double kelvin = 293.15; };
    struct Face {
        int solid = 0, air = 0, axis = 0;        // its bricks, x first
        bool up = false;                         // the air is after the solid along its axis
        double area = 0, emits = 0;              // emits: from 0 to 1
        double kelvin = 293.15;                  // of the surface. Written by who uses it
        double sees = 293.15, conducts = 0;      // it gives conducts (kelvin - sees) watts. When it is much hotter, "sees" is only the number that makes it so
    };
    std::vector<Face> faces;
    // body: of each brick, or -1. emits: of each body. With one brick along z between two mirrors it is a plane: the bodies never end along z
    Radiation(const std::vector<double> (&lines)[3], const std::vector<short>& body, const std::vector<double>& emits, const Side (&sides)[3][2], int rays = 3000000);
    void exchange(double tolerance = 1e-5, int most = 8);      // "sees" and "conducts", from the temperatures
    // Watts of the sun that each face takes. to: towards it, a unit vector. power: W/m2 across its rays. takes, clear: of each body, the part that its
    // surface takes and the part that goes through it. What is given back goes in all directions, and leaves through what is clear
    std::vector<double> sunlight(const double (&to)[3], double power, const std::vector<double>& takes, const std::vector<double>& clear) const;
    double watts(const Face& f) const { return f.conducts * (f.kelvin - f.sees); }
    std::vector<double>& shines() { return leaves; }           // W/m2 of each face, where the next exchange starts
private:
    std::vector<double> grid[3];
    std::vector<short> owner;
    std::vector<size_t> first;                   // the pairs of each face
    std::vector<int> other;
    std::vector<float> weight;                   // m2
    std::vector<double> outside, all, leaves;    // outside: W that arrive from there. all: m2 of all what it sees. leaves: W/m2
};

#endif // RADIATION_H
