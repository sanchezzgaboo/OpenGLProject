// The equations of the heat in 3D, for solid_heat.cpp and solid_time.cpp. The unknown is the difference with the temperature of the air
#ifndef SOLID_HEAT_H
#define SOLID_HEAT_H

#include "physics/solid/solid.h"
#include "physics/solid/solid_matrix.h"

struct SolidHeat {
    FemProblem f;
    int c[3] = {};                               // bricks
    SolidMatrix m;
    std::vector<short> own;                      // part of each brick, or -1
    std::vector<double> size, volume;            // m3 of each brick, and of all the bricks of each part
    std::vector<double> loses, kept;             // W/K to the air, and J/K, of each brick
    std::vector<double> joined;                  // what comes from the parts with a fixed temperature

    explicit SolidHeat(SolidSolution& s);
    void keep(const SolidSolution& s, double slope);         // adds what the bricks keep when their temperature changes. slope: 1/s
    std::vector<double> sources(SolidSolution& s) const;     // with the losses that s has
    void write(SolidSolution& s, const std::vector<double>& x) const;
};

#endif // SOLID_HEAT_H
