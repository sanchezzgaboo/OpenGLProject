#ifndef GAS_HEAT_H
#define GAS_HEAT_H

#include "physics/air/gas.h"
#include "physics/air/radiation.h"

// The temperature inside of the solids of a gas, in its same bricks: they conduct, some of them produce heat, and their surfaces radiate and
// take the light of the sun. The air says how much heat went through each face, and the surfaces say to the air how warm they are. A step here is as
// long as some of the air. It is implicit, so it has no limit of length. See docs/GAS.md
class GasSolids {
public:
    explicit GasSolids(const GasProblem& p);
    std::vector<int> slot;                       // of each brick of the gas: its place in the lists of below, or -1 for the air
    std::vector<double> kelvin, arrived;         // of each solid brick. arrived: J from the air since the last step. In the plane, for each metre
    std::vector<float> share;                    // the surface is this part of the way from the center of the brick to the one of the air
    void step(double seconds);                   // of the air: the solids live p.faster times more
    void report(std::vector<GasHeat>& out);      // the means since the last time that it was called
    void keep(std::vector<double>& out) const;
    bool resume(const std::vector<double>& from);
    int rounds = 0;                              // of the last step

private:
    struct Body { double watts = 0, capacity = 0, half = 0; bool fixed = false; int bricks = 0; double gives = 0, radiates = 0, sun = 0; };      // of each brick: W, J/K, and W/K to its surface. The last three are J of all of it
    std::vector<Body> bodies;
    std::vector<short> body;
    std::vector<int> next[3];                    // the solid brick after each one, or -1
    std::vector<float> joins[3];                 // W/K between them
    std::unique_ptr<Radiation> light;
    std::vector<int> behind;                     // the brick of each face that radiates
    std::vector<double> lit, leaves;             // W of the sun and W that are radiated, of each face
    std::vector<double> diagonal, wanted, r, z, d, q;
    double faster = 1, since = 0;
};

#endif // GAS_HEAT_H
