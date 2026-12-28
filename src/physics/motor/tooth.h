#ifndef TOOTH_H
#define TOOTH_H

#include "physics/fem/fem.h"

#include <memory>
#include <vector>

// The iron and the air between a tooth of the stator and one of the rotor, with finite elements. A stepper motor has many equal
// teeth, so only one is calculated, with the next ones at its sides. The unknown is the scalar potential, in amperes: 0 inside of
// the rotor and "mmf" inside of the stator. All is for each metre of depth.

struct ToothShape {
    double pitch = 1.382e-3, gap = 0.05e-3;      // metres
    double stator = 0.42, rotor = 0.42;          // width of the teeth, as part of the pitch
    double depth = 0.6e-3;                       // of the slots
    FemMaterial iron;
    int across = 48;                             // columns of the mesh in one pitch. A multiple of 4
    std::string key() const;
};
// The mesh is made of rectangles, and both teeth have their sides in its lines, also when the rotor moves
struct ToothMesh {
    int across = 0;
    std::vector<double> y;                       // of the rows, from the rotor to the stator
    int root = 0, face = 0, front = 0, top = 0;  // rows: bottom and end of the teeth of the rotor, and end and bottom of the ones of the stator
    int stator = 0, rotor = 0;                   // columns of each tooth
};
struct ToothState { double flux = 0, coenergy = 0; int steps = 0; std::vector<double> potential; };
ToothMesh meshTooth(const ToothShape& s);
// moved: columns that the rotor moved, 0 when the teeth are in front. start: a potential near the solution, or empty
ToothState solveTooth(const ToothShape& s, const ToothMesh& m, int moved, double mmf, const std::vector<double>& start = {});

// All the positions and all the potentials. The flux is a sum of cosines of the position, whose sizes are cubic curves of the
// potential, and the coenergy is its exact integral. So the force and the flux come from one function, and no energy is lost
class ToothTable {
public:
    ToothShape shape;
    ToothMesh mesh;
    // It remembers the last ones. The tooth of the motors of the list is already calculated, in tooth_table.h
    static std::shared_ptr<const ToothTable> make(const ToothShape& s, double most, bool again = false);
    struct Value { double coenergy, flux, force, stiff, slope, cross; };      // force: dW/d angle. stiff, slope and cross: d2W/d angle2, dflux/dmmf and dflux/dangle
    // angle: 2 pi for each pitch. teeth and each: a pole with this many teeth, where each one is at this angle from the last one
    Value at(double angle, double mmf) const;
    std::vector<double> together(int teeth, double each) const;               // what each cosine keeps when those teeth are added
    Value at(double angle, double mmf, const std::vector<double>& keeps) const;
    double most() const { return levels_.back(); }
    int harmonics() const { return harmonics_; }
    // Tesla in the middle of each rectangle, as x and y, for the nearest position and potential of the table. It is slow: about 0.05 s
    std::vector<glm::vec2> field(int position, int level) const;
    int positions() const { return positions_; }                              // from the teeth in front until half a pitch
    int level(double mmf) const;
    const std::vector<double>& levels() const { return levels_; }
    const std::vector<double>& fluxes() const { return flux_; }               // of each position, in all the levels
    double seconds = 0;

private:
    int harmonics_ = 0, positions_ = 0;
    std::vector<double> levels_;
    std::vector<double> value_, bend_, sum_;     // of each harmonic in each level: the flux, its second derivative, and the coenergy
    std::vector<double> flux_;
};

#endif // TOOTH_H
