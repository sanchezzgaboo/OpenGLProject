#ifndef DESIGN_H
#define DESIGN_H

#include "physics/solid/solid.h"

// The circuit of a transformer or of an inductor, from its field in 3D: what goes in a simulator of circuits. See docs/FEM.md
struct Design {
    std::string error, warning;
    bool transformer = false, finished = false;
    double hertz = 0;
    double on = 0;                               // 0: a sine. If not, the voltage is square, for this part of each half turn. Then all the amounts are the ones of a sine with the same power
    struct Coil {
        int id = 0, number = 0;                  // of the list, and of the winding
        double turns = 0, area = 0;              // area: of its metal in m2, or 0
        double direct = 0, ohms = 0;             // resistance with a constant current, and at this frequency. With a square voltage, the one that has the same losses as all its sines
        double inductance = 0;                   // with the other coil open
        std::complex<double> amperes = 0;        // the largest ones, as all the amounts that alternate
        double watts = 0;
        double farads = 0;                       // between its layers. 0: not known
    } coil[2];
    // Transformer: R1 + leak1, then Rc and Lm in parallel, then an ideal transformer ratio : 1, and leak2 + R2
    double ratio = 1, mutual = 0, main = 0, leak1 = 0, leak2 = 0, joined = 0;      // joined: k
    double leakage() const { return coil[0].inductance - mutual * mutual / coil[1].inductance; }    // from the first coil, when the second one is a short circuit
    double coreOhms = 0, coreWatts = 0;          // 0: nothing is lost
    double field = 0, limit = 0;                 // teslas in the leg, and the ones where it saturates. 0: not known
    double volts = 0, open = 0, loaded = 0;      // of the source, and of the second coil without its load and with it
    double between = 0;                          // farads from one coil to the other one, that the noise crosses. 0: not known
    double resonance() const;                    // hertz where the coils and their layers oscillate alone, without a load. 0: not known
    double load = 0, given = 0, taken = 0;       // ohms, and watts that arrive to it and that come out of the source
    // Inductor: the inductance for small changes, over a constant current
    std::vector<glm::dvec2> curve;               // amperes, henries
    double saturates = 0;                        // amperes where it has lost 10 %. 0: not known
    double current = 0;                          // of its coil
    std::string spice() const;
    double change = NAN;                         // of the main inductance, from the calculation with larger bricks
};
struct DesignPicture { std::shared_ptr<const Design> design; };

// Losses of a core with a square voltage by the ones of a sine with the same largest field: the improved formula of Steinmetz (iGSE) of Venkatachalam and others, 2002
double squareLoss(double exponent, double on);

Design designOf(const MaterialRequest& request, int bricks);     // without the curve
void bend(Design& design, const MaterialRequest& request, int bricks, const std::function<void()>& send);     // the curve of an inductor
void solveDesign(const MaterialRequest& request, const std::function<void(DesignPicture)>& send);
using DesignSolver = Newest<MaterialRequest, DesignPicture>;

#endif // DESIGN_H
