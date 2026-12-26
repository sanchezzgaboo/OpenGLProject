#ifndef WIRE_H
#define WIRE_H

#include <complex>
#include <string>

// Round wires of a coil: their gauge, how the turns are placed, and what they lose when the current alternates. See docs/FEM.md
struct Gauge {
    double copper = 0;                           // diameter of the metal of one strand, in metres. 0: no gauge was written
    int strands = 1;                             // insulated and twisted together (Litz wire), when there are more than one
    double wide = 0;                             // of a foil, in metres: each turn is a sheet as tall as the coil, and "copper" is its thickness. 0: a round wire
    double strand() const;                       // diameter with its enamel
    double outer() const;                        // of the whole wire
    double area() const;                         // of the metal of all its strands
};
double gaugeDiameter(double awg);                // in metres
bool isFoil(const std::string& text);            // "foil 0.2"
// "AWG 24", "24 AWG", "foil 0.2" or a diameter in mm. value: calculates a formula. 0 when it cannot be read
double wireDiameter(const std::string& text, double (*value)(const std::string&, void*), void* context);

// How the turns are placed: complete layers, one over the other
struct Layers { int each = 0, count = 0; double thick = 0; };            // turns of a full layer, layers, and metres of all of them
Layers layersOf(const Gauge& wire, double turns, double length);          // on a leg
Layers layersInRing(const Gauge& wire, double turns, double hole);        // through the hole of a ring, where each layer has less space. count 0: it does not fit

// Electric field between two layers. The enamel has a permittivity of 3.5, and the insulation between two coils 3
// The metres of air from a flat plane to a sheet of metal that has the same capacitance as a layer of these wires. half: of air, from the plane to the enamel
double rowDistance(const Gauge& wire, double half);
// Capacitance between the ends of a coil of some layers, that go and come back one over the other. The voltage grows with each turn. first: metres around its hole. 0 with only one layer
double layerCapacitance(const Gauge& wire, double turns, int each, double first);

// The wires are not drawn one by one. Together they are a material with these properties (Meeker 2011 and 2012, that fits solutions of
// round wires with finite elements), for a sinusoidal field.
// skin: its resistance divided by the one of a constant current, only for the current of its own
// mu: relative permeability. Its imaginary part is what the field of all the turns loses in them (proximity)
struct Wound { double skin = 1; std::complex<double> mu = 1; };
Wound woundMaterial(double diameter, double fill, double conductivity, double hertz);
// The same for sheets, exact when the field goes along them (Dowell, 1966). With both, each layer has what its own current and the one of the others lose in it
Wound woundFoil(double thickness, double fill, double conductivity, double hertz);
Wound woundOf(const Gauge& wire, double fill, double conductivity, double hertz);
// Conductivity for heat across the wires, that are in enamel (Hashin and Shtrikman)
double woundHeat(double metal, double fill);

#endif // WIRE_H
