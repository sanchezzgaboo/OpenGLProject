#ifndef GAS_VIEW_H
#define GAS_VIEW_H

#include "physics/air/gas_film.h"

// What the graphics card draws of a gas, see Gas.shader (in the plane) and Cloud.shader (in the space)
struct GasView {
    enum Show { Dye, Heat, Speed, Swirls, Pressure, Shocks, SHOWS };
    std::shared_ptr<const GasFrame> a, b;        // the moment is between them
    float part = 0;                              // 0: a, 1: b
    double lapse = 0;                            // seconds between them
    int c[3] = {1, 1, 1};
    glm::dvec3 low{0}, high{0};                  // corners, in the graph
    double step = 1;                             // metres
    int show = Dye;
    float most = 1;                              // value of the last color
    float rest = 0;                              // speed of the wind, that is not seen in 3D
    float light = 1;                             // of the smoke
    float kelvin = 293;
    bool cut = false, open = true;               // in 3D: a plane as the one in 2D, or a cloud. open: without the parts that are in front of it
    int axis = 2;                                // that is constant in the plane
    double place = 0;                            // of the plane, in the graph
    bool walls = false;                          // some solids are not parts, and they are painted with their bricks
    glm::vec3 ink{0.7f};                         // color of them
    bool heats = false;                          // the solids also have a temperature
    std::shared_ptr<const std::vector<unsigned char>> cover;          // how much of each brick is solid
    bool same(const GasView& o) const { return a == o.a && b == o.b && part == o.part && show == o.show && heats == o.heats && most == o.most && rest == o.rest && light == o.light && cover == o.cover && low == o.low && high == o.high && cut == o.cut && open == o.open && axis == o.axis && place == o.place && walls == o.walls && ink == o.ink; }
};
glm::vec3 gasColor(int show, double part);       // of 9 of them, that the shaders mix. In ui_gas.cpp
bool gasSigned(int show);                        // its colors have two sides
struct FieldScale;
glm::vec3 scaleColor(const FieldScale& scale, double part);        // the ones of the film, or strengthColor

#endif // GAS_VIEW_H
