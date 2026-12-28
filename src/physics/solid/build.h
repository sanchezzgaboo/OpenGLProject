#ifndef BUILD_H
#define BUILD_H

#include "physics/solid/wire.h"

#include <glm/glm.hpp>
#include <memory>
#include <string>
#include <vector>

// Parts that are built with their sizes: cores, blocks, cylinders and coils. Their place and their sizes are in the unit of the graph.
// The same part gives its section with the plane z = 0, for the calculation in 2D, and the whole body, for the one in 3D.
struct BuildPart {
    enum Kind { Core, Block, Cylinder, Coil, Sink, Room };       // Sink: fins that go up from a plate. "turns" is how many, "axis" is along them, and "leg" is the plate. Room: walls around a box of air
    enum Shape { Window, E, U, Pot };            // of a core. Pot: it turns around the axis y
    enum Around { Square, Round, Ring };         // what is inside of a coil. Ring: the wire goes around the body of a ring
    int id = 0;
    int kind = Block, shape = Window, around = Square;
    std::string material;
    glm::dvec3 at{0};                            // its center
    int axis = 1;                                // of a cylinder and of a coil: x, y or z
    double width = 1, height = 1, depth = 1;     // of a core and a block. Of a square coil, width and depth are the ones of its hole
    double leg = 1;                              // of a core: its central leg, or all of them when there is only one window
    double gap = 0;                              // of a core or a ring
    double contact = 0;                          // of a core: what is left between its two halves, in all their legs at the height of its center
    double radius = 1, hole = 0;                 // of a cylinder and a ring. Of a round coil, hole is the radius of its hole
    double length = 1, thick = 0.5;              // along the axis, and of the wire over its hole. Of a sink and a room: of each fin or wall
    double turns = 1;
    // Of a coil with a gauge. Then "thick" is calculated from its layers
    Gauge wire;
    Layers layers;
    double over = -1;                            // it goes around the last coil of the same place, this far from it. Negative: it has its own hole

    bool inside(const glm::dvec3& p) const;      // of its material, or of its wire
    bool indoors(const glm::dvec3& p) const;     // in the box of a room
    glm::dvec3 center() const;                   // of its mass
    std::vector<double> fins() const;            // where the center of each one is, from the one of the sink
    bool hits(const BuildPart& other) const;     // the wire of this coil, against a core or another coil
    bool aligned() const;                        // all its faces are parallel to the axes
    void bounds(glm::dvec3& low, glm::dvec3& high) const;
    void planes(std::vector<double> (&out)[3]) const;         // where its faces are, for the grid
    // The faces around its gap, where the field changes in a distance as short as the gap
    void edges(std::vector<double> (&out)[3]) const;
    // Current vector potential of a coil with 1 A in all its turns together: its curl is the density of current. In 1 / unit
    // slack: the wire starts this far from its hole, so round iron that is made of small bricks does not enter in it
    glm::dvec3 potential(const glm::dvec3& p, double slack = 0) const;
    glm::dvec3 density(const glm::dvec3& p) const;            // of the same current, in 1 / unit^2
    double turnLength() const;                   // the mean one
    double wireArea() const;                     // of the section of all the turns
    double fill(double unit) const;              // part of it that is metal. unit: metres of 1. 0 without a gauge
    // Its radius when it is seen from its axis: transverse coordinates of a place
    void local(const glm::dvec3& p, double& u, double& v, double& w) const;
    int first() const { return axis == 0 ? 1 : 0; }           // the directions that are not its axis
    int second() const { return axis == 2 ? 1 : 2; }
    double potWall() const, potPlate() const;    // of a pot, with the same section of iron in all its parts
};

// A piece of the section of a part with the plane z = 0
struct Section {
    enum Role { Body, Air, Forward, Back };      // Forward: the current comes to the viewer. Air: a window or a gap
    int role = Body;
    bool ring = false;                           // a disc or a ring, and if not a rectangle
    glm::dvec2 center{0}, half{0};
    double inner = 0, outer = 0;
    double slot = 0;                             // only this height of the ring at its right side, for a gap
    std::vector<std::string> sides() const;      // formulas that are negative inside
};
// round: the drawing turns around the axis y, so only the side x > 0 is used
std::vector<Section> sectionOf(const BuildPart& part, bool round);

// What can be written about each kind of part
struct Dimension { const char *name, *label, *usual, *help; };
std::vector<Dimension> dimensionsOf(const BuildPart& part);
double& dimension(BuildPart& part, const std::string& name);

// The faces of the parts, to draw them
struct Model {
    struct Vertex { glm::vec3 place, normal, color; };
    std::vector<Vertex> vertices;
    std::vector<unsigned int> indices;
    std::vector<int> owner;                      // part of each vertex
    std::vector<glm::vec3> edges;                // pairs
    float opacity = 1;
    glm::vec4 clip{0};                           // what is beyond this plane is not seen: normal and distance. Normal 0: nothing
    double scale = 1;                            // the places are multiplied by it
};
// size: of the squares of the faces. north: direction of a magnet, or 0
void addPart(Model& model, const BuildPart& part, int owner, double size, const glm::dvec3& north);
glm::vec3 materialColor(const std::string& material);

#endif // BUILD_H
