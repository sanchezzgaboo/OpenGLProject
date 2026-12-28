#ifndef SHAPES_H
#define SHAPES_H

#include "language/tape.h"

#include <functional>
#include <glm/glm.hpp>

// Points, curves and surfaces that are written with their coordinates, such as (cos(t), sin(t)), r = 1 + cos(theta)
// or rho = 2 + cos(3 phi). Each coordinate is a function of the parameters: none for a point, one for a curve and
// two for a surface.
struct Shape {
    enum class System {
        Cartesian,                               // x, y, z
        Cylindrical,                             // distance to the z axis, angle around it, z. In 2D without z
        Spherical,                               // distance to the origin, angle around the z axis, angle from it
        Physics                                  // the same with the angles in the other order
    } system = System::Cartesian;
    struct Parameter {
        enum Edge { Number, Reach, MinusReach };  // the last two follow the visible part of the graph
        std::string name;
        double low = 0, high = 1;
        Edge lowEdge = Number, highEdge = Number;
        double line = 0;                         // distance between the lines on a surface, or 0
        double from(double reach) const { return lowEdge == Number ? low : lowEdge == Reach ? reach : -reach; }
        double to(double reach) const { return highEdge == Number ? high : highEdge == Reach ? reach : -reach; }
    };
    std::vector<NodePtr> parts;                  // two or three
    std::vector<std::shared_ptr<const LongFunction>> functions;     // the same, to calculate them
    std::vector<Parameter> parameters;
    bool degrees = false;
    std::string content;                         // equal only when the shape is equal

    bool flat() const { return parts.size() == 2; }
    bool follows() const;                        // some limit depends on what is visible
    // values[i] has count values of the parameter i. Where there is no point it gives NaN
    std::vector<glm::dvec3> run(const double* const* values, size_t count, double from = 0, double part = 1) const;
};

using Path = std::vector<glm::dvec3>;

// Part of the graph that is visible, and the size of a pixel
struct Sight { glm::dvec3 low, high, pixel; double reach; };

// Points of a curve, with more of them where it turns. It is cut where it jumps or has no value.
// sketch: only some points, for a function that takes long
std::vector<Path> followShape(const Shape& shape, const Sight& sight, bool sketch = false);
// The same for any function that gives the points at some values of its parameter, which goes from low to high
using Pointer = std::function<std::vector<glm::dvec3>(const std::vector<double>&)>;
std::vector<Path> followPoints(const Pointer& run, double low, double high, const Sight& sight, bool sketch = false);
// The part of the lines that is inside of a box
std::vector<Path> clipPaths(const std::vector<Path>& paths, glm::dvec3 low, glm::dvec3 high);

// The arrows of a vector field, whose functions have x, y and maybe z. strength: from 0 to 1, compared with the others
struct Arrow { glm::dvec3 from, to; float strength; };
// spacing: between two arrows, in units of the graph
std::vector<Arrow> arrowsOf(const Shape& field, const Sight& sight, glm::dvec3 spacing);

// A surface as triangles
struct PatchMesh {
    struct Vertex { glm::vec3 point, normal; glm::vec2 lines; };    // lines: there is one where it is a whole number
    std::vector<Vertex> vertices;
    std::vector<unsigned int> indices;
};
// size: points along each parameter
PatchMesh meshOf(const Shape& shape, const Sight& sight, int size, double from = 0, double part = 1);

#endif // SHAPES_H
