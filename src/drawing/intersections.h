#ifndef INTERSECTIONS_H
#define INTERSECTIONS_H

#include "drawing/shapes.h"

// The curves where two surfaces cross

struct CrossingSurface {
    std::shared_ptr<const LongFunction> height;  // z = f(x, y)
    std::shared_ptr<const LongFunction> level;   // F(x, y, z) = 0
    std::shared_ptr<const Shape> shape;          // or with two parameters
};

// Inside of the cube from -range to range. The points are exact, up to the last digits of a double.
// Where the surfaces only touch, without crossing, nothing is found
std::vector<Path> crossingCurves(const CrossingSurface& a, const CrossingSurface& b, double range);

#endif // INTERSECTIONS_H
