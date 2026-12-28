#ifndef REGION3D_H
#define REGION3D_H

#include "language/tape.h"

#include <glm/glm.hpp>

// The size of a solid region, F(x, y, z) < 0.
//
// A box is divided in 8, and again, only where the surface can be: intervals of F say which boxes are completely inside or outside
// (R. E. Moore, "Interval Analysis", 1966). In the last ones four lines look for the places where F = 0.

struct SolidSize {
    bool closed = false;                 // or it goes on without end
    bool unsure = false;                 // nobody knows if it is closed
    bool empty = false;
    double volume = 0, sure = 0;         // sure: of the boxes that are certainly inside, so volume is never less than it
    glm::dvec3 centre{0};                // of its volume
    glm::dvec3 low{0}, high{0};          // a box around it
};
SolidSize measureSolid(const Tape& f, int depth = 7);

#endif // REGION3D_H
