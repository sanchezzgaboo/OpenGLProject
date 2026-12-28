#ifndef GAS_ROOM_H
#define GAS_ROOM_H

#include "physics/air/gas_film.h"
#include "physics/fem/materials.h"

// The pieces of the graph as the walls and the sources of a gas
struct GasRoom {
    std::string error;                           // when it cannot be calculated
    GasProblem problem;
    GasFilmInfo info;                            // without the name and the graph
    glm::dvec3 low{0}, high{0};                  // of the space that is calculated, in units of the graph
    glm::dvec3 usualLow{0}, usualHigh{0};        // the ones when nothing is written
    double usualSpan = 1, usualSound = 0;
    bool slowed = false;                         // the sound is slower than the real one
    double reynolds = 0, steps = 0;              // about
    double seconds(double rate) const { return steps * problem.bricks() / rate; }
    size_t walls = 0;                            // bricks
    double usualFaster = 1;                      // see GasProblem::faster
    int thin = -1;                               // id of a piece that is thinner than a brick and a half, so a part of it would not be there
    double thickness = 0;                        // of it, metres
    struct Outline { int id; bool solid; std::vector<glm::dvec2> points; };      // of each piece in the plane: pairs, in the graph
    std::vector<Outline> lines;
    std::vector<unsigned char> cover;            // how much of each one is solid, to draw their border
};
// bricks: with false only the sizes, that is very fast
GasRoom roomOf(const MaterialRequest& request, bool bricks);
// All that changes the result. Not the colors of the drawing or what is shown
std::string gasKey(const MaterialRequest& request);
// Something in it is hot, so its temperatures are what matters
bool gasHeats(const MaterialRequest& request);

#endif // GAS_ROOM_H
