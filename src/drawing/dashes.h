#ifndef DASHES_H
#define DASHES_H

#include <glm/glm.hpp>
#include <vector>

// Dashed and dotted lines. The graphics card draws a curve point by point and does not know its length, so the
// processor follows the line and gives each piece the length that there is before it.

using Line = std::vector<glm::vec2>;                 // in pixels from the lower corner

// From the samples of a curve: value and 1 when there is a jump before the next one, see Samples.shader.
// start and spacing: place of the samples along the axis. value * scale + origin: place across it
std::vector<Line> followCurve(const std::vector<float>& samples, double start, double spacing, double origin, double scale, bool vertical, glm::vec2 size);
// Where a grid of values changes its sign (marching squares). cell: pixels between two values
std::vector<Line> followEquation(const std::vector<float>& values, int width, int height, float cell);

struct DashPiece { glm::vec2 a, b; float phase, period; };
// A place of the graph where the phase is known. With them the dashes do not move when the graph does
struct DashAnchor { glm::dvec2 point; float phase; };
// corner: coordinates of the lower corner. pixel: size of one
std::vector<DashPiece> dashes(const std::vector<Line>& lines, float period, std::vector<DashAnchor>& anchors, glm::dvec2 corner, glm::dvec2 pixel, glm::vec2 size);

#endif // DASHES_H
