#ifndef REGIONS_H
#define REGIONS_H

#include "language/tape.h"

#include <functional>
#include <vector>

// Parts of the graph of F = 0 that need to be drawn. Interval arithmetic gives all the values
// that F can take in a square or a cube: when 0 is not one of them, that part is empty.
// J. Tupper, "Reliable two-dimensional graphing methods", 2001, and M. Keeter, "Massively
// parallel rendering of complex closed-form implicit surfaces", 2020, use the same idea.

struct Tile { float x, y, size, filled; };       // in pixels from the lower corner

// x0, y0: coordinates of the lower corner. inequality: 0, or the sign of F in the filled region
std::vector<Tile> findTiles(const Tape& tape, double x0, double y0, double pixelX, double pixelY, int width, int height, double margin, int inequality);

const int CELLS = 32;                            // on each side of the cube
// For each cell 0 when it can have a solution, or n + 1 when it is in an empty block of 2^n cells
std::vector<unsigned char> findCells(const Tape& tape, double range);

// The same as Samples.shader, calculated by the processor with 16 digits: for each sample, its value
// minus origin, and 1 when the curve jumps before the next one. pixel is the size of one across the axis
std::vector<float> sampleCurve(const Tape& tape, double center, double step, int count, double origin, double pixel);
// from and part: see LongFunction::run
std::vector<float> sampleCurve(const LongFunction& f, double center, double step, int count, double origin, double pixel, double from, double part);

#endif // REGIONS_H
