#ifndef LINE_H
#define LINE_H

#include "base/newest.h"
#include "language/tape.h"

#include <complex>
#include <string>
#include <vector>

// A transmission line: a source with its resistance, a line whose impedance can change along it, Z(x), a stub, and a load.
// x goes from the source, 0, to the load. Lengths in metres, time in ns, frequencies in MHz.

struct LineOptions {
    bool evolves = false;                        // since the source is connected. If not, one frequency after a long time
    int load = 0;                                // 0: with R, L and C. 1: open. 2: a short circuit
    bool parallel = false;                       // R, L and C
    bool stub = false, open = false;             // a piece of line that starts at some place of this one. open: its end
    bool current = false, smith = true, sweep = true;    // what is drawn
    std::string frequency, length, factor, loss, volts, source, ohms, henries, farads, place, piece, own, span, low, high;
    // Calculated from the texts. henries in nH and farads in pF: 0 when there are none
    double megahertz = 100, metres = 3, speed = 0.66, decibels = 0, amplitude = 1, inside = 50, R = 100, L = 0, C = 0;
    double from = 0.5, size = 0.25, stubOhms = 50;      // the stub: metres from the load, and its length
    double nanoseconds = 0, first = 0, last = 0;        // first and last: MHz of the sweep

    double wave() const { return 299.792458 * speed / megahertz; }       // metres
    double across() const { return metres / (0.299792458 * speed); }     // ns that a wave needs
    std::string text() const;
    void set(const std::string& name, const std::string& value);
};
struct LineRequest {
    LineOptions options;
    std::shared_ptr<const Tape> impedance, voltage;      // Z(x) and V(t). Null: the one of the source, and a step
    std::string content;
    std::string key() const;
};
struct LinePicture {
    using Complex = std::complex<double>;
    LineRequest request;
    std::string error;
    int cells = 0;
    double step = 0;                             // metres of each cell
    std::vector<double> ohms;                    // of each cell
    double reference = 50;                       // ohms of the center of the chart
    // One frequency. At the cells + 1 places, the largest value with its phase
    std::vector<Complex> volts, amperes, seen;   // seen: impedance towards the load
    Complex load = 0, input = 0;
    double swr = 1, given = 0, arrives = 0;      // in the last piece of line. Watts that enter in the line, and that arrive to the load
    std::vector<std::pair<double, Complex>> sweep;       // MHz and impedance at the source
    // In time
    std::vector<double> times, start, end;       // ns, and volts at both ends in all the steps
    std::vector<std::vector<float>> frames, currents;
    std::vector<double> frameTimes;
};

std::complex<double> reflection(std::complex<double> z, double reference);
void solveLine(const LineRequest& request, const std::function<void(LinePicture)>& send);
using LineSolver = Newest<LineRequest, LinePicture>;

#endif // LINE_H
