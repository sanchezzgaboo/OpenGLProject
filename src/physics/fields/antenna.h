#ifndef ANTENNA_H
#define ANTENNA_H

#include "physics/fields/magnetic.h"

#include <array>
#include <complex>

// Antennas made of thin wires, with the method of moments. The current of each wire is a line of straight pieces between nodes, and
// each piece acts on all the others with e^(-j k r)/r, so with N nodes it is a system of N equations.
// Phasors are maximum values with e^(j w t). Everything here is in metres, hertz, volts and amperes.
struct AntennaWire {
    int id = 0;
    std::vector<glm::dvec3> points;              // on the curve
    bool closed = false;
    bool fed = true;
    std::complex<double> volts = 1;
    double feed = -1;                            // place of the source, from 0 to 1. Negative: the middle, or the start when it is closed
};
struct AntennaSetup {
    std::vector<AntennaWire> wires;
    double radius = 1e-3;
    double conductivity = 0;                     // in S/m. 0: perfect
    bool ground = false;                         // a perfect one, at z = 0
};

class Antenna {
public:
    using Complex = std::complex<double>;
    // highest: frequency for which the pieces are short enough
    Antenna(const AntennaSetup& setup, double highest);

    struct Feed { int id; glm::dvec3 place; Complex volts, amperes; Complex impedance() const { return volts / amperes; } };
    struct Solution {
        double frequency = 0;
        std::vector<Feed> feeds;
        std::vector<std::array<Complex, 2>> current;     // of each piece, at its two ends
        double power = 0, lost = 0;              // that goes in, and that heats the wires, in watts
    };
    Solution solve(double frequency) const;      // the most expensive part
    // Direction with the angle from z and the angle around it. The two parts of the field, times the distance, in volts
    std::array<Complex, 2> far(const Solution& s, double theta, double phi) const;
    std::array<Complex, 3> electric(const Solution& s, const glm::dvec3& place) const;    // in V/m
    std::array<Complex, 3> magnetic(const Solution& s, const glm::dvec3& place) const;    // in A/m

    struct Piece { int wire, from, to; glm::dvec3 a, b, along; double length; };          // from, to: nodes
    const std::vector<Piece>& pieces() const { return pieces_; }
    int unknowns() const { return (int)basis_.size(); }
    const std::string& warning() const { return warning_; }

private:
    AntennaSetup setup_;
    std::vector<Piece> pieces_;
    // Half of a triangle: 1 at one end of a piece, 0 at the other one
    struct Half { int piece, end; double sign; };
    struct Basis { Half halves[2]; int count; };
    std::vector<Basis> basis_;
    struct Source { int id, basis; glm::dvec3 place; Complex volts; double sign; };
    std::vector<Source> sources_;
    std::string warning_;
};

// Gain in all the directions
struct Pattern {
    int rows = 0, columns = 0;                   // angles from z, from 0 to pi, and around it, from 0 to 2 pi. Both ends are included
    std::vector<double> gain;                    // not in decibels
    double radiated = 0;                         // in watts
    double highest = 0, theta = 0, phi = 0;      // the largest gain and where it is
};
Pattern patternOf(const Antenna& antenna, const Antenna::Solution& s, int rows, int columns);

// Impedance for each length of a round wire, with the skin effect
std::complex<double> wireImpedance(double frequency, double radius, double conductivity);

// Integral of dl dl' / r along two straight pieces, with r at least the radius: what gives an inductance (Neumann)
double neumann(const glm::dvec3& a0, const glm::dvec3& a1, const glm::dvec3& b0, const glm::dvec3& b1, double radius);

struct AntennaOptions {
    std::string frequency, radius, low, high, at;        // in MHz, and in units of the graph
    int unit = 0;                                // m, cm or mm
    bool copper = false, ground = false, pattern = true, decibels = true, impedance = false;     // impedance: what the plot has, and not the SWR
    int field = 0;                               // nothing, its strength or the wave
    int plane = 1;                               // xy, xz or yz
    double range = 5;                            // of the view at the start
    // Calculated from the texts
    double megahertz = 30, thickness = 0.005, from = 15, to = 45, offset = 0;

    std::string text() const;
    void set(const std::string& name, const std::string& value);
};

struct AntennaRequest {
    struct Line { int id; std::shared_ptr<const Shape> shape; bool fed; std::complex<double> volts; double feed; };
    struct Point { int id; glm::dvec3 place; };
    std::vector<Line> wires;
    std::vector<Point> points;                   // that measure the field
    AntennaOptions options;
    double range = 1;
    std::string key() const;
};
struct AntennaPicture {
    AntennaRequest request;
    std::string error, warning;
    std::vector<Antenna::Feed> feeds;
    double power = 0, efficiency = 1;
    Pattern pattern;
    glm::dvec3 center{0};                        // of the pattern
    std::map<int, std::pair<double, double>> points;     // largest electric and magnetic field, in V/m and A/m
    int pieces = 0;
    std::vector<glm::dvec3> nodes;               // their ends, in the graph
    std::map<int, std::vector<double>> currents; // strength along each wire, by the id of the expression
    // The field in the plane
    int size = 0;
    std::vector<float> strength;                 // the largest value in a turn
    std::vector<std::complex<float>> wave;       // the part along the axis where it is larger
    int axis = 2;
    double typical = 0;                          // strength for the colors
    bool noSweep = false;                        // it needs too many pieces
    std::vector<std::pair<double, std::complex<double>>> sweep;          // MHz and impedance of the first source
};

class AntennaSolver {
public:
    ~AntennaSolver() { clear(); }
    void ask(const AntennaRequest& request);
    bool receive();
    void clear();
    const std::shared_ptr<const AntennaPicture>& now() const { return now_; }
    JobPtr job() const { return job_ && !job_->done() ? job_ : nullptr; }

private:
    struct Channel { std::mutex mutex; std::shared_ptr<AntennaPicture> next; std::atomic<bool> useful{false}; };
    std::string wanted_;
    JobPtr job_;
    std::shared_ptr<Channel> channel_;
    std::shared_ptr<const AntennaPicture> now_;
};
void solveAntenna(const AntennaRequest& request, const std::function<void(AntennaPicture)>& send);

double standingWave(std::complex<double> impedance, double line = 50);   // ratio

#endif // ANTENNA_H
