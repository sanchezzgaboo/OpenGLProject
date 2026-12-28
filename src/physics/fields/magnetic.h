#ifndef MAGNETIC_H
#define MAGNETIC_H

#include "base/background.h"
#include "drawing/shapes.h"

#include <functional>
#include <map>
#include <mutex>

// Magnetic field of wires in the air, with the law of Biot and Savart. Each wire is a line of straight segments, whose field
// has an exact formula, so nothing has to be divided in elements and the space has no end.
// The coordinates are in the unit of the graph. The currents are in amperes and the field in teslas.
struct Wire {
    std::vector<glm::dvec3> points;          // on the curve
    double current = 1;
    bool closed = false;
    double length = 0;
};

// The curve as wires: several when it has holes. reach: see Shape::Parameter. A curve that goes until the edge of the graph, as a
// straight line does, is calculated until very far from it, as if it had no end
std::vector<Wire> makeWires(const Shape& curve, double current, double reach);
bool endless(const Shape& curve);

class MagneticField {
public:
    // turn: how much a segment can turn, in radians. With 0.12 the error is less than 1e-4 when the place is farther than a segment, and
    // 0 uses all the points, for a place that is near a wire. unit: metres of each unit of the graph. radius: of the wires, in units of the graph. Inside of them the field goes to 0 in the center
    MagneticField(const std::vector<Wire>& wires, double unit, double radius, double turn = 0);
    glm::dvec3 at(const glm::dvec3& place) const;
    std::vector<glm::dvec3> at(const std::vector<glm::dvec3>& places) const;    // with all the cores
    int segments() const { return count_; }
    std::vector<glm::dvec3> nodes() const;   // the ends of the segments

private:
    std::vector<double> x_, y_, z_, w_;
    int count_ = 0;
    double scale_, thin_;
};

// A line that follows the field, with its strength at each point
struct FieldLine { Path points; std::vector<double> strength; bool closed = false; int side = 0; };

struct FieldOptions {
    bool lines = true, arrows = false, slice = true;
    bool space = false;                      // lines and arrows in all the box, and not only from the plane
    bool volume = false;                     // the colors of all the space, that can be seen through
    double opacity = 0.5;                    // of them
    int plane = 1;                           // xy, xz or yz
    std::string at;                          // place of the plane, that can have the names of other lines
    int density = 12;                        // lines that fit across the box
    int unit = 1;                            // m, cm or mm
    std::string radius;                      // of the wires
    int metal = 0;                           // copper or aluminium
    std::string temperature, frequency;      // of the wires, in degrees Celsius, and of the current, in hertz
    // Calculated from the texts
    double offset = 0, thickness = 0.05, degrees = 20, hertz = 0;

    double conductivity() const;             // in S/m

    static double metres(int unit) { return unit == 0 ? 1 : unit == 1 ? 0.01 : 0.001; }
    std::string text() const;                // for the file, only what is not normal
    void set(const std::string& name, const std::string& value);
    glm::dvec3 place(double a, double b) const;          // a point of the plane
};

// Lines that start at the plane, or in all the box from -range to range. They are never nearer than 2 range/density where they start
std::vector<FieldLine> fieldLines(const MagneticField& field, const FieldOptions& options, double range);
FieldLine followField(const MagneticField& field, glm::dvec3 start, double range, double near);

// Resistance and inductance of each wire, in ohms and henries. NAN when it does not have one
struct WireValues {
    double resistance = NAN;                 // of each metre when it has no end
    double inductance = NAN;                 // only of a closed wire, with the part inside of it
    std::map<int, double> mutual;            // with the other closed ones, by their id
    double flux = NAN;                       // of all of them through it, in Wb
};
struct WireGroup { int id; std::vector<Wire> wires; bool endless = false; };           // of one line of the list
std::map<int, WireValues> wireValues(const std::vector<WireGroup>& groups, const FieldOptions& options);

// What the graph asks for, and what is calculated for it
struct FieldRequest {
    struct Line { int id; std::shared_ptr<const Shape> shape; double current; };
    struct Point { int id; glm::dvec3 place; };
    std::vector<Line> wires, probes;             // a probe is a curve that only measures
    std::vector<Point> points;
    FieldOptions options;
    double range = 5;
    bool moving = false;                         // the plane has always the same number of points
    std::string key() const;                     // equal only when the picture is equal
};
struct FieldPicture {
    struct WireInfo { bool closed = false, endless = false; double length = 0; };
    struct Probe { std::vector<double> strength; double length = 0, circulation = 0; bool closed = false; };   // circulation: of B, in T m
    struct FieldArrow { glm::dvec3 from, to; double strength; };
    std::map<int, WireInfo> wires;               // these three, by the id of the expression
    std::map<int, Probe> probes;
    std::map<int, WireValues> values;            // empty while they are not ready
    std::map<int, glm::dvec3> points;
    std::shared_ptr<const MagneticField> field;  // with all the segments
    FieldOptions options;
    double range = 5, low = 0, high = 0;         // low, high: of the colors that fit it, in teslas. Both 0: there is no field
    int size = 0;                                // points of each side of the plane
    std::shared_ptr<const std::vector<float>> slice;           // log10 of the strength, or the strength when it is linear
    int depth = 0;                               // points of each side of the whole space
    std::shared_ptr<const std::vector<float>> cloud;           // the same there, by x, y and z
    bool linear = false;
    std::function<glm::dvec3(const glm::dvec3&)> measure;      // the field at a place, or null
    std::shared_ptr<const std::vector<FieldLine>> lines;       // only their parts inside of the box
    std::vector<FieldArrow> arrows;
};
struct FieldLimits { double low = 0, high = 0; };          // of the strength, in teslas
// The ones of several pictures together, such as all the places of a slider
FieldLimits limitsOf(const std::vector<FieldRequest>& requests);

// The limits of the colors that are on the screen. While a slider moves they are the ones of all its range, so they do not change
// and the same color is always the same strength. Without a slider, they change only when the field changes a lot
struct FieldScale {
    double low = 0, high = 0;                    // in teslas
    bool linear = false;                         // without logarithms
    int colors = -1;                             // the ones of a film of the air (GasView::Show), or -1: see strengthColor
    double part(double strength) const;          // its place in the colors, from 0 to 1
    // all: the limits of the range of the sliders, or null. moving: something is changing with the mouse. True while the colors change
    bool follow(const FieldPicture& picture, const FieldLimits* all, bool moving, double seconds);

private:
    double goalLow_ = 0, goalHigh_ = 0;
    void fit(FieldLimits limits);
};
// send is called several times, each one with more parts
void solveField(const FieldRequest& request, const std::function<void(FieldPicture)>& send);

// Does it in another thread. The last picture stays until the next one is ready
class FieldSolver {
public:
    ~FieldSolver() { clear(); }
    void ask(const FieldRequest& request);
    bool receive();                              // true when there is a new picture
    void clear();
    const std::shared_ptr<const FieldPicture>& now() const { return now_; }
    JobPtr job() const { return job_ && !job_->done() ? job_ : nullptr; }

private:
    struct Channel { std::mutex mutex; std::shared_ptr<FieldPicture> next; std::atomic<bool> useful{false}; };
    std::string wanted_;
    JobPtr job_;
    std::shared_ptr<Channel> channel_;
    std::shared_ptr<const FieldPicture> now_;
};

// Surface of a wire, with its real radius
PatchMesh tubeOf(const std::vector<Path>& paths, double radius);

glm::vec3 strengthColor(double part);        // from 0, the weakest, to 1
std::string teslas(double b, int digits = 4);                // such as 12.6 uT

#endif // MAGNETIC_H
