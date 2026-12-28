#ifndef SIMULATION_H
#define SIMULATION_H

#include "base/background.h"
#include "language/expression.h"
#include "physics/equations/mechanics.h"

#include <atomic>
#include <memory>
#include <string>
#include <vector>

// Equations that evolve in time: ordinary ones, such as a'' = -9.8 sin(a), and partial ones, such as u_t = 0.1 u_xx, in one, two
// or three dimensions. Any number of them together, with any formula. The space is a grid with central differences of second order.
//
// Names: u, u_t, u_tt... are the unknowns, and u_x, u_xx, u_xy, u_txx... their derivatives in space.

struct SimulationOptions {
    int dimensions = 1;                          // when the equations have derivatives in space
    std::string low, high, time;                 // empty: 0 or -1, 1 and 10
    int points = 0;                              // along each side. 0: automatic
    bool plane = false;                          // ordinary: one value against another one, and not against the time
    bool rods = false;                           // from the origin to the first point, and to the next ones
    int slice = 2;                               // in 3D: xy, xz or yz, as in FieldOptions, but counted by its normal: x, y or z
    std::string at;                              // its place
    bool volume = true, cut = false;             // in 3D: the whole block, and that plane
    double opacity = 0.5;                        // of the block
    int colors = 0;                              // 0: from purple to yellow, 1: from blue to white, as something hot
    std::string rate;                            // seconds of the equation in each second. Empty: automatic
    // Calculated from the texts
    double from = 0, to = 1, seconds = 10, offset = 0;

    std::string text() const;                    // for the file, only what is not normal
    void set(const std::string& name, const std::string& value);
};

struct SimulationRequest {
    enum Edge { Fixed, Slope, Loop };            // its value, its derivative, or joined with the other side
    struct Side { Edge edge = Fixed; NodePtr value; };       // null: 0
    struct Equation {
        std::string name;
        int id = 0, order = 1;                   // in time
        NodePtr right;                           // u_t = right
        std::vector<NodePtr> start;              // u, u_t... at t = 0, as functions of the place
        Side sides[2];                           // left and right. With more dimensions the first one is for all the sides
        int part = 0;                            // of its first series, when a line has several unknowns
    };
    // Calculated from the unknowns. With 2 or 3 parts it is a point. restriction: it is the multiplier of that one, and it has no formula
    struct Measure { std::string name; int id = 0; std::vector<NodePtr> parts; int restriction = -1; };
    std::vector<Equation> equations;
    std::vector<Measure> measures;
    std::shared_ptr<const Mechanics> mechanics;  // the equations have no right side, because they are inside of L or H. See mechanics.h
    int dimensions = 0;                          // of the space. 0: ordinary equations
    double low = 0, high = 1, seconds = 10;
    int points = 0;                              // 0: automatic
    Values constants;
    Functions functions;
    std::string key;                             // equal only when the result is equal
    void makeKey();
    size_t series() const { size_t n = 0; for (const auto& e : equations) n += e.order; for (const auto& m : measures) n += m.parts.size(); return n; }
};

// It is filled by another thread, one frame after another. Only the first "ready" frames can be read
class Simulation {
public:
    explicit Simulation(SimulationRequest r);
    void run();                                  // all the frames. Any problem goes to error()

    const SimulationRequest request;
    struct Series { std::string name; int id, part; bool unknown; };     // unknown: of an equation, and not a Measure
    std::vector<Series> series;                  // for each equation u, u_t..., and then the parts of the measures
    int size = 1;                                // points along each side
    size_t cells = 1;
    double step = 0;                             // between two points
    double place(int i) const { return request.low + step * i; }

    int count = 1;                               // frames, from 0 to seconds
    double time(int frame) const { return request.seconds * frame / std::max(count - 1, 1); }
    int ready() const { return ready_.load(std::memory_order_acquire); }
    bool finished() const { return finished_.load(std::memory_order_acquire); }
    const float* frame(int k, int s) const { return frames_[k].data() + s * cells; }
    double at(double time, int s, size_t cell) const;        // between two frames
    std::pair<double, double> limits(int s) const;           // of all the frames that are ready

    // When it finished
    const std::string& error() const { return error_; }
    const char* method() const { return method_; }
    long steps() const { return steps_; }
    long evaluations() const { return evaluations_; }
    const std::vector<double>& last() const { return last_; }     // unknowns at the end, with all their digits
    double energy(int frame) const { return energies_.empty() ? NAN : energies_[frame]; }      // of a system with L or H, of a frame that is ready
    bool moved() const { return moved_; }        // the start did not respect the restrictions, and it is another one

private:
    std::vector<std::vector<float>> frames_;
    std::vector<std::vector<std::pair<float, float>>> limits_;    // of each frame and series
    std::atomic<int> ready_{0};
    std::atomic<bool> finished_{false};
    std::string error_;
    const char* method_ = "";
    long steps_ = 0, evaluations_ = 0;
    std::vector<double> last_, energies_;
    bool moved_ = false;
    friend class Evolution;
};

// Does it in another thread. The last one stays until the next one has something to show
class Simulator {
public:
    ~Simulator() { clear(); }
    void ask(const std::shared_ptr<const SimulationRequest>& request);     // null: nothing
    void clear();
    const std::shared_ptr<const Simulation>& now() const { return now_; }
    JobPtr job() const { return job_ && !job_->done() ? job_ : nullptr; }

private:
    JobPtr job_;
    std::shared_ptr<Simulation> next_;
    std::shared_ptr<const Simulation> now_;
};

#endif // SIMULATION_H
