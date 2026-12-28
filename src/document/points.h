#ifndef POINTS_H
#define POINTS_H

#include "document/graph.h"

// Points of interest of a curve: where it crosses the axes and the other curves, its maximums and its minimums
struct InterestingPoint {
    enum class Type { AxisX, AxisY, Extreme, Intersection } type;
    double x, y;
};

struct CurveToSearch {
    Kind kind = Kind::Empty;                               // CurveY, CurveX or Implicit
    std::shared_ptr<const LongFunction> function;          // of x, of y, or of both
};

// Part of the graph that is visible, and the size of a pixel
struct SearchArea { double x0, y0, x1, y1, pixelX, pixelY; };

// When a curve crosses something too many times, such as sin(1000x) and the axis, those points are left out.
// part: receives the points found until then, before each curve that takes long
std::vector<InterestingPoint> findPoints(const CurveToSearch& curve, const std::vector<CurveToSearch>& others, const SearchArea& area,
                                         const std::function<void(const std::vector<InterestingPoint>&)>& part = nullptr);

// Calculates them in a Job when something changes, and keeps the last ones
class PointsFinder {
public:
    ~PointsFinder() { if (job_) job_->cancel(); }
    // id: expression whose points are needed, or 0. busy: the long curves are still being drawn, and their points wait
    void update(const Graph& graph, int id, const SearchArea& area, bool busy = false);
    const std::vector<InterestingPoint>& points() const { return points_; }
    bool searching() const { return job_ && !job_->done(); }

private:
    struct Shared;                                         // with the Job
    std::shared_ptr<Shared> shared_;
    JobPtr job_;
    std::string wanted_;
    int id_ = 0;
    long version_ = -1;
    std::vector<InterestingPoint> points_;
};

#endif // POINTS_H
