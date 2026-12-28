// Volume and centre of a solid: boxes that are completely inside or outside, and the others are divided. See region3d.h
#include "numeric/region3d.h"
#include "base/background.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {

struct Points {                          // many places in one call
    const Tape& f;
    std::vector<double> x, y, z, v;
    void add(const glm::dvec3& p) { x.push_back(p.x); y.push_back(p.y); z.push_back(p.z); }
    void clear() { x.clear(); y.clear(); z.clear(); }
    void run() {
        v.resize(x.size());
        for (size_t i = 0; i < x.size(); i += Tape::BLOCK) {
            const int n = (int)std::min<size_t>(Tape::BLOCK, x.size() - i);
            const double* in[] = {&x[i], &y[i], &z[i]};
            if (!f.run(in, n, &v[i], nullptr)) for (int k = 0; k < n; k++) {       // one by one, because some of them have no real value
                const double* one[] = {&x[i + (size_t)k], &y[i + (size_t)k], &z[i + (size_t)k]};
                if (!f.run(one, 1, &v[i + (size_t)k], nullptr)) v[i + (size_t)k] = NAN;
            }
            Background::spend((long)(n * f.cost()));
        }
    }
};

// Is there a place of the cube of this half side where F < 0 on its faces? 1: yes, 0: no, -1: nobody knows
int reaches(const Tape& f, double R) {
    struct Square { double u, v; };
    bool unsure = false;
    for (int face = 0; face < 6; face++) {
        const int a = face / 2;
        const double w = face % 2 ? R : -R;
        std::vector<Square> now{{-R, -R}};
        double h = 2 * R;
        for (int depth = 0; depth < 30 && !now.empty(); depth++) {
            h /= 2;
            std::vector<Square> next;
            for (const Square& s : now) for (int k = 0; k < 4; k++) next.push_back({s.u + (k & 1 ? h : 0), s.v + (k & 2 ? h : 0)});
            now.clear();
            for (size_t i = 0; i < next.size(); i += Tape::BLOCK) {
                const size_t n = std::min<size_t>(Tape::BLOCK, next.size() - i);
                std::vector<Interval> x[3], r(n);
                std::vector<double> p[3], v(n);
                for (size_t k = 0; k < n; k++) {
                    const Square& s = next[i + k];
                    x[a].push_back({w, w}); x[(a + 1) % 3].push_back({s.u, s.u + h}); x[(a + 2) % 3].push_back({s.v, s.v + h});
                    p[a].push_back(w); p[(a + 1) % 3].push_back(s.u + 0.5 * h); p[(a + 2) % 3].push_back(s.v + 0.5 * h);
                }
                const Interval* in[] = {x[0].data(), x[1].data(), x[2].data()};
                f.run(in, (int)n, r.data());
                const double* at[] = {p[0].data(), p[1].data(), p[2].data()};
                if (f.run(at, (int)n, v.data(), nullptr)) for (const double q : v) if (q < 0) return 1;
                Background::spend((long)(5 * n * f.cost()));
                for (size_t k = 0; k < n; k++) { if (r[k].high < 0) return 1; if (!(r[k].low > 0)) now.push_back(next[i + k]); }
            }
            if (now.size() > 6000) break;
        }
        unsure = unsure || !now.empty();
    }
    return unsure ? -1 : 0;
}

} // namespace

SolidSize measureSolid(const Tape& f, int depth) {
    SolidSize out;
    const double far = 98765.4321 * 1.37;              // nothing special happens there
    const int outside = reaches(f, far);
    out.unsure = outside < 0;
    if (outside) return out;
    out.closed = true;
    struct Box { double x, y, z; };                    // its corner. All of them have the same size, that can be another one in each direction
    using Size = glm::dvec3;
    std::vector<Box> now;
    const auto divide = [&](std::vector<Box>& boxes, const Size& h, std::vector<Box>* inside) {
        std::vector<Box> next;
        std::vector<Interval> x, y, z, r;
        for (size_t i = 0; i < boxes.size(); i += Tape::BLOCK) {
            const size_t n = std::min<size_t>(Tape::BLOCK, boxes.size() - i);
            x.clear(); y.clear(); z.clear(); r.resize(n);
            for (size_t k = 0; k < n; k++) { const Box& b = boxes[i + k]; x.push_back({b.x, b.x + h.x}); y.push_back({b.y, b.y + h.y}); z.push_back({b.z, b.z + h.z}); }
            const Interval* in[] = {x.data(), y.data(), z.data()};
            f.run(in, (int)n, r.data());
            Background::spend((long)(4 * n * f.cost()));
            for (size_t k = 0; k < n; k++) {
                if (r[k].low > 0) continue;
                if (inside && r[k].high < 0) inside->push_back(boxes[i + k]); else next.push_back(boxes[i + k]);
            }
        }
        boxes = std::move(next);
    };
    const auto parts = [&](const std::vector<Box>& boxes, const Size& h) {
        std::vector<Box> next;
        next.reserve(8 * boxes.size());
        for (const Box& b : boxes) for (int k = 0; k < 8; k++) next.push_back({b.x + (k & 1 ? h.x : 0), b.y + (k & 2 ? h.y : 0), b.z + (k & 4 ? h.z : 0)});
        return next;
    };
    // First only its limits, each time in a smaller box
    glm::dvec3 start(-far);
    Size size(2 * far);
    for (int pass = 0; pass < 40; pass++) {
        now = {{start.x, start.y, start.z}};
        Size h = size;
        for (int d = 0; d < 5; d++) { h *= 0.5; now = parts(now, h); divide(now, h, nullptr); }
        if (now.empty()) { out.empty = true; return out; }
        glm::dvec3 low(INFINITY), high(-INFINITY);
        for (const Box& b : now) { const glm::dvec3 c(b.x, b.y, b.z); low = glm::min(low, c); high = glm::max(high, c + h); }
        bool smaller = false;
        for (int a = 0; a < 3; a++) {
            const double wide = high[a] - low[a];
            if (wide > 0.8 * size[a]) continue;
            smaller = true;
            start[a] = 0.5 * (low[a] + high[a]) - 0.5031 * wide; size[a] = 1.0062 * wide;
        }
        if (!smaller) break;
    }
    now = {{start.x, start.y, start.z}};
    Size h = size;
    double volume = 0;
    glm::dvec3 moment(0), low(INFINITY), high(-INFINITY);
    const auto touch = [&](const Box& b, const Size& h) { const glm::dvec3 c(b.x, b.y, b.z); low = glm::min(low, c); high = glm::max(high, c + h); };
    for (int d = 0; d < depth; d++) {
        h *= 0.5;
        now = parts(now, h);
        std::vector<Box> inside;
        divide(now, h, &inside);
        const double cell = h.x * h.y * h.z;
        for (const Box& b : inside) { volume += cell; moment += cell * (glm::dvec3(b.x, b.y, b.z) + 0.5 * h); touch(b, h); }
        if (now.size() > 600000) break;
    }
    out.sure = volume;
    // The last boxes: four lines in each one, along the direction in which F changes more, and the places where they cross F = 0.
    // Only the sign of F counts: with several inequalities it can be much smaller inside than outside.
    // The boxes that have an edge of the solid are divided three times more, because there four lines are not enough.
    Points p{f, {}, {}, {}, {}};
    struct Line { glm::dvec3 from; int axis; size_t box; };
    struct Half { size_t line; double end, full, bare, fullValue, bareValue, small; int same; };     // from its end that is full: until where F < 0, and from where it is not
    struct Last { Box at; Size size; };
    std::vector<Last> ends;
    std::vector<Line> lines;
    lines.reserve(4 * now.size());
    const double gauss[2] = {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)};
    for (int level = 0; !now.empty(); level++) {
        p.clear();
        for (const Box& b : now) for (int k = 0; k < 8; k++) p.add({b.x + (k & 1 ? h.x : 0), b.y + (k & 2 ? h.y : 0), b.z + (k & 4 ? h.z : 0)});
        p.run();
        std::vector<Box> edges;
        for (size_t i = 0; i < now.size(); i++) {
            double c[8], most = 0, mean = 0, rise[3] = {}, bent = 0;
            for (int k = 0; k < 8; k++) { c[k] = p.v[8 * i + (size_t)k]; if (std::isfinite(c[k])) most = std::max(most, std::fabs(c[k])); }
            for (int k = 0; k < 8; k++) {
                if (!std::isfinite(c[k])) c[k] = most;                                  // without a value it is outside
                mean += c[k] / 8;
                for (int a = 0; a < 3; a++) rise[a] += (k >> a & 1 ? c[k] : -c[k]) / 8;
            }
            for (int k = 0; k < 8; k++) bent = std::max(bent, std::fabs(c[k] - mean - (k & 1 ? rise[0] : -rise[0]) - (k & 2 ? rise[1] : -rise[1]) - (k & 4 ? rise[2] : -rise[2])));
            const double slope[3] = {std::fabs(rise[0]), std::fabs(rise[1]), std::fabs(rise[2])};
            if (level < 3 && bent > 0.04 * (slope[0] + slope[1] + slope[2]) && edges.size() < 40000) { edges.push_back(now[i]); continue; }
            const double enough = 0.98 * std::max({slope[0], slope[1], slope[2]});       // the first one of those that are almost equal, so the boxes that touch choose the same
            const int axis = slope[0] >= enough ? 0 : slope[1] >= enough ? 1 : 2, u = (axis + 1) % 3, w = (axis + 2) % 3;
            for (int k = 0; k < 4; k++) {
                glm::dvec3 q(now[i].x, now[i].y, now[i].z);
                q[u] += h[u] * gauss[k & 1]; q[w] += h[w] * gauss[k >> 1];
                lines.push_back({q, axis, ends.size()});
            }
            ends.push_back({now[i], h});
        }
        h *= 0.5;
        now = parts(edges, h);
        std::vector<Box> inside;
        divide(now, h, &inside);
        const double cell = h.x * h.y * h.z;
        for (const Box& b : inside) { volume += cell; moment += cell * (glm::dvec3(b.x, b.y, b.z) + 0.5 * h); touch(b, h); }
    }
    const auto along = [&](const Line& l, double at) { glm::dvec3 q = l.from; q[l.axis] += ends[l.box].size[l.axis] * at; return q; };
    p.clear();
    for (const Line& l : lines) for (int k = 0; k < 3; k++) p.add(along(l, 0.5 * k));
    p.run();
    std::vector<char> seen(ends.size(), 0);
    const auto fill = [&](const Line& l, double a, double b) {                           // F < 0 between these two places
        const Last& e = ends[l.box];
        const double part = 0.25 * e.size.x * e.size.y * e.size.z * (b - a);
        if (!(part > 0)) return;
        volume += part;
        moment += part * along(l, 0.5 * (a + b));
        if (!seen[l.box]) { seen[l.box] = 1; touch(e.at, e.size); }
    };
    std::vector<Half> halves;
    for (size_t i = 0; i < lines.size(); i++) for (int k = 0; k < 2; k++) {
        const double a = p.v[3 * i + (size_t)k], b = p.v[3 * i + (size_t)k + 1], x = 0.5 * k, y = x + 0.5;
        if (a < 0 && b < 0) fill(lines[i], x, y);
        else if (a < 0) halves.push_back({i, x, x, y, a, b, 1e-6 * std::min(-a, std::fabs(b)), 0});
        else if (b < 0) halves.push_back({i, y, y, x, b, a, 1e-6 * std::min(-b, std::fabs(a)), 0});
    }
    // The rule of the false position, that divides by two the side that does not move (Illinois)
    std::vector<double> at;
    for (int pass = 0; pass < 40 && !halves.empty(); pass++) {
        p.clear();
        at.clear();
        for (const Half& s : halves) {
            double part = pass % 4 != 3 && std::isfinite(s.bareValue) ? s.fullValue / (s.fullValue - s.bareValue) : 0.5;
            if (!(part >= 0 && part <= 1)) part = 0.5;
            at.push_back(s.full + part * (s.bare - s.full));
            p.add(along(lines[s.line], at.back()));
        }
        p.run();
        size_t kept = 0;
        for (size_t i = 0; i < halves.size(); i++) {
            Half s = halves[i];
            const double v = p.v[i];
            if (v < 0) { s.full = at[i]; s.fullValue = v; if (s.same < 0) s.bareValue *= 0.5; s.same = -1; }
            else { s.bare = at[i]; s.bareValue = v; if (s.same > 0) s.fullValue *= 0.5; s.same = 1; }
            const bool found = std::fabs(v) <= s.small;
            if (!found && std::fabs(s.bare - s.full) > 1e-4) { halves[kept++] = s; continue; }
            const double edge = found ? at[i] : 0.5 * (s.full + s.bare);
            fill(lines[s.line], std::min(s.end, edge), std::max(s.end, edge));
        }
        halves.resize(kept);
    }
    out.volume = volume;
    out.empty = !(volume > 0);
    if (volume > 0) { out.centre = moment / volume; out.low = low; out.high = high; }
    for (int k = 0; k < 3; k++) if (std::fabs(out.centre[k]) < 1e-5 * size[k]) out.centre[k] = 0;
    return out;
}
