// The field of the wires: their pieces, the field, resistance and inductance, and the lines that follow it. See magnetic.h
#include "physics/fields/magnetic.h"
#include "physics/fields/antenna.h"

#include "base/background.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <unordered_map>

#if defined(HAVE_AVX2_KERNELS) && defined(_MSC_VER)
#include <intrin.h>
#endif

using glm::dvec3;
static const double PI = 3.14159265358979323846;

void magneticBasic(const double* x, const double* y, const double* z, const double* w, int count, double thin, const double* place, double* out);
#ifdef HAVE_AVX2_KERNELS
void magneticAvx2(const double* x, const double* y, const double* z, const double* w, int count, double thin, const double* place, double* out);
#endif
bool processorHasAvx2();                     // in tape.cpp

static const auto KERNEL = [] {
#ifdef HAVE_AVX2_KERNELS
    if (processorHasAvx2()) return magneticAvx2;
#endif
    return magneticBasic;
}();

// ------------------------------------------------------------------ Wires

static bool exists(const dvec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }

static double angleBetween(const dvec3& a, const dvec3& b) {
    const double la = glm::length(a), lb = glm::length(b);
    return la == 0 || lb == 0 ? 0 : std::atan2(glm::length(glm::cross(a, b)), glm::dot(a, b));
}

bool endless(const Shape& curve) { return curve.follows(); }

static const size_t MOST = 40000;            // segments of a wire

// Points of the curve, with more of them where it turns. A straight part has only its ends. False when there are too many
static bool sample(const Shape& curve, double low, double high, std::vector<Path>& out) {
    struct Point { double t; dvec3 p; };
    const auto calculate = [&](const std::vector<double>& t) { const double* values[] = {t.data()}; return curve.run(values, t.size()); };
    // Two halves that turn less than this are one arc. A corner is divided until it is very small
    const double most = 0.03, straight = 1e-7;
    const int first = 257;
    std::vector<double> t;
    for (int i = 0; i <= first; i++) t.push_back(i == first ? high : low + (high - low) * i / first);
    std::vector<dvec3> p = calculate(t);
    std::vector<Point> points;
    double size = 0;
    dvec3 before(NAN);
    for (int i = 0; i <= first; i++) {
        points.push_back({t[i], p[i]});
        if (exists(p[i])) { if (exists(before)) size = std::max(size, glm::length(p[i] - before)); before = p[i]; }
    }
    std::vector<char> open(first, 1), bent(first, 0);
    bool enough = true;
    for (int level = 0; level < 40; level++) {
        std::vector<double> middles;
        for (size_t i = 0; i + 1 < points.size(); i++) if (open[i]) for (const double part : {0.5, 0.381}) middles.push_back(points[i].t + (points[i + 1].t - points[i].t) * part);
        if (middles.empty()) break;
        if (points.size() > MOST) { enough = false; break; }
        const std::vector<dvec3> places = calculate(middles);
        Background::spend((long)places.size() * 4);
        std::vector<Point> next;
        std::vector<char> nextOpen, nextBent;
        size_t k = 0;
        for (size_t i = 0; i + 1 < points.size(); i++) {
            const Point &a = points[i], &b = points[i + 1];
            next.push_back(a);
            if (!open[i]) { nextOpen.push_back(0); nextBent.push_back(bent[i]); continue; }
            const Point m = {middles[k], places[k]};
            const dvec3 other = places[k + 1];
            k += 2;
            const bool one = exists(a.p), two = exists(b.p), in = exists(m.p);
            if (!one && !two && !in) { nextOpen.push_back(0); nextBent.push_back(0); continue; }
            if (!one || !two || !in) {                           // the end of a piece is between them
                const bool small = (b.t - a.t) < 1e-12 * (high - low);
                nextOpen.push_back(!small); nextBent.push_back(0);
                if (!small) { next.push_back(m); nextOpen.push_back(1); nextBent.push_back(0); }
                continue;
            }
            // The other place finds a turn that the middle does not see, such as a whole one
            const double turn = std::max(angleBetween(m.p - a.p, b.p - m.p), angleBetween(other - a.p, b.p - other));
            const double chord = std::max(glm::length(b.p - a.p), glm::length(m.p - a.p));
            if (turn <= straight || chord <= 1e-9 * size) { nextOpen.push_back(0); nextBent.push_back(0); continue; }
            const char again = turn > most && chord > 1e-6 * size;
            next.push_back(m);
            nextOpen.push_back(again); nextOpen.push_back(again); nextBent.push_back(1); nextBent.push_back(1);
        }
        next.push_back(points.back());
        points = std::move(next); open = std::move(nextOpen); bent = std::move(nextBent);
    }
    out.clear();
    Path path;
    const auto finish = [&] { if (path.size() > 1) out.push_back(path); path.clear(); };
    for (size_t i = 0; i < points.size(); i++) {
        if (!exists(points[i].p)) { finish(); continue; }
        const dvec3& q = points[i].p;
        if (!path.empty() && glm::length(q - path.back()) <= 1e-12 * size) continue;
        // Straight pieces that follow each other are only one
        if (path.size() > 1 && i > 0 && !bent[i - 1] && angleBetween(path.back() - path[path.size() - 2], q - path.back()) < 1e-9) path.back() = q;
        else path.push_back(q);
    }
    finish();
    return enough;
}

// The segments between points of a curve are always inside of its turns, so their field has an error of second order. With the points
// moved outwards k h^2/12, where k is the curvature and h the length of the segments, the mean distance between both is 0 and the error
// is of fourth order. See N. McGreivy, C. Zhu, L. Gunderson and S. Hudson, 2021
static Path nodesOf(const Path& p, bool closed) {
    const int n = (int)p.size(), last = n - 1;
    Path out = p;
    if (n < 4) return out;
    for (int i = 0; i < n; i++) {
        if (!closed && (i == 0 || i == last)) continue;
        const dvec3 a = p[i] - p[i == 0 ? last - 1 : i - 1], b = p[i == last ? 1 : i + 1] - p[i];
        const double la = glm::length(a), lb = glm::length(b);
        if (angleBetween(a, b) > 0.45 || la > 3 * lb || lb > 3 * la) continue;         // a corner, or the end of a straight part
        out[i] = p[i] - 2.0 * (b / lb - a / la) / (la + lb) * (la * la + lb * lb) / 24.0;
    }
    return out;
}

// Only the points that are needed, one for each turn of this many radians. The corners stay
static Path fewer(const Path& p, double turn) {
    if (turn <= 0 || p.size() < 4) return p;
    std::vector<double> angle(p.size(), 0);
    double all = 0;
    for (size_t i = 1; i + 1 < p.size(); i++) all += angle[i] = angleBetween(p[i] - p[i - 1], p[i + 1] - p[i]);
    const double step = all / std::ceil(all / turn);                    // so the last one is as long as the others
    Path out{p[0]};
    double sum = 0;
    for (size_t i = 1; i + 1 < p.size(); i++) {
        sum += angle[i];
        const bool corner = angle[i] > 0.3, change = glm::length(p[i + 1] - p[i]) > 4 * glm::length(p[i] - p[i - 1]) || glm::length(p[i] - p[i - 1]) > 4 * glm::length(p[i + 1] - p[i]);
        if (sum > step * (1 - 1e-9) - 0.5 * angle[i + 1] || corner || change) { out.push_back(p[i]); sum = 0; }
    }
    out.push_back(p.back());
    return out;
}

std::vector<Wire> makeWires(const Shape& curve, double current, double reach) {
    std::vector<Path> paths;
    const auto& t = curve.parameters.at(0);
    if (!(curve.follows() && sample(curve, t.from(1e4 * reach), t.to(1e4 * reach), paths) && !paths.empty())) sample(curve, t.from(reach), t.to(reach), paths);
    std::vector<Wire> out;
    // The two ends of a closed curve that starts in the middle of a piece
    for (Path& path : paths) {
        Wire w;
        w.points = std::move(path);
        w.current = current;
        dvec3 low = w.points[0], high = low;
        for (size_t i = 0; i < w.points.size(); i++) { low = glm::min(low, w.points[i]); high = glm::max(high, w.points[i]); if (i) w.length += glm::length(w.points[i] - w.points[i - 1]); }
        w.closed = w.points.size() > 3 && glm::length(w.points.front() - w.points.back()) < 1e-7 * glm::length(high - low);
        if (w.closed) w.points.back() = w.points.front();
        out.push_back(std::move(w));
    }
    return out;
}

// ------------------------------------------------------------------ Field

MagneticField::MagneticField(const std::vector<Wire>& wires, double unit, double radius, double turn) : scale_(1e-7 / unit), thin_(radius * radius) {
    for (const Wire& w : wires) {
        if (w.points.size() < 2 || w.current == 0) continue;
        if (!x_.empty()) w_.push_back(0);
        const Path nodes = nodesOf(fewer(w.points, turn), w.closed);
        for (size_t i = 0; i < nodes.size(); i++) {
            x_.push_back(nodes[i].x); y_.push_back(nodes[i].y); z_.push_back(nodes[i].z);
            if (i) w_.push_back(w.current);
        }
    }
    count_ = (int)w_.size();
    for (int i = 0; i < 8 && count_; i++) { x_.push_back(x_.back()); y_.push_back(y_.back()); z_.push_back(z_.back()); w_.push_back(0); }     // the kernel reads some more
}

std::vector<dvec3> MagneticField::nodes() const {
    std::vector<dvec3> all;
    if (count_) for (int i = 0; i <= count_; i++) all.push_back({x_[i], y_[i], z_[i]});
    return all;
}

dvec3 MagneticField::at(const dvec3& p) const {
    dvec3 b(0);
    if (count_) KERNEL(x_.data(), y_.data(), z_.data(), w_.data(), count_, thin_, &p.x, &b.x);
    return b * scale_;
}

std::vector<dvec3> MagneticField::at(const std::vector<dvec3>& places) const {
    std::vector<dvec3> out(places.size());
    const int piece = 64, count = ((int)places.size() + piece - 1) / piece;
    parallelFor(count, [&](int k) {
        const size_t end = std::min(places.size(), (size_t)(k + 1) * piece);
        for (size_t i = (size_t)k * piece; i < end; i++) out[i] = at(places[i]);
        Background::spend(piece * (long)(count_ / 8 + 1));
    });
    return out;
}

// ------------------------------------------------------------------ Resistance and inductance

double FieldOptions::conductivity() const {
    const bool copper = metal == 0;
    return 1 / ((copper ? 1.72e-8 : 2.82e-8) * std::max(1 + (copper ? 0.00393 : 0.00403) * (degrees - 20), 0.01));
}

// The formula of Neumann, mu0/(4 pi) times the integral of dl dl'/r. Two round wires that are apart act as two lines. The radius is only
// needed near the same place of the same wire, where the distance would be 0
std::map<int, WireValues> wireValues(const std::vector<WireGroup>& groups, const FieldOptions& o) {
    const double unit = FieldOptions::metres(o.unit), radius = o.thickness * unit;
    const std::complex<double> each = o.hertz > 0 ? wireImpedance(o.hertz, radius, o.conductivity()) : 1 / (o.conductivity() * PI * radius * radius);
    // Of each metre, because of the field inside of the wire
    const double inside = o.hertz > 0 ? each.imag() / (2 * PI * o.hertz) : 1e-7 / 2;
    std::map<int, WireValues> out;
    std::vector<int> closed;
    struct Piece { dvec3 first, second; int wire; double at; };              // at: the length of the wire until its middle
    std::vector<std::vector<Piece>> pieces;
    std::vector<std::vector<double>> lengths;
    for (const double turn : {0.08, 0.16, 0.3}) {                       // fewer pieces when there are many
        closed.clear(); pieces.clear(); lengths.clear();
        size_t count = 0;
        for (int g = 0; g < (int)groups.size(); g++) {
            const WireGroup& group = groups[g];
            if (group.endless || group.wires.empty() || std::any_of(group.wires.begin(), group.wires.end(), [](const Wire& w) { return !w.closed; })) continue;
            closed.push_back(g);
            pieces.push_back({}); lengths.push_back({});
            for (const Wire& w : group.wires) { double at = 0; const Path p = nodesOf(fewer(w.points, turn), true); for (size_t i = 1; i < p.size(); i++) if (p[i] != p[i - 1]) { const double l = glm::length(p[i] - p[i - 1]) * unit; pieces.back().push_back({p[i - 1] * unit, p[i] * unit, (int)lengths.back().size(), at + l / 2}); at += l; } lengths.back().push_back(at); }
            count += pieces.back().size();
        }
        if (count < 2500) break;
    }
    for (const WireGroup& g : groups) {
        double length = 0;
        for (const Wire& w : g.wires) length += w.length * unit;
        if (length > 0) out[g.id].resistance = each.real() * (g.endless ? 1 : length);
        if (length > 0) out[g.id].inductance = NAN;
    }
    for (size_t a = 0; a < closed.size(); a++) for (size_t b = a; b < closed.size(); b++) {
        const auto &p = pieces[a], &q = pieces[b];
        std::vector<double> sums(p.size());
        parallelFor((int)p.size(), [&](int i) {
            double sum = 0;
            for (size_t j = a == b ? i : 0; j < q.size(); j++) {
                double apart = INFINITY;
                if (a == b && p[i].wire == q[j].wire) {
                    apart = std::fabs(p[i].at - q[j].at);
                    apart = std::min(apart, lengths[a][p[i].wire] - apart) - (glm::length(p[i].second - p[i].first) + glm::length(q[j].second - q[j].first)) / 2;
                }
                sum += (a == b && j > (size_t)i ? 2 : 1) * neumann(p[i].first, p[i].second, q[j].first, q[j].second, apart < 10 * radius ? radius : 1e-3 * radius);
            }
            sums[i] = sum;
            Background::spend((long)q.size() * 8);
        });
        double m = 0;
        for (const double s : sums) m += 1e-7 * s;
        const int i = groups[closed[a]].id, j = groups[closed[b]].id;
        if (a != b) { out[i].mutual[j] = out[j].mutual[i] = m; continue; }
        double length = 0;
        for (const Piece& s : p) length += glm::length(s.second - s.first);
        out[i].inductance = m + inside * length;
    }
    for (const int g : closed) {
        WireValues& v = out[groups[g].id];
        v.flux = v.inductance * groups[g].wires[0].current;
        for (const int h : closed) if (h != g) v.flux += v.mutual[groups[h].id] * groups[h].wires[0].current;
    }
    return out;
}

// ------------------------------------------------------------------ Lines

// The method of Dormand and Prince, of fifth order, with the length of the line as the variable. Between two steps the line is a cubic
FieldLine followField(const MagneticField& field, dvec3 start, double range, double near) {
    const double tolerance = 1e-5 * range, limit = 3 * range, longest = 12 * range, largest = std::min(range / 6, 0.5 * near);
    struct Point { dvec3 p, d; double b; };
    const auto look = [&](const dvec3& p) { const dvec3 b = field.at(p); const double l = glm::length(b); return Point{p, l > 0 && std::isfinite(l) ? b / l : dvec3(0), l}; };
    const Point origin = look(start);
    FieldLine line;
    if (origin.d == dvec3(0)) return line;
    std::vector<Point> parts[2];
    // Most lines do not close, and they pass near themselves again and again. One turn is enough
    struct Passed { dvec3 p; double at; int side; };
    std::vector<Passed> passed;
    for (const int side : {0, 1}) {
        const double sign = side ? -1 : 1;
        std::vector<Point>& out = parts[side];
        out.push_back(origin);
        double h = range / 50, travelled = 0;
        Point now = origin;
        for (int step = 0; step < 2000 && travelled < longest; step++) {
            const dvec3 a = now.d * sign, p = now.p;
            const dvec3 b = look(p + h * (a / 5.0)).d * sign;
            const dvec3 c = look(p + h * (a * (3 / 40.0) + b * (9 / 40.0))).d * sign;
            const dvec3 d = look(p + h * (a * (44 / 45.0) - b * (56 / 15.0) + c * (32 / 9.0))).d * sign;
            const dvec3 e = look(p + h * (a * (19372 / 6561.0) - b * (25360 / 2187.0) + c * (64448 / 6561.0) - d * (212 / 729.0))).d * sign;
            const dvec3 f = look(p + h * (a * (9017 / 3168.0) - b * (355 / 33.0) + c * (46732 / 5247.0) + d * (49 / 176.0) - e * (5103 / 18656.0))).d * sign;
            const Point next = look(p + h * (a * (35 / 384.0) + c * (500 / 1113.0) + d * (125 / 192.0) - e * (2187 / 6784.0) + f * (11 / 84.0)));
            const dvec3 g = next.d * sign;
            const double error = h * glm::length(a * (71 / 57600.0) - c * (71 / 16695.0) + d * (71 / 1920.0) - e * (17253 / 339200.0) + f * (22 / 525.0) - g / 40.0);
            const double change = std::clamp(0.9 * std::pow(tolerance / std::max(error, 1e-300), 0.2), 0.2, 4.0);
            if (error > tolerance && h > 1e-7 * range) { h *= change; continue; }
            if (next.d == dvec3(0)) break;
            // It is a cubic with the direction at both ends. More points where it turns
            const int pieces = std::clamp((int)std::ceil(angleBetween(a, g) / 0.1), 1, 40);
            bool back = false;
            for (int i = 1; i <= pieces && !back; i++) {
                const double u = (double)i / pieces, v = 1 - u;
                const dvec3 q = i == pieces ? next.p : (1 + 2 * u) * v * v * p + u * v * v * h * a + u * u * (3 - 2 * u) * next.p - u * u * v * h * g;
                // The end of the loop
                if (travelled + h * u > 0.5 * near) {
                    const dvec3 before = out.back().p, along = q - before;
                    const double s = std::clamp(glm::dot(start - before, along) / std::max(glm::dot(along, along), 1e-300), 0.0, 1.0);
                    if (glm::length(before + along * s - start) < 0.1 * near) { back = true; break; }
                }
                out.push_back({q, now.d, now.b * v + next.b * u});
            }
            if (back) { out.push_back(origin); line.closed = true; line.side = side; break; }
            travelled += h;
            bool again = false;
            for (const Passed& q : passed) if ((q.side != side || travelled - q.at > 0.8 * near) && glm::length(next.p - q.p) < 0.4 * near) { again = true; break; }
            if (again) break;
            if (travelled > 0.6 * near && (passed.empty() || passed.back().side != side || travelled - passed.back().at > 0.2 * near)) passed.push_back({next.p, travelled, side});
            now = next;
            h = std::min(h * change, largest);
            if (std::max({std::fabs(now.p.x), std::fabs(now.p.y), std::fabs(now.p.z)}) > limit) break;
        }
        Background::spend((long)(out.size() * 6 * (field.segments() / 8 + 1)));
        if (line.closed) break;
    }
    const auto put = [&](const Point& p) { line.points.push_back(p.p); line.strength.push_back(p.b); };
    // From the end of one side to the end of the other, or only the side that came back
    if (!line.closed || line.side) for (size_t i = parts[1].size(); i-- > (line.closed ? 0u : 1u);) put(parts[1][i]);
    if (!line.closed || !line.side) for (const Point& p : parts[0]) put(p);
    return line;
}

dvec3 FieldOptions::place(double a, double b) const { return plane == 0 ? dvec3(a, b, offset) : plane == 1 ? dvec3(a, offset, b) : dvec3(offset, a, b); }

// Seeds from the center to the edges that are not near another line. It is the idea of B. Jobard and W. Lefer, 1997, with whole lines:
// they are nearer where the field is stronger
std::vector<FieldLine> fieldLines(const MagneticField& field, const FieldOptions& options, double range) {
    std::vector<FieldLine> out;
    if (!field.segments()) return out;
    const double apart = 2 * range / std::clamp(options.density, 2, 60), step = options.space ? apart : apart / 3;
    const int half = (int)std::floor(range * 0.98 / step);
    std::vector<dvec3> seeds;
    for (int i = -half; i <= half; i++) for (int j = -half; j <= half; j++) {
        if (!options.space) seeds.push_back(options.place(i * step, j * step));
        else for (int k = -half; k <= half; k++) seeds.push_back({i * step, j * step, k * step});
    }
    const dvec3 center = options.space ? dvec3(0) : options.place(0, 0);
    std::stable_sort(seeds.begin(), seeds.end(), [&](const dvec3& a, const dvec3& b) { return glm::length(a - center) < glm::length(b - center) - 1e-9 * range; });
    // The places of the lines by cells
    std::unordered_map<long long, std::vector<dvec3>> cells;
    const auto cell = [&](const dvec3& p, int k) { return (long long)std::floor(p[k] / apart) + 1000; };
    const auto key = [](long long a, long long b, long long c) { return (a * 4096 + b) * 4096 + c; };
    const auto free = [&](const dvec3& p) {
        for (int a = -1; a <= 1; a++) for (int b = -1; b <= 1; b++) for (int c = -1; c <= 1; c++) {
            const auto found = cells.find(key(cell(p, 0) + a, cell(p, 1) + b, cell(p, 2) + c));
            if (found == cells.end()) continue;
            for (const dvec3& q : found->second) if (glm::length(p - q) < apart * 0.999) return false;
        }
        return true;
    };
    const auto occupy = [&](const FieldLine& line) {
        for (size_t i = 0; i < line.points.size(); i++) {
            const dvec3 a = line.points[i], b = i + 1 < line.points.size() ? line.points[i + 1] : a;
            if (std::max({std::fabs(a.x), std::fabs(a.y), std::fabs(a.z)}) > 1.2 * range) continue;
            const int pieces = std::max(1, (int)std::ceil(glm::length(b - a) / (0.25 * apart)));
            for (int k = 0; k < pieces; k++) { const dvec3 p = a + (b - a) * ((double)k / pieces); cells[key(cell(p, 0), cell(p, 1), cell(p, 2))].push_back(p); }
        }
    };
    const size_t most = options.space ? 220 : 400;
    for (size_t next = 0; next < seeds.size() && out.size() < most;) {
        // Several at the same time. They are far from each other, but one can still pass near the start of another
        std::vector<dvec3> chosen;
        for (; next < seeds.size() && chosen.size() < 8; next++) {
            const dvec3& p = seeds[next];
            if (!free(p)) continue;
            bool near = false;
            for (const dvec3& q : chosen) near = near || glm::length(p - q) < apart * 0.999;
            if (near) break;
            chosen.push_back(p);
        }
        std::vector<FieldLine> lines(chosen.size());
        parallelFor((int)chosen.size(), [&](int i) { lines[i] = followField(field, chosen[i], range, apart); });
        for (size_t i = 0; i < chosen.size(); i++) {
            if (lines[i].points.size() < 2 || !free(chosen[i])) continue;
            occupy(lines[i]);
            out.push_back(std::move(lines[i]));
        }
    }
    return out;
}

// ------------------------------------------------------------------ Picture

// The parts of a line inside of the box
static void clipLine(const FieldLine& line, double range, std::vector<FieldLine>& out) {
    bool open = false;
    for (size_t i = 1; i < line.points.size(); i++) {
        const dvec3 &a = line.points[i - 1], &b = line.points[i], d = b - a;
        double from = 0, to = 1;
        for (int k = 0; k < 3; k++) {
            if (d[k] == 0) { if (std::fabs(a[k]) > range) from = 2; continue; }
            const double s = (-range - a[k]) / d[k], e = (range - a[k]) / d[k];
            from = std::max(from, std::min(s, e));
            to = std::min(to, std::max(s, e));
        }
        if (from > to) { open = false; continue; }
        const double p = line.strength[i - 1], q = line.strength[i];
        if (!open || from > 0) { out.push_back({{a + from * d}, {p + from * (q - p)}}); }
        out.back().points.push_back(to < 1 ? a + to * d : b);
        out.back().strength.push_back(p + to * (q - p));
        open = to == 1;
    }
    if (line.closed && out.size() && out.back().points.size() == line.points.size()) out.back().closed = true;
}

// 1, 2 or 5 by a power of ten, so the colors do not change at each moment while a current changes
static double nice(double v, bool up) {
    const double ten = std::pow(10.0, std::floor(std::log10(v) + 1e-12)), x = v / ten;
    for (const double n : up ? std::vector<double>{1, 2, 5, 10} : std::vector<double>{5, 2, 1}) if (up ? n >= x * 0.999 : n <= x * 1.001) return n * ten;
    return ten;
}

double FieldScale::part(double strength) const { return linear ? high > low ? std::clamp((strength - low) / (high - low), 0.0, 1.0) : 0 : high > low && strength > 0 ? std::clamp(std::log(strength / low) / std::log(high / low), 0.0, 1.0) : 0; }

void FieldScale::fit(FieldLimits l) {
    goalHigh_ = nice(l.high, true);
    goalLow_ = nice(std::clamp(l.low, goalHigh_ * 1e-4, goalHigh_ * 0.1), false);
}

bool FieldScale::follow(const FieldPicture& p, const FieldLimits* all, bool moving, double seconds) {
    if (all && all->high > 0) fit(*all);
    else if (p.high > 0) {
        const bool large = p.high > (moving ? 3 : 1.25) * goalHigh_, small = !moving && (p.high < goalHigh_ / 5 || p.low < goalLow_ / 5 || p.low > goalLow_ * 10);
        if (goalHigh_ <= 0 || large || small) fit({p.low, p.high});
    } else if (!moving) goalLow_ = goalHigh_ = 0;                    // without currents
    if (high <= 0 || goalHigh_ <= 0) { low = goalLow_; high = goalHigh_; return false; }
    const double part = 1 - std::exp(-12 * std::clamp(seconds, 0.0, 0.1));
    const auto near = [&](double& now, double goal) {
        const double away = std::log(goal / now);
        if (std::fabs(away) < 0.003) { now = goal; return true; }
        now *= std::exp(away * part);
        return false;
    };
    const bool first = near(low, goalLow_), second = near(high, goalHigh_);
    return !(first && second);
}

// Without the points nearest to the wires and the ones where the field is almost 0
static FieldLimits limitsOf(std::vector<double>& sizes) {
    const auto at = [&](double part) { const auto i = sizes.begin() + (size_t)(part * (sizes.size() - 1)); std::nth_element(sizes.begin(), i, sizes.end()); return *i; };
    FieldLimits l;
    l.high = at(0.985);
    l.low = std::clamp(at(0.03), l.high * 1e-4, l.high * 0.1);
    return l;
}

FieldLimits limitsOf(const std::vector<FieldRequest>& requests) {
    std::vector<double> lows;
    double high = 0;
    for (const FieldRequest& r : requests) {
        std::vector<Wire> wires;
        for (const auto& line : r.wires) for (Wire& w : makeWires(*line.shape, line.current, r.range)) wires.push_back(std::move(w));
        const MagneticField field(wires, FieldOptions::metres(r.options.unit), r.options.thickness, 0.12);
        if (!field.segments()) continue;
        const int size = 41;
        std::vector<dvec3> places;
        for (int j = 0; j < size; j++) for (int i = 0; i < size; i++) places.push_back(r.options.place(r.range * (2.0 * i / (size - 1) - 1), r.range * (2.0 * j / (size - 1) - 1)));
        std::vector<double> sizes;
        for (const dvec3& b : field.at(places)) if (const double l = glm::length(b); l > 0 && std::isfinite(l)) sizes.push_back(l);
        if (sizes.empty()) continue;
        const FieldLimits l = limitsOf(sizes);
        high = std::max(high, l.high);
        lows.push_back(l.low);
    }
    if (lows.empty()) return {};
    // The one in the middle. The least of all would be almost 0 when a current changes its direction
    std::sort(lows.begin(), lows.end());
    return {std::clamp(lows[lows.size() / 2], high * 1e-4, high * 0.1), high};
}

std::string FieldRequest::key() const {
    std::string text = options.text();
    char n[200];
    if (moving) text += " moving";
    std::snprintf(n, sizeof n, " %.17g %.17g %.17g %.17g %.17g", range, options.offset, options.thickness, options.degrees, options.hertz);
    text += n;
    for (const auto* list : {&wires, &probes}) for (const Line& l : *list) {
        std::snprintf(n, sizeof n, " %c%d %.17g ", list == &wires ? 'w' : 'p', l.id, l.current);
        text += n + l.shape->content;
    }
    for (const Point& p : points) { std::snprintf(n, sizeof n, " b%d %.17g %.17g %.17g", p.id, p.place.x, p.place.y, p.place.z); text += n; }
    return text;
}

void solveField(const FieldRequest& request, const std::function<void(FieldPicture)>& send) {
    const FieldOptions& o = request.options;
    const double range = request.range, unit = FieldOptions::metres(o.unit);
    FieldPicture picture;
    picture.options = o;
    picture.range = range;
    std::vector<Wire> wires;
    std::vector<std::vector<Wire>> found(request.wires.size());
    parallelFor((int)found.size(), [&](int i) { found[i] = makeWires(*request.wires[i].shape, request.wires[i].current, range); });
    const auto copies = found;
    for (size_t i = 0; i < found.size(); i++) {
        FieldPicture::WireInfo& info = picture.wires[request.wires[i].id];
        info.closed = !found[i].empty();
        info.endless = endless(*request.wires[i].shape);
        for (Wire& w : found[i]) { info.length += w.length; info.closed = info.closed && w.closed; wires.push_back(std::move(w)); }
    }
    const auto exact = std::make_shared<MagneticField>(wires, unit, o.thickness);
    const MagneticField quick(wires, unit, o.thickness, 0.12);
    picture.field = exact;
    if (exact->segments()) picture.measure = [exact](const dvec3& p) { return exact->at(p); };

    std::vector<WireGroup> groups;
    size_t many = 0;
    for (size_t i = 0; i < found.size(); i++) {
        groups.push_back({request.wires[i].id, {}, endless(*request.wires[i].shape)});
        for (const Wire& w : copies[i]) { groups.back().wires.push_back(w); if (w.closed) many += w.points.size(); }
    }
    // They take less than the lines when the wires are short, and if not they are the last ones
    const bool soon = many < 900;
    if (soon) picture.values = wireValues(groups, o);
    const auto finish = [&] { if (!soon && !request.moving) { picture.values = wireValues(groups, o); send(picture); } };

    // The points and the curves that measure
    for (const auto& p : request.points) picture.points[p.id] = exact->at(p.place);
    for (const auto& line : request.probes) {
        FieldPicture::Probe& probe = picture.probes[line.id];
        probe.closed = true;
        std::vector<Wire> curves = makeWires(*line.shape, 1, range);
        for (const Wire& w : curves) {
            // The rule of Gauss with two points in each segment, as the points are near where the curve turns
            std::vector<dvec3> places, steps;
            const double longest = std::max(w.length / 400, 1e-300), half = 0.5 / std::sqrt(3.0);
            for (size_t i = 1; i < w.points.size(); i++) {
                const dvec3 a = w.points[i - 1], d = w.points[i] - a;
                const int pieces = std::max(1, (int)std::ceil(glm::length(d) / longest));
                for (int k = 0; k < pieces; k++) for (const double s : {0.5 - half, 0.5 + half}) { places.push_back(a + d * ((k + s) / pieces)); steps.push_back(d * (0.5 / pieces)); }
            }
            const std::vector<dvec3> b = exact->at(places);
            double travelled = 0, next = 0;
            for (size_t i = 0; i < b.size(); i++) {
                probe.circulation += glm::dot(b[i], steps[i]) * unit;
                if (travelled >= next) { probe.strength.push_back(glm::length(b[i])); next += w.length / 240; }
                travelled += glm::length(steps[i]);
            }
            probe.length += w.length;
            probe.closed = probe.closed && w.closed;
        }
        probe.closed = probe.closed && !curves.empty();
    }
    if (!exact->segments()) {
        picture.lines = std::make_shared<std::vector<FieldLine>>();
        if (!request.wires.empty()) { picture.size = 2; picture.slice = std::make_shared<std::vector<float>>(4, -30.0f); }
        send(picture);
        finish();
        return;
    }

    // The plane: first with few points, which are also used for the limits of the colors
    std::vector<double> sizes;
    const auto plane = [&](int size, bool measure) {
        std::vector<dvec3> places;
        for (int j = 0; j < size; j++) for (int i = 0; i < size; i++) places.push_back(o.place(range * (2.0 * i / (size - 1) - 1), range * (2.0 * j / (size - 1) - 1)));
        const std::vector<dvec3> b = quick.at(places);
        auto out = std::make_shared<std::vector<float>>(b.size());
        const size_t some = b.size() > 16000 ? 13 : 1;
        for (size_t i = 0; i < b.size(); i++) {
            const double l = glm::length(b[i]);
            (*out)[i] = (float)std::log10(std::isfinite(l) ? std::max(l, 1e-30) : 1e30);
            // Some 8000 of them are enough, and they are not in columns
            if (measure && i % some == 0 && l > 0 && std::isfinite(l)) sizes.push_back(l);
        }
        picture.slice = out;
        picture.size = size;
    };
    // Always the same sizes, so the plane does not change while a slider moves, nor when it stops
    const int complete = quick.segments() > 4000 ? 193 : 321, start = std::min(quick.segments() < 200 ? 321 : quick.segments() < 5000 ? 129 : 65, complete);
    plane(start, true);
    if (sizes.empty()) sizes.push_back(1e-30);
    const FieldLimits limits = limitsOf(sizes);
    picture.low = limits.low;
    picture.high = limits.high;
    if (o.arrows) {
        const double apart = 2 * range / (o.space ? std::min(o.density, 12) : o.density * 1.5);
        const int half = (int)std::floor(range * 0.99 / apart);
        std::vector<dvec3> places;
        for (int i = -half; i <= half; i++) for (int j = -half; j <= half; j++) {
            if (!o.space) places.push_back(o.place(i * apart, j * apart));
            else for (int k = -half; k <= half; k++) places.push_back({i * apart, j * apart, k * apart});
        }
        const std::vector<dvec3> b = quick.at(places);
        for (size_t i = 0; i < b.size(); i++) {
            const double l = glm::length(b[i]);
            if (l > 0 && std::isfinite(l)) picture.arrows.push_back({places[i] - b[i] / l * (0.42 * apart), places[i] + b[i] / l * (0.42 * apart), l});
        }
    }
    send(picture);
    if (o.lines) {
        auto lines = std::make_shared<std::vector<FieldLine>>();
        for (const FieldLine& l : fieldLines(quick, o, range)) clipLine(l, range, *lines);
        picture.lines = lines;
    } else picture.lines = std::make_shared<std::vector<FieldLine>>();
    send(picture);
    if (o.slice && start != complete && !request.moving) { plane(complete, false); send(picture); }
    if (o.volume) for (const int size : {33, 65}) {
        if (size > 33 && (request.moving || quick.segments() > 4000)) break;
        std::vector<dvec3> places;
        const auto at = [&](int i) { return range * (2.0 * i / (size - 1) - 1); };
        for (int k = 0; k < size; k++) for (int j = 0; j < size; j++) for (int i = 0; i < size; i++) places.push_back({at(i), at(j), at(k)});
        const std::vector<dvec3> b = quick.at(places);
        const auto cloud = std::make_shared<std::vector<float>>(b.size());
        for (size_t i = 0; i < b.size(); i++) { const double l = glm::length(b[i]); (*cloud)[i] = (float)std::log10(std::isfinite(l) ? std::max(l, 1e-30) : 1e30); }
        picture.cloud = cloud;
        picture.depth = size;
        send(picture);
    }
    finish();
}

void FieldSolver::ask(const FieldRequest& request) {
    std::string key = request.key();
    if (key == wanted_) return;
    if (job_ && !job_->done()) {
        // Lines that are almost ready are still useful, so they also move while a slider does
        if (!channel_->useful && job_->seconds() < 1) return;
        job_->cancel();
    }
    wanted_ = std::move(key);
    channel_ = std::make_shared<Channel>();
    job_ = Background::start([request, channel = channel_] {
        solveField(request, [&](FieldPicture p) {
            const bool useful = p.lines != nullptr;
            { std::lock_guard<std::mutex> lock(channel->mutex); channel->next = std::make_shared<FieldPicture>(std::move(p)); }
            channel->useful = useful;
            Background::changed();
        });
    });
}

bool FieldSolver::receive() {
    if (!channel_) return false;
    std::shared_ptr<FieldPicture> next;
    { std::lock_guard<std::mutex> lock(channel_->mutex); next.swap(channel_->next); }
    if (!next) return false;
    if (!next->lines && now_ && next->options.lines && now_->range == next->range) next->lines = now_->lines;
    if (next->values.empty() && now_) next->values = now_->values;
    if (!next->cloud && now_ && next->options.volume && now_->range == next->range) { next->cloud = now_->cloud; next->depth = now_->depth; }
    now_ = next;
    return true;
}

void FieldSolver::clear() {
    if (job_) job_->cancel();
    job_ = nullptr;
    channel_ = nullptr;
    now_ = nullptr;
    wanted_.clear();
}

// ------------------------------------------------------------------ Options

std::string FieldOptions::text() const {
    const FieldOptions normal;
    std::string out;
    const auto put = [&](const char* name, const std::string& value, bool write) { if (write && !value.empty()) out += std::string(name) + "=" + value + " "; };
    const auto clean = [](std::string s) { for (char& c : s) if (c == ' ') c = '~'; return s; };
    put("lines", std::to_string(lines), lines != normal.lines); put("arrows", std::to_string(arrows), arrows != normal.arrows);
    put("volume", std::to_string(volume), volume); { char t[30]; std::snprintf(t, sizeof t, "%.3g", opacity); put("opacity", t, opacity != normal.opacity); }
    put("slice", std::to_string(slice), slice != normal.slice); put("space", std::to_string(space), space != normal.space);
    put("plane", std::to_string(plane), plane != normal.plane); put("density", std::to_string(density), density != normal.density);
    put("unit", std::to_string(unit), unit != normal.unit); put("at", clean(at), true); put("radius", clean(radius), true);
    put("metal", std::to_string(metal), metal != normal.metal); put("temperature", clean(temperature), true); put("frequency", clean(frequency), true);
    return out;
}

void FieldOptions::set(const std::string& name, const std::string& value) {
    const int whole = std::atoi(value.c_str());
    std::string text = value;
    for (char& c : text) if (c == '~') c = ' ';
    if (name == "lines") lines = whole != 0;
    else if (name == "arrows") arrows = whole != 0;
    else if (name == "slice") slice = whole != 0;
    else if (name == "space") space = whole != 0;
    else if (name == "plane") plane = std::clamp(whole, 0, 2);
    else if (name == "density") density = std::clamp(whole, 4, 30);
    else if (name == "unit") unit = std::clamp(whole, 0, 2);
    else if (name == "at") at = text;
    else if (name == "radius") radius = text;
    else if (name == "volume") volume = whole != 0;
    else if (name == "opacity") opacity = std::clamp(std::atof(value.c_str()), 0.02, 1.0);
    if (name == "metal") metal = std::clamp(whole, 0, 1);
    else if (name == "temperature") temperature = text;
    else if (name == "frequency") frequency = text;
}

PatchMesh tubeOf(const std::vector<Path>& paths, double radius) {
    PatchMesh mesh;
    const int sides = 20;
    for (const Path& path : paths) {
        // One ring each time that it turns a little
        Path p;
        double turned = 0;
        for (size_t i = 0; i < path.size(); i++) {
            if (!p.empty() && glm::length(path[i] - p.back()) <= 1e-9 * radius) continue;
            if (p.empty() || i + 1 == path.size()) { p.push_back(path[i]); continue; }
            turned += angleBetween(path[i] - path[i - 1], path[i + 1] - path[i]);
            if (turned > 0.07) { p.push_back(path[i]); turned = 0; }
        }
        const int n = (int)p.size();
        if (n < 2) continue;
        const bool closed = n > 3 && glm::length(p[0] - p[n - 1]) < 1e-6 * (radius + glm::length(p[n / 2] - p[0]));
        const auto direction = [&](int i) {
            const dvec3 a = i > 0 ? p[i] - p[i - 1] : closed ? p[n - 1] - p[n - 2] : p[1] - p[0], b = i + 1 < n ? p[i + 1] - p[i] : closed ? p[1] - p[0] : a;
            const dvec3 sum = glm::normalize(a) + glm::normalize(b);
            return glm::length(sum) > 1e-6 ? glm::normalize(sum) : glm::normalize(b);
        };
        dvec3 t = direction(0), side = glm::normalize(glm::cross(t, std::fabs(t.z) < 0.9 ? dvec3(0, 0, 1) : dvec3(1, 0, 0)));
        const auto ring = [&](const dvec3& center, const dvec3& normal, bool flat) {
            const dvec3 up = glm::cross(normal, side);
            const unsigned int first = (unsigned int)mesh.vertices.size();
            for (int k = 0; k < sides; k++) {
                const double a = 6.283185307179586 * k / sides;
                const dvec3 out = std::cos(a) * side + std::sin(a) * up;
                mesh.vertices.push_back({glm::vec3(center + radius * out), glm::vec3(flat ? normal : out), glm::vec2(0.5f)});
            }
            return first;
        };
        const auto cap = [&](const dvec3& center, const dvec3& normal) {
            const unsigned int first = ring(center, normal, true);
            for (unsigned int k = 2; k < (unsigned int)sides; k++) for (const unsigned int q : {0u, k - 1, k}) mesh.indices.push_back(first + q);
        };
        if (!closed) cap(p[0], t);
        unsigned int before = 0;
        for (int i = 0; i < n; i++) {
            const dvec3 now = direction(i);
            side = glm::normalize(side - glm::dot(side, now) * now);    // it turns as little as possible
            const unsigned int first = ring(p[i], now, false);
            if (i) for (unsigned int k = 0; k < (unsigned int)sides; k++) {
                const unsigned int next = (k + 1) % sides;
                for (const unsigned int q : {before + k, first + k, first + next, before + k, first + next, before + next}) mesh.indices.push_back(q);
            }
            before = first;
            t = now;
        }
        if (!closed) cap(p[n - 1], t);
    }
    return mesh;
}

// Purple, blue, green and yellow: the lightness always grows, so the order is also clear without the colors
glm::vec3 strengthColor(double part) {
    static const glm::vec3 colors[] = {{0.28f, 0.16f, 0.47f}, {0.25f, 0.29f, 0.54f}, {0.19f, 0.41f, 0.56f}, {0.14f, 0.52f, 0.56f}, {0.12f, 0.63f, 0.53f},
                                       {0.29f, 0.73f, 0.43f}, {0.55f, 0.81f, 0.27f}, {0.79f, 0.87f, 0.16f}, {0.99f, 0.91f, 0.24f}};
    const double x = std::clamp(std::isfinite(part) ? part : 0, 0.0, 1.0) * 8;
    const int i = std::min((int)x, 7);
    return glm::mix(colors[i], colors[i + 1], (float)(x - i));
}

std::string teslas(double b, int digits) {
    const double size = std::fabs(b);
    static const std::pair<double, const char*> units[] = {{1, "T"}, {1e-3, "mT"}, {1e-6, "\xC2\xB5T"}, {1e-9, "nT"}, {1e-12, "pT"}};
    char text[40];
    for (const auto& [value, name] : units) if (size >= 0.9995 * value) { std::snprintf(text, sizeof text, "%.*g %s", digits, b / value, name); return text; }
    return size < 1e-18 ? "0 T" : (std::snprintf(text, sizeof text, "%.3g T", b), text);
}
