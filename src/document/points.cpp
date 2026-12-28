// The search of the points of interest, in a line and in the plane, in another thread. See points.h
#include "document/points.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <mutex>

namespace {

using List = std::vector<double>;
using Function = std::function<void(const List&, List&)>;      // values at many places
const double NONE = std::numeric_limits<double>::quiet_NaN();
const size_t MOST = 150;                                       // points of each type

List call(const LongFunction& f, const List& a, const List* b = nullptr) {
    List r(a.size());
    const double* const inputs[] = {a.data(), b ? b->data() : nullptr};
    if (!a.empty()) f.run(inputs, a.size(), r.data());
    return r;
}

// ------------------------------------------------------------ In one line

struct Place { double t, reach; };                             // reach: distance to the next sample

// Near a root the function must tend to zero, and near an extreme to its value. At a jump or a pole it does not.
std::vector<bool> continuous(const Function& f, const std::vector<Place>& places) {
    List t, v;
    for (const Place& p : places)
        for (const double d : {0.0, -1e-3, 1e-3, -1.0, 1.0}) t.push_back(p.t + d * p.reach);
    f(t, v);
    std::vector<bool> good(places.size());
    for (size_t i = 0; i < places.size(); i++) {
        const double* const x = &v[5 * i];
        const double change = std::max(std::fabs(x[3] - x[0]), std::fabs(x[4] - x[0]));
        good[i] = std::isfinite(x[0]) && std::isfinite(change) && std::fabs(x[1] - x[0]) <= 0.4 * change && std::fabs(x[2] - x[0]) <= 0.4 * change;
    }
    return good;
}

// t: places of the samples, with the same distance between them. v: values. scale: of the numbers that were
// subtracted to get v, to know what is only a rounding error
std::vector<Place> findExtremes(const Function& f, const List& t, const List& v, double scale) {
    struct Search { double a, b, sign; };
    std::vector<Search> searches;
    const double step = t.size() > 1 ? t[1] - t[0] : 1, noise = 1e-13 * scale;
    for (size_t i = 1; i + 1 < t.size() && searches.size() <= 4 * MOST; i++) {
        const double left = v[i] - v[i - 1], right = v[i] - v[i + 1];
        if (!std::isfinite(left) || !std::isfinite(right)) continue;
        const double sign = left > 0 || right > 0 ? 1 : -1;
        if (left * sign > noise && right * sign > noise) searches.push_back({t[i - 1], t[i + 1], sign});
        else if (std::fabs(right) <= noise && i + 2 < t.size() && std::isfinite(v[i + 2]) && std::fabs(left) > noise &&
                 (v[i + 1] - v[i + 2]) * (left > 0 ? 1 : -1) > noise) {
            searches.push_back({t[i], t[i + 1], left > 0 ? 1.0 : -1.0});   // between two equal samples
        }
    }
    if (searches.size() > 4 * MOST) return {};
    // Each turn keeps the two pieces around the best place
    const int PIECES = 8;
    std::vector<Search> now = searches;
    List places, values;
    std::vector<Place> found(searches.size());
    for (int turn = 0; turn < 11 && !now.empty(); turn++) {
        places.clear();
        for (const Search& s : now) for (int k = 0; k <= PIECES; k++) places.push_back(s.a + (s.b - s.a) * k / PIECES);
        f(places, values);
        for (size_t i = 0; i < now.size(); i++) {
            const double* const x = &values[i * (PIECES + 1)];
            const double* const p = &places[i * (PIECES + 1)];
            int best = 0;
            double low = NONE, high = NONE;
            for (int k = 0; k <= PIECES; k++) {
                if (x[k] * now[i].sign > x[best] * now[i].sign || std::isnan(x[best])) best = k;
                if (!(x[k] >= low)) low = x[k];
                if (!(x[k] <= high)) high = x[k];
            }
            // At the end the changes are smaller than the rounding. The center of a parabola has more digits
            if (turn > 0 && best > 0 && best < PIECES && high - low < 1e-7 * scale + 1e-300) {
                const double a = x[best] - x[best - 1], b = x[best] - x[best + 1];
                if (high - low > 1e-10 * scale && a + b != 0) found[i].t = p[best] + 0.5 * (p[1] - p[0]) * (a - b) / (a + b);
                else if (turn < 4) found[i].t = p[best];
                if (high - low <= 1e-10 * scale) continue;
            } else found[i].t = p[best];
            now[i].a = p[std::max(best - 1, 0)]; now[i].b = p[std::min(best + 1, PIECES)];
        }
    }
    for (Place& p : found) p.reach = step;
    const std::vector<bool> good = continuous(f, found);
    std::vector<Place> result;
    for (size_t i = 0; i < found.size(); i++) if (good[i]) result.push_back(found[i]);
    // Two equal samples can also be a flat part, and there can be a jump in the same pixel
    if (!result.empty()) {
        const int SIDE = 8;
        places.clear();
        for (const Place& p : result) for (int k = -SIDE; k <= SIDE; k++) places.push_back(p.t + step * k / SIDE);
        f(places, values);
        std::vector<Place> sharp;
        for (size_t i = 0; i < result.size(); i++) {
            const double* const x = &values[i * (2 * SIDE + 1) + SIDE];
            double most = 0;
            for (int k = -SIDE; k < SIDE; k++) most = std::max(most, std::fabs(x[k + 1] - x[k]));
            const double change = std::max(std::fabs(x[SIDE] - x[0]), std::fabs(x[-SIDE] - x[0]));
            if ((x[0] - x[-6]) * (x[0] - x[6]) > 0 && most < 0.7 * change) sharp.push_back(result[i]);
        }
        result = sharp;
    }
    return result;
}

// extremes: of f, because some of them can touch zero without crossing it, such as the one of x^2
List findRoots(const Function& f, const List& t, const List& v, double scale, const std::vector<Place>& extremes) {
    struct Search { double a, b, fa; };
    std::vector<Search> now;
    std::vector<Place> found;
    const double step = t.size() > 1 ? t[1] - t[0] : 1, noise = 1e-13 * scale;
    for (size_t i = 0; i < t.size(); i++) {
        if (now.size() + found.size() > 4 * MOST) return {};
        if (std::fabs(v[i]) <= noise) {
            // Zero in this sample. When the next ones are also zero, both curves are the same there
            const bool alone = i > 0 && i + 1 < t.size() && std::fabs(v[i - 1]) > noise && std::fabs(v[i + 1]) > noise;
            if (alone) found.push_back({t[i], step});
        } else if (i + 1 < t.size() && std::fabs(v[i + 1]) > noise && std::isfinite(v[i]) && std::isfinite(v[i + 1]) && (v[i] > 0) != (v[i + 1] > 0))
            now.push_back({t[i], t[i + 1], v[i]});
    }
    const int PIECES = 8;
    List places, values;
    for (int turn = 0; turn < 11 && !now.empty(); turn++) {
        places.clear();
        for (const Search& s : now) for (int k = 1; k < PIECES; k++) places.push_back(s.a + (s.b - s.a) * k / PIECES);
        f(places, values);
        for (size_t i = 0; i < now.size(); i++) {
            Search& s = now[i];
            const double a = s.a, width = (s.b - s.a) / PIECES;
            int k = 1;
            double before = s.fa;
            for (; k < PIECES; k++) {
                const double x = values[i * (PIECES - 1) + k - 1];
                if (!((x > 0) == (s.fa > 0) && x != 0)) break;
                before = x;
            }
            s.a = a + width * (k - 1); s.b = k == PIECES ? s.b : a + width * k; s.fa = before;
        }
    }
    for (const Search& s : now) found.push_back({0.5 * (s.a + s.b), step});
    const std::vector<bool> good = continuous(f, found);
    List roots;
    for (size_t i = 0; i < found.size(); i++) if (good[i]) roots.push_back(found[i].t);
    if (!extremes.empty()) {
        List at, x;
        for (const Place& p : extremes) for (const double d : {0.0, -1.0, 1.0}) at.push_back(p.t + d * step);
        f(at, x);
        for (size_t i = 0; i < extremes.size(); i++) {
            const double change = std::max(std::fabs(x[3 * i + 1] - x[3 * i]), std::fabs(x[3 * i + 2] - x[3 * i]));
            if (std::fabs(x[3 * i]) <= 1e-7 * change + noise) roots.push_back(extremes[i].t);
        }
    }
    return roots;
}

// True when f changes many times inside a pixel, such as sin(1000x). Then the samples say nothing about it
bool tooFast(const Function& f, const List& t, const List& v, double pixel) {
    const double PART = 0.382;                                 // the middle can have the same phase
    const size_t SKIP = 3;                                     // some of the pixels are enough
    List middle((t.size() - 1) / SKIP), m;
    for (size_t k = 0; k < middle.size(); k++) middle[k] = t[k * SKIP] + PART * (t[k * SKIP + 1] - t[k * SKIP]);
    f(middle, m);
    size_t all = 0, bad = 0;
    for (size_t k = 0; k < m.size(); k++) {
        const size_t i = k * SKIP;
        if (!std::isfinite(m[k]) || !std::isfinite(v[i]) || !std::isfinite(v[i + 1])) continue;
        all++;
        bad += std::fabs(m[k] - v[i] - PART * (v[i + 1] - v[i])) > 0.5 * std::fabs(v[i + 1] - v[i]) + 2 * pixel;
    }
    return bad * 10 > all;
}

// ------------------------------------------------------------ In the plane

using Field = std::function<List(const List& x, const List& y)>;

// Where two functions of x and y are zero
std::vector<std::pair<double, double>> solve(const Field& f, const Field& g, const SearchArea& area) {
    // Squares where both change their sign
    const double side = 6;                                     // pixels
    const double dx = side * area.pixelX, dy = side * area.pixelY;
    const int columns = (int)std::ceil((area.x1 - area.x0) / dx) + 2, rows = (int)std::ceil((area.y1 - area.y0) / dy) + 2;
    List x, y;
    for (int j = 0; j < rows; j++)
        for (int i = 0; i < columns; i++) { x.push_back(area.x0 + (i - 0.37) * dx); y.push_back(area.y0 + (j - 0.41) * dy); }
    const List a = f(x, y), b = g(x, y);
    std::vector<int> cells;
    for (int j = 0; j + 1 < rows; j++)
        for (int i = 0; i + 1 < columns; i++) {
            const int c = j * columns + i;
            auto changes = [&](const List& v) {
                int up = 0, down = 0;                              // a value that does not exist is none of them
                for (const int k : {c, c + 1, c + columns, c + columns + 1}) { up += v[k] >= 0; down += v[k] <= 0; }
                return up > 0 && down > 0 && up + down >= 4;
            };
            if (changes(a) && changes(b)) cells.push_back(c);
        }
    if (cells.size() > 20 * MOST) return {};
    // Newton's method from the center of each one
    List px, py;
    for (const int c : cells) { px.push_back(x[c] + 0.5 * dx); py.push_back(y[c] + 0.5 * dy); }
    std::vector<double> moved(cells.size(), 1e9);
    const double h = 1e-3;
    for (int turn = 0; turn < 24 && !cells.empty(); turn++) {
        List qx, qy;
        for (size_t i = 0; i < px.size(); i++)
            for (const auto& [u, v] : {std::pair{0.0, 0.0}, {h, 0.0}, {-h, 0.0}, {0.0, h}, {0.0, -h}}) { qx.push_back(px[i] + u * dx); qy.push_back(py[i] + v * dy); }
        const List F = f(qx, qy), G = g(qx, qy);
        for (size_t i = 0; i < px.size(); i++) {
            const double* const p = &F[5 * i];
            const double* const q = &G[5 * i];
            const double fx = (p[1] - p[2]) / (2 * h), fy = (p[3] - p[4]) / (2 * h), gx = (q[1] - q[2]) / (2 * h), gy = (q[3] - q[4]) / (2 * h);
            const double determinant = fx * gy - fy * gx;
            double u = -(p[0] * gy - q[0] * fy) / determinant, v = -(fx * q[0] - gx * p[0]) / determinant;
            if (p[0] == 0 && q[0] == 0) u = v = 0;
            const double length = std::hypot(u, v);
            if (length > 1) { u /= length; v /= length; }      // not farther than one square each time
            px[i] += u * dx; py[i] += v * dy;
            moved[i] = std::isfinite(length) ? length : 1e9;
        }
    }
    std::vector<std::pair<double, double>> result;
    for (size_t i = 0; i < px.size(); i++)
        if (moved[i] < 1e-5 && std::fabs(px[i] - x[cells[i]] - 0.5 * dx) < 2 * dx && std::fabs(py[i] - y[cells[i]] - 0.5 * dy) < 2 * dy) result.push_back({px[i], py[i]});
    return result;
}

double largest(const List& v) {
    double m = 0;
    for (const double x : v) if (std::isfinite(x)) m = std::max(m, std::fabs(x));
    return m;
}

} // namespace

std::vector<InterestingPoint> findPoints(const CurveToSearch& curve, const std::vector<CurveToSearch>& others, const SearchArea& area,
                                         const std::function<void(const std::vector<InterestingPoint>&)>& part) {
    using Type = InterestingPoint::Type;
    std::vector<InterestingPoint> all;
    // Some points can be found twice, such as a minimum on the axis
    auto add = [&](Type type, std::vector<std::pair<double, double>> places) {
        std::vector<InterestingPoint> some;
        for (auto [x, y] : places) {
            // What is almost 0 is 0
            if (std::fabs(x) < 1e-6 * area.pixelX) x = 0;
            if (std::fabs(y) < 1e-6 * area.pixelY) y = 0;
            if (!(x >= area.x0 && x <= area.x1 && y >= area.y0 && y <= area.y1)) continue;
            auto near = [&, x = x, y = y](const InterestingPoint& p) { return std::fabs(p.x - x) < 0.05 * area.pixelX && std::fabs(p.y - y) < 0.05 * area.pixelY; };
            if (std::any_of(all.begin(), all.end(), near) || std::any_of(some.begin(), some.end(), near)) continue;
            some.push_back({type, x, y});
            if (some.size() > MOST) return;
        }
        all.insert(all.end(), some.begin(), some.end());
    };
    const double spacing = curve.function->terms() > 20000 ? 2 : 1;
    auto samples = [&](bool vertical) {                        // one for each pixel, or for two in a very long sum, and some more outside
        const double a = vertical ? area.y0 : area.x0, b = vertical ? area.y1 : area.x1, pixel = spacing * (vertical ? area.pixelY : area.pixelX);
        const int count = (int)std::ceil((b - a) / pixel) + 5;
        List t(count);
        for (int i = 0; i < count; i++) t[i] = a + (i - 2.31) * pixel;   // so the round numbers are not at the samples
        return t;
    };
    // Other curve along one of the form y = f(x) or x = f(y): zero where they cross
    auto along = [&](const CurveToSearch& c, const CurveToSearch& other, const List& t, const List& v) {
        const bool vertical = c.kind == Kind::CurveX;
        double scale = 0;
        const Function difference = [&](const List& p, List& out) {
            const List q = &p == &t ? v : call(*c.function, p);
            const List &x = vertical ? q : p, &y = vertical ? p : q;
            if (other.kind == Kind::Implicit) { out = call(*other.function, x, &y); scale = std::max(scale, 1.0); return; }
            const bool same = other.kind == c.kind;
            out = call(*other.function, same ? p : q);
            for (size_t i = 0; i < p.size(); i++) out[i] = std::isfinite(q[i]) ? (same ? q[i] : p[i]) - out[i] : NONE;
        };
        List d;
        difference(t, d);
        if (other.kind != Kind::Implicit) {
            double low = vertical ? area.x0 : area.y0, high = vertical ? area.x1 : area.y1;
            scale = std::max(std::fabs(low), std::fabs(high));
            if (other.kind != c.kind) scale = std::max({scale, std::fabs(t.front()), std::fabs(t.back())});
        } else scale = std::min(largest(d), 1e3);
        const List roots = findRoots(difference, t, d, scale, findExtremes(difference, t, d, scale)), values = call(*c.function, roots);
        std::vector<std::pair<double, double>> places;
        for (size_t i = 0; i < roots.size(); i++) places.push_back(vertical ? std::pair{values[i], roots[i]} : std::pair{roots[i], values[i]});
        return places;
    };

    if (curve.kind != Kind::Implicit) {
        const bool vertical = curve.kind == Kind::CurveX;
        const List t = samples(vertical), v = call(*curve.function, t);
        const Function f = [&](const List& p, List& out) { out = call(*curve.function, p); };
        const double scale = std::max(std::fabs(vertical ? area.x0 : area.y0), std::fabs(vertical ? area.x1 : area.y1));
        std::vector<std::pair<double, double>> places;
        const double start = call(*curve.function, {0})[0];
        if (tooFast(f, t, v, vertical ? area.pixelX : area.pixelY)) {
            if (std::isfinite(start)) add(vertical ? Type::AxisX : Type::AxisY, {vertical ? std::pair{start, 0.0} : std::pair{0.0, start}});
            return all;
        }
        const std::vector<Place> found = findExtremes(f, t, v, scale);
        for (const double r : findRoots(f, t, v, scale, found)) places.push_back(vertical ? std::pair{0.0, r} : std::pair{r, 0.0});
        add(vertical ? Type::AxisY : Type::AxisX, places);
        if (std::isfinite(start)) add(vertical ? Type::AxisX : Type::AxisY, {vertical ? std::pair{start, 0.0} : std::pair{0.0, start}});
        places.clear();
        List extremes;
        for (const Place& p : found) extremes.push_back(p.t);
        const List values = call(*curve.function, extremes);
        for (size_t i = 0; i < extremes.size(); i++) places.push_back(vertical ? std::pair{values[i], extremes[i]} : std::pair{extremes[i], values[i]});
        add(Type::Extreme, places);
        for (const CurveToSearch& other : others) {
            if (part && std::max(other.function->terms(), curve.function->terms()) > 300) part(all);
            add(Type::Intersection, along(curve, other, t, v));
        }
        return all;
    }

    const Field F = [&](const List& x, const List& y) { return call(*curve.function, x, &y); };
    for (const bool vertical : {false, true}) {                // the axes
        const List t = samples(vertical);
        const Function f = [&](const List& p, List& out) { const List zero(p.size(), 0.0); out = vertical ? F(zero, p) : F(p, zero); };
        List v;
        f(t, v);
        std::vector<std::pair<double, double>> places;
        const double scale = std::min(largest(v), 1e3);
        for (const double r : findRoots(f, t, v, scale, findExtremes(f, t, v, scale))) places.push_back(vertical ? std::pair{0.0, r} : std::pair{r, 0.0});
        add(vertical ? Type::AxisY : Type::AxisX, places);
    }
    // Where the curve is horizontal, F does not change along x
    const double h = 0.05 * area.pixelX;
    const Field Fx = [&](const List& x, const List& y) {
        List a = x, b = x;
        for (size_t i = 0; i < x.size(); i++) { a[i] -= h; b[i] += h; }
        List left = F(a, y), right = F(b, y);
        for (size_t i = 0; i < x.size(); i++) right[i] -= left[i];
        return right;
    };
    add(Type::Extreme, solve(F, Fx, area));
    for (const CurveToSearch& other : others) {
        if (part && std::max(other.function->terms(), curve.function->terms()) > 300) part(all);
        if (other.kind == Kind::Implicit) {
            add(Type::Intersection, solve(F, [&](const List& x, const List& y) { return call(*other.function, x, &y); }, area));
            continue;
        }
        const List t = samples(other.kind == Kind::CurveX);
        add(Type::Intersection, along(other, curve, t, call(*other.function, t)));
    }
    return all;
}

// ------------------------------------------------------------ In a Job

struct PointsFinder::Shared {
    std::mutex mutex;
    bool ready = false;
    std::vector<InterestingPoint> points;
    std::map<std::string, std::shared_ptr<const LongFunction>> functions;   // by their content, because preparing them takes time
};

void PointsFinder::update(const Graph& graph, int id, const SearchArea& area, bool busy) {
    if (!shared_) shared_ = std::make_shared<Shared>();
    if (id != id_) { points_.clear(); id_ = id; }
    {
        std::lock_guard<std::mutex> lock(shared_->mutex);
        if (shared_->ready) { points_ = std::move(shared_->points); shared_->ready = false; }
    }
    const Expression* curve = nullptr;
    auto drawn = [](const Expression& e) { return e.visible && e.function && (e.kind == Kind::CurveY || e.kind == Kind::CurveX || e.kind == Kind::Implicit); };
    for (const Expression& e : graph.expressions) if (e.id == id && drawn(e)) curve = &e;
    if (!curve || !(area.x1 > area.x0) || !(area.y1 > area.y0)) {
        if (job_) job_->cancel();
        job_ = nullptr;
        points_.clear();
        wanted_.clear();
        return;
    }
    char text[240];
    std::snprintf(text, sizeof text, "%d %d %ld %.17g %.17g %.17g %.17g %.17g", busy, id, graph.version(), area.x0, area.y0, area.x1, area.y1, area.pixelX);
    if (wanted_ == text) return;
    if (busy && curve->slow) {
        if (searching()) { job_->cancel(); wanted_.clear(); }
        if (graph.version() != version_) points_.clear();
        return;
    }
    // Almost always it takes some thousandths of a second. If not, the old points are not valid
    if (searching()) {
        if (job_->seconds() < 0.15) return;
        if (graph.version() != version_) points_.clear();
        job_->cancel();
    }
    version_ = graph.version();
    wanted_ = text;
    struct Item { Kind kind; NodePtr function; std::shared_ptr<const LongFunction> slow; };
    std::vector<Item> items{{curve->kind, curve->function, curve->slow}};
    for (const bool slow : {false, true})                      // the ones that take longer are the last ones
        for (const Expression& e : graph.expressions) if (&e != curve && drawn(e) && (e.slow != nullptr) == slow && !(slow && busy)) items.push_back({e.kind, e.function, e.slow});
    auto shared = std::make_shared<Shared>();                  // the Job that was cancelled can still write in the other
    {
        std::lock_guard<std::mutex> lock(shared_->mutex);
        shared->functions = shared_->functions;
    }
    shared_ = shared;
    job_ = Background::start([shared, items, area, constants = graph.constants, functions = graph.functions] {
        std::map<std::string, std::shared_ptr<const LongFunction>> known, used;
        { std::lock_guard<std::mutex> lock(shared->mutex); known = shared->functions; }
        std::vector<CurveToSearch> curves;
        for (const Item& i : items) {
            // In the plane the search needs many places
            if (i.slow && i.kind == Kind::Implicit && i.slow->terms() > 20000) { curves.push_back({}); continue; }
            std::shared_ptr<const LongFunction> f = i.slow;
            if (!f) {
                const std::string key = std::to_string((int)i.kind) + contentOf(i.function, constants, functions);
                std::shared_ptr<const LongFunction>& place = used[key];
                if (const auto it = known.find(key); it != known.end()) place = it->second;
                if (!place) place = LongFunction::build(i.function, constants, functions, i.kind == Kind::CurveY ? std::vector<std::string>{"x"} :
                                                        i.kind == Kind::CurveX ? std::vector<std::string>{"y"} : std::vector<std::string>{"x", "y"}, -1);
                f = place;
            }
            curves.push_back({i.kind, f});
        }
        std::vector<InterestingPoint> points;
        const CurveToSearch main = curves[0];
        curves.erase(curves.begin());
        curves.erase(std::remove_if(curves.begin(), curves.end(), [](const CurveToSearch& c) { return !c.function; }), curves.end());
        if (main.function) points = findPoints(main, curves, area, [&](const std::vector<InterestingPoint>& some) {
            { std::lock_guard<std::mutex> lock(shared->mutex); shared->points = some; shared->ready = true; }
            Background::changed();
        });
        std::lock_guard<std::mutex> lock(shared->mutex);
        shared->points = std::move(points);
        shared->functions = std::move(used);
        shared->ready = true;
    }, true);
}
