// The triangles of Delaunay with exact numbers, and more of them where the shapes are small. See mesh.h
#include "physics/fem/mesh.h"
#include "base/background.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <string>
#include <unordered_map>
#ifdef _MSC_VER
#include <intrin.h>
#endif

using glm::dvec2;

namespace {

const int OUTSIDE = -2;
double cross(const dvec2& a, const dvec2& b) { return a.x * b.y - a.y * b.x; }

// ---- Exact arithmetic. The points are whole numbers below 2^27, so no result is ever rounded
struct Whole { int32_t x, y; };
bool operator==(const Whole& a, const Whole& b) { return a.x == b.x && a.y == b.y; }
int64_t turn(const Whole& a, const Whole& b, const Whole& c) {
    return ((int64_t)b.x - a.x) * ((int64_t)c.y - a.y) - ((int64_t)b.y - a.y) * ((int64_t)c.x - a.x);
}
int signOfProducts(const int64_t a[3], const int64_t b[3]) {      // of a0 b0 + a1 b1 + a2 b2
#ifdef _MSC_VER
    int64_t high = 0;
    uint64_t low = 0;
    for (int i = 0; i < 3; i++) {
        int64_t h;
        const uint64_t l = (uint64_t)_mul128(a[i], b[i], &h);
        low += l;
        high += h + (low < l);
    }
    return high < 0 ? -1 : (high | (int64_t)low) ? 1 : 0;
#else
    __int128 s = 0;
    for (int i = 0; i < 3; i++) s += (__int128)a[i] * b[i];
    return s < 0 ? -1 : s > 0;
#endif
}
// The circle of a, b, c, in the positive direction, has d inside
bool inCircle(const Whole& a, const Whole& b, const Whole& c, const Whole& d) {
    const int64_t ax = (int64_t)a.x - d.x, ay = (int64_t)a.y - d.y, bx = (int64_t)b.x - d.x, by = (int64_t)b.y - d.y, cx = (int64_t)c.x - d.x, cy = (int64_t)c.y - d.y;
    const int64_t lifts[3] = {ax * ax + ay * ay, bx * bx + by * by, cx * cx + cy * cy}, parts[3] = {bx * cy - by * cx, cx * ay - cy * ax, ax * by - ay * bx};
    double sum = 0, size = 0;
    for (int i = 0; i < 3; i++) { const double p = (double)lifts[i] * (double)parts[i]; sum += p; size += std::fabs(p); }
    if (std::fabs(sum) > 1e-14 * size) return sum > 0;
    return signOfProducts(lifts, parts) > 0;
}

struct Labels {
    std::vector<MeshRegion> regions;
    bool half = false;
    dvec2 center{0};
    double radius = 0;                           // 0: without an end
    std::vector<std::array<dvec2, 2>> boxes;     // that contain each region, or nothing

    std::vector<int> operator()(const std::vector<dvec2>& p) const {
        std::vector<int> out(p.size(), Mesh::AIR);
        static const int BLOCK = 256;
        const int blocks = (int)((p.size() + BLOCK - 1) / BLOCK);
        parallelFor(blocks, [&](int k) {
            double x[BLOCK], y[BLOCK], v[BLOCK];
            const int n = (int)std::min<size_t>(BLOCK, p.size() - (size_t)k * BLOCK);
            for (int i = 0; i < n; i++) { x[i] = p[(size_t)k * BLOCK + i].x; y[i] = p[(size_t)k * BLOCK + i].y; }
            int* label = out.data() + (size_t)k * BLOCK;
            const auto [x0, x1] = std::minmax_element(x, x + n);
            const auto [y0, y1] = std::minmax_element(y, y + n);
            for (size_t r = 0; r < regions.size(); r++) {
                if (!boxes.empty() && (*x1 < boxes[r][0].x || *x0 > boxes[r][1].x || *y1 < boxes[r][0].y || *y0 > boxes[r][1].y)) continue;
                bool inside[BLOCK];
                std::fill(inside, inside + n, !regions[r].sides.empty());
                for (const auto& side : regions[r].sides) { side(x, y, n, v); for (int i = 0; i < n; i++) inside[i] = inside[i] && v[i] < 0; }
                for (int i = 0; i < n; i++) if (inside[i]) label[i] = (int)r;
            }
            for (int i = 0; i < n; i++) if ((half && x[i] < 0) || (radius > 0 && std::hypot(x[i] - center.x, y[i] - center.y) > radius)) label[i] = OUTSIDE;
        });
        return out;
    }
    int operator()(const dvec2& p) const { return (*this)(std::vector<dvec2>{p})[0]; }

    // A side of a region, or of the space: OUTSIDE and 0 is the circle, and OUTSIDE and 1 the axis
    struct Side { int region = OUTSIDE, index = 0; bool operator==(const Side& o) const { return region == o.region && index == o.index; } };
    double value(const Side& s, const dvec2& p) const {
        if (s.region == OUTSIDE) return s.index ? -p.x : glm::length(p - center) - radius;
        double v;
        regions[s.region].sides[s.index](&p.x, &p.y, 1, &v);
        return v;
    }
    dvec2 slope(const Side& s, const dvec2& p, double h) const {
        return dvec2(value(s, p + dvec2(h, 0)) - value(s, p - dvec2(h, 0)), value(s, p + dvec2(0, h)) - value(s, p - dvec2(0, h))) / (2 * h);
    }
    // The nearest place of the border, or p if it is not near
    dvec2 onBorder(const Side& s, const dvec2& p, double most) const {
        dvec2 q = p;
        for (int k = 0; k < 12; k++) {
            const dvec2 g = slope(s, q, 1e-5 * most + 1e-300);
            const double v = value(s, q), size = glm::dot(g, g);
            if (!(size > 0) || !std::isfinite(v)) return p;
            const dvec2 step = g * (v / size);
            q -= step;
            if (!(glm::length(q - p) <= most)) return p;
            if (glm::length(step) < 1e-11 * most) break;
        }
        return q;
    }
};

// The part of the plane that has a region. False when it was not found. open: it does not end
bool extent(const MeshRegion& region, bool half, double most, dvec2& low, dvec2& high, bool& open) {
    Labels one;
    one.regions = {region};
    one.half = half;
    const int N = 72;
    const auto look = [&](dvec2 a, dvec2 b, dvec2& l, dvec2& h) {
        std::vector<dvec2> p;
        for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) p.push_back(a + (b - a) * dvec2((i + 0.4871) / N, (j + 0.5213) / N));
        const std::vector<int> labels = one(p);
        l = dvec2(1e300); h = dvec2(-1e300);
        for (size_t i = 0; i < p.size(); i++) if (labels[i] == 0) { l = glm::min(l, p[i]); h = glm::max(h, p[i]); }
        return l.x <= h.x;
    };
    dvec2 l, h;
    bool found = false;
    low = dvec2(1e300); high = dvec2(-1e300);
    open = false;
    for (double s = most; s > most * 1e-7; s /= 4) {
        if (!look(dvec2(-s), dvec2(s), l, h)) continue;
        const double cell = 2 * s / N;
        found = true;
        low = glm::min(low, l - cell); high = glm::max(high, h + cell);
        if (s == most && (h.x > s - 2 * cell || l.x < -s + 2 * cell || h.y > s - 2 * cell || l.y < -s + 2 * cell)) open = true;
    }
    if (!found) {                                // it is small: it is searched where the formulas are nearest to 0
        dvec2 a(-most), b(most);
        for (int k = 0; k < 16 && !found; k++) {
            std::vector<double> x, y, worst((size_t)N * N, -1e300), v((size_t)N * N);
            for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) { x.push_back(a.x + (b.x - a.x) * (i + 0.4871) / N); y.push_back(a.y + (b.y - a.y) * (j + 0.5213) / N); }
            for (const auto& side : region.sides) for (int j = 0; j < N * N; j += 256) {
                const int n = std::min(256, N * N - j);
                side(&x[j], &y[j], n, &v[j]);
                for (int i = j; i < j + n; i++) worst[i] = std::max(worst[i], std::isfinite(v[i]) ? v[i] : 1e300);
            }
            const size_t best = std::min_element(worst.begin(), worst.end()) - worst.begin();
            if (worst[best] >= 1e300) return false;
            const dvec2 cell = (b - a) / (double)N, p(x[best], y[best]);
            if (worst[best] < 0 && !(half && p.x < 0)) {
                // It grows until the region ends inside of the window
                found = true;
                dvec2 w = cell;
                for (int k = 0; k < 60; k++) {
                    const bool some = look(p - w, p + w, l, h);
                    low = p - w; high = p + w;
                    const bool x = !some || l.x < low.x + w.x * 0.1 || h.x > high.x - w.x * 0.1, y = !some || l.y < low.y + w.y * 0.1 || h.y > high.y - w.y * 0.1;
                    if (!x && !y) break;
                    if (x) w.x *= 1.7;
                    if (y) w.y *= 1.7;
                }
                low = glm::max(low, dvec2(-most)); high = glm::min(high, dvec2(most));
            }
            a = p - cell * 3.0; b = p + cell * 3.0;
        }
        if (!found) return false;
    }
    if (open) { low = glm::max(low, dvec2(-most)); high = glm::min(high, dvec2(most)); }
    // Something thin and long is only seen from near, where its ends are outside of the window
    else for (int k = 0; k < 80 && look(low, high, l, h); k++) {
        const dvec2 size = high - low, cell = size / (double)N;
        bool more = false;
        for (int c = 0; c < 2; c++) {
            if (l[c] < low[c] + cell[c] && low[c] > -most && !(half && !c && low[c] < 0)) { low[c] = std::max(low[c] - 0.7 * size[c], -most); more = true; }
            if (h[c] > high[c] - cell[c] && high[c] < most) { high[c] = std::min(high[c] + 0.7 * size[c], most); more = true; }
        }
        if (!more) break;
    }
    // Nearer, until its size is well known
    for (int k = 0; k < 12; k++) {
        if (!look(low, high, l, h)) break;
        const dvec2 cell = (high - low) / (double)N;
        const dvec2 a = glm::max(low, l - cell), b = glm::min(high, h + cell);
        const bool enough = (b.x - a.x) > 0.93 * (high.x - low.x) && (b.y - a.y) > 0.93 * (high.y - low.y);
        low = a; high = b;
        if (enough) break;
    }
    return true;
}

// ---- Triangles of Delaunay
struct Triangulation {
    struct Tri { int v[3], n[3], s[3]; int label = OUTSIDE; unsigned serial = 0; bool alive = true; };   // n and s: triangle and piece of border in front of each corner
    std::vector<Whole> points;
    std::vector<Tri> tris;
    std::vector<int> free, any;                  // any: one triangle of each point
    unsigned serial = 0;
    int last = 0;
    std::vector<int> cavity, mark;
    struct Rim { int a, b, outer, inner, s; };
    std::vector<Rim> rim;
    std::vector<int> fresh;
    int stamp = 0;

    void start(int32_t size) {
        points = {{0, 0}, {size, 0}, {size, size}, {0, size}};
        tris.resize(2);
        tris[0].v[0] = 0; tris[0].v[1] = 1; tris[0].v[2] = 2;
        tris[1].v[0] = 0; tris[1].v[1] = 2; tris[1].v[2] = 3;
        for (Tri& t : tris) for (int i = 0; i < 3; i++) { t.n[i] = -1; t.s[i] = -1; }
        tris[0].n[1] = 1; tris[1].n[2] = 0;
        any = {0, 0, 0, 1};
        mark.assign(2, 0);
    }
    int locate(const Whole& p, int from) const {
        int t = from >= 0 && tris[from].alive ? from : last;
        for (size_t guard = 0; guard < tris.size() * 2 + 100; guard++) {
            const Tri& a = tris[t];
            int next = -1;
            for (int k = 0; k < 3; k++) {
                const int i = (k + (int)guard) % 3;
                if (turn(points[a.v[(i + 1) % 3]], points[a.v[(i + 2) % 3]], p) < 0) { next = a.n[i]; break; }
            }
            if (next < 0) return t;
            t = next;
        }
        return t;
    }
    // Triangles that disappear when p is added
    void dig(const Whole& p, int from) {
        cavity.clear(); rim.clear();
        stamp++;
        cavity.push_back(from);
        mark[from] = stamp;
        for (size_t k = 0; k < cavity.size(); k++) {
            const int c = cavity[k];
            for (int i = 0; i < 3; i++) {
                const int n = tris[c].n[i];
                if (n >= 0 && mark[n] == stamp) continue;
                if (n >= 0 && inCircle(points[tris[n].v[0]], points[tris[n].v[1]], points[tris[n].v[2]], p)) { mark[n] = stamp; cavity.push_back(n); }
            }
        }
        for (const int c : cavity) for (int i = 0; i < 3; i++) {
            const int n = tris[c].n[i];
            if (n < 0 || mark[n] != stamp) rim.push_back({tris[c].v[(i + 1) % 3], tris[c].v[(i + 2) % 3], n, c, tris[c].s[i]});
        }
    }
    int fill(const Whole& p) {                   // after dig
        const int v = (int)points.size();
        points.push_back(p);
        any.push_back(-1);
        std::vector<int> labels;
        for (const Rim& r : rim) labels.push_back(tris[r.inner].label);
        for (const int c : cavity) { tris[c].alive = false; free.push_back(c); }
        fresh.clear();
        std::unordered_map<int, int> byStart;
        for (size_t k = 0; k < rim.size(); k++) {
            const Rim& r = rim[k];
            int t;
            if (free.empty()) { t = (int)tris.size(); tris.emplace_back(); mark.push_back(0); } else { t = free.back(); free.pop_back(); }
            Tri& a = tris[t];
            a = Tri{{v, r.a, r.b}, {r.outer, -1, -1}, {r.s, -1, -1}, labels[k], ++serial, true};
            if (r.outer >= 0) for (int i = 0; i < 3; i++) { Tri& o = tris[r.outer]; if (o.v[i] != r.a && o.v[i] != r.b) o.n[i] = t; }
            any[r.a] = any[r.b] = any[v] = t;
            byStart[r.a] = t;
            fresh.push_back(t);
        }
        for (const int t : fresh) {              // the next one starts where this one ends
            const int o = byStart[tris[t].v[2]];
            tris[t].n[1] = o;
            tris[o].n[2] = t;
        }
        last = fresh.back();
        return v;
    }
    // The triangle with a side from a to b, and the corner in front of it
    bool side(int a, int b, int& t, int& i) const {
        const int first = any[a];
        for (int way = 0; way < 2; way++) {
            int now = first;
            do {
                const Tri& q = tris[now];
                int k = 0;
                while (q.v[k] != a) k++;
                if (q.v[(k + 1) % 3] == b) { t = now; i = (k + 2) % 3; return true; }
                if (q.v[(k + 2) % 3] == b) { t = now; i = (k + 1) % 3; return true; }
                now = way ? q.n[(k + 2) % 3] : q.n[(k + 1) % 3];
            } while (now >= 0 && now != first);
            if (now == first) break;
        }
        return false;
    }
};

} // namespace

struct Mesher::Work {
    MeshRequest request;
    Labels labels;
    std::string error;
    Mesh mesh;
    Triangulation t;
    dvec2 corner{0};
    double unit = 1;                             // length of 1 in the triangulation
    struct Piece { int a, b; Labels::Side side; bool alive = true; };    // of a border
    std::vector<Piece> pieces;
    std::vector<char> acute;                     // points where two borders make a small angle
    std::vector<double> largest;                 // side of the triangles in each region, and at the end in the air
    double shortest = 0;
    std::vector<int> missing, near;              // pieces to divide
    struct Bad { int tri; unsigned serial; };
    std::vector<Bad> bad;
    std::vector<int> of;                         // triangulation, for each triangle of the mesh

    Whole whole(const dvec2& p) const { const dvec2 q = (p - corner) / unit; return {(int32_t)std::lround(q.x), (int32_t)std::lround(q.y)}; }
    dvec2 place(int v) const { return corner + dvec2(t.points[v].x, t.points[v].y) * unit; }

    // ---- The borders
    struct Knot { dvec2 at; bool fixed = false; std::vector<int> links; };
    struct Link { int a, b; Labels::Side side; int first, second; };
    std::vector<Knot> knots;
    std::vector<Link> links;

    std::vector<double> lines(double low, double high, double normal, std::vector<std::array<double, 3>> wishes) const {
        std::vector<double> at = {low};
        while (at.back() < high && at.size() < 1500) {
            double h = normal;
            for (const auto& w : wishes) h = std::min(h, w[2] + 0.4 * std::max({w[0] - at.back(), at.back() - w[1], 0.0}));
            at.push_back(at.back() + h);
        }
        return at;
    }

    bool findBorders() {
        const auto& regions = request.regions;
        labels.regions = regions;
        labels.half = request.half;
        std::vector<dvec2> low(regions.size()), high(regions.size());
        std::vector<char> found(regions.size(), 0), open(regions.size(), 0);
        const double most = request.most > 0 ? request.most : 1000;
        for (size_t r = 0; r < regions.size(); r++) {
            Background::spend(1000);
            bool o;
            found[r] = extent(regions[r], request.half, most, low[r], high[r], o);
            open[r] = o;
        }
        mesh.empty.assign(regions.size(), 1);
        mesh.cut = open;
        // The space has all the regions that end
        dvec2 a(1e300), b(-1e300);
        for (int pass = 0; pass < 2 && a.x > b.x; pass++) for (size_t r = 0; r < regions.size(); r++) if (found[r] && (pass || !open[r])) { a = glm::min(a, low[r]); b = glm::max(b, high[r]); }
        if (a.x > b.x) { error = "There are no regions"; return false; }
        if (request.half) { a.x = -b.x; }
        labels.center = (a + b) * 0.5;
        if (request.half) labels.center.x = 0;
        labels.radius = std::max(request.margin * 0.5 * glm::length(b - a), 0.5 * glm::length(b - a) + request.space);
        for (size_t r = 0; r < regions.size(); r++) if (found[r]) {
            const dvec2 far(std::max(std::fabs(low[r].x - labels.center.x), std::fabs(high[r].x - labels.center.x)), std::max(std::fabs(low[r].y - labels.center.y), std::fabs(high[r].y - labels.center.y)));
            if (std::max(far.x, far.y) > labels.radius) mesh.cut[r] = 1;
        }
        for (size_t r = 0; r < regions.size(); r++) {
            const dvec2 more = open[r] ? dvec2(1e300) : (high[r] - low[r]) * 0.1;
            labels.boxes.push_back({found[r] ? low[r] - more : dvec2(1e300), found[r] ? high[r] + more : dvec2(-1e300)});
        }
        mesh.center = labels.center;
        mesh.radius = labels.radius;
        const double R = labels.radius, normal = 2 * R / 180;
        largest.assign(regions.size() + 1, 0.17 * R / request.detail);
        std::vector<std::array<double, 3>> wide, tall;
        for (size_t r = 0; r < regions.size(); r++) if (found[r]) {
            const dvec2 size = glm::min(high[r] - low[r], dvec2(2 * R));
            largest[r] = std::min(largest[r], 0.5 * std::max(std::min(size.x, size.y), 0.15 * std::max(size.x, size.y)) / request.detail);
            wide.push_back({low[r].x, high[r].x, size.x / 26});
            tall.push_back({low[r].y, high[r].y, size.y / 26});
        }
        for (size_t r = 0; r < std::min(largest.size(), request.sides.size()); r++) if (request.sides[r] > 0) largest[r] = std::min(largest[r], request.sides[r]);
        // Lines of the grid, nearer to each other where something is thin
        const dvec2 first = labels.center - R * dvec2(1.0163, 1.0147), end = labels.center + R * 1.012;
        std::vector<double> x, y;
        for (int pass = 0; pass < 3; pass++) {
            x = lines(request.half ? -R * 0.0163 : first.x, end.x, normal, wide);
            y = lines(first.y, end.y, normal, tall);
            if (pass == 2) break;
            const int FINE = 6;
            bool more = false;
            for (int way = 0; way < 2; way++) {
                const std::vector<double>&along = way ? y : x, &across = way ? x : y;
                std::vector<dvec2> p;
                for (size_t j = 0; j < across.size(); j += 1) for (size_t i = 0; i + 1 < along.size(); i++) for (int k = 0; k < FINE; k++) {
                    const double s = along[i] + (along[i + 1] - along[i]) * (k + 0.31) / FINE;
                    p.push_back(way ? dvec2(across[j], s) : dvec2(s, across[j]));
                }
                const std::vector<int> l = labels(p);
                const size_t row = (along.size() - 1) * FINE;
                std::vector<std::array<double, 3>> extra;
                for (size_t j = 0; j * row < p.size(); j++) for (size_t i = 0, from = 0; i <= row; i++) {
                    if (i < row && l[j * row + i] == l[j * row + from]) continue;
                    const size_t count = i - from;
                    if (count < 3 * FINE && from > 0 && i < row) {
                        const dvec2 q = p[j * row + from], e = p[j * row + i - 1];
                        const double s = way ? q.y : q.x, f = way ? e.y : e.x, cell = along[from / FINE + 1] - along[from / FINE], length = std::max(f - s, 0.7 * cell / FINE);
                        if (length / 3 < 0.8 * cell) extra.push_back({s - length, f + length, std::max(length / 3, 2e-5 * R)});
                    }
                    from = i;
                }
                // Equal ones only once
                std::sort(extra.begin(), extra.end());
                std::vector<std::array<double, 3>>& wishes = way ? tall : wide;
                for (const auto& w : extra) {
                    const auto& z = wishes.back();
                    if (std::fabs(w[0] - z[0]) < 0.3 * w[2] && std::fabs(w[1] - z[1]) < 0.3 * w[2] && w[2] > 0.8 * z[2]) continue;
                    if (wishes.size() > 400) break;
                    wishes.push_back(w);
                    more = true;
                }
            }
            if (!more) break;
        }
        const int nx = (int)x.size(), ny = (int)y.size();
        std::vector<dvec2> grid;
        grid.reserve((size_t)nx * ny);
        for (const double v : y) for (const double u : x) grid.push_back({u, v});
        const std::vector<int> l = labels(grid);
        Background::spend(100000);

        // Where the sides of the grid cross a border
        struct Cross { size_t a, b; int left, right; dvec2 p, q; Labels::Side side; dvec2 normal; double wrong; };
        std::vector<Cross> crosses;
        std::vector<int> flat((size_t)nx * ny, -1), up((size_t)nx * ny, -1);
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            const size_t k = (size_t)j * nx + i;
            if (i + 1 < nx && l[k] != l[k + 1]) { flat[k] = (int)crosses.size(); crosses.push_back({k, k + 1, l[k], l[k + 1], grid[k], grid[k + 1]}); }
            if (j + 1 < ny && l[k] != l[k + nx]) { up[k] = (int)crosses.size(); crosses.push_back({k, k + nx, l[k], l[k + nx], grid[k], grid[k + nx]}); }
        }
        for (int n = 0; n < 42; n++) {
            std::vector<dvec2> p;
            for (const Cross& c : crosses) p.push_back((c.p + c.q) * 0.5);
            const std::vector<int> now = labels(p);
            for (size_t k = 0; k < crosses.size(); k++) { Cross& c = crosses[k]; if (now[k] == c.left) c.p = p[k]; else { c.q = p[k]; c.right = now[k]; } }
        }
        parallelFor((int)crosses.size(), [&](int k) {
            Cross& c = crosses[k];
            const double cell = glm::length(grid[c.a] - grid[c.b]);
            c.p = (c.p + c.q) * 0.5;
            c.wrong = 1e300;
            c.normal = dvec2(1, 0);
            for (const int region : {c.left, c.right}) {
                if (region == Mesh::AIR) continue;
                const int count = region == OUTSIDE ? labels.half ? 2 : 1 : (int)labels.regions[region].sides.size();
                for (int s = 0; s < count; s++) {
                    const Labels::Side side{region, s};
                    const dvec2 g = labels.slope(side, c.p, 1e-5 * cell);
                    const double size = glm::length(g), wrong = std::fabs(labels.value(side, c.p)) / size;
                    if (std::isfinite(wrong) && wrong < c.wrong) { c.wrong = wrong; c.side = side; c.normal = g / size; }
                }
            }
        });

        // One point in each cell where something changes
        std::vector<int> cell((size_t)nx * ny, -1);
        for (int j = 0; j + 1 < ny; j++) for (int i = 0; i + 1 < nx; i++) {
            const size_t k = (size_t)j * nx + i;
            const int around[4] = {flat[k], flat[k + nx], up[k], up[k + 1]};
            dvec2 mean(0);
            int count = 0;
            for (const int c : around) if (c >= 0) { mean += crosses[c].p; count++; }
            if (!count) continue;
            mean /= count;
            double xx = 0, xy = 0, yy = 0;
            dvec2 right(0);
            for (const int c : around) if (c >= 0) {
                const dvec2 n = crosses[c].normal;
                const double d = glm::dot(n, crosses[c].p - mean);
                xx += n.x * n.x; xy += n.x * n.y; yy += n.y * n.y;
                right += n * d;
            }
            Knot knot;
            knot.at = mean;
            const double det = xx * yy - xy * xy, trace = xx + yy;
            const double small = 0.5 * (trace - std::sqrt(std::max(trace * trace - 4 * det, 0.0)));
            const dvec2 cellLow(x[i], y[j]), cellHigh(x[i + 1], y[j + 1]), slack = (cellHigh - cellLow) * 0.02;
            if (small > 0.035 * trace) {
                const dvec2 q = mean + dvec2(yy * right.x - xy * right.y, xx * right.y - xy * right.x) / det;
                if (q.x > cellLow.x - slack.x && q.y > cellLow.y - slack.y && q.x < cellHigh.x + slack.x && q.y < cellHigh.y + slack.y) { knot.at = q; knot.fixed = true; }
            }
            if (!knot.fixed) for (const int c : around) if (c >= 0) { knot.at = labels.onBorder(crosses[c].side, mean, glm::length(cellHigh - cellLow)); break; }
            cell[k] = (int)knots.size();
            knots.push_back(knot);
        }
        const auto join = [&](size_t a, size_t b, const Cross& c) {
            const int i = cell[a], j = cell[b];
            if (i < 0 || j < 0 || i == j) return;
            knots[i].links.push_back((int)links.size()); knots[j].links.push_back((int)links.size());
            links.push_back({i, j, c.side, std::min(c.left, c.right), std::max(c.left, c.right)});
        };
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            const size_t k = (size_t)j * nx + i;
            if (flat[k] >= 0 && j > 0) join(k, k - nx, crosses[flat[k]]);
            if (up[k] >= 0 && i > 0) join(k, k - 1, crosses[up[k]]);
        }
        if (links.empty()) { error = "The regions are too small"; return false; }
        return true;
    }

    // Long pieces where the border is straight, and shorter ones where it turns
    void simplify(std::vector<std::pair<dvec2, dvec2>>& ends, std::vector<Labels::Side>& sides) {
        std::vector<char> keep(knots.size(), 0), used(links.size(), 0);
        for (size_t i = 0; i < knots.size(); i++) {
            const Knot& k = knots[i];
            keep[i] = k.fixed || k.links.size() != 2;
            if (!keep[i]) {
                const Link &a = links[k.links[0]], &b = links[k.links[1]];
                if (a.first != b.first || a.second != b.second) keep[i] = 1;
            }
        }
        const auto walk = [&](int start, int link) {
            std::vector<int> chain = {start};
            std::vector<int> through;
            int at = start;
            while (link >= 0 && !used[link]) {
                used[link] = 1;
                through.push_back(link);
                at = links[link].a == at ? links[link].b : links[link].a;
                chain.push_back(at);
                if (keep[at] || at == start) break;
                const auto& l = knots[at].links;
                link = l[0] == link ? l[1] : l[0];
            }
            const std::function<void(int, int)> divide = [&](int i, int j) {
                const dvec2 a = knots[chain[i]].at, b = knots[chain[j]].at, d = b - a;
                const double length = glm::length(d);
                double off = 0, total = 0;
                for (int k = i + 1; k <= j; k++) {
                    const dvec2 p = knots[chain[k]].at;
                    total += glm::length(p - knots[chain[k - 1]].at);
                    if (k < j) off = std::max(off, length > 0 ? std::fabs(cross(d, p - a)) / length : 1e300);
                }
                const Link& l = links[through[i]];
                double most = 1e300;
                for (const int r : {l.first, l.second}) if (r != OUTSIDE) most = std::min(most, largest[r == Mesh::AIR ? largest.size() - 1 : r]);
                if (j - i > 1 && (off > 0.03 * length || total > 1.4 * most)) {
                    double half = 0;
                    int m = i + 1;
                    for (; m < j - 1; m++) { half += glm::length(knots[chain[m]].at - knots[chain[m - 1]].at); if (half >= total / 2) break; }
                    divide(i, m); divide(m, j);
                    return;
                }
                ends.push_back({a, b});
                sides.push_back(l.side);
            };
            const int n = (int)chain.size() - 1;
            if (chain.front() == chain.back() && n > 3) { divide(0, n / 3); divide(n / 3, 2 * n / 3); divide(2 * n / 3, n); }
            else if (n > 0) divide(0, n);
        };
        for (size_t i = 0; i < knots.size(); i++) if (keep[i]) for (const int l : knots[i].links) if (!used[l]) walk((int)i, l);
        for (size_t i = 0; i < knots.size(); i++) for (const int l : knots[i].links) if (!used[l]) walk((int)i, l);
    }

    // ---- The triangles
    bool inside(const Piece& s, int v) const {   // of the circle that has the piece as its diameter
        const Whole &a = t.points[s.a], &b = t.points[s.b], &p = t.points[v];
        return ((int64_t)a.x - p.x) * ((int64_t)b.x - p.x) + ((int64_t)a.y - p.y) * ((int64_t)b.y - p.y) < 0;
    }
    double lengthOf(const Piece& s) const { return std::hypot((double)t.points[s.a].x - t.points[s.b].x, (double)t.points[s.a].y - t.points[s.b].y); }
    bool present(int s) {
        int tri, i;
        if (!t.side(pieces[s].a, pieces[s].b, tri, i)) return false;
        t.tris[tri].s[i] = s;
        const int o = t.tris[tri].n[i];
        if (o >= 0) for (int k = 0; k < 3; k++) if (t.tris[o].n[k] == tri) t.tris[o].s[k] = s;
        return true;
    }
    bool invaded(int s) const {
        int tri, i;
        if (!t.side(pieces[s].a, pieces[s].b, tri, i)) return true;
        if (inside(pieces[s], t.tris[tri].v[i])) return true;
        const int o = t.tris[tri].n[i];
        if (o >= 0) for (int k = 0; k < 3; k++) if (t.tris[o].n[k] == tri) return inside(pieces[s], t.tris[o].v[k]);
        return false;
    }
    // After fill: pieces that disappeared, and others with the new point too near
    void after(int v, const std::vector<int>& lost, int divided) {
        for (const int s : lost) if (s != divided && pieces[s].alive) missing.push_back(s);
        for (const Triangulation::Rim& r : t.rim) if (r.s >= 0 && pieces[r.s].alive && inside(pieces[r.s], v)) near.push_back(r.s);
        for (const int n : t.fresh) bad.push_back({n, t.tris[n].serial});
    }
    std::vector<int> lostPieces() const {
        std::vector<int> lost;
        for (const int c : t.cavity) for (int i = 0; i < 3; i++) {
            const int s = t.tris[c].s[i], n = t.tris[c].n[i];
            if (s >= 0 && n >= 0 && t.mark[n] == t.stamp) lost.push_back(s);
        }
        std::sort(lost.begin(), lost.end());
        lost.erase(std::unique(lost.begin(), lost.end()), lost.end());
        return lost;
    }
    int addPoint(const Whole& p, int from, int divided = -1) {
        const int at = t.locate(p, from);
        for (const int v : t.tris[at].v) if (t.points[v] == p) return v;
        t.dig(p, at);
        const std::vector<int> lost = lostPieces();
        const int v = t.fill(p);
        acute.push_back(0);
        // When the border is curved, the old straight piece can stay as the side of a triangle
        if (divided >= 0) for (size_t k = 0; k < t.rim.size(); k++) if (t.rim[k].s == divided) {
            t.tris[t.fresh[k]].s[0] = -1;
            if (const int o = t.rim[k].outer; o >= 0) { for (int i = 0; i < 3; i++) if (t.tris[o].s[i] == divided) t.tris[o].s[i] = -1; t.tris[t.fresh[k]].label = t.tris[o].label; }
        }
        after(v, lost, divided);
        return v;
    }
    bool divide(int s) {
        const Piece piece = pieces[s];
        const double length = lengthOf(piece);
        double part = 0.5;
        if (acute[piece.a] != acute[piece.b]) {  // the same distances from the corner in its two sides
            const double d = std::pow(2.0, std::round(std::log2(length / 2)));
            part = acute[piece.a] ? d / length : 1 - d / length;
        }
        const dvec2 a = place(piece.a), b = place(piece.b), m = a + (b - a) * part;
        const Whole p = whole(labels.onBorder(piece.side, m, 0.2 * glm::length(b - a)));
        if (p == t.points[piece.a] || p == t.points[piece.b]) return false;
        pieces[s].alive = false;
        const int v = addPoint(p, t.any[piece.a], s);
        for (const int e : {piece.a, piece.b}) if (e != v) {
            pieces.push_back({e, v, piece.side});
            const int n = (int)pieces.size() - 1;
            if (!present(n)) missing.push_back(n); else if (invaded(n)) near.push_back(n);
        }
        return true;
    }
    void borders() {
        while (!missing.empty() || !near.empty()) {
            Background::spend(50);
            const bool lost = !missing.empty();
            std::vector<int>& from = lost ? missing : near;
            const int s = from.back();
            from.pop_back();
            if (!pieces[s].alive) continue;
            if (lost && present(s)) { if (invaded(s)) near.push_back(s); continue; }
            if (!lost && (lengthOf(pieces[s]) < 2 * shortest || !invaded(s))) continue;
            if (t.points.size() > 400000) return;
            divide(s);
        }
    }
    // Center of the circle of a triangle, and its radius compared with the shortest side
    bool center(const Triangulation::Tri& a, dvec2& c, double& radius, double& side) const {
        const dvec2 o(t.points[a.v[0]].x, t.points[a.v[0]].y), p = dvec2(t.points[a.v[1]].x, t.points[a.v[1]].y) - o, q = dvec2(t.points[a.v[2]].x, t.points[a.v[2]].y) - o;
        const double d = 2 * cross(p, q), pp = glm::dot(p, p), qq = glm::dot(q, q);
        if (!(d > 0)) return false;
        const dvec2 r = dvec2(q.y * pp - p.y * qq, p.x * qq - q.x * pp) / d;
        radius = glm::length(r);
        side = std::sqrt(std::min({pp, qq, glm::dot(p - q, p - q)}));
        c = o + r;
        return true;
    }
    void split(int tri, bool always) {
        const Triangulation::Tri a = t.tris[tri];
        if (a.label == OUTSIDE) return;
        dvec2 c;
        double radius, side;
        if (!center(a, c, radius, side)) return;
        const double most = largest[a.label == Mesh::AIR ? largest.size() - 1 : a.label] / unit * 0.62;
        const bool thin = radius > 1.18 * side;      // an angle below 25 degrees
        if (!always && !(thin && side > shortest) && radius <= most) return;
        // Nearer to the shortest side when it is thin, so fewer points are needed (Ungor, 2004)
        if (thin && radius > 1.18 * side) {
            for (int i = 0; i < 3; i++) {
                const dvec2 p(t.points[a.v[(i + 1) % 3]].x, t.points[a.v[(i + 1) % 3]].y), q(t.points[a.v[(i + 2) % 3]].x, t.points[a.v[(i + 2) % 3]].y);
                if (std::fabs(glm::length(p - q) - side) > 1e-6 * side) continue;
                const dvec2 m = (p + q) * 0.5;
                const double d = glm::length(c - m), want = side * 1.05;
                if (d > want) c = m + (c - m) * (want / d);
                break;
            }
        }
        const double size = t.points[2].x;
        if (!(c.x > 0 && c.y > 0 && c.x < size && c.y < size)) return;
        const Whole p{(int32_t)std::lround(c.x), (int32_t)std::lround(c.y)};
        const int at = t.locate(p, tri);
        for (const int v : t.tris[at].v) if (t.points[v] == p) return;
        t.dig(p, at);
        // It cannot be too near to a border: then the border is divided
        std::vector<int> close;
        bool blocked = false;
        for (const int k : t.cavity) for (const int s : t.tris[k].s) if (s >= 0 && pieces[s].alive) {
            const Whole &u = t.points[pieces[s].a], &w = t.points[pieces[s].b];
            if (((int64_t)u.x - p.x) * ((int64_t)w.x - p.x) + ((int64_t)u.y - p.y) * ((int64_t)w.y - p.y) < 0) { if (lengthOf(pieces[s]) > 2 * shortest) close.push_back(s); else blocked = true; }
        }
        if (close.empty() && !blocked) for (const int s : lostPieces()) { blocked = true; if (lengthOf(pieces[s]) > 2 * shortest) close.push_back(s); }
        if (close.empty() && (blocked || t.tris[at].label == OUTSIDE)) return;
        if (close.empty()) { const int v = t.fill(p); acute.push_back(0); after(v, {}, -1); return; }
        std::sort(close.begin(), close.end());
        close.erase(std::unique(close.begin(), close.end()), close.end());
        bool done = false;
        for (const int s : close) if (pieces[s].alive) done = divide(s) || done;
        borders();
        if (done && t.tris[tri].alive && t.tris[tri].serial == a.serial) bad.push_back({tri, a.serial});
    }
    void improve() {
        for (size_t k = 0; k < bad.size(); k++) {
            if (k % 256 == 0) Background::spend(256 * 50);
            const Bad b = bad[k];
            if (t.tris[b.tri].alive && t.tris[b.tri].serial == b.serial) split(b.tri, false);
            if (t.points.size() > 400000) break;
        }
        bad.clear();
    }
    void paint() {                               // the region of each triangle
        std::vector<int> group(t.tris.size(), -1);
        int count = 0;
        std::vector<std::vector<std::pair<double, int>>> large;
        for (size_t i = 0; i < t.tris.size(); i++) if (t.tris[i].alive && group[i] < 0) {
            std::vector<int> stack = {(int)i};
            group[i] = count;
            std::vector<std::pair<double, int>> best;
            while (!stack.empty()) {
                const int a = stack.back();
                stack.pop_back();
                const auto& q = t.tris[a];
                const double area = (double)turn(t.points[q.v[0]], t.points[q.v[1]], t.points[q.v[2]]);
                best.push_back({-area, a});
                for (int k = 0; k < 3; k++) if (q.s[k] < 0 && q.n[k] >= 0 && group[q.n[k]] < 0) { group[q.n[k]] = count; stack.push_back(q.n[k]); }
            }
            const size_t n = std::min<size_t>(best.size(), 9);
            std::partial_sort(best.begin(), best.begin() + n, best.end());
            best.resize(n);
            large.push_back(best);
            count++;
        }
        std::vector<int> label(count);
        for (int g = 0; g < count; g++) {
            std::unordered_map<int, double> votes;
            std::vector<dvec2> p;
            for (const auto& [area, a] : large[g]) p.push_back((place(t.tris[a].v[0]) + place(t.tris[a].v[1]) + place(t.tris[a].v[2])) / 3.0);
            const std::vector<int> l = labels(p);
            for (size_t k = 0; k < p.size(); k++) votes[l[k]] -= large[g][k].first;
            double best = -1;
            for (const auto& [name, v] : votes) if (v > best) { best = v; label[g] = name; }
        }
        for (size_t i = 0; i < t.tris.size(); i++) if (t.tris[i].alive) t.tris[i].label = label[group[i]];
    }

    void build() {
        std::vector<std::pair<dvec2, dvec2>> ends;
        std::vector<Labels::Side> sides;
        simplify(ends, sides);
        const double R = labels.radius;
        const int32_t size = 1 << 26;
        unit = 4 * R / size * 1.01;
        corner = labels.center - 0.5 * size * unit;
        shortest = 6e-5 * R / unit;
        t.start(size);
        acute.assign(4, 0);
        std::unordered_map<int64_t, int> known;
        const auto vertex = [&](const dvec2& p) {
            const Whole w = whole(p);
            const int64_t key = ((int64_t)w.x << 32) | (uint32_t)w.y;
            const auto it = known.find(key);
            return it != known.end() ? it->second : known[key] = addPoint(w, -1);
        };
        for (size_t k = 0; k < ends.size(); k++) {
            const int a = vertex(ends[k].first), b = vertex(ends[k].second);
            if (a != b) pieces.push_back({a, b, sides[k]});
        }
        std::unordered_map<int, std::vector<dvec2>> ways;
        for (const Piece& p : pieces) { const dvec2 d = glm::normalize(place(p.b) - place(p.a)); ways[p.a].push_back(d); ways[p.b].push_back(-d); }
        for (const auto& [v, d] : ways) for (size_t i = 0; i < d.size(); i++) for (size_t j = 0; j < i; j++) if (glm::dot(d[i], d[j]) > 0.55) acute[v] = 1;
        for (size_t s = 0; s < pieces.size(); s++) missing.push_back((int)s);
        borders();
        paint();
        bad.clear();
        for (size_t i = 0; i < t.tris.size(); i++) if (t.tris[i].alive) bad.push_back({(int)i, t.tris[i].serial});
        improve();
        paint();
    }

    void extract() {
        mesh.points.clear(); mesh.triangles.clear(); mesh.rim.clear(); mesh.axis.clear(); mesh.borders.clear();
        of.clear();
        std::vector<int> number(t.points.size(), -1);
        for (size_t i = 0; i < t.tris.size(); i++) if (t.tris[i].alive && t.tris[i].label != OUTSIDE) {
            Mesh::Triangle q;
            q.region = t.tris[i].label;
            if (q.region >= 0) mesh.empty[q.region] = 0;
            for (int k = 0; k < 3; k++) {
                int& n = number[t.tris[i].v[k]];
                if (n < 0) { n = (int)mesh.points.size(); mesh.points.push_back(place(t.tris[i].v[k])); }
                q.v[k] = n;
            }
            mesh.triangles.push_back(q);
            of.push_back((int)i);
        }
        mesh.corners = (int)mesh.points.size();
        std::vector<char> onAxis(mesh.points.size(), 0);
        std::vector<int> index(t.tris.size(), -1);
        for (size_t k = 0; k < of.size(); k++) index[of[k]] = (int)k;
        for (size_t k = 0; k < of.size(); k++) for (int i = 0; i < 3; i++) {
            const Triangulation::Tri& a = t.tris[of[k]];
            const int o = a.n[i], other = o >= 0 ? index[o] : -1;
            if (other >= 0 && other < (int)k) {
                for (int m = 0; m < 3; m++) if (t.tris[o].n[m] == of[k]) mesh.triangles[k].v[3 + i] = mesh.triangles[other].v[3 + m];
                continue;
            }
            const int p = mesh.triangles[k].v[(i + 1) % 3], q = mesh.triangles[k].v[(i + 2) % 3], n = (int)mesh.points.size();
            dvec2 m = (mesh.points[p] + mesh.points[q]) * 0.5;
            const int s = a.s[i];
            const bool axis = s >= 0 && pieces[s].side == Labels::Side{OUTSIDE, 1};
            if (s >= 0 && !axis) m = labels.onBorder(pieces[s].side, m, 0.12 * glm::length(mesh.points[p] - mesh.points[q]));
            if (axis) { m.x = 0; onAxis[p] = onAxis[q] = 1; mesh.points[p].x = mesh.points[q].x = 0; }
            mesh.points.push_back(m);
            onAxis.push_back(axis);
            mesh.triangles[k].v[3 + i] = n;
            const int here = mesh.triangles[k].region, there = other >= 0 ? mesh.triangles[other].region : OUTSIDE;
            if (other < 0) { if (!axis) mesh.rim.push_back({p, q, n}); }
            else if (here != there) mesh.borders.push_back({{p, q, n}, here, there});
        }
        for (size_t i = 0; i < onAxis.size(); i++) if (onAxis[i]) mesh.axis.push_back((int)i);
    }
};

Mesher::Mesher(MeshRequest request) : work_(new Work) {
    work_->request = std::move(request);
    if (!work_->findBorders()) return;
    work_->build();
    work_->extract();
}
Mesher::~Mesher() = default;
const Mesh& Mesher::mesh() const { return work_->mesh; }
const std::string& Mesher::error() const { return work_->error; }

void Mesher::refine(const std::vector<char>& triangles) {
    Work& w = *work_;
    std::vector<Work::Bad> chosen;
    for (size_t i = 0; i < triangles.size() && i < w.of.size(); i++) if (triangles[i]) chosen.push_back({w.of[i], w.t.tris[w.of[i]].serial});
    for (const auto& b : chosen) if (w.t.tris[b.tri].alive && w.t.tris[b.tri].serial == b.serial) w.split(b.tri, true);
    w.improve();
    w.paint();
    w.extract();
}
