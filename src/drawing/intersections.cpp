// Where two surfaces cross, for each pair of kinds. See intersections.h
#include "drawing/intersections.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <unordered_map>

namespace {

using Points = std::vector<glm::dvec3>;
using Column = std::vector<double>;
using Id = unsigned long long;

bool exists(const glm::dvec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }

Points place(const CrossingSurface& s, const Column& u, const Column& v) {
    const double* values[] = {u.data(), v.data()};
    if (s.shape) return s.shape->run(values, u.size());
    Column z(u.size());
    s.height->run(values, u.size(), z.data());
    Points p(u.size());
    for (size_t i = 0; i < p.size(); i++) p[i] = {u[i], v[i], z[i]};
    return p;
}

// 0 on the surface, and with another sign at each side
Column side(const CrossingSurface& s, const Points& p) {
    Column x(p.size()), y(p.size()), z(p.size()), out(p.size());
    for (size_t i = 0; i < p.size(); i++) { x[i] = p[i].x; y[i] = p[i].y; z[i] = p[i].z; }
    const double* values[] = {x.data(), y.data(), z.data()};
    if (s.level) { s.level->run(values, p.size(), out.data()); return out; }
    s.height->run(values, p.size(), out.data());
    for (size_t i = 0; i < p.size(); i++) out[i] = z[i] - out[i];
    return out;
}

// Pieces with two ends that share their points
struct Web {
    std::unordered_map<Id, int> known;
    std::vector<std::array<int, 2>> pieces;
    int count = 0;
    int point(Id key, bool& fresh) { const auto [it, added] = known.emplace(key, count); fresh = added; count += added; return it->second; }

    // Lines as long as possible
    std::vector<Path> paths(const Points& points) const {
        std::vector<std::vector<int>> at(points.size());
        for (int i = 0; i < (int)pieces.size(); i++) for (const int p : pieces[i]) at[p].push_back(i);
        std::vector<char> used(pieces.size());
        std::vector<Path> out;
        const auto walk = [&](int p) {
            Path path{points[p]};
            for (bool more = true; more;) {
                more = false;
                for (const int i : at[p]) if (!used[i]) {
                    used[i] = 1;
                    p = pieces[i][0] == p ? pieces[i][1] : pieces[i][0];
                    path.push_back(points[p]);
                    more = true;
                    break;
                }
            }
            if (path.size() > 1) out.push_back(std::move(path));
        };
        for (const bool ends : {true, false}) for (int i = 0; i < (int)pieces.size(); i++) for (const int p : pieces[i])
            if (!used[i] && exists(points[p]) && (!ends || at[p].size() == 1)) walk(p);
        return out;
    }
    // Without the ones whose points did not reach the curve
    void clean(const Points& points) {
        pieces.erase(std::remove_if(pieces.begin(), pieces.end(), [&](const auto& s) { return s[0] == s[1] || !exists(points[s[0]]) || !exists(points[s[1]]); }), pieces.end());
    }
};

// ------------------------------------------------------- A surface with parameters, and one with an equation

std::vector<Path> onParameters(const CrossingSurface& a, const CrossingSurface& b, double range) {
    const int n = 256, row = n + 1;
    const double reach = range * std::sqrt(2.0);
    double low[2] = {-range, -range}, high[2] = {range, range};
    if (a.shape) for (int i = 0; i < 2; i++) { low[i] = a.shape->parameters[i].from(reach); high[i] = a.shape->parameters[i].to(reach); }
    const auto u = [&](int i) { return i == n ? high[0] : low[0] + (high[0] - low[0]) * i / n; };
    const auto v = [&](int j) { return j == n ? high[1] : low[1] + (high[1] - low[1]) * j / n; };
    Column us, vs;
    for (int j = 0; j <= n; j++) for (int i = 0; i <= n; i++) { us.push_back(u(i)); vs.push_back(v(j)); }
    const Points where = place(a, us, vs);
    const Column g = side(b, where);

    // The same surface twice has no curve
    double largest = 0;
    size_t zeros = 0, all = 0;
    for (const double x : g) if (std::isfinite(x)) { largest = std::max(largest, std::fabs(x)); all++; }
    for (const double x : g) zeros += std::fabs(x) <= 1e-13 * std::max(largest, 1.0);
    if (zeros * 5 > all) return {};

    // An edge between two points of the grid with different signs has one point of the curve
    Web web;
    struct Edge { int from, to; };
    std::vector<Edge> edges;
    const auto cross = [&](int p, int q) {
        bool fresh;
        const int id = web.point((Id)std::min(p, q) * 2 + (std::abs(p - q) == 1 ? 0 : 1), fresh);
        if (fresh) edges.push_back({p, q});
        return id;
    };
    std::vector<std::array<int, 2>> doubtful;                   // squares with four crossings
    for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
        const int c[4] = {j * row + i, j * row + i + 1, (j + 1) * row + i + 1, (j + 1) * row + i};
        int mask = 0;
        bool good = true;
        for (int k = 0; k < 4; k++) { good = good && std::isfinite(g[c[k]]); mask |= (g[c[k]] > 0) << k; }
        if (!good || mask == 0 || mask == 15) continue;
        int found[4], count = 0;
        for (int k = 0; k < 4; k++) if ((g[c[k]] > 0) != (g[c[(k + 1) % 4]] > 0)) found[count++] = cross(c[k], c[(k + 1) % 4]);
        if (count == 2) { web.pieces.push_back({found[0], found[1]}); continue; }
        const bool middle = g[c[0]] + g[c[1]] + g[c[2]] + g[c[3]] > 0, first = g[c[0]] > 0;
        const int shift = middle == first ? 0 : 1;              // the corners with the sign of the center are together
        web.pieces.push_back({found[shift], found[(shift + 1) % 4]});
        web.pieces.push_back({found[(shift + 2) % 4], found[(shift + 3) % 4]});
    }
    if (edges.empty()) return {};

    // Regula falsi (Illinois) on all the edges at the same time
    const size_t count = edges.size();
    Column t0(count, 0), t1(count, 1), g0(count), g1(count), size(count), now(count), gu(count), gv(count);
    for (size_t k = 0; k < count; k++) { g0[k] = g[edges[k].from]; g1[k] = g[edges[k].to]; size[k] = std::fabs(g0[k]) + std::fabs(g1[k]); }
    Points p;
    Column best;
    std::vector<signed char> last(count, 0);
    for (int step = 0; step < 60; step++) {
        for (size_t k = 0; k < count; k++) {
            now[k] = step % 8 == 7 ? (t0[k] + t1[k]) / 2 : (t0[k] * g1[k] - t1[k] * g0[k]) / (g1[k] - g0[k]);
            if (!(now[k] >= t0[k] && now[k] <= t1[k])) now[k] = (t0[k] + t1[k]) / 2;
            gu[k] = us[edges[k].from] + (us[edges[k].to] - us[edges[k].from]) * now[k];
            gv[k] = vs[edges[k].from] + (vs[edges[k].to] - vs[edges[k].from]) * now[k];
        }
        p = place(a, gu, gv);
        best = side(b, p);
        bool more = false;
        for (size_t k = 0; k < count; k++) {
            const double x = best[k];
            if (!std::isfinite(x) || std::fabs(x) <= 1e-13 * size[k]) { t0[k] = t1[k] = now[k]; g0[k] = -1; g1[k] = 1; continue; }
            if ((x > 0) == (g1[k] > 0)) { t1[k] = now[k]; g1[k] = x; if (last[k] == 1) g0[k] /= 2; last[k] = 1; }
            else { t0[k] = now[k]; g0[k] = x; if (last[k] == -1) g1[k] /= 2; last[k] = -1; }
            more = more || t1[k] - t0[k] > 1e-15;
        }
        if (!more) break;
    }
    for (size_t k = 0; k < count; k++) if (!(std::fabs(best[k]) <= 1e-6 * size[k])) p[k] = glm::dvec3(NAN);     // a jump
    web.clean(p);
    return web.paths(p);
}

// ------------------------------------------------------- Two equations

std::vector<Path> onEquations(const CrossingSurface& a, const CrossingSurface& b, double range) {
    const int n = 64, row = n + 1;
    const double cell = 2 * range / n;
    // A little outside of the center, so the planes of symmetry are not in the grid
    const double shift = 0.137 * cell;
    const auto at = [&](int i) { return -range - cell / 2 + shift + (2 * range + cell) * i / n; };
    Points grid;
    grid.reserve((size_t)row * row * row);
    for (int k = 0; k <= n; k++) for (int j = 0; j <= n; j++) for (int i = 0; i <= n; i++) grid.push_back({at(i), at(j), at(k)});
    const Column f = side(a, grid), g = side(b, grid);
    Web web;
    Points points;
    static const int cubes[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7}, {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 4, 6, 7}};
    for (int k = 0; k < n; k++) for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
        int c[8];
        int signs[2] = {0, 0};
        bool good = true;
        for (int m = 0; m < 8; m++) {
            c[m] = ((k + (m >> 2 & 1)) * row + j + (m >> 1 & 1)) * row + i + (m & 1);
            good = good && std::isfinite(f[c[m]]) && std::isfinite(g[c[m]]);
            signs[0] += f[c[m]] > 0; signs[1] += g[c[m]] > 0;
        }
        if (!good || signs[0] % 8 == 0 || signs[1] % 8 == 0) continue;
        for (const auto& t : cubes) {
            // The line enters and leaves each tetrahedron through two of its faces
            int found[4], count = 0;
            for (int skip = 0; skip < 4; skip++) {
                int q[3], m = 0;
                for (int s = 0; s < 4; s++) if (s != skip) q[m++] = c[t[s]];
                std::sort(q, q + 3);
                const double f0 = f[q[2]], f1 = f[q[0]] - f0, f2 = f[q[1]] - f0, h0 = g[q[2]], h1 = g[q[0]] - h0, h2 = g[q[1]] - h0;
                const double d = f1 * h2 - f2 * h1;
                if (d == 0) continue;
                const double s = (-f0 * h2 + f2 * h0) / d, r = (-f1 * h0 + f0 * h1) / d;
                if (!(s >= 0 && r >= 0 && s + r <= 1)) continue;
                bool fresh;
                const Id base = (Id)row * row * row;
                const int id = web.point(((Id)q[0] * base + q[1]) * 64 + (Id)((q[2] - q[1]) % 61), fresh);
                if (fresh) points.push_back(grid[q[0]] * s + grid[q[1]] * r + grid[q[2]] * (1 - s - r));
                found[count++] = id;
            }
            if (count == 2) web.pieces.push_back({found[0], found[1]});
        }
    }
    if (points.empty() || points.size() > 100000) return {};

    // Newton, each step with the shortest movement that solves both equations
    const Points start = points;
    const double h = 1e-5 * range;
    Column size;
    for (int step = 0; step < 12; step++) {
        Points near;
        for (const glm::dvec3& p : points) { near.push_back(p); for (int i = 0; i < 3; i++) for (const double s : {-h, h}) { glm::dvec3 q = p; q[i] += s; near.push_back(q); } }
        const Column fs = side(a, near), gs = side(b, near);
        double moved = 0;
        for (size_t m = 0; m < points.size(); m++) {
            glm::dvec3 df, dg;
            for (int i = 0; i < 3; i++) { df[i] = (fs[m * 7 + 2 + 2 * i] - fs[m * 7 + 1 + 2 * i]) / (2 * h); dg[i] = (gs[m * 7 + 2 + 2 * i] - gs[m * 7 + 1 + 2 * i]) / (2 * h); }
            const double x = fs[m * 7], y = gs[m * 7], aa = glm::dot(df, df), ab = glm::dot(df, dg), bb = glm::dot(dg, dg), d = aa * bb - ab * ab;
            if (!exists(points[m])) continue;
            if (x == 0 && y == 0) continue;
            glm::dvec3 move = d > 1e-12 * aa * bb ? -(df * ((bb * x - ab * y) / d) + dg * ((aa * y - ab * x) / d)) : glm::dvec3(NAN);
            if (!exists(move) || glm::distance(points[m] + move, start[m]) > 3 * cell) { points[m] = glm::dvec3(NAN); continue; }
            points[m] += move;
            moved = std::max(moved, glm::length(move));
        }
        if (moved < 1e-13 * range) break;
    }
    // Where it did not converge, such as at the edge of a condition
    const Column fs = side(a, points), gs = side(b, points);
    double fl = 0, gl = 0;
    for (size_t m = 0; m < f.size(); m++) { if (std::isfinite(f[m])) fl = std::max(fl, std::fabs(f[m])); if (std::isfinite(g[m])) gl = std::max(gl, std::fabs(g[m])); }
    for (size_t m = 0; m < points.size(); m++) if (!(std::fabs(fs[m]) <= 1e-7 * fl && std::fabs(gs[m]) <= 1e-7 * gl)) points[m] = glm::dvec3(NAN);
    web.clean(points);
    return web.paths(points);
}

// ------------------------------------------------------- Two surfaces with parameters

struct Net {
    static const int n = 120, row = n + 1;
    Column u, v;
    Points p;
    glm::dvec2 low, high;
    std::vector<std::array<int, 3>> triangles;

    Net(const CrossingSurface& s, double range) {
        const double reach = range * std::sqrt(2.0);
        for (int i = 0; i < 2; i++) { low[i] = s.shape->parameters[i].from(reach); high[i] = s.shape->parameters[i].to(reach); }
        for (int j = 0; j <= n; j++) for (int i = 0; i <= n; i++) { u.push_back(low.x + (high.x - low.x) * i / n); v.push_back(low.y + (high.y - low.y) * j / n); }
        p = place(s, u, v);
        const auto add = [&](int a, int b, int c) { if (exists(p[a]) && exists(p[b]) && exists(p[c])) triangles.push_back({a, b, c}); };
        for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) { const int a = j * row + i; add(a, a + 1, a + row + 1); add(a, a + row + 1, a + row); }
    }
};

std::vector<Path> onNets(const CrossingSurface& a, const CrossingSurface& b, double range) {
    const Net nets[2] = {Net(a, range), Net(b, range)};
    const int cells = 40;
    const auto cellsOf = [&](const Net& net, int t, const std::function<void(int)>& visit) {
        glm::ivec3 from, to;
        const auto& [i, j, k] = net.triangles[t];
        const glm::dvec3 lowest = glm::min(net.p[i], glm::min(net.p[j], net.p[k])), highest = glm::max(net.p[i], glm::max(net.p[j], net.p[k]));
        for (int c = 0; c < 3; c++) {
            if (highest[c] < -range || lowest[c] > range) return;
            from[c] = std::clamp((int)std::floor((lowest[c] / range + 1) / 2 * cells), 0, cells - 1);
            to[c] = std::clamp((int)std::floor((highest[c] / range + 1) / 2 * cells), 0, cells - 1);
        }
        for (int z = from.z; z <= to.z; z++) for (int y = from.y; y <= to.y; y++) for (int x = from.x; x <= to.x; x++) visit((z * cells + y) * cells + x);
    };
    std::vector<std::vector<int>> inside(cells * cells * cells);
    for (int t = 0; t < (int)nets[1].triangles.size(); t++) cellsOf(nets[1], t, [&](int c) { inside[c].push_back(t); });

    Web web;
    struct Place { glm::dvec4 at; };                            // the parameters on both surfaces
    std::vector<Place> places;
    const auto parameters = [](const Net& net, const std::array<int, 3>& t, glm::dvec3 w) { return glm::dvec2(net.u[t[0]] * w.x + net.u[t[1]] * w.y + net.u[t[2]] * w.z, net.v[t[0]] * w.x + net.v[t[1]] * w.y + net.v[t[2]] * w.z); };
    // The point where an edge of one crosses a triangle of the other
    const auto edge = [&](int which, int triangle, int e, int other) {
        const Net &m = nets[which], &o = nets[1 - which];
        int p = m.triangles[triangle][e], q = m.triangles[triangle][(e + 1) % 3];
        if (p > q) std::swap(p, q);
        const auto& t = o.triangles[other];
        const glm::dvec3 from = m.p[p], d = m.p[q] - from, x = o.p[t[1]] - o.p[t[0]], y = o.p[t[2]] - o.p[t[0]], c = glm::cross(d, y);
        const double det = glm::dot(x, c);
        if (det == 0) return -1;
        const glm::dvec3 s = from - o.p[t[0]], r = glm::cross(s, x);
        const double i = glm::dot(s, c) / det, j = glm::dot(d, r) / det, k = glm::dot(y, r) / det;
        if (!(i >= 0 && j >= 0 && i + j <= 1 && k >= 0 && k <= 1)) return -1;
        bool fresh;
        const Id corners = Net::row * Net::row;
        const int id = web.point((((Id)p * corners + q) * corners * 2 + other) * 2 + which, fresh);
        if (fresh) {
            const glm::dvec2 mine(m.u[p] + (m.u[q] - m.u[p]) * k, m.v[p] + (m.v[q] - m.v[p]) * k), its = parameters(o, t, {1 - i - j, i, j});
            places.push_back({which ? glm::dvec4(its, mine) : glm::dvec4(mine, its)});
        }
        return id;
    };
    std::vector<int> seen(nets[1].triangles.size(), -1);
    size_t close = 0;
    for (int t = 0; t < (int)nets[0].triangles.size(); t++) cellsOf(nets[0], t, [&](int c) {
        for (const int s : inside[c]) {
            if (seen[s] == t) continue;
            seen[s] = t;
            // Both corners at the same side is the usual case
            const auto& [p0, p1, p2] = nets[0].triangles[t];
            const auto& q = nets[1].triangles[s];
            const glm::dvec3 origin = nets[0].p[p0], normal = glm::cross(nets[0].p[p1] - origin, nets[0].p[p2] - origin);
            const double d0 = glm::dot(nets[1].p[q[0]] - origin, normal), d1 = glm::dot(nets[1].p[q[1]] - origin, normal), d2 = glm::dot(nets[1].p[q[2]] - origin, normal);
            if ((d0 > 0 && d1 > 0 && d2 > 0) || (d0 < 0 && d1 < 0 && d2 < 0)) continue;
            int found[6], count = 0;
            for (int e = 0; e < 3; e++) { if (const int id = edge(0, t, e, s); id >= 0) found[count++] = id; if (const int id = edge(1, s, e, t); id >= 0) found[count++] = id; }
            close += count > 2;
            if (count == 2) web.pieces.push_back({found[0], found[1]});
        }
    });
    if (places.empty() || places.size() > 100000 || close * 4 > web.pieces.size() + 40) return {};

    // Newton for the four parameters, with the shortest step
    const size_t count = places.size();
    Points where(count, glm::dvec3(NAN));
    const glm::dvec4 size(nets[0].high - nets[0].low, nets[1].high - nets[1].low);
    const glm::dvec4 low(nets[0].low, nets[1].low), high = low + size;
    std::vector<glm::dvec4> now(count);
    for (size_t i = 0; i < count; i++) now[i] = places[i].at;
    for (int step = 0; step < 8; step++) {
        Column u[2], v[2];
        for (const glm::dvec4& q : now) for (int s = 0; s < 2; s++) for (int m = 0; m < 5; m++) {
            const int k = 2 * s;
            u[s].push_back(q[k] + (m == 1 ? -1 : m == 2 ? 1 : 0) * 1e-5 * size[k]);
            v[s].push_back(q[k + 1] + (m == 3 ? -1 : m == 4 ? 1 : 0) * 1e-5 * size[k + 1]);
        }
        const Points p[2] = {place(a, u[0], v[0]), place(b, u[1], v[1])};
        for (size_t i = 0; i < count; i++) {
            const glm::dvec3 miss = p[0][i * 5] - p[1][i * 5];
            where[i] = glm::length(miss) <= 1e-6 * range ? (p[0][i * 5] + p[1][i * 5]) * 0.5 : glm::dvec3(NAN);
            glm::dvec3 j[4];                                    // for each parameter, over its whole length
            for (int k = 0; k < 4; k++) { const Points& q = p[k / 2]; const size_t m = i * 5 + 1 + 2 * (k % 2); j[k] = (q[m + 1] - q[m]) / 2e-5 * (k < 2 ? 1.0 : -1.0); }
            glm::dmat3 m(0);
            for (const glm::dvec3& c : j) m += glm::outerProduct(c, c);
            const double det = glm::determinant(m);
            if (!(std::fabs(det) > 0)) continue;
            const glm::dvec3 w = glm::inverse(m) * miss;
            glm::dvec4 next = now[i];
            for (int k = 0; k < 4; k++) next[k] -= glm::clamp(glm::dot(j[k], w), -0.05, 0.05) * size[k];
            if (std::isfinite(next.x + next.y + next.z + next.w)) now[i] = glm::clamp(next, low, high);
        }
    }
    web.clean(where);
    return web.paths(where);
}

} // namespace

std::vector<Path> crossingCurves(const CrossingSurface& a, const CrossingSurface& b, double range) {
    std::vector<Path> paths;
    if (a.shape && b.shape) paths = onNets(a, b, range);
    else if (a.shape || (a.height && !b.shape)) paths = onParameters(a, b, range);
    else if (b.shape || b.height) paths = onParameters(b, a, range);
    else paths = onEquations(a, b, range);
    return clipPaths(paths, glm::dvec3(-range), glm::dvec3(range));
}
