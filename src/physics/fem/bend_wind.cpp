// The wind that pushes the solids: the equations of Navier and Stokes in the plane, for a flow that does not change. Triangles with a velocity
// of second order and a pressure of first order (Taylor and Hood, 1973), solved with the method of Newton.
//
// Fast air has whirls that come and go. What they do in their mean is, about, what a thicker air would do. Until a Reynolds number of 45, where the
// whirls of a cylinder begin, the air is the real one. Then it is as thick as if that number were 20: with it, the forces on five blunt shapes are
// within 20 % of the ones of experiments. So there is always one result, that does not change. It is not for thin wings along the wind.
// See docs/SOLIDS.md
#include "physics/fem/materials.h"
#include "physics/fem/fem_parts.h"

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
#include <Eigen/SparseLU>
#ifdef _MSC_VER
#pragma warning(pop)
#endif

using namespace fem;

namespace {
// Triangles and sides of the solids, in boxes, to know how far a point is from them
struct Outline {
    struct Piece { dvec2 a, b; };
    std::vector<Piece> sides;
    std::vector<std::array<dvec2, 3>> inside;
    dvec2 low{1e300}, high{-1e300};
    double box = 1;
    int cx = 1, cy = 1;
    std::vector<std::vector<int>> nearSides, nearInside;
    int cell(double v, double from, int n) const { return std::clamp((int)std::floor((v - from) / box), 0, n - 1); }
    void ready() {
        box = std::max(high.x - low.x, high.y - low.y) / 48;
        cx = std::max((int)std::ceil((high.x - low.x) / box), 1); cy = std::max((int)std::ceil((high.y - low.y) / box), 1);
        nearSides.resize((size_t)cx * cy); nearInside = nearSides;
        const auto put = [&](std::vector<std::vector<int>>& to, const dvec2& a, const dvec2& b, int id) { for (int j = cell(a.y, low.y, cy); j <= cell(b.y, low.y, cy); j++) for (int i = cell(a.x, low.x, cx); i <= cell(b.x, low.x, cx); i++) to[i + (size_t)cx * j].push_back(id); };
        for (size_t k = 0; k < sides.size(); k++) put(nearSides, glm::min(sides[k].a, sides[k].b), glm::max(sides[k].a, sides[k].b), (int)k);
        for (size_t k = 0; k < inside.size(); k++) { const auto& t = inside[k]; put(nearInside, glm::min(t[0], glm::min(t[1], t[2])), glm::max(t[0], glm::max(t[1], t[2])), (int)k); }
    }
    // Negative inside
    double away(const dvec2& p) const {
        const dvec2 q = glm::clamp(p, low, high);
        if (const double far = glm::length(p - q); far > 2 * box) return far;      // it is not needed exactly
        const int i0 = cell(p.x, low.x, cx), j0 = cell(p.y, low.y, cy);
        double best = 1e300;
        for (int ring = 0; ring < std::max(cx, cy) + 1; ring++) {
            for (int j = std::max(j0 - ring, 0); j <= std::min(j0 + ring, cy - 1); j++) for (int i = std::max(i0 - ring, 0); i <= std::min(i0 + ring, cx - 1); i++) {
                if (std::max(std::abs(i - i0), std::abs(j - j0)) != ring) continue;
                for (const int k : nearSides[i + (size_t)cx * j]) { const dvec2 a = sides[k].a, d = sides[k].b - a; const double t = std::clamp(glm::dot(p - a, d) / std::max(glm::dot(d, d), 1e-300), 0.0, 1.0); best = std::min(best, glm::length(p - a - d * t)); }
            }
            if (best < (ring - 1) * box) break;
        }
        bool in = false;
        if (p == q) for (const int k : nearInside[i0 + (size_t)cx * j0]) {
            const auto& t = inside[k];
            const auto side = [&](const dvec2& a, const dvec2& b) { return (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x); };
            const double u = side(t[0], t[1]), v = side(t[1], t[2]), w = side(t[2], t[0]);
            if ((u >= 0 && v >= 0 && w >= 0) || (u <= 0 && v <= 0 && w <= 0)) { in = true; break; }
        }
        return in ? -best : best;
    }
};
} // namespace

static std::vector<dvec2> placesOf(const Mesh& mesh, const std::vector<dvec2>& moved, double unit) {
    std::vector<dvec2> now(mesh.points.size());
    for (size_t v = 0; v < now.size(); v++) now[v] = mesh.points[v] * unit + (moved.empty() ? dvec2(0) : moved[v]);
    return now;
}

std::shared_ptr<Breeze> breezeOf(const BendProblem& problem, const Mesh& mesh, const std::vector<dvec2>& moved, dvec2 wind, bool water, int detail, const Breeze* before) {
    auto out = std::make_shared<Breeze>();
    const auto now = placesOf(mesh, moved, problem.unit);
    const auto firm = [&](int r) { return r >= 0 && problem.parts[r].solid; };
    const double fast = glm::length(wind);
    if (!(fast > 0)) { out->error = "There is no wind"; return out; }
    const dvec2 along = wind / fast, across(-along.y, along.x);
    auto shape = std::make_shared<Outline>();
    double low = 1e300, high = -1e300;
    for (const auto& t : mesh.triangles) if (firm(t.region)) {
        for (int i = 0; i < 6; i++) { const dvec2 q = now[t.v[i]]; shape->low = glm::min(shape->low, q); shape->high = glm::max(shape->high, q); const double s = glm::dot(q, across); low = std::min(low, s); high = std::max(high, s); }
        for (const auto& q : {std::array{0, 5, 4}, {5, 1, 3}, {4, 3, 2}, {3, 4, 5}}) shape->inside.push_back({now[t.v[q[0]]], now[t.v[q[1]]], now[t.v[q[2]]]});
    }
    if (shape->inside.empty()) { out->error = "There is no solid piece"; return out; }
    for (const auto& s : mesh.borders) if (firm(s.left) != firm(s.right)) { shape->sides.push_back({now[s.side.a], now[s.side.middle]}); shape->sides.push_back({now[s.side.middle], now[s.side.b]}); }
    // All of it in a drawing where the solids measure 2
    const dvec2 center = (shape->low + shape->high) * 0.5;
    const double size = std::max(shape->high.x - shape->low.x, shape->high.y - shape->low.y) / 2, wide = std::max((high - low) / size, 0.05);
    for (auto& s : shape->sides) { s.a = (s.a - center) / size; s.b = (s.b - center) / size; }
    for (auto& t : shape->inside) for (dvec2& q : t) q = (q - center) / size;
    shape->low = (shape->low - center) / size; shape->high = (shape->high - center) / size;
    shape->ready();
    out->center = center; out->size = size; out->density = water ? 998 : 1.204;
    const double real = water ? 1e-6 : 1.516e-5;
    out->reynolds = fast * (high - low) / real;
    // In units of the wind, of that drawing, and of density V^2
    const double above = std::max(out->reynolds - 45, 0.0), few = 20, seen = std::min(out->reynolds, few + (45 - few) * std::exp(-above / 200));
    const double thick = wide / seen;
    out->friction = real / (fast * size);
    MeshRequest request;
    request.regions.push_back({{[shape](const double* x, const double* y, int n, double* v) { for (int i = 0; i < n; i++) v[i] = shape->away({x[i], y[i]}); }}});
    request.space = 40 * std::max(wide, 1.0);
    request.most = 3;
    const double least = std::array<double, 3>{0.14, 0.09, 0.05}[detail] * std::min(wide, 1.0);
    request.sides = {0, 0};
    Mesher mesher(request);
    if (!mesher.error().empty()) { out->error = mesher.error(); return out; }
    // Smaller triangles next to the solids, and behind them
    for (int pass = 0; pass < 12; pass++) {
        const Mesh& m = mesher.mesh();
        std::vector<char> chosen(m.triangles.size(), 0);
        size_t many = 0;
        for (size_t t = 0; t < m.triangles.size(); t++) if (m.triangles[t].region < 0) {
            const dvec2 a = m.points[m.triangles[t].v[0]], b = m.points[m.triangles[t].v[1]], c = m.points[m.triangles[t].v[2]], p = (a + b + c) / 3.0;
            const double side = std::max({glm::length(a - b), glm::length(b - c), glm::length(c - a)}), far = std::max(shape->away(p), 0.0), behind = glm::dot(p, along), aside = std::fabs(glm::dot(p, across));
            double wanted = least + 0.35 * far;
            if (behind > 0 && behind < 7 * wide && aside < wide) wanted = std::min(wanted, 3 * least + 0.06 * behind);
            if (side > 1.5 * wanted) { chosen[t] = 1; many++; }
        }
        if (!many || m.triangles.size() > 14000) break;
        mesher.refine(chosen);
    }
    auto air = std::make_shared<FemSolution>();
    air->mesh = std::make_shared<Mesh>(mesher.mesh());
    const Mesh& m = *air->mesh;
    // The unknowns: two velocities at each point, and the pressure at the corners
    const int points = (int)m.points.size();
    std::vector<int> speed(points, -2), press(points, -1);
    for (const auto& t : m.triangles) if (t.region < 0) for (int i = 0; i < 6; i++) speed[t.v[i]] = 0;
    std::vector<dvec2> u(points, dvec2(0));
    for (const auto& b : m.borders) if ((b.left < 0) != (b.right < 0)) for (const int v : {b.side.a, b.side.b, b.side.middle}) speed[v] = -1;
    for (const auto& r : m.rim) for (const int v : {r.a, r.b, r.middle}) if (glm::dot(m.points[v] - m.center, along) < 0.3 * m.radius) { speed[v] = -1; u[v] = along; }       // where it arrives
    int n = 0;
    for (int v = 0; v < points; v++) if (speed[v] == 0) { speed[v] = n; n += 2; }
    for (const auto& t : m.triangles) if (t.region < 0) for (int i = 0; i < 3; i++) if (press[t.v[i]] < 0) press[t.v[i]] = n++;
    std::vector<double> p(points, 0);
    if (before && before->air) {                 // from the flow around another shape
        for (int v = 0; v < points; v++) if (speed[v] >= 0) { Complex w; FemSolution::Field g{0, 0}; int r = -1; if (before->air->at((m.points[v] * size + center - before->center) / before->size, w, g, r) && r < 0) u[v] = {w.real(), w.imag()}; else u[v] = along; }
    } else for (int v = 0; v < points; v++) if (speed[v] >= 0) u[v] = along * std::min(shape->away(m.points[v]), 1.0);
    std::vector<int> airy;
    for (size_t t = 0; t < m.triangles.size(); t++) if (m.triangles[t].region < 0) airy.push_back((int)t);
    std::vector<Spot> spots(airy.size() * 7);
    parallelFor((int)(airy.size() + 255) / 256, [&](int block) { for (size_t e = block * 256; e < std::min(airy.size(), (size_t)(block + 1) * 256); e++) {
        dvec2 c[6];
        for (int i = 0; i < 6; i++) c[i] = m.points[m.triangles[airy[e]].v[i]];
        for (int k = 0; k < 7; k++) spots[e * 7 + k] = spot(c, QUAD[k][0], QUAD[k][1], QUAD[k][2]);
    } });
    Eigen::SparseLU<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>> direct;
    Eigen::SparseMatrix<double> matrix(n, n);
    std::vector<Eigen::Triplet<double>> all;
    double last = 1;
    out->settled = false;
    for (int round = 0; round < 25; round++) {
        Background::spend(5000);
        // First only the air that arrives is the known one (Picard), and near the result also the one that is moved (Newton)
        const bool newton = last < 0.1;
        std::vector<std::array<double, 15 * 15>> k(airy.size());
        std::vector<std::array<double, 15>> f(airy.size());
        parallelFor((int)(airy.size() + 127) / 128, [&](int block) { for (size_t e = block * 128; e < std::min(airy.size(), (size_t)(block + 1) * 128); e++) {
            const int* v = m.triangles[airy[e]].v;
            auto& K = k[e]; auto& F = f[e];
            K.fill(0); F.fill(0);
            for (int q = 0; q < 7; q++) {
                const Spot& s = spots[e * 7 + q];
                const double N[3] = {QUAD[q][0], QUAD[q][1], 1 - QUAD[q][0] - QUAD[q][1]};
                dvec2 w(0), dx(0), dy(0);
                for (int i = 0; i < 6; i++) { w += s.n[i] * u[v[i]]; dx += s.g[i].x * u[v[i]]; dy += s.g[i].y * u[v[i]]; }
                const dvec2 carried = w.x * dx + w.y * dy;
                for (int i = 0; i < 6; i++) {
                    for (int j = 0; j < 6; j++) {
                        const double a = s.w * (thick * glm::dot(s.g[i], s.g[j]) + s.n[i] * glm::dot(w, s.g[j]));
                        K[(2 * i) * 15 + 2 * j] += a; K[(2 * i + 1) * 15 + 2 * j + 1] += a;
                        if (newton) { const double b = s.w * s.n[i] * s.n[j]; K[(2 * i) * 15 + 2 * j] += b * dx.x; K[(2 * i) * 15 + 2 * j + 1] += b * dy.x; K[(2 * i + 1) * 15 + 2 * j] += b * dx.y; K[(2 * i + 1) * 15 + 2 * j + 1] += b * dy.y; }
                    }
                    if (newton) { F[2 * i] += s.w * s.n[i] * carried.x; F[2 * i + 1] += s.w * s.n[i] * carried.y; }
                    for (int j = 0; j < 3; j++) for (int c = 0; c < 2; c++) { const double b = -s.w * s.g[i][c] * N[j]; K[(2 * i + c) * 15 + 12 + j] += b; K[(12 + j) * 15 + 2 * i + c] += b; }
                }
            }
        } });
        all.clear();
        Eigen::VectorXd right = Eigen::VectorXd::Zero(n);
        for (size_t e = 0; e < airy.size(); e++) {
            const int* v = m.triangles[airy[e]].v;
            int at[15]; double given[15] = {};
            for (int i = 0; i < 6; i++) { at[2 * i] = speed[v[i]] < 0 ? -1 : speed[v[i]]; at[2 * i + 1] = speed[v[i]] < 0 ? -1 : speed[v[i]] + 1; given[2 * i] = u[v[i]].x; given[2 * i + 1] = u[v[i]].y; }
            for (int i = 0; i < 3; i++) at[12 + i] = press[v[i]];
            for (int i = 0; i < 15; i++) if (at[i] >= 0) {
                right[at[i]] += f[e][i];
                for (int j = 0; j < 15; j++) { const double a = k[e][i * 15 + j]; if (at[j] >= 0) all.emplace_back(at[i], at[j], a); else right[at[i]] -= a * given[j]; }
            }
        }
        matrix.setFromTriplets(all.begin(), all.end());
        if (!round) direct.analyzePattern(matrix);
        direct.factorize(matrix);
        if (direct.info() != Eigen::Success) { out->error = "The air around this shape was not found"; return out; }
        const Eigen::VectorXd x = direct.solve(right);
        double change = 0, whole = 1e-300;
        for (int v = 0; v < points; v++) if (speed[v] >= 0) { const dvec2 next(x[speed[v]], x[speed[v] + 1]), d = next - u[v]; change += glm::dot(d, d); whole += glm::dot(next, next); u[v] = next; }
        for (int v = 0; v < points; v++) if (press[v] >= 0) p[v] = x[press[v]];
        last = std::sqrt(change / whole);
        out->rounds = round + 1;
        if (!std::isfinite(last)) { out->error = "The air around this shape was not found"; return out; }
        if (last < 1e-5) { out->settled = true; break; }
    }
    // For whoever asks: the velocity, the pressure and how fast the air turns
    air->value.resize(points);
    for (int v = 0; v < points; v++) air->value[v] = {u[v].x, u[v].y};
    air->field.assign(points + 1, {0, 0});
    std::vector<double> turns(points, 0), weight(points, 0), pressure(points, 0);
    for (const int t : airy) {
        const int* v = m.triangles[t].v;
        dvec2 c[6];
        for (int i = 0; i < 6; i++) c[i] = m.points[v[i]];
        for (int i = 0; i < 6; i++) {
            const Spot s = spot(c, NODES[i][0], NODES[i][1], 1);
            double r = 0;
            for (int j = 0; j < 6; j++) r += s.g[j].x * u[v[j]].y - s.g[j].y * u[v[j]].x;
            turns[v[i]] += r; weight[v[i]]++;
        }
        for (int i = 0; i < 3; i++) pressure[v[i]] = p[v[i]];
        pressure[v[3]] = (p[v[1]] + p[v[2]]) / 2; pressure[v[4]] = (p[v[0]] + p[v[2]]) / 2; pressure[v[5]] = (p[v[0]] + p[v[1]]) / 2;
    }
    for (int v = 0; v < points; v++) air->field[v + 1] = {pressure[v], turns[v] / std::max(weight[v], 1.0)};
    air->smooth.assign(m.triangles.size() * 6, 0);
    for (const int t : airy) for (int i = 0; i < 6; i++) air->smooth[(size_t)t * 6 + i] = m.triangles[t].v[i] + 1;
    air->parts.resize(1); air->problem.parts.resize(1);
    locate(*air);
    out->air = air; out->fast = fast; out->least = least;
    out->paths(along, problem.unit);
    return out;
}

bool Breeze::at(const dvec2& place, dvec2& speed, double& pressure, double& turns) const {
    Complex v; FemSolution::Field g{0, 0}; int region = -1;
    if (!air || !air->at((place - center) / size, v, g, region) || region >= 0) return false;
    speed = fast * dvec2(v.real(), v.imag()); pressure = density * fast * fast * g.x.real(); turns = fast / size * g.y.real();
    return true;
}

// The lines that the air follows, for the drawing
void Breeze::paths(const dvec2& along, double unit) {
    const dvec2 across(-along.y, along.x);
    const double step = 0.03 * size;
    for (int n = -16; n <= 16; n++) {
        dvec2 p = center + size * (-3.0 * along + (n * 0.16) * across), v, w;
        std::vector<glm::vec2> line = {glm::vec2(p / unit)};
        double pressure, turns;
        for (int k = 0; k < 400; k++) {
            if (!at(p, v, pressure, turns) || glm::length(v) < 0.01 * fast) break;
            if (!at(p + v * (0.5 * step / glm::length(v)), w, pressure, turns) || glm::length(w) < 0.01 * fast) break;
            p += w * (step / glm::length(w));
            if (k % 2) line.push_back(glm::vec2(p / unit));
        }
        if (line.size() > 2) lines.push_back(std::move(line));
    }
}

void Breeze::on(const BendProblem& given, const Mesh& mesh, const std::vector<dvec2>& moved, std::vector<dvec2>& push, std::vector<dvec2>& parts) const {
    const auto now = placesOf(mesh, moved, given.unit);
    push.assign(mesh.points.size(), dvec2(0)); parts.assign(given.parts.size(), dvec2(0));
    const auto firm = [&](int r) { return r >= 0 && given.parts[r].solid; };
    for (const auto& s : mesh.borders) {
        if (firm(s.left) == firm(s.right)) continue;
        const int v[3] = {s.side.a, s.side.b, s.side.middle};
        for (const auto& [t, w] : {std::pair(-std::sqrt(0.6), 5 / 9.0), {0.0, 8 / 9.0}, {std::sqrt(0.6), 5 / 9.0}}) {
            const double shape[3] = {t * (t - 1) / 2, t * (t + 1) / 2, 1 - t * t}, d[3] = {t - 0.5, t + 0.5, -2 * t};
            dvec2 place(0), along(0);
            for (int i = 0; i < 3; i++) { place += now[v[i]] * shape[i]; along += now[v[i]] * d[i]; }
            // From a to b, the left side is (-y, x)
            const dvec2 inside = firm(s.left) ? dvec2(-along.y, along.x) : dvec2(along.y, -along.x), out = -inside / std::max(glm::length(inside), 1e-300);
            dvec2 speed(0); double pressure = 0, turns = 0;
            for (double far = 0.02; far < 2; far *= 2) if (at(place + out * (far * least * size), speed, pressure, turns)) break;
            // The friction of the real air. Next to a wall it is its viscosity by how fast it turns
            const dvec2 rub = density * friction * fast * size * turns * dvec2(-out.y, out.x) * glm::length(inside);
            const dvec2 force = (inside * pressure + rub) * (w * given.depth);
            parts[firm(s.left) ? s.left : s.right] += force;
            for (int i = 0; i < 3; i++) push[v[i]] += shape[i] * force;
        }
    }
}
