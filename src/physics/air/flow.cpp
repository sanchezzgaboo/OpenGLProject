// Air that moves and heat: finite volumes on bricks, see flow.h and docs/FLOW.md
#include "physics/air/flow.h"
#include "physics/air/radiation.h"
#include "physics/solid/solid_matrix.h"

#include <algorithm>
#include <cmath>

using glm::dvec3;

namespace {
enum Kind : char { Air, Solid, Border };         // Border: outside, and which one is in "edge"

// Seven numbers for each brick: a[2 d] from the one before along d, a[2 d + 1] from the next one. diagonal x - sum(a x) = right
struct Seven {
    int n = 0, stride[3] = {};
    std::vector<double> diagonal, a[6], right;
    void size(int count, const int* s) { n = count; for (int d = 0; d < 3; d++) stride[d] = s[d]; diagonal.assign(n, 1); right.assign(n, 0); for (auto& v : a) v.assign(n, 0); }
    void sweep(std::vector<double>& x, int from, int to, bool back) const {
        const int s = stride[1], t = stride[2];
        const auto one = [&](int q) { x[q] = (right[q] + a[0][q] * x[q - 1] + a[1][q] * x[q + 1] + a[2][q] * x[q - s] + a[3][q] * x[q + s] + a[4][q] * x[q - t] + a[5][q] * x[q + t]) / diagonal[q]; };
        if (back) for (int q = to; q-- > from;) one(q); else for (int q = from; q < to; q++) one(q);
    }
    // Conjugate gradients for any matrix (BiCGSTAB of Van der Vorst), with an incomplete LU
    int solve(std::vector<double>& x, double tolerance, int most) {
        const int s = stride[1], t = stride[2], from = t, to = n - t;
        inverse.assign(n, 1);
        for (int q = from; q < to; q++) {
            const double d = diagonal[q] - a[0][q] * a[1][q - 1] * inverse[q - 1] - a[2][q] * a[3][q - s] * inverse[q - s] - a[4][q] * a[5][q - t] * inverse[q - t];
            inverse[q] = 1 / (d > 1e-3 * diagonal[q] ? d : diagonal[q]);
        }
        const auto times = [&](const std::vector<double>& v, std::vector<double>& out) { for (int q = from; q < to; q++) out[q] = diagonal[q] * v[q] - a[0][q] * v[q - 1] - a[1][q] * v[q + 1] - a[2][q] * v[q - s] - a[3][q] * v[q + s] - a[4][q] * v[q - t] - a[5][q] * v[q + t]; };
        const auto easier = [&](const std::vector<double>& v, std::vector<double>& out) {
            for (int q = from; q < to; q++) out[q] = (v[q] + a[0][q] * out[q - 1] + a[2][q] * out[q - s] + a[4][q] * out[q - t]) * inverse[q];
            for (int q = to; q-- > from;) out[q] += (a[1][q] * out[q + 1] + a[3][q] * out[q + s] + a[5][q] * out[q + t]) * inverse[q];
        };
        const auto dot = [&](const std::vector<double>& u, const std::vector<double>& v) { double sum = 0; for (int q = from; q < to; q++) sum += u[q] * v[q]; return sum; };
        std::vector<double> r(n, 0), r0, p(n, 0), v(n, 0), y(n, 0), z(n, 0), f(n, 0);
        times(x, r);
        for (int q = from; q < to; q++) r[q] = right[q] - r[q];
        r0 = r;
        const double first = dot(r, r);
        double rho = 1, alpha = 1, omega = 1;
        int k = 0;
        for (; k < most && first > 0; k++) {
            const double now = dot(r0, r), beta = now / rho * alpha / omega;
            if (!std::isfinite(beta) || now == 0) break;
            rho = now;
            for (int q = from; q < to; q++) p[q] = r[q] + beta * (p[q] - omega * v[q]);
            easier(p, y); times(y, v);
            alpha = rho / dot(r0, v);
            if (!std::isfinite(alpha)) break;
            for (int q = from; q < to; q++) { r[q] -= alpha * v[q]; x[q] += alpha * y[q]; }
            easier(r, z); times(z, f);
            const double ff = dot(f, f);
            omega = ff > 0 ? dot(f, r) / ff : 0;
            for (int q = from; q < to; q++) { x[q] += omega * z[q]; r[q] -= omega * f[q]; }
            if (omega == 0 || dot(r, r) < tolerance * tolerance * first) { k++; break; }
        }
        return k;
    }
private:
    std::vector<double> inverse;
};

// Law of the wall of D. B. Spalding (1961): y+ from u+, and its slope
const double KAPPA = 0.417, WALL = 8.8;
void wallLaw(double u, double& y, double& slope) {
    const double k = std::min(KAPPA * u, 60.0), e = std::exp(k);
    y = u + (e - 1 - k * (1 + k / 2 * (1 + k / 3 * (1 + k / 4)))) / WALL;
    slope = 1 + KAPPA / WALL * std::max(e - 1 - k * (1 + k / 2 * (1 + k / 3)), 0.0);
}
double wallSpeed(double reynolds) {              // u+ where u+ y+ is this
    if (reynolds < 1e-3) return std::sqrt(std::max(reynolds, 0.0));
    double u = std::min(std::sqrt(reynolds), 8 + 2.2 * std::log1p(reynolds / 100));
    for (int k = 0; k < 30; k++) {
        double y, s; wallLaw(u, y, s);
        const double step = (u * y - reynolds) / (y + u * s);
        u = std::max(u - step, 0.2 * u);
        if (std::fabs(step) < 1e-6 * u) break;
    }
    return u;
}
}

struct FlowSolver::Work {
    FlowProblem f;
    std::vector<double> h[3], gap[3], mid[3];    // size of each brick, with one more at each side, and the distance from the center of the one before
    std::vector<char> kind, edge;                // edge: 2 d + end of the outside
    std::vector<short> body;
    std::vector<char> known[3];                  // the velocity of this face does not change
    std::vector<double> old[3], drag[3], cooler, heat, wide, away, turbulent, wall;       // drag: what the pressure moves each face. wall: viscosity next to a wall
    std::vector<int> cells;                      // the ones of air
    Seven parts[3], warmth;
    SolidMatrix press;
    std::vector<double> excess, push;
    double seconds = 0, sizeU = 0;
    bool hot = false, lifts = false;
    std::unique_ptr<Radiation> rays;
    std::vector<int> seen[3];                    // the surface that is at each face, or -1
    std::vector<double> felt;                    // the temperature that lifts the air
    std::vector<double> lit;                     // watts of the sun in each surface, or empty
    std::vector<double> inner, outer;            // W/K from each surface to the center of its solid, and to the one of its air
    std::vector<int> blows[3];                   // the fan with a pressure of each face, or -1
    std::vector<std::vector<int>> sealed;        // cells of air that nothing joins to the outside: their pressure can be any one
};

FlowSolver::~FlowSolver() { delete w; }

FlowSolver::FlowSolver(const FlowProblem& problem) : w(new Work) {
    w->f = problem;
    FlowProblem& f = w->f;
    if (std::isnan(f.expansion)) f.expansion = 1 / (f.air + 273.15);
    int size[3];
    for (int d = 0; d < 3; d++) {
        s.c[d] = (int)f.lines[d].size() - 1;
        size[d] = s.c[d] + 2;
        for (int i = 0; i < s.c[d]; i++) w->h[d].push_back(f.lines[d][i + 1] - f.lines[d][i]);
        w->h[d].insert(w->h[d].begin(), w->h[d].front()); w->h[d].push_back(w->h[d].back());
        w->gap[d].assign(size[d], 0); w->mid[d].assign(size[d], 0);
        for (int i = 1; i < size[d]; i++) w->gap[d][i] = (w->h[d][i - 1] + w->h[d][i]) / 2;
        w->mid[d][0] = f.lines[d][0] - w->h[d][0] / 2;
        for (int i = 1; i < size[d]; i++) w->mid[d][i] = w->mid[d][i - 1] + w->gap[d][i];
    }
    s.stride[0] = 1; s.stride[1] = size[0]; s.stride[2] = size[0] * size[1];
    s.n = size[0] * size[1] * size[2];
    const int n = s.n;
    w->kind.assign(n, Border); w->edge.assign(n, 0); w->body.assign(n, -1);
    s.p.assign(n, 0); s.t.assign(n, f.air); s.swirl.assign(n, 1);
    w->turbulent.assign(n, f.viscosity); w->wall.assign(n, f.viscosity); w->heat.assign(n, 0); w->wide.assign(n, 0);
    std::vector<double> volume(f.bodies.size(), 0);
    w->hot = false;
    for (int k = 0; k < size[2]; k++) for (int j = 0; j < size[1]; j++) for (int i = 0; i < size[0]; i++) {
        const int q = i + s.stride[1] * j + s.stride[2] * k, at[] = {i, j, k};
        w->wide[q] = w->h[0][i] * w->h[1][j] * w->h[2][k];
        bool in = true;
        for (int d = 0; d < 3; d++) { if (at[d] == 0) { w->edge[q] = (char)(2 * d); in = false; } if (at[d] == size[d] - 1) { w->edge[q] = (char)(2 * d + 1); in = false; } }
        if (!in) continue;
        const int cell = i - 1 + s.c[0] * (j - 1 + s.c[1] * (k - 1)), b = f.body[cell];
        w->body[q] = (short)b;
        w->kind[q] = b < 0 ? Air : Solid;
        if (b < 0) w->cells.push_back(q);
        else { volume[b] += w->wide[q]; s.t[q] = f.bodies[b].fixed ? f.bodies[b].temperature : f.air; }
        if (!f.begins.empty() && std::isfinite(f.begins[cell]) && !(b >= 0 && f.bodies[b].fixed)) { s.t[q] = f.begins[cell]; w->hot = w->hot || s.t[q] != f.air; }
        if (!f.heat.empty()) w->heat[q] = f.heat[cell] * w->wide[q];
    }
    for (int q = 0; q < n; q++) if (const int b = w->body[q]; b >= 0) w->heat[q] += f.bodies[b].watts * w->wide[q] / volume[b];
    for (const double v : w->heat) w->hot = w->hot || v != 0;
    for (const auto& b : f.bodies) w->hot = w->hot || (b.fixed && b.temperature != f.air);
    for (int d = 0; d < 3; d++) for (int e = 0; e < 2; e++) w->hot = w->hot || (f.side[d][e] == FlowProblem::Wall && std::isfinite(f.warm[d][e]) && f.warm[d][e] != f.air);
    const double shines = glm::length(f.sun);
    w->hot = w->hot || shines > 0;
    w->lifts = w->hot && glm::length(f.gravity) > 0;
    // The faces where the velocity is known
    for (int d = 0; d < 3; d++) {
        s.u[d].assign(n + s.stride[2], 0);  w->known[d].assign(n, 1); w->drag[d].assign(n, 0);      // the last ones of u are only read
        w->parts[d].size(n, s.stride);
        for (int q = s.stride[d]; q < n; q++) {
            const int a = q - s.stride[d];
            const char ka = w->kind[a], kb = w->kind[q];
            if (ka == Air && kb == Air) { w->known[d][q] = 0; s.u[d][q] = f.wind[d]; continue; }
            const bool low = ka == Border && w->edge[a] == 2 * d && kb == Air, high = kb == Border && w->edge[q] == 2 * d + 1 && ka == Air;
            if (!low && !high) continue;
            const int side = f.side[d][high];
            const bool enters = high ? f.wind[d] < 0 : f.wind[d] > 0;
            if (side == FlowProblem::Wind && enters) s.u[d][q] = f.wind[d];
            else if (side == FlowProblem::Wind || side == FlowProblem::Open) { w->known[d][q] = 0; s.u[d][q] = f.wind[d]; }
        }
    }
    // A flow in the plane does not have the other direction
    for (const FlowProblem::Fan& v : f.fans) {
        const int c = v.brick, q = s.at(c % s.c[0], c / s.c[0] % s.c[1], c / s.c[0] / s.c[1]);
        if (w->kind[q] != Air || w->kind[q - s.stride[v.axis]] != Air) continue;
        w->known[v.axis][q] = !(v.pressure > 0); s.u[v.axis][q] = v.pressure > 0 ? 0.5 * v.speed : v.speed;
        if (v.pressure > 0) { if (w->blows[v.axis].empty()) w->blows[v.axis].assign(n, -1); w->blows[v.axis][q] = (int)(&v - f.fans.data()); }
    }
    if (w->hot && std::any_of(f.bodies.begin(), f.bodies.end(), [&](const FlowProblem::Body& b) { return b.emits > 0 || shines > 0; })) {
        Radiation::Side sides[3][2];
        for (int d = 0; d < 3; d++) for (int e = 0; e < 2; e++) {
            const bool wall = f.side[d][e] == FlowProblem::Wall;
            sides[d][e].kind = f.side[d][e] == FlowProblem::Mirror || (wall && std::isnan(f.warm[d][e])) ? Radiation::Mirrors : Radiation::Shines;
            sides[d][e].kelvin = 273.15 + (wall && std::isfinite(f.warm[d][e]) ? f.warm[d][e] : f.air);
        }
        std::vector<double> emits;
        for (const auto& b : f.bodies) emits.push_back(b.emits);
        w->rays = std::make_unique<Radiation>(f.lines, f.body, emits, sides);
        if (shines > 0) {
            std::vector<double> takes, clear;
            for (const auto& b : f.bodies) { takes.push_back(b.takes); clear.push_back(b.clear); }
            const double to[] = {f.sun.x / shines, f.sun.y / shines, f.sun.z / shines};
            w->lit = w->rays->sunlight(to, shines, takes, clear);
        }
        for (auto& v : w->seen) v.assign(n, -1);
        w->inner.assign(w->rays->faces.size(), 0); w->outer.assign(w->rays->faces.size(), 0);
        for (size_t i = 0; i < w->rays->faces.size(); i++) {
            Radiation::Face& r = w->rays->faces[i];
            const auto place = [&](int c) { return s.at(c % s.c[0], c / s.c[0] % s.c[1], c / s.c[0] / s.c[1]); };
            r.solid = place(r.solid); r.air = place(r.air);
            w->seen[r.axis][std::max(r.solid, r.air)] = (int)i;
            r.kelvin = s.t[r.solid] + 273.15;
        }
    }
    w->warmth.size(n, s.stride);
    {
        std::vector<char> seen(n, 0);
        for (const int first : w->cells) if (!seen[first]) {
            std::vector<int> all = {first};
            bool open = false;
            seen[first] = 1;
            for (size_t i = 0; i < all.size(); i++) for (int d = 0; d < 3; d++) for (const int way : {-1, 1}) {
                const int q = all[i] + way * s.stride[d], face = way > 0 ? q : all[i];
                if (w->kind[q] == Border) open = open || !w->known[d][face];
                else if (w->kind[q] == Air && !seen[q]) { seen[q] = 1; all.push_back(q); }
            }
            if (!open) w->sealed.push_back(std::move(all));
        }
    }
    // Distance to the nearest wall, for the turbulence: the least of (x - x')^2 along each direction, one after the other
    if (f.model != FlowProblem::Smooth) {
        w->away.assign(n, 1e30);
        for (int q = 0; q < n; q++) if (w->kind[q] == Solid || (w->kind[q] == Border && f.side[w->edge[q] / 2][w->edge[q] % 2] == FlowProblem::Wall)) w->away[q] = 0;
        for (int d = 0; d < 3; d++) {
            const int m = size[d], st = s.stride[d];
            std::vector<double> line(m);
            for (int q = 0; q < n; q++) if (q / st % m == 0) {
                for (int i = 0; i < m; i++) line[i] = w->away[q + i * st];
                for (int i = 0; i < m; i++) {
                    double best = 1e30;
                    for (int k = 0; k < m; k++) if (line[k] < best) best = std::min(best, line[k] + std::pow(k == i ? 0 : std::fabs(w->mid[d][i] - w->mid[d][k]) - w->h[d][k] / 2, 2));
                    w->away[q + i * st] = best;
                }
            }
        }
        for (double& v : w->away) v = std::sqrt(v);
    }
}

void FlowSolver::start(const FlowState& o, const FlowProblem& its) {
    // Between the values of the other bricks. The faces and the centers have other places
    const auto find = [](const std::vector<double>& x, double v, int& i, double& part) { i = (int)(std::upper_bound(x.begin(), x.end(), v) - x.begin()) - 1; i = std::clamp(i, 0, (int)x.size() - 2); part = std::clamp((v - x[i]) / (x[i + 1] - x[i]), 0.0, 1.0); };
    std::vector<double> centers[3], faces[3];
    for (int d = 0; d < 3; d++) {
        faces[d] = its.lines[d];
        const auto& l = its.lines[d];
        centers[d].push_back(l[0] - (l[1] - l[0]) / 2);
        for (size_t i = 0; i + 1 < l.size(); i++) centers[d].push_back((l[i] + l[i + 1]) / 2);
        centers[d].push_back(2 * l.back() - centers[d].back());
    }
    for (int what = 0; what < 5; what++) {       // the three velocities, the pressure and the temperature
        const std::vector<double>& from = what < 3 ? o.u[what] : what == 3 ? o.p : o.t;
        std::vector<double>& to = what < 3 ? s.u[what] : what == 3 ? s.p : s.t;
        std::vector<int> at[3]; std::vector<double> part[3];
        for (int d = 0; d < 3; d++) for (int i = 0; i < s.c[d] + 2; i++) {
            int k; double v;
            double x = d == what ? w->mid[d][i] - w->h[d][i] / 2 : w->mid[d][i];
            if (what == 4) x = std::clamp(x, centers[d][1], centers[d][centers[d].size() - 2]);        // the border has no temperature
            find(d == what ? faces[d] : centers[d], x, k, v);
            at[d].push_back(d == what ? k + 1 : k); part[d].push_back(v);
        }
        for (int q : w->cells) {
            if (what < 3 && w->known[what][q]) continue;
            const int i = q % s.stride[1], j = q / s.stride[1] % (s.c[1] + 2), k = q / s.stride[2];
            double sum = 0;
            for (int e = 0; e < 8; e++) sum += (e & 1 ? part[0][i] : 1 - part[0][i]) * (e & 2 ? part[1][j] : 1 - part[1][j]) * (e & 4 ? part[2][k] : 1 - part[2][k])
                * from[at[0][i] + (e & 1) + o.stride[1] * (at[1][j] + (e >> 1 & 1)) + o.stride[2] * (at[2][k] + (e >> 2))];
            to[q] = sum;
        }
    }
    // The bodies start with the temperature of their nearest brick
    for (int q = 0; q < s.n; q++) if (w->kind[q] == Solid && !w->f.bodies[w->body[q]].fixed) {
        const int i = q % s.stride[1], j = q / s.stride[1] % (s.c[1] + 2), k = q / s.stride[2], place[] = {i, j, k};
        int m[3]; double v;
        for (int d = 0; d < 3; d++) { find(faces[d], w->mid[d][place[d]], m[d], v); }
        s.t[q] = o.t[o.at(m[0], m[1], m[2])];
    }
}

static double sloped(double before, double here, double next, double db, double dn, double to) {      // value at a face, from the side where the air comes
    const double a = (here - before) / db, b = (next - here) / dn;
    if (a * b <= 0) return here;
    const double more = 2 * a * b / (a + b) * to;                       // with bricks of different sizes it could be beyond the next one
    return here + (std::fabs(more) < std::fabs(next - here) ? more : next - here);
}

// What the air of a face has, more than the brick where it comes from. x: what moves with the air
double FlowSolver::later(const std::vector<double> (&u)[3], const std::vector<double>& x, int e, int up, int q, int at, double flow) const {
    const Work& m = *w;
    const int way = up ? 1 : -1, o = q + way * s.stride[e], first = flow > 0 ? q : o, second = flow > 0 ? o : q, third = 2 * first - second;
    if (m.kind[third] != Air || flow == 0) return 0;
    const int f0 = at + (flow > 0 ? 0 : way), f1 = at + (flow > 0 ? way : 0), f2 = 2 * f0 - f1;
    const double more = sloped(x[third], x[first], x[second], std::fabs(m.mid[e][f0] - m.mid[e][f2]), std::fabs(m.mid[e][f1] - m.mid[e][f0]), m.h[e][f0] / 2) - x[first];
    // Never more than what the air that enters behind that brick brings, or it would become colder than all the ones around it
    const double leaves = u[e][up ? o : q], comes = u[e][second > first ? first : first + s.stride[e]];
    const double most = std::clamp(comes / leaves, 0.0, 1.0) * std::fabs(x[first] - x[third]);
    return std::clamp(more, -most, most);
}

// The temperature of each surface, and what it gives and receives as light
void FlowSolver::surfaces() {
    Work& m = *w;
    if (!m.rays) return;
    const FlowProblem& f = m.f;
    auto& faces = m.rays->faces;
    parallelFor(((int)faces.size() + 1023) / 1024, [&](int block) { for (size_t i = (size_t)block * 1024; i < std::min(faces.size(), (size_t)(block + 1) * 1024); i++) {
        Radiation::Face& r = faces[i];
        const FlowProblem::Body& own = f.bodies[m.body[r.solid]];
        const auto half = [&](int q) { return m.h[r.axis][r.axis == 0 ? q % s.stride[1] : r.axis == 1 ? q / s.stride[1] % (s.c[1] + 2) : q / s.stride[2]] / 2; };
        m.inner[i] = r.area * own.conduction / half(r.solid);
        m.outer[i] = r.area * (f.conduction + f.capacity * (m.wall[r.air] - f.viscosity) / 0.9) / half(r.air);
        if (own.fixed) { r.kelvin = own.temperature + 273.15; continue; }
        const double all = m.inner[i] + m.outer[i] + r.conducts;
        r.kelvin = std::max((m.inner[i] * s.t[r.solid] + m.outer[i] * s.t[r.air] + r.conducts * (r.sees - 273.15) + (m.lit.empty() ? 0 : m.lit[i])) / all + 273.15, 1.0);
    } });
    m.rays->exchange();
}

void FlowSolver::round() {
    Work& m = *w;
    const FlowProblem& f = m.f;
    const int n = s.n;
    const double relax = m.seconds > 0 ? 0.95 : m.lifts ? glm::length(f.wind) > 0 || !f.fans.empty() ? 0.7 : 0.5 : 0.8;      // the weight and the heat follow each other more slowly
    const int size[] = {s.c[0] + 2, s.c[1] + 2, s.c[2] + 2};
    const bool flat = s.c[2] == 1 && f.side[2][0] == FlowProblem::Mirror && f.side[2][1] == FlowProblem::Mirror;
    // Viscosity of the small swirls, that the bricks do not see
    if (f.model != FlowProblem::Smooth) parallelFor(((int)m.cells.size() + 4095) / 4096, [&](int block) {
        for (size_t e = (size_t)block * 4096; e < std::min(m.cells.size(), (size_t)(block + 1) * 4096); e++) {
            const int q = m.cells[e];
            double v2 = 0;
            for (int d = 0; d < 3; d++) { const double v = (s.u[d][q] + s.u[d][q + s.stride[d]]) / 2; v2 += v * v; }
            const double v = std::sqrt(v2), l = m.away[q];
            double now = f.viscosity, near = f.viscosity;
            if (f.model == FlowProblem::Rooms) now = near = f.viscosity + 0.03874 * v * l;
            else { double y, slope; const double u = wallSpeed(v * l / f.viscosity); wallLaw(u, y, slope); now = f.viscosity * slope; near = f.viscosity * (u > 0 ? y / u : 1); }
            m.turbulent[q] = 0.5 * (m.turbulent[q] + now); m.wall[q] = 0.5 * (m.wall[q] + near);
            s.swirl[q] = (float)(m.turbulent[q] / f.viscosity);
        }
    });
    const std::vector<double> before[3] = {s.u[0], s.u[1], s.u[2]};
    const std::vector<double> cold = s.t;
    // What lifts the air follows its temperature more slowly when nothing else moves it. The temperature itself does not wait, or a room with good walls would need thousands of rounds
    const bool slow = m.lifts && !(m.seconds > 0) && !(glm::length(f.wind) > 0) && f.fans.empty();
    if (slow && m.felt.size() == cold.size()) for (int q = 0; q < n; q++) m.felt[q] += 0.4 * (cold[q] - m.felt[q]);
    else if (slow) m.felt = cold;
    const std::vector<double>& felt = slow ? m.felt : cold;
    const auto borderOf = [&](int q) { return f.side[m.edge[q] / 2][m.edge[q] % 2]; };

    // The three parts of the velocity, and the heat
    parallelFor(4, [&](int d) {
        if (d == 2 && flat) return;
        if (d == 3) {
            if (!m.hot) return;
            surfaces();
            Seven& a = m.warmth;
            for (int k = 1; k <= s.c[2]; k++) for (int j = 1; j <= s.c[1]; j++) for (int i = 1; i <= s.c[0]; i++) {
                const int q = i + s.stride[1] * j + s.stride[2] * k, at[] = {i, j, k};
                const bool air = m.kind[q] == Air;
                const FlowProblem::Body* own = air ? nullptr : &f.bodies[m.body[q]];
                if (own && own->fixed) { a.diagonal[q] = 1; a.right[q] = own->temperature; for (auto& v : a.a) v[q] = 0; continue; }
                const double here = air ? f.conduction + f.capacity * (m.turbulent[q] - f.viscosity) / 0.9 : own->conduction, hereWall = air ? f.conduction + f.capacity * (m.wall[q] - f.viscosity) / 0.9 : here;
                double sum = 0, right = m.heat[q];
                for (int e = 0; e < 3; e++) for (int up = 0; up < 2; up++) {
                    const int o = q + (up ? s.stride[e] : -s.stride[e]);
                    const double area = m.wide[q] / m.h[e][at[e]], mine = m.h[e][at[e]] / 2, other = m.h[e][at[e] + (up ? 1 : -1)] / 2;
                    double& c = a.a[2 * e + up][q];
                    c = 0;
                    const double flow = (up ? 1 : -1) * before[e][up ? o : q] * area * f.capacity;        // that leaves
                    if (m.kind[o] == Border) {
                        const int side = borderOf(o);
                        if (side == FlowProblem::Wall && std::isfinite(f.warm[e][up])) { const double g = area * hereWall / mine; sum += g; right += g * f.warm[e][up]; }
                        else if (side == FlowProblem::Wind || side == FlowProblem::Open) { const double g = std::max(-flow, 0.0) + (side == FlowProblem::Wind && flow < 0 ? area * here / mine : 0); sum += g; right += g * f.air; }
                        continue;
                    }
                    const bool airy = m.kind[o] == Air;
                    const double there = airy ? f.conduction + f.capacity * ((air ? m.turbulent[o] : m.wall[o]) - f.viscosity) / 0.9 : f.bodies[m.body[o]].conduction;
                    c = area / (mine / (airy ? here : hereWall) + (!airy && f.bodies[m.body[o]].fixed ? 0 : other / there));
                    if (m.rays && air != airy) if (const int r = m.seen[e][up ? o : q]; r >= 0 && !f.bodies[m.body[air ? o : q]].fixed) {
                        // The surface has its own temperature: what arrives from the solid leaves with the air and with the light
                        const double in = m.inner[r], out = m.outer[r], light = m.rays->faces[r].conducts, both = in + out + light, g = (air ? out : in) * light / both;
                        c = in * out / both;
                        sum += g; right += g * (m.rays->faces[r].sees - 273.15);
                        if (!m.lit.empty()) right += (air ? out : in) / both * m.lit[r];
                    }
                    if (air && airy) {
                        c += std::max(-flow, 0.0);
                        // The part of second order, with the last temperatures
                        right -= flow * later(before, cold, e, up, q, at[e], flow);
                    }
                    sum += c;
                }
                if (m.seconds > 0) { const double keeps = (air ? f.capacity : own->capacity) * m.wide[q] / m.seconds; sum += keeps; right += keeps * m.cooler[q]; }
                if (!(sum > 0)) { a.diagonal[q] = 1; a.right[q] = cold[q]; continue; }
                a.diagonal[q] = sum; a.right[q] = right;
            }
            a.solve(s.t, m.seconds > 0 ? 1e-3 : 1e-2, 60);
            return;
        }
        Seven& a = m.parts[d];
        const int along = s.stride[d];
        const std::vector<double>& u = before[d];
        for (int k = 1; k < size[2]; k++) for (int j = 1; j < size[1]; j++) for (int i = 1; i < size[0]; i++) {
            const int q = i + s.stride[1] * j + s.stride[2] * k, at[] = {i, j, k};
            if (m.known[d][q]) { a.diagonal[q] = 1; a.right[q] = u[q]; for (auto& v : a.a) v[q] = 0; m.drag[d][q] = 0; continue; }
            const int cells[] = {q - along, q};
            const double half[] = {m.h[d][at[d] - 1] / 2, m.h[d][at[d]] / 2}, area = m.wide[q] / m.h[d][at[d]], volume = area * (half[0] + half[1]);
            double sum = 0, right = 0, joined = 0;
            for (int e = 0; e < 3; e++) for (int up = 0; up < 2; up++) {
                double& c = a.a[2 * e + up][q];
                c = 0;
                double flow = 0;
                const int way = up ? 1 : -1, o = q + way * s.stride[e];
                if (e == d) {                     // through the middle of one of the two bricks
                    const int cell = cells[up];
                    if (m.kind[cell] == Border) { const double out = way * u[q] * area; if (out < 0) { sum -= out; right -= out * u[q]; } continue; }      // what enters has the same velocity
                    flow = way * (u[q] + u[o]) / 2 * area;
                    c = m.turbulent[cell] * area / (2 * half[up]) + std::max(-flow, 0.0);
                } else for (int b = 0; b < 2; b++) {
                    const int cell = cells[b], next = cell + way * s.stride[e];
                    if (m.kind[cell] == Border) continue;
                    const double face = half[b] * area / m.h[e][at[e]];                  // half of the side of this brick
                    const double mine = m.h[e][at[e]] / 2;
                    const double out = way * before[e][up ? next : cell] * face;
                    if (m.kind[next] == Air) {
                        const double nu = 2 / (1 / m.turbulent[cell] + 1 / m.turbulent[next]);
                        c += nu * face / (mine + m.h[e][at[e] + way] / 2);
                        flow += out;
                        continue;
                    }
                    double speed = 0;
                    if (m.kind[next] == Border) {
                        const int side = borderOf(next);
                        if (side == FlowProblem::Mirror) continue;
                        if (side == FlowProblem::Open || side == FlowProblem::Wind) {
                            if (side == FlowProblem::Wind && f.wind[e] * way < 0) { const double g = m.turbulent[cell] * face / mine; sum += g; right += g * f.wind[d]; }
                            if (out < 0) { sum -= out; right -= out * f.wind[d]; }
                            continue;
                        }
                        speed = f.slides[e][up][d];
                    }
                    const double g = m.wall[cell] * face / mine;
                    sum += g; right += g * speed;
                }
                if (e != d) c += std::max(-flow, 0.0);
                sum += c; joined += c;
                if (flow == 0 || c == 0) continue;
                const int first = flow > 0 ? q : o, second = flow > 0 ? o : q, third = 2 * first - second;
                if (third < 0 || third >= n) continue;
                const int p0 = at[e] + (flow > 0 ? 0 : way), p1 = at[e] + (flow > 0 ? way : 0), p2 = 2 * p0 - p1;
                if (p2 < (e == d ? 1 : 0) || p2 >= size[e]) continue;
                // Faces that are in a wall do not say how the air changes along other directions
                if (e != d && (m.kind[third] != Air || m.kind[third - along] != Air)) continue;
                double x0, x1, x2, to;
                if (e == d) { const auto face = [&](int v) { return m.mid[d][v] - m.h[d][v] / 2; }; x0 = face(p0); x1 = face(p1); x2 = face(p2); to = std::fabs(x1 - x0) / 2; }
                else { x0 = m.mid[e][p0]; x1 = m.mid[e][p1]; x2 = m.mid[e][p2]; to = m.h[e][p0] / 2; }
                right -= flow * (sloped(u[third], u[first], u[second], std::fabs(x0 - x2), std::fabs(x1 - x0), to) - u[first]);
            }
            if (m.lifts) {
                const double warm = m.kind[cells[0]] == Border ? felt[q] : m.kind[q] == Border ? felt[cells[0]] : (felt[cells[0]] * half[0] + felt[q] * half[1]) / (half[0] + half[1]);
                right -= f.gravity[d] * f.expansion * (warm - f.air) * volume;
            }
            if (m.seconds > 0) { sum += volume / m.seconds; right += volume / m.seconds * m.old[d][q]; }
            if (!m.blows[d].empty() && m.blows[d][q] >= 0) {
                // The curve of a fan is of its static pressure, and it also gives to the air the pressure of its velocity
                const FlowProblem::Fan& v = f.fans[m.blows[d][q]];
                const double way = v.speed < 0 ? -1 : 1, most = std::fabs(v.speed), now = std::clamp(way * u[q], 0.0, most);
                sum += v.pressure / most / f.density * area; right += way * (v.pressure / f.density + 0.5 * now * now) * area;
            }
            // Outside, the air is still: what enters gave pressure to take its velocity
            const auto pressure = [&](int cell) { if (m.kind[cell] != Border) return s.p[cell]; const bool enters = (cell == q ? u[q] < 0 : u[q] > 0); return enters && borderOf(cell) == FlowProblem::Open ? -0.5 * f.density * u[q] * u[q] : 0.0; };
            sum = std::max(sum, 1e-30);
            right += (pressure(cells[0]) - pressure(q)) / f.density * area + sum * (1 / relax - 1) * u[q];
            sum /= relax;
            a.diagonal[q] = sum; a.right[q] = right;
            m.drag[d][q] = area / std::max(sum - joined, 0.02 * sum) / f.density;
        }
        for (int e = 0; e < 3; e++) { a.sweep(s.u[d], s.stride[2], n, false); a.sweep(s.u[d], s.stride[2], n, true); }
    });

    // The pressure that leaves no extra air in any brick
    SolidMatrix& p = m.press;
    p.n = n;
    p.diagonal.assign(n, 1);
    for (int d = 0; d < 3; d++) { p.stride[d] = s.stride[d]; p.side[d].assign(n, 0); }
    m.excess.assign(n, 0); m.push.assign(n, 0);
    for (const int q : m.cells) p.diagonal[q] = 0;
    double through = 0, lost = 0;
    for (int d = 0; d < 3; d++) {
        const int along = s.stride[d];
        for (int q = along; q < n; q++) {
            const int o = q - along;
            const bool a = m.kind[o] == Air, b = m.kind[q] == Air;
            if (!a && !b) continue;
            const int i = q / along % size[d];
            const double area = m.wide[q] / m.h[d][i], flow = s.u[d][q] * area, g = m.drag[d][q] * area;
            if (b) { m.excess[q] += flow; through += std::fabs(flow) / 2; }
            if (a) { m.excess[o] -= flow; }
            if (!(g > 0) || m.known[d][q]) continue;
            if (b) p.diagonal[q] += g;
            if (a) p.diagonal[o] += g;
            if (a && b) p.side[d][o] = g;
        }
    }
    for (const int q : m.cells) { lost += std::fabs(m.excess[q]); if (!(p.diagonal[q] > 0)) p.diagonal[q] = 1; }
    for (const auto& room : m.sealed) { double all = 0; for (const int q : room) all += m.excess[q]; for (const int q : room) m.excess[q] -= all / room.size(); }
    s.leak = through > 0 ? lost / through : 0;
    p.prepare();
    s.steps += p.gradients(m.excess, m.push, m.seconds > 0 ? 0.01 : 0.05, 250);
    double move = 0, size2 = 0;
    for (int d = 0; d < 3; d++) for (int q = s.stride[d]; q < n; q++) if (!m.known[d][q]) {
        const int o = q - s.stride[d];
        s.u[d][q] += m.drag[d][q] * ((m.kind[o] == Air ? m.push[o] : 0) - (m.kind[q] == Air ? m.push[q] : 0));
        const double v = s.u[d][q] - before[d][q], volume = m.wide[q];
        move += v * v * volume; size2 += s.u[d][q] * s.u[d][q] * volume;
    }
    for (const int q : m.cells) s.p[q] += m.push[q];
    for (const auto& room : m.sealed) { double base = 0; for (const int q : room) base += s.p[q]; for (const int q : room) s.p[q] -= base / room.size(); }
    s.moved = size2 > 0 ? std::sqrt(move / size2) : 0;
    double most = 0, change = 0;
    if (m.hot) for (int q = 0; q < n; q++) if (m.kind[q] != Border) { most = std::max(most, std::fabs(s.t[q] - f.air)); change = std::max(change, std::fabs(s.t[q] - cold[q])); }
    s.warmed = most > 0 ? change / most : 0;
    s.rounds++;
    if (!std::isfinite(size2)) s.error = "The flow could not be calculated";
}

bool FlowSolver::still(double tolerance) const { return s.moved < tolerance && s.warmed < 5 * tolerance && s.leak < 20 * tolerance; }

void FlowSolver::advance(double seconds, int rounds) {
    for (int d = 0; d < 3; d++) w->old[d] = s.u[d];
    w->cooler = s.t; w->seconds = seconds;
    for (int k = 0; k < rounds && s.error.empty(); k++) round();
    w->seconds = 0;
    s.time += seconds;
}

void FlowSolver::results() {
    const Work& m = *w;
    const FlowProblem& f = m.f;
    s.bodies.assign(f.bodies.size(), {});
    surfaces();
    s.fans.clear();
    std::vector<double> face;
    for (const FlowProblem::Fan& v : f.fans) {
        const int c = v.brick, q = s.at(c % s.c[0], c / s.c[0] % s.c[1], c / s.c[0] / s.c[1]), o = q - s.stride[v.axis], i = v.axis == 0 ? c % s.c[0] : v.axis == 1 ? c / s.c[0] % s.c[1] : c / s.c[0] / s.c[1];
        if (m.kind[q] != Air || m.kind[o] != Air) continue;
        if ((int)s.fans.size() <= v.group) { s.fans.resize(v.group + 1); face.resize(v.group + 1, 0); }
        const double area = m.wide[q] / m.h[v.axis][i + 1], way = v.speed < 0 ? -1 : 1, u = way * s.u[v.axis][q];
        s.fans[v.group].flow += u * area; face[v.group] += area;
        s.fans[v.group].pressure += area * (v.pressure > 0 ? v.pressure * (1 - u / std::fabs(v.speed)) : way * (s.p[q] - s.p[o]) - 0.5 * f.density * u * u);
    }
    for (size_t i = 0; i < face.size(); i++) if (face[i] > 0) s.fans[i].pressure /= face[i];
    std::vector<double> volume(f.bodies.size(), 0);
    s.fastest = 0;
    const int size[] = {s.c[0] + 2, s.c[1] + 2, s.c[2] + 2};
    for (int q = 0; q < s.n; q++) {
        if (m.kind[q] == Air) { double v2 = 0; for (int d = 0; d < 3; d++) v2 += std::pow((s.u[d][q] + s.u[d][q + s.stride[d]]) / 2, 2); s.fastest = std::max(s.fastest, std::sqrt(v2)); continue; }
        if (m.kind[q] != Solid) continue;
        const int at[] = {q % size[0], q / s.stride[1] % size[1], q / s.stride[2]};
        FlowState::Body& b = s.bodies[m.body[q]];
        const FlowProblem::Body& own = f.bodies[m.body[q]];
        b.warm += s.t[q] * m.wide[q]; volume[m.body[q]] += m.wide[q]; b.hottest = std::max(b.hottest, s.t[q]);
        for (int e = 0; e < 3; e++) for (const int way : {-1, 1}) {
            const int o = q + way * s.stride[e];
            if (m.kind[o] != Air) continue;
            const double area = m.wide[q] / m.h[e][at[e]], mine = m.h[e][at[e]] / 2, other = m.h[e][at[e] + way] / 2;
            dvec3 place(m.mid[0][at[0]], m.mid[1][at[1]], m.mid[2][at[2]]), push(0), drag(0);
            place[e] += way * mine;
            push[e] = -way * s.p[o] * area;
            for (int d = 0; d < 3; d++) if (d != e) drag[d] = f.density * m.wall[o] * (s.u[d][o] + s.u[d][o + s.stride[d]]) / 2 / other * area;
            b.push += push; b.drag += drag; b.torque += glm::cross(place, push + drag);
            const double k = f.conduction + f.capacity * (m.wall[o] - f.viscosity) / 0.9;
            const int r = m.rays ? m.seen[e][std::max(q, o)] : -1;
            if (r >= 0) { b.gives += area * (m.rays->faces[r].kelvin - 273.15 - s.t[o]) * k / other; b.radiates += m.rays->watts(m.rays->faces[r]); if (!m.lit.empty()) b.sun += m.lit[r]; }
            else b.gives += area * (s.t[q] - s.t[o]) / (other / k + (own.fixed ? 0 : mine / own.conduction));
        }
    }
    for (size_t i = 0; i < volume.size(); i++) if (volume[i] > 0) s.bodies[i].warm /= volume[i];
}

// Each second makes the air one second older, and the age moves and mixes as the heat does (Sandberg, 1981)
void FlowSolver::ages(const std::vector<char>& inside) {
    const Work& m = *w;
    const FlowProblem& f = m.f;
    Seven a;
    a.size(s.n, s.stride);
    s.age.assign(s.n, 0);
    if (!s.rounds) return;
    // The little air that is lost in each brick does not matter outside, but it can be more than all what enters through one window
    std::vector<double> u[3] = {s.u[0], s.u[1], s.u[2]};
    {
        std::vector<double> excess(s.n, 0), push(s.n, 0);
        for (int d = 0; d < 3; d++) for (int q = s.stride[d]; q < s.n; q++) {
            const int o = q - s.stride[d], at = q / s.stride[d] % (s.c[d] + 2);
            const double flow = u[d][q] * m.wide[q] / m.h[d][at];
            if (m.kind[q] == Air) excess[q] += flow;
            if (m.kind[o] == Air) excess[o] -= flow;
        }
        for (const auto& room : m.sealed) { double all = 0; for (const int q : room) all += excess[q]; for (const int q : room) excess[q] -= all / room.size(); }
        w->press.gradients(excess, push, 1e-6, 2000);
        for (int d = 0; d < 3; d++) for (int q = s.stride[d]; q < s.n; q++) if (!m.known[d][q]) { const int o = q - s.stride[d]; u[d][q] += m.drag[d][q] * ((m.kind[o] == Air ? push[o] : 0) - (m.kind[q] == Air ? push[q] : 0)); }
    }
    const double slow = 1e-7;                    // air that nothing replaces does not become infinitely old
    const auto in = [&](int q) { return m.kind[q] == Air && (inside.empty() || inside[q % s.stride[1] - 1 + s.c[0] * (q / s.stride[1] % (s.c[1] + 2) - 1 + s.c[1] * (q / s.stride[2] - 1))]); };
    double large = 0;
    for (int turn = 0; turn < 60; turn++) {
        const std::vector<double> before = s.age;
        for (const int q : m.cells) {
            const int at[] = {q % s.stride[1], q / s.stride[1] % (s.c[1] + 2), q / s.stride[2]};
            double sum = slow * m.wide[q], right = m.wide[q];
            for (int e = 0; e < 3; e++) for (const int up : {0, 1}) {
                const int way = up ? 1 : -1, o = q + way * s.stride[e];
                double& c = a.a[2 * e + up][q];
                c = 0;
                const double area = m.wide[q] / m.h[e][at[e]], flow = way * u[e][up ? o : q] * area;
                if (m.kind[o] == Border) { sum += std::max(-flow, 0.0); continue; }
                if (m.kind[o] != Air) continue;
                const auto mixes = [&](int k) { return f.conduction / f.capacity + (m.turbulent[k] - f.viscosity) / 0.9; };
                const double enters = std::max(-flow, 0.0) + area / (m.h[e][at[e]] / 2 / mixes(q) + m.h[e][at[e] + way] / 2 / mixes(o));
                sum += enters;
                if (in(o)) c = enters;
                right -= flow * later(u, before, e, up, q, at[e], flow);
            }
            if (!in(q)) { sum = 1; right = 0; for (auto& v : a.a) v[q] = 0; }
            a.diagonal[q] = sum; a.right[q] = right;
        }
        a.solve(s.age, turn ? 1e-2 : 1e-6, 400);
        double change = 0; large = 0;
        for (const int q : m.cells) { change = std::max(change, std::fabs(s.age[q] - before[q])); large = std::max(large, std::fabs(s.age[q])); }
        if (turn && change < 1e-3 * large) break;
    }
}
