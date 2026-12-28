// Solids that bend. See bend.h
#include "physics/fem/bend.h"
#include "physics/fem/fem_parts.h"

#ifdef _MSC_VER
#pragma warning(push, 0)
#endif
#include <Eigen/Eigenvalues>
#ifdef _MSC_VER
#pragma warning(pop)
#endif

#include <cstdio>
#include <map>
#include <random>

using namespace fem;
static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI, EPS0 = 8.8541878128e-12;
using Values = std::vector<double>;              // two of each point, or one of each unknown

double BendSolution::Stress::mises() const { return std::sqrt(0.5 * ((x - y) * (x - y) + (y - z) * (y - z) + (z - x) * (z - x)) + 3 * xy * xy); }
void BendSolution::Stress::main(double& high, double& low, double& angle) const {
    const double middle = (x + y) / 2, r = std::hypot((x - y) / 2, xy);
    high = middle + r; low = middle - r; angle = 0.5 * std::atan2(2 * xy, x - y);
}

namespace {
// Stress of each strain (x, y, xy, z), and how it expands
struct Law { double d[4][4] = {}, warm = 0, density = 0, young = 0, poisson = 0, shear = 0, sides = 0; bool thin = false; };        // shear and sides: the constants of Lame

// For large movements, the law of rubber (neo-Hooke): W = G/2 (I1 - 3 - 2 ln J) + L/2 (ln J)^2. With small strains it is the one of Hooke, and a piece cannot be pressed to nothing.
// e: Green's strain in x, y, xy (twice) and z. warm: how much longer it would be alone. Returns the energy, and in s and d its derivatives. 1e300 when there is no such shape
static double rubber(const Law& l, const double* e, double warm, double* s, double (*d)[4]) {
    // x, y and v are what the squares of the lengths grow, so small strains are not lost in the rounding
    const double g = 1 + warm, less = 1 / (g * g), grown = warm * (2 + warm), G = l.shear, L = l.sides;
    const double x = (2 * e[0] - grown) * less, y = (2 * e[1] - grown) * less, c = e[2] * less, wide = x + y + x * y - c * c, area = 1 + wide;
    double v = (2 * e[3] - grown) * less;
    if (!(area > 0) || !(1 + x > 0) || !(1 + v > 0)) return 1e300;
    const double flat = std::log1p(wide);
    if (l.thin) {                                // as thick as needed, so nothing pushes its faces
        v = 0;
        for (int k = 0; k < 60; k++) {
            const double next = std::max(v - (G * v + L / 2 * (flat + std::log1p(v))) / (G + L / (2 * (1 + v))), -1 + (1 + v) * 0.1), moved = std::fabs(next - v);
            v = next;
            if (moved <= 1e-15 * std::fabs(v)) break;
        }
    }
    const double z = 1 + v, A = (1 + y) / area, B = (1 + x) / area, C = -c / area, Z = 1 / z, J = 0.5 * (flat + std::log1p(v)), m = G - L * J;
    if (s) {                                     // G (1 - A) + L J A, and the others
        s[0] = g * (G * ((1 + y) * x - c * c) / area + L * J * A); s[1] = g * (G * ((1 + x) * y - c * c) / area + L * J * B);
        s[2] = g * -m * C; s[3] = l.thin ? 0 : g * (G * v / z + L * J * Z);
    }
    if (d) {
        const double t = L + 2 * m, h = 1 / g;
        double q[4][4] = {{t * A * A, L * A * B + 2 * m * C * C, t * A * C, L * A * Z}, {0, t * B * B, t * B * C, L * B * Z}, {0, 0, L * C * C + m * (A * B + C * C), L * C * Z}, {0, 0, 0, t * Z * Z}};
        for (int i = 0; i < 4; i++) for (int j = 0; j < i; j++) q[i][j] = q[j][i];
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) d[i][j] = l.thin ? i < 3 && j < 3 ? h * (q[i][j] - q[i][3] * q[3][j] / q[3][3]) : 0 : h * q[i][j];
    }
    return g * g * g * (G / 2 * (x + y + v - 2 * J) + L / 2 * J * J);
}

struct Elastic {
    const BendProblem& p;
    const Mesh& mesh;
    const bool round, large;
    std::vector<dvec2> points;                   // m
    std::vector<int> solids;                     // triangles
    std::vector<Spot> spots;                     // 7 of each one of them
    Values size;                                 // their volumes
    std::vector<Law> laws;
    std::vector<int> number;                     // 2 of each point: its unknown, or -1
    Values given;                                // and how much it moves, when it is held
    std::vector<int> holder;                     // of each point: the part that holds it
    std::vector<int> body;                       // of each part
    Values volume, mass;                         // of each part
    int n = 0;
    Symmetric<double> matrix;
    std::vector<std::array<int, 78>> places;     // of the lower half of 12 x 12
    std::vector<std::array<double, 21>> masses;  // of the lower half of 6 x 6
    std::vector<Values> loose;                   // ways to move without bending, with a mass of 1
    std::vector<Values> heavy;                   // the mass by each one of them
    std::vector<int> pins;
    struct Contact { int point; double length; };
    std::vector<Contact> contacts;
    double hard = 0;                             // of the floor, N/m3
    std::string error;

    static int low(int i, int j) { return i * (i + 1) / 2 + j; }

    Elastic(const BendProblem& problem, const Mesh& m) : p(problem), mesh(m), round(problem.shape == BendProblem::Round), large(problem.large) {
        points.resize(mesh.points.size());
        for (size_t i = 0; i < points.size(); i++) points[i] = mesh.points[i] * p.unit;
        for (size_t t = 0; t < mesh.triangles.size(); t++) if (const int r = mesh.triangles[t].region; r >= 0 && p.parts[r].solid) solids.push_back((int)t);
        if (solids.empty()) { error = "There is no solid piece. The air and the water only push the other ones"; return; }
        for (const BendPart& q : p.parts) {
            Law l;
            const double E = q.material.young, v = std::clamp(q.material.poisson, -0.99, 0.4999), G = E / (2 * (1 + v));
            l.warm = q.material.expands; l.density = std::max(q.material.density, 1e-6);      // without a mass nothing says how it would move alone
            l.young = E; l.poisson = v; l.shear = G; l.sides = E * v / ((1 + v) * (1 - 2 * v)); l.thin = p.shape == BendProblem::Thin;
            if (p.shape == BendProblem::Thin) { const double c = E / (1 - v * v); l.d[0][0] = l.d[1][1] = c; l.d[0][1] = l.d[1][0] = c * v; }
            else {
                const double c = E / ((1 + v) * (1 - 2 * v));
                for (const int i : {0, 1, 3}) for (const int j : {0, 1, 3}) l.d[i][j] = c * (i == j ? 1 - v : v);
            }
            l.d[2][2] = G;
            laws.push_back(l);
        }
        const int count = (int)solids.size();
        spots.resize((size_t)count * 7); size.resize((size_t)count * 7); masses.resize(count);
        parallelFor((count + 255) / 256, [&](int block) {
            for (int e = block * 256; e < std::min(count, (block + 1) * 256); e++) {
                dvec2 c[6];
                const auto& t = mesh.triangles[solids[e]];
                for (int i = 0; i < 6; i++) c[i] = points[t.v[i]];
                masses[e].fill(0);
                for (int k = 0; k < 7; k++) {
                    const Spot& s = spots[(size_t)e * 7 + k] = spot(c, QUAD[k][0], QUAD[k][1], QUAD[k][2]);
                    const double w = size[(size_t)e * 7 + k] = s.w * (round ? 2 * PI * s.p.x : p.depth);
                    for (int i = 0; i < 6; i++) for (int j = 0; j <= i; j++) masses[e][low(i, j)] += w * laws[t.region].density * s.n[i] * s.n[j];
                }
            }
        });
        volume.assign(p.parts.size(), 0); mass = volume;
        for (int e = 0; e < count; e++) for (int k = 0; k < 7; k++) volume[region(e)] += size[(size_t)e * 7 + k];
        for (size_t r = 0; r < p.parts.size(); r++) mass[r] = volume[r] * laws[r].density;
        // What is held, and the pieces that touch
        body.resize(p.parts.size());
        std::iota(body.begin(), body.end(), 0);
        const std::function<int(int)> find = [&](int a) { return body[a] == a ? a : body[a] = find(body[a]); };
        std::vector<int> owner(points.size(), -1);
        number.assign(points.size() * 2, -1); given.assign(points.size() * 2, 0); holder.assign(points.size(), -1);
        std::vector<char> fixed(points.size() * 2, 0);
        for (const int t : solids) {
            const int r = mesh.triangles[t].region;
            for (const int v : mesh.triangles[t].v) {
                if (owner[v] >= 0 && find(owner[v]) != find(r)) body[find(owner[v])] = find(r);
                owner[v] = r;
                for (int c = 0; c < 2; c++) if (std::isfinite(p.parts[r].stays[c])) { fixed[2 * v + c] = 1; given[2 * v + c] = p.parts[r].stays[c]; holder[v] = r; }
            }
        }
        for (size_t r = 0; r < body.size(); r++) body[r] = find((int)r);
        if (round) for (const int v : mesh.axis) if (owner[v] >= 0) { fixed[2 * v] = 1; given[2 * v] = 0; }
        for (size_t v = 0; v < points.size(); v++) if (owner[v] >= 0) for (int c = 0; c < 2; c++) if (!fixed[2 * v + c]) number[2 * v + c] = n++;
        if (!n) { error = "Everything is held, so nothing can bend"; return; }
        // The matrix
        std::vector<std::pair<int, int>> pairs;
        pairs.reserve((size_t)count * 78);
        for (const int t : solids) {
            int at[12];
            unknowns(t, at);
            for (int i = 0; i < 12; i++) for (int j = 0; j <= i; j++) if (at[i] >= 0 && at[j] >= 0) pairs.push_back({at[i], at[j]});
        }
        matrix.pattern(n, pairs);
        places.resize(count);
        parallelFor((count + 255) / 256, [&](int block) {
            for (int e = block * 256; e < std::min(count, (block + 1) * 256); e++) {
                int at[12];
                unknowns(solids[e], at);
                for (int i = 0; i < 12; i++) for (int j = 0; j <= i; j++) places[e][low(i, j)] = at[i] >= 0 && at[j] >= 0 ? matrix.position(at[i], at[j]) : -1;
            }
        });
        findLoose(owner);
    }
    int region(int e) const { return mesh.triangles[solids[e]].region; }
    void unknowns(int t, int* at) const { for (int i = 0; i < 6; i++) for (int c = 0; c < 2; c++) at[2 * i + c] = number[2 * mesh.triangles[t].v[i] + c]; }

    // The mass by a movement of all the points
    Values massOf(const Values& u) const {
        Values out(u.size(), 0);
        for (size_t e = 0; e < solids.size(); e++) {
            const auto& v = mesh.triangles[solids[e]].v;
            for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) { const double m = masses[e][i >= j ? low(i, j) : low(j, i)]; out[2 * v[i]] += m * u[2 * v[j]]; out[2 * v[i] + 1] += m * u[2 * v[j] + 1]; }
        }
        return out;
    }
    Values gather(const Values& all) const { Values x(n); for (size_t i = 0; i < number.size(); i++) if (number[i] >= 0) x[number[i]] = all[i]; return x; }
    Values spread(const Values& x) const { Values all(number.size(), 0); for (size_t i = 0; i < number.size(); i++) if (number[i] >= 0) all[i] = x[number[i]]; return all; }
    Values massOfUnknowns(const Values& x) const { return gather(massOf(spread(x))); }
    static double dot(const Values& a, const Values& b) { double s = 0; for (size_t i = 0; i < a.size(); i++) s += a[i] * b[i]; return s; }

    // A body that nothing holds, or that can still slide or turn
    void findLoose(const std::vector<int>& owner) {
        for (size_t b = 0; b < body.size(); b++) {
            if (body[b] != (int)b) continue;
            std::vector<int> mine;
            for (size_t v = 0; v < points.size(); v++) if (owner[v] >= 0 && body[owner[v]] == (int)b) mine.push_back((int)v);
            if (mine.empty()) continue;
            dvec2 a(1e300), c(-1e300);
            for (const int v : mine) { a = glm::min(a, points[v]); c = glm::max(c, points[v]); }
            const dvec2 middle = (a + c) * 0.5;
            const double half = std::max(glm::length(c - a) / 2, 1e-30);
            const auto way = [&](int v, int axis) { const dvec2 q = (points[v] - middle) / half; return round ? glm::dvec3(0, axis, 0) : axis ? glm::dvec3(0, 1, q.x) : glm::dvec3(1, 0, -q.y); };
            Eigen::Matrix3d A = Eigen::Matrix3d::Zero();
            double held = 0;
            for (const int v : mine) for (int k = 0; k < 2; k++) if (number[2 * v + k] < 0) { const auto g = way(v, k); held++; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A(i, j) += g[i] * g[j]; }
            if (round) A(0, 0) += 1, A(2, 2) += 1;
            const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> all(A);
            std::vector<Values> mineLoose;
            for (int k = 0; k < 3; k++) if (all.eigenvalues()[k] <= 1e-9 * std::max(held, 1.0)) {
                Values x(n, 0);
                for (const int v : mine) for (int c1 = 0; c1 < 2; c1++) if (number[2 * v + c1] >= 0) { const auto g = way(v, c1); for (int i = 0; i < 3; i++) x[number[2 * v + c1]] += all.eigenvectors()(i, k) * g[i]; }
                mineLoose.push_back(std::move(x));
            }
            // The ones that have a mass of 1 and nothing in common
            const size_t from = loose.size();
            for (Values& x : mineLoose) {
                Values m = massOfUnknowns(x);
                for (size_t k = from; k < loose.size(); k++) { const double d = dot(loose[k], m); for (int i = 0; i < n; i++) x[i] -= d * loose[k][i]; }
                m = massOfUnknowns(x);
                const double s = std::sqrt(dot(x, m));
                if (!(s > 0)) continue;
                for (int i = 0; i < n; i++) { x[i] /= s; m[i] /= s; }
                loose.push_back(x); heavy.push_back(std::move(m));
            }
            // Some places where a spring stops them. Without a total force on the body, these springs do nothing
            std::vector<Values> rest(loose.begin() + from, loose.end());
            for (size_t k = 0; k < rest.size(); k++) {
                int best = 0;
                for (int i = 0; i < n; i++) if (std::fabs(rest[k][i]) > std::fabs(rest[k][best])) best = i;
                pins.push_back(best);
                for (size_t j = k + 1; j < rest.size(); j++) { const double f = rest[j][best] / rest[k][best]; for (int i = 0; i < n; i++) rest[j][i] -= f * rest[k][i]; }
            }
        }
    }
    // The force that remains when all of it goes together
    void balance(Values& f) const { for (size_t k = 0; k < loose.size(); k++) { const double d = dot(loose[k], f); for (int i = 0; i < n; i++) f[i] -= d * heavy[k][i]; } }
    void settle(Values& x) const { for (size_t k = 0; k < loose.size(); k++) { const double d = dot(heavy[k], x); for (int i = 0; i < n; i++) x[i] -= d * loose[k][i]; } }

    double degrees(const Spot& s, int e) const {
        if (p.warmer.empty()) return p.parts[region(e)].warmer;
        double d = 0;
        for (int i = 0; i < 6; i++) d += s.n[i] * p.warmer[mesh.triangles[solids[e]].v[i]];
        return d;
    }
    struct Strain { double e[4], f[2][2], hoop; };           // f: where each direction goes
    Strain strain(const Spot& s, const int* v, const Values& u) const {
        Strain a;
        double h[2][2] = {};
        a.hoop = 0;
        for (int i = 0; i < 6; i++) for (int c = 0; c < 2; c++) { const double w = u[2 * v[i] + c]; h[c][0] += w * s.g[i].x; h[c][1] += w * s.g[i].y; if (round && !c) a.hoop += w * s.n[i] / s.p.x; }
        a.e[0] = h[0][0]; a.e[1] = h[1][1]; a.e[2] = h[0][1] + h[1][0]; a.e[3] = a.hoop;
        if (large) {
            a.e[0] += 0.5 * (h[0][0] * h[0][0] + h[1][0] * h[1][0]); a.e[1] += 0.5 * (h[0][1] * h[0][1] + h[1][1] * h[1][1]);
            a.e[2] += h[0][0] * h[0][1] + h[1][0] * h[1][1]; a.e[3] += 0.5 * a.hoop * a.hoop;
            a.f[0][0] = 1 + h[0][0]; a.f[0][1] = h[0][1]; a.f[1][0] = h[1][0]; a.f[1][1] = 1 + h[1][1];
        } else { a.f[0][0] = a.f[1][1] = 1; a.f[0][1] = a.f[1][0] = 0; a.hoop = 0; }
        return a;
    }
    static void apply(const Law& l, const double* e, double* s) { for (int i = 0; i < 4; i++) { s[i] = 0; for (int j = 0; j < 4; j++) s[i] += l.d[i][j] * e[j]; } }

    // The forces of the stresses, between two moments, and the energy of the second one. With "tangent" also the matrix. In only one moment, u0 is u1.
    // part: of the heat. viscous: how much of the speed of the strain, in seconds, is added to it, divided by the step
    double inner(const Values& u0, const Values& u1, double part, double viscous, Values& force, bool tangent, double* lost = nullptr) {
        const bool two = &u0 != &u1;
        const int count = (int)solids.size();
        static thread_local std::vector<std::array<double, 12>> f;
        static thread_local std::vector<std::array<double, 78>> k;
        static thread_local Values energies, losses;
        auto &F = f; auto &K = k; auto &En = energies; auto &Lo = losses;
        F.resize(count); En.assign(count, 0); Lo.assign(count, 0);
        if (tangent) K.resize(count);
        parallelFor((count + 127) / 128, [&](int block) {
            for (int e = block * 128; e < std::min(count, (block + 1) * 128); e++) {
                const int* v = mesh.triangles[solids[e]].v;
                const Law& law = laws[region(e)];
                F[e].fill(0);
                if (tangent) K[e].fill(0);
                for (int q = 0; q < 7; q++) {
                    const Spot& s = spots[(size_t)e * 7 + q];
                    const double w = size[(size_t)e * 7 + q], warm = law.warm * degrees(s, e) * part;
                    Strain b = strain(s, v, u1);
                    double now[4], S[4], own[4];
                    for (int i = 0; i < 4; i++) own[i] = b.e[i] - (i == 2 ? 0 : warm);
                    double D[4][4], (*tight)[4] = D;                          // how the stress grows with the strain
                    double own1 = 0;
                    if (large) {
                        own1 = b.f[0][0] * b.f[1][1] - b.f[0][1] * b.f[1][0] > 0 && b.hoop > -1 ? rubber(law, b.e, warm, S, two ? nullptr : D) : 1e300;
                        if (own1 >= 1e300) { std::fill(S, S + 4, NAN); std::fill(&D[0][0], &D[0][0] + 16, 0.0); }      // turned inside out: whoever asks makes a shorter step
                        En[e] += w * own1;
                    } else {
                        apply(law, own, S);
                        std::copy(&law.d[0][0], &law.d[0][0] + 16, &D[0][0]);
                        for (int i = 0; i < 4; i++) En[e] += 0.5 * w * S[i] * own[i];
                    }
                    if (two) {
                        const Strain a = strain(s, v, u0);
                        double speed[4], drag[4];
                        for (int i = 0; i < 4; i++) { now[i] = 0.5 * (a.e[i] + b.e[i]) - (i == 2 ? 0 : warm) + viscous * (b.e[i] - a.e[i]); speed[i] = b.e[i] - a.e[i]; }
                        apply(law, speed, drag);
                        if (large) {
                            // The stress of the middle, with the part that makes its work the change of the energy (Gonzalez), and the one of the damping
                            double middle[4], along = 0, square = 0, fast = 0;
                            for (int i = 0; i < 4; i++) middle[i] = 0.5 * (a.e[i] + b.e[i]);
                            const double own0 = rubber(law, a.e, warm, nullptr, nullptr);
                            rubber(law, middle, warm, S, D);
                            for (int i = 0; i < 4; i++) { along += S[i] * speed[i]; square += drag[i] * speed[i]; fast = std::max(fast, std::fabs(speed[i])); }
                            const double more = fast > 1e-7 && square > 0 ? (own1 - own0 - along) / square : 0;
                            for (int i = 0; i < 4; i++) { S[i] += (more + viscous) * drag[i]; for (int j = 0; j < 4; j++) D[i][j] = (0.5 * D[i][j] + viscous * law.d[i][j]) / (0.5 + viscous); }
                        } else apply(law, now, S);
                        for (int i = 0; i < 4; i++) Lo[e] += w * viscous * drag[i] * speed[i];
                        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) b.f[i][j] = 0.5 * (a.f[i][j] + b.f[i][j]);
                        b.hoop = 0.5 * (a.hoop + b.hoop);
                    }
                    double B[12][4], DB[12][4];
                    for (int i = 0; i < 6; i++) for (int c = 0; c < 2; c++) {
                        double* r = B[2 * i + c];
                        r[0] = b.f[c][0] * s.g[i].x; r[1] = b.f[c][1] * s.g[i].y; r[2] = b.f[c][0] * s.g[i].y + b.f[c][1] * s.g[i].x;
                        r[3] = round && !c ? (1 + b.hoop) * s.n[i] / s.p.x : 0;
                        F[e][2 * i + c] += w * (r[0] * S[0] + r[1] * S[1] + r[2] * S[2] + r[3] * S[3]);
                    }
                    if (!tangent) continue;
                    for (int i = 0; i < 12; i++) for (int a = 0; a < 4; a++) DB[i][a] = w * (tight[a][0] * B[i][0] + tight[a][1] * B[i][1] + tight[a][2] * B[i][2] + tight[a][3] * B[i][3]);
                    for (int i = 0; i < 12; i++) for (int j = 0; j <= i; j++) K[e][low(i, j)] += DB[i][0] * B[j][0] + DB[i][1] * B[j][1] + DB[i][2] * B[j][2] + DB[i][3] * B[j][3];
                    if (large) for (int i = 0; i < 6; i++) for (int j = 0; j <= i; j++) {
                        const double g = w * (S[0] * s.g[i].x * s.g[j].x + S[1] * s.g[i].y * s.g[j].y + S[2] * (s.g[i].x * s.g[j].y + s.g[i].y * s.g[j].x)) / (two ? 1 + 2 * viscous : 1);
                        K[e][low(2 * i, 2 * j)] += g + (round ? w * S[3] * s.n[i] * s.n[j] / (s.p.x * s.p.x) : 0);
                        K[e][low(2 * i + 1, 2 * j + 1)] += g;
                    }
                }
            }
        });
        std::fill(force.begin(), force.end(), 0.0);
        double all = 0;
        const double scale = two ? 0.5 + viscous : 1;
        for (int e = 0; e < count; e++) {
            const int* v = mesh.triangles[solids[e]].v;
            for (int i = 0; i < 6; i++) for (int c = 0; c < 2; c++) force[2 * v[i] + c] += F[e][2 * i + c];
            if (tangent) for (int i = 0; i < 78; i++) if (places[e][i] >= 0) matrix.add(places[e][i], scale * K[e][i]);
            all += En[e];
            if (lost) *lost += Lo[e];
        }
        return all;
    }
    void addMass(double times) {
        for (size_t e = 0; e < solids.size(); e++) for (int i = 0; i < 6; i++) for (int j = 0; j <= i; j++) for (int c = 0; c < 2; c++) if (const int q = places[e][low(2 * i + c, 2 * j + c)]; q >= 0) matrix.add(q, times * masses[e][low(i, j)]);
    }

    // The forces from outside, on each point
    void outer(const Values& u, double part, double time, Values& f) const {
        std::fill(f.begin(), f.end(), 0.0);
        const bool moves = time >= 0;
        std::vector<dvec2> each(p.parts.size());
        Values presses(p.parts.size());
        for (size_t r = 0; r < p.parts.size(); r++) {
            const BendPart& q = p.parts[r];
            dvec2 a = q.force;
            if (moves && q.forceX) a.x = q.forceX(time);
            if (moves && q.forceY) a.y = q.forceY(time);
            if (round) a.x = 0;
            each[r] = part * ((volume[r] > 0 ? a / volume[r] : dvec2(0)) + laws[r].density * p.falls * (round ? dvec2(0, 1) : dvec2(1)));
            presses[r] = part * (moves && q.pressureAt ? q.pressureAt(time) : q.pressure);
        }
        for (size_t e = 0; e < solids.size(); e++) {
            const int* v = mesh.triangles[solids[e]].v;
            const dvec2 g = each[region((int)e)];
            if (g == dvec2(0)) continue;
            for (int k = 0; k < 7; k++) { const Spot& s = spots[e * 7 + k]; const double w = size[e * 7 + k]; for (int i = 0; i < 6; i++) { f[2 * v[i]] += w * s.n[i] * g.x; f[2 * v[i] + 1] += w * s.n[i] * g.y; } }
        }
        // A pressure is against the side of the solid. With large movements it follows the side
        for (const auto& b : mesh.borders) {
            const auto firm = [&](int r) { return r >= 0 && p.parts[r].solid; };
            if (firm(b.left) == firm(b.right)) continue;
            const int in = firm(b.left) ? b.left : b.right, out = firm(b.left) ? b.right : b.left;
            const double pressure = (out >= 0 ? presses[out] : 0) + presses[in];
            if (pressure == 0) continue;
            const int v[3] = {b.side.a, b.side.b, b.side.middle};
            dvec2 q[3];
            for (int i = 0; i < 3; i++) q[i] = points[v[i]] + (large ? dvec2(u[2 * v[i]], u[2 * v[i] + 1]) : dvec2(0));
            for (const auto& [t, w] : {std::pair(-std::sqrt(0.6), 5 / 9.0), {0.0, 8 / 9.0}, {std::sqrt(0.6), 5 / 9.0}}) {
                const double s[3] = {t * (t - 1) / 2, t * (t + 1) / 2, 1 - t * t}, d[3] = {t - 0.5, t + 0.5, -2 * t};
                dvec2 at(0), along(0);
                for (int i = 0; i < 3; i++) { at += q[i] * s[i]; along += q[i] * d[i]; }
                // The left side from a to b is (-y, x)
                const dvec2 inside = (firm(b.left) ? dvec2(-along.y, along.x) : dvec2(along.y, -along.x)) * (pressure * w * (round ? 2 * PI * at.x : p.depth));
                for (int i = 0; i < 3; i++) { f[2 * v[i]] += s[i] * inside.x; f[2 * v[i] + 1] += s[i] * inside.y; }
            }
        }
        std::vector<dvec2> push = p.push;
        if (moves && p.pushAt) p.pushAt(time, push);
        if (!push.empty()) for (size_t v = 0; v < points.size(); v++) { f[2 * v] += part * push[v].x; f[2 * v + 1] += part * push[v].y; }
    }

    // Without time. False when it does not find it
    bool still(Values& u, int& tries, std::string& wrong) {
        Values inside(u.size()), outside(u.size()), before = u;
        double part = 0, step = 1;
        bool any = false;
        while (part < 1) {
            const double next = std::min(part + step, 1.0);
            u = before;
            bool good = false;
            double last = 1e300, far = 0;
            if (large) for (size_t i = 0; i < u.size(); i++) if (number[i] < 0) far = std::max(far, std::fabs((next - part) * given[i]));
            if (far > 0) {
                // All of the piece follows what holds it, as in a small movement. If only the ends moved, their triangles would be turned inside out
                const double little = 1e-7 * mesh.radius * p.unit / far;
                Values pushed(u.size()), trial = u;
                matrix.clear();
                inner(u, u, next, 0, inside, true);
                outer(u, next, -1, outside);
                for (size_t i = 0; i < u.size(); i++) if (number[i] < 0) trial[i] += little * (next - part) * given[i];
                inner(trial, trial, next, 0, pushed, false);
                Values r(n);
                for (size_t i = 0; i < u.size(); i++) if (number[i] >= 0) r[number[i]] = outside[i] - inside[i] - (pushed[i] - inside[i]) / little;
                balance(r);
                for (const int i : pins) matrix.add(matrix.position(i, i), stiffAt(i));
                if (matrix.factor()) { Values d = matrix.solve(r); settle(d); for (size_t i = 0; i < u.size(); i++) if (number[i] >= 0) u[i] += d[number[i]]; }
            }
            for (size_t i = 0; i < u.size(); i++) if (number[i] < 0) u[i] = next * given[i];
            for (int k = 0; k < (large ? 25 : 2); k++) {
                Background::spend(2000);
                tries++;
                matrix.clear();
                inner(u, u, next, 0, inside, true);
                outer(u, next, -1, outside);
                Values r(n);
                double left = 0, whole = 0;
                for (size_t i = 0; i < number.size(); i++) if (number[i] >= 0) r[number[i]] = outside[i] - inside[i];
                for (size_t i = 0; i < number.size(); i++) whole += outside[i] * outside[i] + inside[i] * inside[i];
                balance(r);
                for (const double v : r) left += v * v;
                left = std::sqrt(left); whole = std::sqrt(whole);
                if (!std::isfinite(left)) break;
                if (left <= 1e-10 * whole || (k > 2 && left > 0.5 * last && left < 1e-7 * whole)) { good = true; break; }
                last = left;
                for (const int i : pins) matrix.add(matrix.position(i, i), stiffAt(i));
                if (!matrix.factor()) break;
                Values d = matrix.solve(r);
                if (!large) matrix.refine(r, d);
                settle(d);
                // A step that is too long is made shorter
                double most = 0;
                for (const double v : d) most = std::max(most, std::fabs(v));
                if (!std::isfinite(most)) break;
                double times = 1;
                if (large) {
                    const double reach = 0.25 * mesh.radius * p.unit;
                    times = std::min(1.0, reach / std::max(most, 1e-300));
                    Values best = u;
                    for (int h = 0; h < 6; h++, times /= 2) {
                        Values trial = u;
                        for (size_t i = 0; i < number.size(); i++) if (number[i] >= 0) trial[i] += times * d[number[i]];
                        inner(trial, trial, next, 0, inside, false); outer(trial, next, -1, outside);
                        Values q(n);
                        for (size_t i = 0; i < number.size(); i++) if (number[i] >= 0) q[number[i]] = outside[i] - inside[i];
                        balance(q);
                        double size1 = 0;
                        for (const double v : q) size1 += v * v;
                        best = trial;
                        // At the beginning the ends of a thin piece become longer, and it is normal that the forces grow
                        if (std::isfinite(size1) && (std::sqrt(size1) < left || (k < 6 && std::sqrt(size1) < 1e4 * whole))) break;
                    }
                    u = best;
                } else { for (size_t i = 0; i < number.size(); i++) if (number[i] >= 0) u[i] += d[number[i]]; good = true; break; }
            }
            if (good) { before = u; part = next; any = true; if (step < 1) step *= 1.5; }
            else {
                step /= 4;
                if (step < 1.0 / 300) {
                    char t[200];
                    std::snprintf(t, sizeof t, "It was only possible with %.3g %% of the forces. With more it jumps to another shape or folds: use In time, or smaller forces", 100 * part);
                    wrong = any ? t : "These forces are too large for this piece";
                    u = before;
                    return false;
                }
            }
        }
        return true;
    }
    double stiff_ = 0;
    double stiffAt(int) {                        // of the springs that stop what nothing holds
        if (stiff_ == 0) for (const Law& l : laws) stiff_ = std::max(stiff_, l.young * (round ? mesh.radius * p.unit : p.depth));
        return stiff_;
    }

    // The slowest ways to vibrate, around u: all of them are improved at the same time (Bathe)
    std::vector<BendSolution::Mode> modes(const Values& u, int count, double part) {
        std::vector<BendSolution::Mode> out;
        Values unused(u.size());
        matrix.clear();
        inner(u, u, part, 0, unused, true);
        for (const int i : pins) matrix.add(matrix.position(i, i), stiffAt(i));
        if (!matrix.factor()) return out;
        const int q = std::min({2 * count, count + 8, n - (int)loose.size()});
        if (q < 1) return out;
        std::mt19937 random(5);
        std::uniform_real_distribution<double> any(-1, 1);
        std::vector<Values> x(q, Values(n));
        for (Values& a : x) { for (double& v : a) v = any(random); settle(a); }
        Eigen::VectorXd last = Eigen::VectorXd::Zero(q);
        for (int k = 0; k < 60; k++) {
            Background::spend(2000);
            std::vector<Values> f(q), y(q), my(q);
            parallelFor(q, [&](int i) {
                f[i] = massOfUnknowns(x[i]); balance(f[i]);
                y[i] = matrix.solve(f[i]); settle(y[i]);
                my[i] = massOfUnknowns(y[i]);
            });
            Eigen::MatrixXd A(q, q), M(q, q);
            for (int i = 0; i < q; i++) for (int j = 0; j <= i; j++) { A(i, j) = A(j, i) = 0.5 * (dot(y[i], f[j]) + dot(y[j], f[i])); M(i, j) = M(j, i) = dot(y[i], my[j]); }
            const Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> s(A, M);
            if (s.info() != Eigen::Success) break;
            for (int i = 0; i < q; i++) { Values a(n, 0); for (int j = 0; j < q; j++) { const double c = s.eigenvectors()(j, i); for (int m = 0; m < n; m++) a[m] += c * y[j][m]; } x[i] = std::move(a); }
            double change = 0;
            for (int i = 0; i < std::min(count, q); i++) change = std::max(change, std::fabs(s.eigenvalues()[i] - last[i]) / std::max(std::fabs(s.eigenvalues()[i]), 1e-300));
            last = s.eigenvalues();
            if (change < 1e-9) break;
        }
        for (int i = 0; i < std::min(count, q); i++) {
            BendSolution::Mode m;
            m.hertz = (last[i] < 0 ? -1 : 1) * std::sqrt(std::fabs(last[i])) / (2 * PI);        // negative: it does not come back, it folds
            const Values all = spread(x[i]);
            double most = 0;
            for (size_t v = 0; v < points.size(); v++) most = std::max(most, std::hypot(all[2 * v], all[2 * v + 1]));
            // The same sense each time, although the numbers of the mesh are others
            double sense = 0;
            for (size_t v = 0; v < points.size(); v++) sense += all[2 * v + 1] * (1 + 0.1 * points[v].x / (mesh.radius * p.unit)) + 0.37 * all[2 * v];
            for (size_t v = 0; v < points.size(); v++) m.moved.push_back(dvec2(all[2 * v], all[2 * v + 1]) / (sense < 0 ? -most : most));
            out.push_back(std::move(m));
        }
        return out;
    }

    // The stresses, the error and what each part does. part: of the heat
    void results(BendSolution& out, const Values& u, double part, double time, bool errors) {
        const int count = (int)solids.size(), all = (int)mesh.triangles.size();
        const auto real = [&](const Spot& s, int e) {
            const Strain a = strain(s, mesh.triangles[solids[e]].v, u);
            const Law& l = laws[region(e)];
            const double warm = l.warm * degrees(s, e) * part;
            double own[4], S[4];
            for (int i = 0; i < 4; i++) own[i] = a.e[i] - (i == 2 ? 0 : warm);
            if (large) rubber(l, a.e, warm, S, nullptr); else apply(l, own, S);
            if (large) {                         // the ones of the shape that it has now
                const double (&f)[2][2] = a.f, J = f[0][0] * f[1][1] - f[0][1] * f[1][0], h = 1 + a.hoop;
                const double xx = f[0][0] * (S[0] * f[0][0] + S[2] * f[0][1]) + f[0][1] * (S[2] * f[0][0] + S[1] * f[0][1]);
                const double yy = f[1][0] * (S[0] * f[1][0] + S[2] * f[1][1]) + f[1][1] * (S[2] * f[1][0] + S[1] * f[1][1]);
                const double xy = f[0][0] * (S[0] * f[1][0] + S[2] * f[1][1]) + f[0][1] * (S[2] * f[1][0] + S[1] * f[1][1]);
                return BendSolution::Stress{xx / J / h, yy / J / h, xy / J / h, S[3] * h / J};
            }
            return BendSolution::Stress{S[0], S[1], S[2], S[3]};
        };
        std::vector<BendSolution::Stress> raw((size_t)count * 6);
        parallelFor((count + 127) / 128, [&](int block) {
            for (int e = block * 128; e < std::min(count, (block + 1) * 128); e++) {
                dvec2 c[6];
                for (int i = 0; i < 6; i++) c[i] = points[mesh.triangles[solids[e]].v[i]];
                for (int i = 0; i < 6; i++) {
                    // On the axis, the middle of the piece says how much it grows around
                    double a = NODES[i][0], b = NODES[i][1];
                    if (round && !(c[i].x > 1e-9 * mesh.radius * p.unit)) { a = 0.98 * a + 0.02 / 3; b = 0.98 * b + 0.02 / 3; }
                    raw[(size_t)e * 6 + i] = real(spot(c, a, b, 1), e);
                }
            }
        });
        out.moved.resize(points.size());
        for (size_t v = 0; v < points.size(); v++) out.moved[v] = {u[2 * v], u[2 * v + 1]};
        out.smooth.assign((size_t)all * 6, -1); out.stress.clear();
        std::map<std::pair<int, int>, int> others;
        std::vector<int> seen(points.size(), -1), slot(points.size(), -1);
        Values weights;
        for (int e = 0; e < count; e++) {
            double area = 0;
            for (int k = 0; k < 7; k++) area += spots[(size_t)e * 7 + k].w;
            const int r = region(e);
            for (int i = 0; i < 6; i++) {
                const int v = mesh.triangles[solids[e]].v[i];
                int at;
                if (seen[v] < 0 || seen[v] == r) { if (seen[v] < 0) { seen[v] = r; slot[v] = (int)out.stress.size(); out.stress.push_back({0, 0, 0, 0}); weights.push_back(0); } at = slot[v]; }
                else { const auto [it, isNew] = others.try_emplace({v, r}, (int)out.stress.size()); if (isNew) { out.stress.push_back({0, 0, 0, 0}); weights.push_back(0); } at = it->second; }
                out.smooth[(size_t)solids[e] * 6 + i] = at;
                auto& s = out.stress[at];
                const auto& q = raw[(size_t)e * 6 + i];
                s.x += q.x / area; s.y += q.y / area; s.xy += q.xy / area; s.z += q.z / area;
                weights[at] += 1 / area;
            }
        }
        for (size_t i = 0; i < weights.size(); i++) { auto& s = out.stress[i]; s.x /= weights[i]; s.y /= weights[i]; s.xy /= weights[i]; s.z /= weights[i]; }
        out.parts.assign(p.parts.size(), {});
        for (size_t r = 0; r < p.parts.size(); r++) { auto& q = out.parts[r]; q.mass = mass[r]; q.volume = volume[r]; q.body = body[r]; q.held = p.parts[r].solid && (std::isfinite(p.parts[r].stays[0]) || std::isfinite(p.parts[r].stays[1])); }
        out.highest = out.farthest = 0;
        for (int e = 0; e < count; e++) {
            auto& q = out.parts[region(e)];
            for (int i = 0; i < 6; i++) {
                const int v = mesh.triangles[solids[e]].v[i];
                const double m = out.stress[out.smooth[(size_t)solids[e] * 6 + i]].mises(), d = glm::length(out.moved[v]);
                if (m > q.highest) { q.highest = m; q.where = mesh.points[v]; }
                q.farthest = std::max(q.farthest, d);
            }
            for (int k = 0; k < 7; k++) { const Spot& s = spots[(size_t)e * 7 + k]; for (int i = 0; i < 6; i++) q.mean += size[(size_t)e * 7 + k] * s.n[i] * out.moved[mesh.triangles[solids[e]].v[i]]; }
        }
        for (auto& q : out.parts) if (q.volume > 0) { q.mean /= q.volume; out.highest = std::max(out.highest, q.highest); out.farthest = std::max(out.farthest, q.farthest); }
        // What holds it
        Values inside(u.size()), outside(u.size());
        out.energy = inner(u, u, part, 0, inside, false);
        outer(u, part, time, outside);
        std::vector<dvec2> middle(p.parts.size(), dvec2(0));
        for (int e = 0; e < count; e++) for (int k = 0; k < 7; k++) middle[region(e)] += size[(size_t)e * 7 + k] * spots[(size_t)e * 7 + k].p;
        for (size_t r = 0; r < p.parts.size(); r++) if (volume[r] > 0) middle[r] /= volume[r];
        for (size_t v = 0; v < points.size(); v++) if (const int r = holder[v]; r >= 0) {
            const dvec2 f(number[2 * v] < 0 ? inside[2 * v] - outside[2 * v] : 0, number[2 * v + 1] < 0 ? inside[2 * v + 1] - outside[2 * v + 1] : 0), at = points[v] - middle[r];
            if (!round) out.parts[r].holds.x += f.x;
            out.parts[r].holds.y += f.y;
            out.parts[r].torque += round ? 0 : at.x * f.y - at.y * f.x;
        }
        out.unknowns = n; out.loose = (int)loose.size();
        if (!errors) return;
        out.wrong.assign(all, 0);
        double wrong = 0, whole = 0;
        for (int e = 0; e < count; e++) {
            const Law& l = laws[region(e)];
            const auto flexible = [&](const double* a) { return ((a[0] * a[0] + a[1] * a[1] + a[3] * a[3]) - 2 * l.poisson * (a[0] * a[1] + a[1] * a[3] + a[0] * a[3]) + 2 * (1 + l.poisson) * a[2] * a[2]) / l.young; };
            for (int k = 0; k < 7; k++) {
                const Spot& s = spots[(size_t)e * 7 + k];
                const auto a = real(s, e);
                double g[4] = {}, d[4] = {a.x, a.y, a.xy, a.z};
                for (int i = 0; i < 6; i++) { const auto& t = out.stress[out.smooth[(size_t)solids[e] * 6 + i]]; g[0] += s.n[i] * t.x; g[1] += s.n[i] * t.y; g[2] += s.n[i] * t.xy; g[3] += s.n[i] * t.z; }
                whole += size[(size_t)e * 7 + k] * flexible(d);
                for (int i = 0; i < 4; i++) g[i] -= d[i];
                const double q = size[(size_t)e * 7 + k] * flexible(g);
                wrong += q; out.wrong[solids[e]] += q;
            }
        }
        for (double& w : out.wrong) w /= std::max(whole, 1e-300);
        out.error2 = wrong / std::max(whole, 1e-300);
    }
};
} // namespace

std::shared_ptr<BendSolution> solveBend(const BendProblem& problem, std::shared_ptr<const Mesh> mesh, int modes) {
    auto out = std::make_shared<BendSolution>();
    out->mesh = mesh; out->problem = problem;
    out->problem.parts.resize(mesh->empty.size());
    Elastic a(out->problem, *mesh);
    if (!a.error.empty()) { out->error = a.error; return out; }
    Values u(mesh->points.size() * 2, 0);
    std::string wrong;
    const bool good = a.still(u, out->tries, wrong);
    if (!good) out->warning = wrong;
    a.results(*out, u, 1, -1, good);
    if (!good) out->wrong.clear();
    if (modes > 0) {
        out->modes = a.modes(u, modes, 1);
        if (!(out->farthest > 0) && !out->modes.empty()) {       // without forces, the triangles are chosen for its first ways to vibrate
            out->wrong.assign(mesh->triangles.size(), 0); out->error2 = 0;
            const size_t some = std::min<size_t>(out->modes.size(), 3);
            for (size_t k = 0; k < some; k++) {
                BendSolution one;
                one.problem = out->problem;
                Values m(u.size());
                for (size_t v = 0; v < m.size() / 2; v++) { m[2 * v] = 1e-6 * out->modes[k].moved[v].x; m[2 * v + 1] = 1e-6 * out->modes[k].moved[v].y; }
                a.results(one, m, 0, -1, true);
                for (size_t t = 0; t < one.wrong.size(); t++) out->wrong[t] += one.wrong[t] / some;
                out->error2 += one.error2 / some;
            }
        }
    }
    return out;
}

std::shared_ptr<BendSolution> solveBend(BendProblem problem, Mesher& mesher, double error, int most, int modes, const std::function<std::string(BendProblem&, std::shared_ptr<const Mesh>)>& fill, const std::function<void(std::shared_ptr<BendSolution>)>& each) {
    for (int pass = 0;; pass++) {
        const auto mesh = std::make_shared<Mesh>(mesher.mesh());
        if (fill) if (const std::string wrong = fill(problem, mesh); !wrong.empty()) { auto s = std::make_shared<BendSolution>(); s->mesh = mesh; s->problem = problem; s->error = wrong; return s; }
        auto s = solveBend(problem, mesh, modes);
        // Without forces only its ways to vibrate can choose where the triangles are smaller
        const bool nothing = !(s->farthest > 0) && s->modes.empty();
        if (!s->error.empty() || s->wrong.empty() || nothing || std::sqrt(s->error2) < error || (int)mesh->triangles.size() > 0.8 * most || pass > 24) return s;
        if (each) each(s);
        std::vector<int> order(s->wrong.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) { return s->wrong[a] > s->wrong[b]; });
        std::vector<char> chosen(order.size(), 0);
        double sum = 0;
        const size_t limit = std::min(order.size() * 2 / 5, (size_t)std::max(most - (int)order.size(), 0) / 2);
        for (size_t k = 0; k < limit && sum < 0.85 * s->error2; k++) { chosen[order[k]] = 1; sum += s->wrong[order[k]]; }
        const size_t before = order.size();
        mesher.refine(chosen);
        if (mesher.mesh().triangles.size() <= before) return s;
    }
}

// ------------------------------------------------------------------ In time

int BendMovie::nearest(double time) const {
    if (frames.empty()) return 0;
    const int i = (int)(std::lower_bound(frames.begin(), frames.end(), time) - frames.begin());
    if (i == 0) return 0;
    if (i == (int)frames.size()) return i - 1;
    return time - frames[i - 1] < frames[i] - time ? i - 1 : i;
}

std::shared_ptr<BendSolution> BendMovie::at(int frame) const {
    auto out = std::make_shared<BendSolution>();
    out->mesh = base->mesh; out->problem = base->problem; out->warning = warning;
    Elastic a(out->problem, *out->mesh);
    const auto& m = moved[std::clamp(frame, 0, (int)moved.size() - 1)];
    Values u(m.size() * 2);
    for (size_t i = 0; i < m.size(); i++) { u[2 * i] = m[i].x; u[2 * i + 1] = m[i].y; }
    a.results(*out, u, 1, frames[std::clamp(frame, 0, (int)frames.size() - 1)], false);
    return out;
}

void moveBend(const BendProblem& problem, std::shared_ptr<const Mesh> mesh, double seconds, int steps, int frames, const std::function<void(const BendMovie&)>& send) {
    BendMovie movie;
    auto base = std::make_shared<BendSolution>();
    base->mesh = mesh; base->problem = problem;
    base->problem.parts.resize(mesh->empty.size());
    movie.base = base;
    Elastic a(base->problem, *mesh);
    const auto fail = [&](const std::string& why) { movie.error = why; movie.finished = true; send(movie); };
    if (!a.error.empty()) return fail(a.error);
    const Values zero(mesh->points.size() * 2, 0);
    {
        Elastic& b = a;
        const auto modes = b.modes(zero, 1, 0);
        if (!modes.empty() && modes[0].hertz > 0) movie.first = modes[0].hertz;
    }
    const bool falls = !a.loose.empty();
    if (!(seconds > 0)) {
        seconds = movie.first > 0 ? 8 / movie.first : 1;
        if (falls && base->problem.falls != dvec2(0)) seconds = std::max(seconds, 2 * std::sqrt(2 * mesh->radius * problem.unit / glm::length(base->problem.falls)));
    }
    movie.seconds = seconds; movie.steps = steps;
    const double whole = seconds / steps;
    // The points of its border, and how long is the one that each has
    const bool floor = std::isfinite(problem.floor);
    if (floor) {
        std::map<int, double> lengths;
        for (const auto& b : mesh->borders) {
            const bool left = b.left >= 0 && problem.parts[b.left].solid, right = b.right >= 0 && problem.parts[b.right].solid;
            if (left == right) continue;
            const double all = glm::length(a.points[b.side.a] - a.points[b.side.b]);
            for (const auto& [v, part] : {std::pair(b.side.a, 1 / 6.0), {b.side.b, 1 / 6.0}, {b.side.middle, 4 / 6.0}}) lengths[v] += part * all * (a.round ? 2 * PI * std::max(a.points[v].x, all / 8) : problem.depth);
        }
        double soft = 1e300;
        for (size_t r = 0; r < problem.parts.size(); r++) if (problem.parts[r].solid && a.volume[r] > 0) soft = std::min(soft, problem.parts[r].material.young);
        a.hard = 25 * soft / (mesh->radius * problem.unit);
        for (const auto& [v, l] : lengths) if (a.number[2 * v + 1] >= 0) a.contacts.push_back({v, l});
    }
    const size_t many = zero.size();
    Values u = zero, v(many, 0), inside(many), outside(many);
    for (size_t i = 0; i < many; i++) if (a.number[i] < 0) u[i] = 0;
    const auto means = [&](const Values& w) {
        std::vector<dvec2> m(problem.parts.size(), dvec2(0));
        for (size_t e = 0; e < a.solids.size(); e++) for (int k = 0; k < 7; k++) { const Spot& s = a.spots[e * 7 + k]; for (int i = 0; i < 6; i++) { const int q = mesh->triangles[a.solids[e]].v[i]; m[a.region((int)e)] += a.size[e * 7 + k] * s.n[i] * dvec2(w[2 * q], w[2 * q + 1]); } }
        std::vector<glm::vec2> out;
        for (size_t r = 0; r < m.size(); r++) out.push_back(a.volume[r] > 0 ? glm::vec2(m[r] / a.volume[r]) : glm::vec2(0));
        return out;
    };
    const auto keep = [&](double time) { movie.frames.push_back(time); std::vector<glm::vec2> m(many / 2); for (size_t i = 0; i < m.size(); i++) m[i] = {(float)u[2 * i], (float)u[2 * i + 1]}; movie.moved.push_back(std::move(m)); };
    double work = 0, lost = 0;
    const auto note = [&](double time, double elastic) {
        const Values m = a.massOf(v);
        movie.times.push_back(time); movie.kinetic.push_back(0.5 * Elastic::dot(v, m)); movie.elastic.push_back(elastic); movie.work.push_back(work); movie.lost.push_back(lost);
        movie.means.push_back(means(u));
    };
    const double y0 = floor ? problem.floor : 0;
    // The heat and what holds it are there from the beginning. Its stress is not work of the forces
    note(0, a.inner(u, u, 1, 0, inside, false));
    keep(0);
    bool ready = false;                          // the matrix of a small movement is always the same one
    double energy = 0, floorNow = 0;
    const std::function<bool(double, double, int)> advance = [&](double from, double h, int smaller) {
        Background::spend(2000);
        const double time = from + h, middle = from + h / 2, viscous = movie.first > 0 ? 2 * problem.damping / (2 * PI * movie.first) / h : 0;
        // What is held moves to its place in the first tenth, without a jump
        const auto ramp = [&](double t) { const double s = std::clamp(t / (0.1 * seconds), 0.0, 1.0); return s * s * (3 - 2 * s); };
        Values w = u;
        for (size_t i = 0; i < many; i++) if (a.number[i] >= 0) w[i] = u[i] + h * v[i]; else w[i] = ramp(time) * a.given[i];
        double part = 0, before = 1e300;
        bool good = false;
        Values bounce(floor ? many : 0);
        for (int tries = 0; tries < 30; tries++) {
            movie.tries++;
            const bool fresh = a.large || floor || !ready;
            if (fresh) { a.matrix.clear(); a.addMass(2 / (h * h)); }
            part = 0;
            energy = a.inner(u, w, 1, viscous, inside, fresh, &part);
            Values half(many);
            if (a.large) for (size_t i = 0; i < many; i++) half[i] = 0.5 * (u[i] + w[i]);
            a.outer(half, 1, middle, outside);
            floorNow = 0;
            std::fill(bounce.begin(), bounce.end(), 0.0);
            for (const auto& c : a.contacts) {
                const int i = 2 * c.point + 1;
                const double at = a.points[c.point].y - y0, d0 = std::max(-(at + u[i]), 0.0), d1 = std::max(-(at + w[i]), 0.0), stiff = a.hard * c.length;
                if (d0 == 0 && d1 == 0) continue;
                const double move = w[i] - u[i];
                // The change of its energy by how much it moved, so nothing is gained in a bounce
                bounce[i] = std::fabs(move) > 1e-14 * problem.unit ? -0.5 * stiff * (d1 * d1 - d0 * d0) / move : stiff * d1;
                outside[i] += bounce[i];
                floorNow += 0.5 * stiff * d1 * d1;
                const double part1 = d1 / std::max(std::fabs(move), 1e-300), part0 = d0 / std::max(std::fabs(move), 1e-300);
                a.matrix.add(a.matrix.position(a.number[i], a.number[i]), stiff * (d0 > 0 && d1 > 0 ? 0.5 : d1 > 0 ? std::clamp(part1 - part1 * part1 / 2, 0.0, 0.5) : std::min(0.5 * part0 * part0, 0.5)));
            }
            Values speed(many);
            for (size_t i = 0; i < many; i++) speed[i] = 2 * (w[i] - u[i]) / (h * h) - 2 * v[i] / h;
            const Values inertia = a.massOf(speed);
            Values r(a.n);
            double left = 0, whole = 0;
            for (size_t i = 0; i < many; i++) if (a.number[i] >= 0) { r[a.number[i]] = outside[i] - inside[i] - inertia[i]; whole += outside[i] * outside[i] + inside[i] * inside[i] + inertia[i] * inertia[i]; }
            for (const double q : r) left += q * q;
            if (!std::isfinite(left)) break;
            if (tries && (left <= 1e-20 * whole || (left <= 1e-14 * whole && left > 0.01 * before))) { good = true; break; }     // or what is missing is only the rounding
            before = left;
            if (whole == 0) { good = true; break; }
            if (fresh && !a.matrix.factor()) break;
            ready = true;
            const Values d = a.matrix.solve(r);
            for (size_t i = 0; i < many; i++) if (a.number[i] >= 0) w[i] += d[a.number[i]];
            if (!a.large && !floor && tries) { good = true; energy = a.inner(u, w, 1, viscous, inside, false); break; }
        }
        if (!good) return smaller > 0 && (a.large || floor) && advance(from, h / 2, smaller - 1) && advance(from + h / 2, h / 2, smaller - 1);
        for (size_t i = 0; i < many; i++) {
            const double move = w[i] - u[i];
            if (a.number[i] >= 0) work += (outside[i] - (floor ? bounce[i] : 0)) * move;  // of the forces. The one of the floor returns
            v[i] = 2 * move / h - v[i];
            if (a.number[i] < 0) { work += (inside[i]) * move; v[i] = move / h; }         // and of what holds it, when it moves
        }
        lost += part;
        u = w;
        return true;
    };
    for (int k = 1; k <= steps; k++) {
        const double time = k * whole;
        if (!advance((k - 1) * whole, whole, 6)) return fail("A step did not find its result. Use more steps, or smaller forces");
        note(time, energy + floorNow);
        if (k == steps || k * (long long)frames / steps != (k - 1) * (long long)frames / steps) { keep(time); if (movie.frames.size() % 25 == 0 && k < steps) send(movie); }
    }
    movie.finished = true;
    send(movie);
}

// ------------------------------------------------------------------ For the drawing

std::shared_ptr<FemSolution> BendSolution::seen(double times, const std::vector<dvec2>* another) const {
    auto out = std::make_shared<FemSolution>();
    auto now = std::make_shared<Mesh>(*mesh);
    const std::vector<dvec2>& go = another ? *another : moved;
    dvec2 a(1e300), b(-1e300);
    std::vector<char> firm(now->points.size(), 0);
    for (size_t t = 0; t < mesh->triangles.size(); t++) if (smooth[t * 6] >= 0) for (const int v : mesh->triangles[t].v) firm[v] = 1;
    for (size_t v = 0; v < now->points.size(); v++) {
        if (firm[v]) now->points[v] += go[v] * (times / problem.unit);
        a = glm::min(a, now->points[v]); b = glm::max(b, now->points[v]);
    }
    const bool round = problem.shape == BendProblem::Round;
    if (round) a.x = 0;
    now->radius = std::max(mesh->radius, glm::length(b - a) / 2);
    if (now->radius > mesh->radius * 1.0001) now->center = round ? dvec2(0, (a.y + b.y) / 2) : (a + b) * 0.5;
    if (round) now->radius = std::max({now->radius, b.x, glm::length(b - now->center)});
    out->mesh = now;
    out->problem.kind = FemProblem::Solid; out->problem.axial = round; out->problem.unit = problem.unit; out->problem.depth = problem.depth;
    out->problem.parts.resize(problem.parts.size());
    out->value.resize(go.size());
    for (size_t v = 0; v < go.size(); v++) out->value[v] = firm[v] ? Complex(go[v].x, go[v].y) : Complex(0);
    out->field.push_back({0, 0});
    for (const Stress& s : stress) out->field.push_back({Complex(s.x, s.y), Complex(s.xy, s.z)});
    out->smooth.resize(smooth.size());
    for (size_t i = 0; i < smooth.size(); i++) out->smooth[i] = smooth[i] + 1;
    out->parts.resize(problem.parts.size());
    out->error2 = error2; out->warning = warning; out->error = error;
    locate(*out);
    return out;
}

// ------------------------------------------------------------------ The forces of a field

std::vector<dvec2> pushOf(const FemSolution& s) {
    const FemProblem& f = s.problem;
    const Mesh& mesh = *s.mesh;
    std::vector<dvec2> out(mesh.points.size(), dvec2(0));
    const bool magnetic = f.kind == FemProblem::Magnetic, alternating = magnetic && f.frequency > 0, axial = f.axial;
    if (!magnetic && f.kind != FemProblem::Electric) return out;
    // The energy that is missing for each B in iron that saturates
    std::map<int, Values> tables;
    std::vector<double> tops(f.parts.size(), 0);
    for (size_t r = 0; r < f.parts.size(); r++) if (const FemMaterial& m = f.parts[r].material; magnetic && !alternating && m.saturation > 0 && m.mu > 1) {
        Values& t = tables[(int)r];
        const int N = 2000;
        tops[r] = std::max(3 * m.saturation, 1.2 * s.highest);
        double before = 0, h = 0, slope = 0;
        t.push_back(0);
        for (int i = 1; i <= N; i++) { magnetize(m, tops[r] * i / N, h, slope); double middle; magnetize(m, tops[r] * (i - 0.5) / N, middle, slope); t.push_back(t.back() + (before + 4 * middle + h) / 6 * tops[r] / N); before = h; }
    }
    const int count = (int)mesh.triangles.size();
    std::vector<std::array<dvec2, 6>> parts(count);
    parallelFor((count + 255) / 256, [&](int block) {
        for (int t = block * 256; t < std::min(count, (block + 1) * 256); t++) {
            const auto& e = mesh.triangles[t];
            parts[t].fill(dvec2(0));
            dvec2 c[6];
            for (int i = 0; i < 6; i++) c[i] = mesh.points[e.v[i]] * f.unit;
            const FemPart* q = e.region < 0 ? nullptr : &f.parts[e.region];
            for (int k = 0; k < 7; k++) {
                const Spot p = spot(c, QUAD[k][0], QUAD[k][1], QUAD[k][2]);
                const double w = p.w * (axial ? 2 * PI * p.p.x : f.depth) * (alternating ? 0.5 : 1);
                Complex dx(0), dy(0), a(0);
                for (int i = 0; i < 6; i++) { dx += s.value[e.v[i]] * p.g[i].x; dy += s.value[e.v[i]] * p.g[i].y; a += s.value[e.v[i]] * p.n[i]; }
                Complex b[2], h[2];              // flow and force of the field
                double energy;                   // without it, and with the two of them
                if (magnetic) {
                    if (axial) { b[0] = -dy; b[1] = dx + a / p.p.x; } else { b[0] = dy; b[1] = -dx; }
                    const double nu = 1 / (MU0 * (q ? q->material.mu : 1));
                    const dvec2 own = q ? q->material.remanence : dvec2(0);
                    h[0] = nu * (b[0] - own.x); h[1] = nu * (b[1] - own.y);
                    if (e.region >= 0 && tops[e.region] > 0) {
                        const double size = std::hypot(b[0].real(), b[1].real());
                        const Values& table = tables.at(e.region);
                        double strength, slope;
                        magnetize(q->material, size, strength, slope);
                        for (int i = 0; i < 2; i++) h[i] = size > 0 ? strength * b[i] / size : 0.0;
                        const double at = std::min(size / tops[e.region] * (table.size() - 1), table.size() - 1.001);
                        energy = strength * size - (table[(size_t)at] + (at - std::floor(at)) * (table[(size_t)at + 1] - table[(size_t)at]));
                    } else energy = (h[0] * std::conj(b[0]) + h[1] * std::conj(b[1])).real() - 0.5 * nu * (std::norm(b[0] - own.x) + std::norm(b[1] - own.y));
                } else {
                    h[0] = -dx; h[1] = -dy;
                    const double eps = EPS0 * (q ? q->material.epsilon : 1);
                    b[0] = eps * h[0]; b[1] = eps * h[1];
                    energy = 0.5 * (h[0] * b[0] + h[1] * b[1]).real();
                }
                for (int i = 0; i < 6; i++) {
                    const Complex along = std::conj(b[0]) * p.g[i].x + std::conj(b[1]) * p.g[i].y;
                    parts[t][i] -= w * dvec2((h[0] * along).real() - energy * p.g[i].x - (axial ? energy * p.n[i] / p.p.x : 0), (h[1] * along).real() - energy * p.g[i].y);
                }
            }
        }
    });
    for (int t = 0; t < count; t++) for (int i = 0; i < 6; i++) out[mesh.triangles[t].v[i]] += parts[t][i];
    return out;
}
