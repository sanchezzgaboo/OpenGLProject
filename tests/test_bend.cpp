// Solids that bend, against formulas. With a word only that part is done: still, large, vibrates, time, field
#include "physics/fem/bend.h"
#include "physics/fem/materials.h"
#include "base/background.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

using glm::dvec2;
static const double PI = 3.14159265358979323846;
static int passed = 0, total = 0;
static bool check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    const bool good = std::fabs(value - expected) <= tolerance * std::max(std::fabs(expected), 1e-300);
    if (good) passed++;
    std::printf("%s%-52s %14.7g  %14.7g   %.2g %%\n", good ? "" : "FAILED ", name.c_str(), value, expected, 100 * (value / expected - 1));
    return good;
}
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED %s\n", name.c_str()); }

static MeshRegion region(std::vector<std::function<double(double, double)>> sides) {
    MeshRegion r;
    for (const auto& s : sides) r.sides.push_back([s](const double* x, const double* y, int n, double* out) { for (int i = 0; i < n; i++) out[i] = s(x[i], y[i]); });
    return r;
}
static MeshRegion box(double a, double b, double c, double d) { return region({[=](double x, double) { return std::max(a - x, x - b); }, [=](double, double y) { return std::max(c - y, y - d); }}); }
static MeshRegion disk(double x0, double y0, double r) { return region({[=](double x, double y) { return (x - x0) * (x - x0) + (y - y0) * (y - y0) - r * r; }}); }
static MeshRegion ring(double a, double b) { return region({[=](double x, double y) { return x * x + y * y - b * b; }, [=](double x, double y) { return a * a - x * x - y * y; }}); }
static BendPart of(double young, double poisson, double density = 0, double expands = 0) { BendPart q; q.material = {young, poisson, density, expands, 0}; return q; }
static BendPart held(BendPart q, bool x = true, bool y = true) { if (x) q.stays[0] = 0; if (y) q.stays[1] = 0; return q; }
static BendPart fluid(double pressure) { BendPart q; q.solid = false; q.pressure = pressure; return q; }

static MeshRequest shapes(std::vector<MeshRegion> r, bool half = false, double side = 0) {
    MeshRequest q; q.regions = r; q.half = half;
    if (side > 0) { q.sides.assign(r.size() + 1, side); q.sides.back() = 0; }
    return q;
}
static std::shared_ptr<BendSolution> solve(const std::string& name, const BendProblem& p, const MeshRequest& q, double error = 0.003, int most = 12000, int modes = 0) {
    const auto start = std::chrono::steady_clock::now();
    Mesher mesher(q);
    const auto s = solveBend(p, mesher, error, most, modes);
    std::printf("-- %s: %d triangles, %d unknowns, error %.2g %%, %d tries, %.0f ms %s%s\n", name.c_str(), (int)s->mesh->triangles.size(), s->unknowns, 100 * std::sqrt(s->error2), s->tries,
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count(), s->error.c_str(), s->warning.c_str());
    return s;
}
static bool look(const BendSolution& s, dvec2 at, dvec2& moved, BendSolution::Stress& t) {
    const auto f = s.seen(0);
    std::complex<double> v; FemSolution::Field g; int r;
    if (!f->at(at, v, g, r) || r < 0) { std::printf("nothing at %g %g\n", at.x, at.y); return false; }
    moved = {v.real(), v.imag()}; t = {g.x.real(), g.x.imag(), g.y.real(), g.y.imag()};
    return true;
}

static void still() {
    dvec2 u; BendSolution::Stress t;
    {
        // A bar that hangs. Without the effect of Poisson it is exact
        BendProblem p; p.falls = {0, -9.81}; p.parts = {of(1e6, 0, 1000), held(of(1e6, 0, 1000))};
        const auto s = solve("bar that hangs", p, shapes({box(-0.1, 0.1, 0, 2), box(-0.1, 0.1, 2, 2.2)}));
        if (look(*s, {0.0, 0.0005}, u, t)) check("bar that hangs, m", u.y, -1000 * 9.81 * 4 / 2 / 1e6, 1e-5);
        check("what holds it, N", s->parts[1].holds.y, 1000 * 9.81 * (0.4 + 0.04), 1e-6);
        check("nothing at its side", std::fabs(s->parts[1].holds.x) < 1e-6);
    }
    {
        // A shelf with its weight: Timoshenko, with the shear
        const double L = 1, h = 0.1, E = 200e9, v = 0.3, q = 7850 * 9.81 * h, I = h * h * h / 12, G = E / 2 / (1 + v);
        BendProblem p; p.falls = {0, -9.81}; p.parts = {of(E, v, 7850), held(of(E, v, 0))};
        const auto s = solve("shelf", p, shapes({box(0, L, 0, h), box(-0.1, 0, -0.1, 0.2)}));
        if (look(*s, {L - 1e-4, h / 2}, u, t)) check("shelf with its weight, m", u.y, -(q * L * L * L * L / 8 / E / I + 1.2 * q * L * L / 2 / G / h), 0.003);
        if (look(*s, {L / 2, h - 1e-6}, u, t)) check("stress of its upper side, Pa", t.x, q * L * L / 8 / I * h / 2, 0.01);
        check("moment that holds it", s->parts[1].torque + 0, -(-q * L * (L / 2 + 0.05)), 0.002);
    }
    for (const int shape : {BendProblem::Thin, BendProblem::Thick}) {
        // Lame: a tube with pressure inside, that nothing holds
        const double a = 1, b = 2, P = 1e6, E = 70e9, v = 0.33;
        BendProblem p; p.shape = shape; p.unit = 0.01; p.parts = {of(E, v), fluid(P)};
        const auto s = solve(shape ? "long tube" : "ring", p, shapes({disk(0, 0, b), disk(0, 0, a)}), 0.002);
        if (look(*s, {a + 1e-5, 0}, u, t)) {
            const double C = P * a * a / (b * b - a * a), k = shape ? (1 + v) * ((1 - 2 * v) + b * b / (a * a)) : (1 - v) + (1 + v) * b * b / (a * a);
            check("stress around the hole, Pa", t.y, C * (1 + b * b / (a * a)), 0.003);
            check("stress through it, Pa", t.x, -P, 0.004);
            check("how much it grows, m", u.x, C * k * a * p.unit / E, 0.001);
            if (shape) check("stress along it, Pa", t.z, v * 2 * C, 0.003); else check("nothing along it", t.z == 0);
        }
        check("nothing holds it", s->loose == 3);
        check("its middle does not move", glm::length(s->parts[0].mean) < 1e-6 * s->farthest);
    }
    {
        // A ball with pressure inside, as a shape that turns
        const double a = 1, b = 1.5, P = 2e5, E = 5e6, v = 0.45;
        BendProblem p; p.shape = BendProblem::Round; p.unit = 0.1; p.parts = {of(E, v), fluid(P)};
        const auto s = solve("hollow ball", p, shapes({disk(0, 0, b), disk(0, 0, a)}, true), 0.002);
        const double a3 = a * a * a, b3 = b * b * b, C = P * a3 / (b3 - a3), k = C * ((1 - 2 * v) + (1 + v) * b3 / (2 * a3)) * a * p.unit / E;
        if (look(*s, {a + 1e-5, 0}, u, t)) { check("ball, how much it grows", u.x, k, 0.001); check("stress around", t.z, C * (1 + b3 / (2 * a3)), 0.006); check("the other one", t.y, C * (1 + b3 / (2 * a3)), 0.006); }
        if (look(*s, {1e-6, a + 2e-4}, u, t)) { check("the same at its pole", u.y, k, 0.001); check("and its stress there", t.z, C * (1 + b3 / (2 * a3)), 0.02); }
        check("one way to move", s->loose == 1);
    }
    {
        // A plate with a hole that is a fifth of its width: 3.14 times the stress far away (Howland, 1930)
        BendProblem p; p.parts = {of(200e9, 0.3), {}, fluid(-1e6), fluid(-1e6)}; p.parts[1].solid = false;
        const auto s = solve("plate with a hole", p, shapes({box(-10, 10, -2.5, 2.5), disk(0, 0, 0.5), box(-10.5, -10, -2.5, 2.5), box(10, 10.5, -2.5, 2.5)}), 0.002, 20000);
        check("largest stress by the hole", s->parts[0].highest, 3.14e6, 0.01);
        check("it is over the hole", std::fabs(s->parts[0].where.x) < 0.05 && std::fabs(std::fabs(s->parts[0].where.y) - 0.5) < 0.02);
    }
    {
        // Heat
        BendProblem p; p.parts = {of(100e9, 0.3, 0, 2e-5)}; p.parts[0].warmer = 100;
        const auto s = solve("warm plate", p, shapes({box(0, 2, 0, 1)}));
        dvec2 q;
        if (look(*s, {1.999, 0.5}, u, t) && look(*s, {0.001, 0.5}, q, t)) check("a warm plate is longer", u.x - q.x, 2e-5 * 100 * 1.998, 1e-6);
        check("without stress", s->highest < 1);
        p.parts = {of(100e9, 0.3, 0, 2e-5), held(of(100e9, 0.3, 0, 2e-5), true, false), held(of(100e9, 0.3, 0, 2e-5), true, false)}; for (BendPart& b : p.parts) b.warmer = 100;
        const auto w = solve("warm plate between walls", p, shapes({box(0, 2, 0, 1), box(-0.2, 0, 0, 1), box(2, 2.2, 0, 1)}));
        if (look(*w, {1, 0.5}, u, t)) check("between two walls, Pa", t.x, -100e9 * 2e-5 * 100, 1e-4);
        check("it can slide", w->loose == 1);
        // Two metals: Timoshenko, 1925
        const double L = 50, h = 1, da = 10e-6, T = 80;
        BendProblem m; m.unit = 0.001; m.parts = {of(100e9, 0.3, 0, 20e-6), of(100e9, 0.3, 0, 10e-6)}; for (BendPart& b : m.parts) b.warmer = T;
        const auto b = solve("two metals", m, shapes({box(0, L, 0, h / 2), box(0, L, h / 2, h)}));
        dvec2 c;
        if (look(*b, {L - 1e-3, h / 2}, u, t) && look(*b, {L / 2, h / 2}, q, t) && look(*b, {1e-3, h / 2}, c, t)) check("two metals, how much they bend", (u.y + c.y) / 2 - q.y, 1.5 * da * T / (h * 1e-3) * std::pow(L * 1e-3, 2) / 8, 0.004);
    }
    {
        // Rubber that almost does not change its volume, pushed by a plate that moves
        BendProblem p; p.shape = BendProblem::Thick; p.unit = 0.01; p.parts = {of(5e6, 0.499), held(of(1e9, 0.3), false, true), held(of(1e9, 0.3), false, true)}; p.parts[2].stays[1] = -0.0005;
        const auto s = solve("rubber", p, shapes({box(-1, 1, 0, 1), box(-1, 1, -0.2, 0), box(-1, 1, 1, 1.2)}), 0.003);
        // It slides in x with the plates, so the plates cannot slide over it: they are glued. The force is larger than the one of a free piece
        const double free = 5e6 / (1 - 0.499 * 0.499) * 0.05 * 0.02;
        check("rubber between plates is harder than free", -s->parts[2].holds.y > 1.02 * free && -s->parts[2].holds.y < 2 * free);
        check("the two plates have the same force", s->parts[1].holds.y, -s->parts[2].holds.y, 1e-6);
    }
}

// A thin strip of 1 m by h, held at its left side. The force is on the points of its end
struct Strip { std::shared_ptr<Mesh> mesh; BendProblem p; std::vector<int> end; double EI; };
static Strip strip(double h, double side, double E = 1e9, double density = 1000) {
    Strip s;
    MeshRequest q = shapes({box(0, 1, -h / 2, h / 2), box(-0.05, 0, -h / 2, h / 2)}, false, side);
    s.mesh = std::make_shared<Mesh>(Mesher(q).mesh());
    s.p.parts = {of(E, 0, density), held(of(E, 0, density))};
    s.p.push.assign(s.mesh->points.size(), dvec2(0));
    s.EI = E * h * h * h / 12;
    for (const auto& b : s.mesh->borders) if (std::fabs(s.mesh->points[b.side.a].x - 1) < 1e-6 && std::fabs(s.mesh->points[b.side.b].x - 1) < 1e-6) {
        const double l = glm::length(s.mesh->points[b.side.a] - s.mesh->points[b.side.b]) / h;
        s.p.push[b.side.a].y += l / 6; s.p.push[b.side.b].y += l / 6; s.p.push[b.side.middle].y += 4 * l / 6;
    }
    double sum = 0;
    for (const dvec2& f : s.p.push) sum += f.y;
    check("all the force is on the end", sum, 1, 1e-4);
    return s;
}
static dvec2 endOf(const Strip& s, const std::vector<dvec2>& moved) { dvec2 m(0); for (size_t v = 0; v < moved.size(); v++) m += s.p.push[v].y * moved[v]; return m; }

static void large() {
    {
        // The elastica: numbers of Mattiasson, 1981
        const Strip s = strip(0.01, 0.01);
        for (const auto& [load, down, back] : {std::tuple(1.0, 0.30172, 0.05643), {2.0, 0.49346, 0.16064}, {5.0, 0.71379, 0.38763}, {10.0, 0.81061, 0.55500}}) {
            BendProblem p = s.p; p.large = true;
            for (dvec2& f : p.push) f.y *= -load * s.EI;
            const auto a = solveBend(p, s.mesh);
            const dvec2 e = endOf(s, a->moved);
            check("strip that bends a lot, down (" + std::to_string((int)load) + ")", -e.y, down, 0.002);
            check("and back", -e.x, back, 0.003);
            if (!a->warning.empty()) std::printf("%s\n", a->warning.c_str());
        }
        // With small forces both strains are the same
        BendProblem p = s.p;
        for (dvec2& f : p.push) f.y *= -0.001 * s.EI;
        const auto a = solveBend(p, s.mesh);
        p.large = true;
        const auto b = solveBend(p, s.mesh);
        check("a small force, with both strains", endOf(s, a->moved).y, endOf(s, b->moved).y, 1e-5);
    }
    {
        // A load along it makes it softer, until it folds: Euler
        const Strip s = strip(0.02, 0.02);
        const double fold = PI * PI * s.EI / 4;
        double free = 0;
        for (const double part : {0.0, 0.5, 0.9}) {
            BendProblem p = s.p; p.large = true;
            for (dvec2& f : p.push) f = {-f.y * part * fold, 0};
            const auto a = solveBend(p, s.mesh, 1);
            if (part == 0) free = a->modes[0].hertz;
            else {
                // The exact one of a thin column: the first place where this is 0
                const double load = part * PI * PI / 4;
                const auto f = [&](double a) { const double b = std::sqrt(load + a * a), c = std::cos(b), s1 = std::sin(b), ch = std::cosh(a), sh = std::sinh(a); return (a * a * ch + b * b * c) * (a * b * b * ch + a * a * a * c) - (a * a * sh + a * b * s1) * (a * b * b * sh - a * a * b * s1); };
                double low = 0.01, high = low;
                while (f(high) * f(low) > 0) high += 0.01;
                low = high - 0.01;
                for (int i = 0; i < 60; i++) { const double m = (low + high) / 2; (f(m) * f(low) > 0 ? low : high) = m; }
                check("a column with " + std::to_string((int)(100 * part + 0.5)) + " % of the load of Euler", a->modes[0].hertz / free, low * std::sqrt(load + low * low) / (1.87510407 * 1.87510407), 0.004);
            }
        }
    }
    {
        // Pressure that follows the side: a thin ring grows as a balloon. With this law of the material the stress is known
        const double E = 1e6, h = 0.05, P = 5e3;
        BendProblem p; p.large = true; p.parts = {of(E, 0), fluid(P)};
        const auto s = solve("balloon", p, shapes({disk(0, 0, 1 + h / 2), disk(0, 0, 1 - h / 2)}), 0.003);
        dvec2 u; BendSolution::Stress t;
        double k = 1;                            // k: how many times larger. P (r k - h/2) = E (1 - 1/k^2)/2 k h
        for (int i = 0; i < 200; i++) k = 1 / std::sqrt(1 - 2 * P * (1 - h / 2 / k) / (E * h));
        if (look(*s, {1, 0}, u, t)) check("balloon, how much it grows", u.x, k - 1, 0.01);
    }
    {
        // A wide block of rubber that is pressed to 70 % and pulled to the double, between two plates where it slides (a narrow one goes to a side, as a column). The law gives how wide it is, q, and its force
        const double E = 5e6, poisson = 0.45, G = E / 2 / (1 + poisson), L = E * poisson / (1 + poisson) / (1 - 2 * poisson);
        for (const double k : {0.7, 2.0}) {
            BendProblem p; p.large = true; p.parts = {of(E, poisson), of(E, poisson), of(E, poisson)};
            p.parts[1].stays[1] = 0; p.parts[2].stays[1] = k - 1;
            const auto s = solve(k < 1 ? "pressed" : "pulled", p, shapes({box(-1.5, 1.5, 0, 1), box(-1.5, 1.5, -0.01, 0), box(-1.5, 1.5, 1, 1.01)}), 0.02);
            double q = 1;                        // squared
            for (int i = 0; i < 200; i++) q -= (G * (q - 1) + L / 2 * std::log(k * k * q * q)) / (G + L / q);
            const double J = std::log(k * q), force = 3 * k * (G * (1 - 1 / k / k) + L * J / k / k);
            check(k < 1 ? "rubber that is pressed to 70 %, N" : "rubber that is pulled to the double, N", s->parts[2].holds.y, force, 0.01);
        }
    }
}

static void vibrates() {
    {
        const double h = 0.02;
        const Strip s = strip(h, 0.02, 70e9, 2700);
        const auto a = solveBend(s.p, s.mesh, 4);
        const double f = std::sqrt(s.EI / (2700 * h)) / (2 * PI);
        check("first way of a strip that is held, Hz", a->modes[0].hertz, 1.87510407 * 1.87510407 * f, 0.002);
        check("second", a->modes[1].hertz, 4.69409113 * 4.69409113 * f, 0.004);
        check("third", a->modes[2].hertz, 7.85475744 * 7.85475744 * f, 0.01);
    }
    {
        const double h = 0.01, E = 200e9;
        BendProblem p; p.parts = {of(E, 0.3, 7850)};
        const auto s = solve("free bar", p, shapes({box(0, 1, 0, h)}, false, 0.01), 0.003, 12000, 3);
        const double f = std::sqrt(E * h * h / 12 / 7850) / (2 * PI);
        check("free bar, as in a xylophone", s->modes[0].hertz, 4.73004074 * 4.73004074 * f, 0.002);
        check("its second one", s->modes[1].hertz, 7.85320462 * 7.85320462 * f, 0.004);
        // A ring, that becomes an ellipse
        const double R = 1, t = 0.04;
        const auto r = solve("ring", p, shapes({ring(R - t / 2, R + t / 2)}, false, 0.04), 0.003, 12000, 2);
        check("a ring that becomes an ellipse", r->modes[0].hertz, std::sqrt(36 / 5.0 * E * t * t / 12 / 7850) / (R * R) / (2 * PI), 0.003);
        check("in two directions", r->modes[1].hertz, r->modes[0].hertz, 1e-3);
    }
    {
        // Along its axis, as a shape that turns: a rod that is free at both ends
        BendProblem p; p.shape = BendProblem::Round; p.parts = {of(200e9, 0.3, 7850)};
        const auto s = solve("free rod", p, shapes({box(0, 0.02, -0.5, 0.5)}, true, 0.012), 0.003, 12000, 1);
        check("sound along a rod", s->modes[0].hertz, std::sqrt(200e9 / 7850) / 2, 0.001);
    }
}

static void time() {
    {
        // The weight appears at once: it goes to about the double, and it returns
        BendProblem p; p.falls = {0, -9.81}; p.parts = {of(1e9, 0.3, 1000), held(of(1e9, 0.3, 1000))};
        const auto mesh = std::make_shared<Mesh>(Mesher(shapes({box(0, 1, 0, 0.05), box(-0.1, 0, -0.05, 0.1)}, false, 0.05)).mesh());
        const auto rest = solveBend(p, mesh);
        BendMovie m;
        const auto start = std::chrono::steady_clock::now();
        moveBend(p, mesh, 0, 400, 100, [&](const BendMovie& q) { m = q; });
        std::printf("-- shelf in time: %d unknowns, %.2f s, %s\n", (int)mesh->points.size() * 2, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), m.error.c_str());
        double lowest = 0, wrong = 0, most = 0, when = 0;
        for (size_t i = 0; i < m.times.size(); i++) {
            if (m.means[i][0].y < lowest) { lowest = m.means[i][0].y; when = m.times[i]; }
            most = std::max(most, m.kinetic[i]); wrong = std::max(wrong, std::fabs(m.kinetic[i] + m.elastic[i] - m.work[i]));
        }
        check("a sudden weight bends it the double", lowest, 2 * rest->parts[0].mean.y, 0.03);
        check("energy that appears or disappears", wrong < 1e-9 * most);
        double half = 0;
        for (size_t i = 1; i < m.times.size() && !half; i++) if (m.times[i] > 0.3 / m.first && m.means[i][0].y > m.means[i - 1][0].y) half = m.times[i - 1];
        check("half a turn of its first way", half * m.first, 0.5, 0.05);
        (void)when;
        // It stops little by little
        p.damping = 0.05;
        moveBend(p, mesh, 0, 800, 100, [&](const BendMovie& q) { m = q; });
        std::vector<double> peaks;
        for (size_t i = 1; i + 1 < m.times.size(); i++) if (m.means[i][0].y < m.means[i - 1][0].y && m.means[i][0].y <= m.means[i + 1][0].y) peaks.push_back(rest->parts[0].mean.y - m.means[i][0].y);
        check("some turns were found", peaks.size() > 4);
        if (peaks.size() > 4) check("how much it stops in each turn", peaks[3] / peaks[2], std::exp(-2 * PI * 0.05 / std::sqrt(1 - 0.05 * 0.05)), 0.02);
        check("the lost energy", m.work.back() - m.lost.back() - m.kinetic.back() - m.elastic.back() < 1e-9 * m.lost.back() && m.lost.back() > 0);
    }
    {
        // A bar that nothing holds turns after a push at its sides, and it does not lose its energy. Its length is the same one
        BendProblem p; p.large = true; p.parts = {of(1e8, 0.3, 1000)};
        const auto mesh = std::make_shared<Mesh>(Mesher(shapes({box(-0.5, 0.5, -0.05, 0.05)}, false, 0.06)).mesh());
        const double push = 0.02;
        p.push.assign(mesh->points.size(), dvec2(0));
        p.pushAt = [&](double t, std::vector<dvec2>& f) { for (size_t v = 0; v < f.size(); v++) { const dvec2 q = mesh->points[v]; f[v] = t < push && std::fabs(q.x) <= 0.5 && std::fabs(q.y) <= 0.05 ? dvec2(-q.y, q.x) * (1200 * std::sin(PI * t / push)) : dvec2(0); } };
        BendMovie m;
        const auto start = std::chrono::steady_clock::now();
        moveBend(p, mesh, 0.3, 600, 60, [&](const BendMovie& q) { m = q; });
        std::printf("-- bar that turns: %d unknowns, %.2f s, %d tries, %s\n", (int)mesh->points.size() * 2, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), m.tries, m.error.c_str());
        size_t from = 0;
        while (from < m.times.size() && m.times[from] < push * 1.01) from++;
        const double energy = m.kinetic[from] + m.elastic[from];
        double wrong = 0;
        for (size_t i = from; i < m.times.size(); i++) wrong = std::max(wrong, std::fabs(m.kinetic[i] + m.elastic[i] - energy));
        check("a bar that turns keeps its energy", wrong < 1e-8 * energy);
        // How much it turned
        size_t a = 0, b = 0;
        for (size_t v = 0; v < mesh->points.size(); v++) if (std::fabs(mesh->points[v].y) <= 0.0501) { if (mesh->points[v].x < mesh->points[a].x || std::fabs(mesh->points[a].y) > 0.0501) if (std::fabs(mesh->points[v].x) <= 0.5001) a = v; if (std::fabs(mesh->points[v].x) <= 0.5001 && (mesh->points[v].x > mesh->points[b].x || std::fabs(mesh->points[b].x) > 0.5001)) b = v; }
        double turned = 0, last = 0;
        for (size_t f = 0; f < m.frames.size(); f++) { const dvec2 d = mesh->points[b] + dvec2(m.moved[f][b]) - mesh->points[a] - dvec2(m.moved[f][a]); double angle = std::atan2(d.y, d.x); while (angle < last - PI) angle += 2 * PI; last = angle; turned = angle; if (f + 1 == m.frames.size()) check("its length is the same one", glm::length(d), glm::length(mesh->points[b] - mesh->points[a]), 0.01); }
        check("it gave more than a turn", turned > 2 * PI);
        std::printf("   it turned %.4g degrees\n", turned * 180 / PI);
    }
    {
        // A ball that falls on a floor
        BendProblem p; p.large = true; p.falls = {0, -9.81}; p.floor = 0; p.unit = 0.01; p.parts = {of(1e6, 0.45, 1000)};
        const auto mesh = std::make_shared<Mesh>(Mesher(shapes({disk(0, 15, 3)}, false, 1)).mesh());
        BendMovie m;
        const auto start = std::chrono::steady_clock::now();
        moveBend(p, mesh, 0.45, 900, 90, [&](const BendMovie& q) { m = q; });
        std::printf("-- ball: %d unknowns, %.2f s, %d tries, %s\n", (int)mesh->points.size() * 2, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), m.tries, m.error.c_str());
        double wrong = 0, most = 0, low = 0, high = -1e9, when = 0;
        for (size_t i = 0; i < m.times.size(); i++) {
            wrong = std::max(wrong, std::fabs(m.kinetic[i] + m.elastic[i] - m.work[i])); most = std::max(most, m.kinetic[i]);
            if (m.means[i][0].y < low) { low = m.means[i][0].y; when = m.times[i]; }
            if (when > 0 && m.times[i] > when) high = std::max(high, (double)m.means[i][0].y);
            if (std::fabs(m.times[i] - 0.1) < 1e-9) check("it falls", m.means[i][0].y, -9.81 * 0.1 * 0.1 / 2, 1e-4);
        }
        check("it touches the floor", low < -0.12 && low > -0.14);
        check("the energy of a bounce", wrong < 1e-7 * most);
        std::printf("   lowest %.4g cm, and it returns to %.4g cm\n", low * 100, high * 100);
        check("it returns, but a bit less, because it vibrates", high < 0 && high > -0.03);
    }
}

static void field() {
    // The forces of each point, all together, are the force of the body
    const auto whole = [](const FemSolution& s, int region) {
        const auto push = pushOf(s);
        std::vector<char> mine(push.size(), 0);
        for (const auto& t : s.mesh->triangles) if (t.region == region) for (const int v : t.v) mine[v] = 1;
        dvec2 f(0);
        for (size_t v = 0; v < push.size(); v++) if (mine[v]) f += push[v];
        return f;
    };
    {
        FemProblem p; p.unit = 0.01; p.parts.resize(2); p.parts[0].material.mu = 1.05; p.parts[0].material.remanence = {0, 1.3}; p.parts[1].material.mu = 1500; p.parts[1].material.saturation = 2.05;
        Mesher mesher(shapes({box(-1, 1, 0, 1), box(-1.5, 1.5, -1.2, -0.5)}));
        const auto s = solveFem(p, mesher, 0.003, 12000);
        check("a magnet over steel, N/m", whole(*s, 0).y, s->parts[0].force.y, 1e-6);
        check("the steel, that saturates", whole(*s, 1).y, s->parts[1].force.y, 1e-6);
    }
    {
        FemProblem p; p.kind = FemProblem::Electric; p.unit = 0.001; p.parts.resize(2); for (FemPart& q : p.parts) q.metal = true; p.parts[0].volts = 100;
        Mesher mesher(shapes({box(-5, 5, 0.5, 1), box(-5, 5, -1, -0.5)}));
        const auto s = solveFem(p, mesher, 0.003, 12000);
        check("two plates with a voltage", whole(*s, 0).y, s->parts[0].force.y, 1e-6);
    }
    {
        // A long solenoid pushes its wire outwards: the pressure is B^2 / 2 mu0, and the stress of the wire is the one of a thin tube
        const double B = 0.5, I = B / (4e-7 * PI) * 0.4;                 // A turns of 40 cm
        FemProblem p; p.axial = true; p.unit = 0.01; p.parts.resize(1); p.parts[0].amperes = I; p.parts[0].driven = true;
        const auto mesh = std::make_shared<Mesh>(Mesher(shapes({box(4.9, 5.1, -20, 20)}, true, 0.2)).mesh());
        const auto s = solveFem(p, mesh);
        BendProblem q; q.shape = BendProblem::Round; q.unit = 0.01; q.parts = {of(120e9, 0.34)};
        q.push = pushOf(*s);
        const auto b = solveBend(q, mesh);
        dvec2 u; BendSolution::Stress t;
        std::complex<double> v; FemSolution::Field g; int r;
        s->at({0.01, 0}, v, g, r);
        const double in = g.y.real();
        if (look(*b, {5, 0}, u, t)) check("stress in the wire of a solenoid, Pa", t.z, in * in / (8e-7 * PI) * 0.05 / 0.002, 0.03);
        std::printf("   %.4g T in the middle\n", in);
    }
    {
        // Slow air around a cylinder, Reynolds 20 and 40: the force of Dennis and Chang (1970), 2.045 and 1.522. And at 40, the part of its pressure, 0.998
        BendProblem p; p.unit = 0.01; p.parts = {of(1e9, 0.3)};
        const auto force = [&](const char* name, const MeshRequest& q, double unit, dvec2 wind, double tall) {
            const auto mesh = std::make_shared<Mesh>(Mesher(q).mesh());
            const auto since = std::chrono::steady_clock::now();
            p.unit = unit;
            const auto s = breezeOf(p, *mesh, {}, wind, false, 1);
            std::vector<dvec2> push;
            if (s->error.empty()) s->on(p, *mesh, {}, push, s->parts);
            dvec2 sum(0), all = s->whole();
            for (const auto& f : push) sum += f;
            const double by = 0.5 * s->density * glm::dot(wind, wind) * tall * unit;
            std::printf("   %s: Reynolds %.4g, force %.4f, %.4f to a side, %d triangles, %d rounds, %.1f s %s\n", name, s->reynolds, all.x / by, all.y / by, s->air ? (int)s->air->mesh->triangles.size() : 0, s->rounds, std::chrono::duration<double>(std::chrono::steady_clock::now() - since).count(), s->error.c_str());
            check("the forces of the points are the same one", glm::length(sum - all) < 1e-9 * glm::length(all));
            return std::pair(s, all.x / by);
        };
        const double slow = 1.516e-5 / 0.01;
        const auto a = force("cylinder", shapes({disk(0, 0, 0.5)}, false, 0.05), 0.01, {20 * slow, 0}, 1), b = force("cylinder", shapes({disk(0, 0, 0.5)}, false, 0.05), 0.01, {40 * slow, 0}, 1);
        check("air on a cylinder, Reynolds 20", a.second, 2.045, 0.02);
        check("air on a cylinder, Reynolds 40", b.second, 1.522, 0.02);
        // Fast air, against experiments with long bodies (Hoerner, 1965)
        const auto w = force("wall", shapes({box(0, 0.1, -2, 2)}, false, 0.1), 1, {10, 0}, 4), t = force("thin wall", shapes({box(0, 0.02, -2, 2)}, false, 0.1), 1, {10, 0}, 4);
        const auto q = force("square", shapes({box(-2, 2, -2, 2)}, false, 0.3), 1, {10, 0}, 4), d = force("disk", shapes({disk(0, 0, 2)}, false, 0.3), 1, {10, 0}, 4), l = force("long box", shapes({box(-6, 6, -2, 2)}, false, 0.3), 1, {10, 0}, 4);
        check("force on a wall in a wind", w.second, 2, 0.1); check("force on a thin wall", t.second, 2, 0.1); check("force on a square", q.second, 2.05, 0.25); check("force on a cylinder", d.second, 1.2, 0.1); check("force on a box three times longer", l.second, 1.3, 0.15);
        dvec2 v; double pressure = 0, turns;
        w.first->at({-0.01, 0}, v, pressure, turns);
        check("pressure in the middle of a wall", pressure, 60.2, 0.2);
    }
}

int main(int count, char** words) {
    std::string only;
    for (int i = 1; i < count; i++) only += std::string(words[i]) + " ";
    const auto wanted = [&](const char* name) { return only.empty() || only.find(name) != std::string::npos; };
    const auto start = std::chrono::steady_clock::now();
    if (wanted("still")) still();
    if (wanted("large")) large();
    if (wanted("vibrates")) vibrates();
    if (wanted("time")) time();
    if (wanted("field")) field();
    std::printf("%d of %d passed, in %.1f s\n", passed, total, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    Background::finish();
    return passed == total ? 0 : 1;
}
