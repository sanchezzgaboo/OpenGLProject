// Air that moves and heat, against exact solutions and well known results
//   tests_flow [group] [bricks along each side]
#include "physics/air/flow.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

static int passed = 0, total = 0;
static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    const double error = std::fabs(value - expected) / (expected != 0 ? std::fabs(expected) : 1);
    const bool good = error <= tolerance;
    passed += good;
    std::printf("%s%s: %.6g, expected %.6g (%.2g %%)\n", good ? "" : "FAILED: ", name.c_str(), value, expected, 100 * (expected != 0 ? (value - expected) / std::fabs(expected) : error));
}
static std::vector<double> even(double a, double b, int n) { std::vector<double> v; for (int i = 0; i <= n; i++) v.push_back(a + (b - a) * i / n); return v; }
// Smaller next to both ends
static std::vector<double> both(double a, double b, int n, double k = 0.8) { std::vector<double> v; for (int i = 0; i <= n; i++) { const double x = (double)i / n; v.push_back(a + (b - a) * (x - k * std::sin(2 * 3.14159265358979 * x) / (2 * 3.14159265358979))); } return v; }
static FlowProblem flat(std::vector<double> x, std::vector<double> y) {
    FlowProblem p;
    p.lines[0] = std::move(x); p.lines[1] = std::move(y); p.lines[2] = {0, 1};
    p.side[2][0] = p.side[2][1] = FlowProblem::Mirror;
    p.body.assign((p.lines[0].size() - 1) * (p.lines[1].size() - 1), -1);
    p.density = 1; p.capacity = 1; p.air = 0; p.expansion = 0;
    return p;
}
static void settle(FlowSolver& s, double tolerance, int most) {
    const auto start = std::chrono::steady_clock::now();
    while (s.s.rounds < most && s.s.error.empty() && (s.s.rounds < 5 || !s.still(tolerance))) s.round();
    s.results();
    std::printf("   %d bricks, %d rounds, %d steps of the pressure, %.1f s, last change %.2g, %.2g, lost %.2g %s\n", s.s.c[0] * s.s.c[1] * s.s.c[2], s.s.rounds, s.s.steps, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), s.s.moved, s.s.warmed, s.s.leak, s.s.error.c_str());
}
// Value of a line at a place, between its points
static double between(const std::vector<double>& x, const std::vector<double>& v, double at) { for (size_t i = 1; i < x.size(); i++) if (x[i] >= at) return v[i - 1] + (v[i] - v[i - 1]) * (at - x[i - 1]) / (x[i] - x[i - 1]); return v.back(); }

// Between two plates: the parabola of Poiseuille
static void channel(int n) {
    FlowProblem p = flat(even(0, 8, 2 * n), even(0, 1, n / 2));
    p.side[0][0] = FlowProblem::Wind; p.side[1][0] = p.side[1][1] = FlowProblem::Wall;
    p.wind = {1, 0, 0}; p.viscosity = 0.02;
    FlowSolver s(p);
    settle(s, 1e-6, 2000);
    double most = 0;
    for (int j = 0; j < s.s.c[1]; j++) most = std::max(most, s.s.u[0][s.s.at(s.s.c[0] - 1, j, 0)]);
    check("Speed in the middle of two plates", most, 1.5, 0.01);
    const int a = s.s.at(s.s.c[0] * 3 / 4, 3, 0), b = s.s.at(s.s.c[0] * 7 / 8, 3, 0);
    check("Pressure that it loses", s.s.p[a] - s.s.p[b], 12 * 0.02 * 1, 0.01);
}
// A box whose lid slides. O. Botella and R. Peyret, 1998: least speed in the vertical line of the middle, and limits of the horizontal one
static void lid(int n) {
    FlowProblem p = flat(both(0, 1, n), both(0, 1, n));
    for (int d = 0; d < 2; d++) p.side[d][0] = p.side[d][1] = FlowProblem::Wall;
    p.slides[1][1] = {1, 0, 0}; p.viscosity = 1e-3;
    FlowSolver s(p);
    settle(s, 1e-6, 4000);
    const auto& t = s.s;
    double least = 0, low = 0, high = 0;
    for (int j = 0; j < n; j++) least = std::min(least, t.u[0][t.at(n / 2, j, 0)]);
    for (int i = 0; i < n; i++) { const double v = t.u[1][t.at(i, n / 2, 0)]; low = std::min(low, v); high = std::max(high, v); }
    check("Lid that slides, Reynolds 1000: least horizontal speed", least, -0.38857, 0.02);
    check("Its largest vertical speed", high, 0.37694, 0.02);
    check("Its least vertical speed", low, -0.52707, 0.02);
}
// Air between a warm wall and a cold one. G. de Vahl Davis, 1983
static void warm(int n) {
    const double rayleigh[] = {1e4, 1e5, 1e6}, nusselt[] = {2.243, 4.519, 8.800};
    for (int k = 0; k < 3; k++) {
        FlowProblem p = flat(both(0, 1, n), both(0, 1, n));
        for (int d = 0; d < 2; d++) p.side[d][0] = p.side[d][1] = FlowProblem::Wall;
        p.warm[0][0] = 0.5; p.warm[0][1] = -0.5;
        const double prandtl = 0.71;
        p.viscosity = std::sqrt(prandtl / rayleigh[k]); p.conduction = p.viscosity / prandtl; p.expansion = 1; p.gravity = {0, -1, 0};
        FlowSolver s(p);
        settle(s, 1e-6, 4000);
        double heat = 0;
        for (int j = 0; j < n; j++) heat += (p.lines[1][j + 1] - p.lines[1][j]) * (0.5 - s.s.t[s.s.at(0, j, 0)]) / (p.lines[0][1] / 2);
        char t[80]; std::snprintf(t, sizeof t, "Heat through still air by 1, Rayleigh %.0e", rayleigh[k]);
        check(t, heat, nusselt[k], 0.015);
    }
}
// The same in a cube, whose other walls keep the heat. E. Tric, G. Labrosse and M. Betrouni, 2000
static void cube(int n) {
    FlowProblem p;
    for (auto& l : p.lines) l = both(0, 1, n);
    p.body.assign(n * n * n, -1);
    p.density = p.capacity = 1; p.air = 0; p.expansion = 1;
    for (auto& d : p.side) d[0] = d[1] = FlowProblem::Wall;
    p.warm[0][0] = 0.5; p.warm[0][1] = -0.5; p.gravity = {0, -1, 0};
    p.viscosity = std::sqrt(0.71 / 1e5); p.conduction = p.viscosity / 0.71;
    FlowSolver s(p);
    settle(s, 1e-5, 1000);
    double heat = 0;
    for (int k = 0; k < n; k++) for (int j = 0; j < n; j++) heat += (p.lines[1][j + 1] - p.lines[1][j]) * (p.lines[2][k + 1] - p.lines[2][k]) * (0.5 - s.s.t[s.s.at(0, j, k)]) / (p.lines[0][1] / 2);
    check("Heat through the air of a cube, Rayleigh 1e5", heat, 4.337, 0.02);
}
// A step where a channel becomes twice as high. D. K. Gartling, 1990: Reynolds 800, the air returns to the wall 6.1 heights later
static void step(int n) {
    std::vector<double> x = {-0.5};
    for (double d = 0.04; x.back() < 18; d = x.back() > 9 ? d * 1.05 : 0.08 * 40.0 / n) x.push_back(x.back() + d);
    FlowProblem p = flat(x, both(0, 1, 2 * (n / 2), 0.4));
    const int cx = (int)x.size() - 1, cy = (int)p.lines[1].size() - 1;
    p.side[0][0] = FlowProblem::Wind; p.side[1][0] = p.side[1][1] = FlowProblem::Wall;
    p.wind = {1, 0, 0}; p.viscosity = 1.0 / 800;
    p.bodies.push_back({});
    for (int j = 0; j < cy; j++) for (int i = 0; i < cx; i++) if (p.lines[1][j + 1] < 0.5 + 1e-9 && x[i] < -1e-9 && x[i + 1] < 1e-2) p.body[i + cx * j] = 0;
    // The parabola enters as a row of fans
    double all = 0;
    for (int j = 0; j < cy; j++) if (p.body[1 + cx * j] < 0) { const double y = (p.lines[1][j] + p.lines[1][j + 1]) / 2 - 0.5, v = 24 * y * (0.5 - y); p.fans.push_back({0, 1 + cx * j, v}); all += v * (p.lines[1][j + 1] - p.lines[1][j]); }
    for (auto& f : p.fans) f.speed *= 0.5 / all;
    for (int j = 0; j < cy; j++) if (p.body[1 + cx * j] < 0) for (const auto& f : p.fans) if (f.brick == 1 + cx * j) {}
    p.side[0][0] = FlowProblem::Open;
    FlowSolver s(p);
    settle(s, 1e-6, 4000);
    double returns = 0;
    for (int i = cx / 40 + 2; i + 1 < cx && !returns; i++) { const double a = s.s.u[0][s.s.at(i, 0, 0)], b = s.s.u[0][s.s.at(i + 1, 0, 0)]; if (x[i] > 1 && a < 0 && b >= 0) returns = x[i] + (x[i + 1] - x[i]) * a / (a - b); }
    check("Where the air returns to the wall after a step", returns, 6.1, 0.05);
}
// A thin plate along the wind: the friction of H. Blasius, 1908
static void plate(int n) {
    std::vector<double> x = {-0.5}, y = {0};
    while (x.back() < -1e-9) x.push_back(std::min(0.0, x.back() + std::max(0.004, -x.back() * 0.25)));
    while (x.back() < 1) x.push_back(x.back() + std::min(0.004 + 0.1 * x.back(), 1.2 / n));
    while (y.back() < 0.6) y.push_back(y.back() + std::min(0.05, 0.0012 * 60 / n + 0.09 * y.back()));
    FlowProblem p = flat(x, y);
    p.wind = {1, 0, 0}; p.viscosity = 1e-4;
    p.side[0][0] = FlowProblem::Wind; p.side[1][0] = FlowProblem::Mirror; p.side[1][1] = FlowProblem::Open;
    // A mirror before the plate, and the plate is one row of bricks
    p.lines[1].insert(p.lines[1].begin(), -0.002);
    const int cx = (int)x.size() - 1, cy = (int)p.lines[1].size() - 1;
    p.body.assign(cx * cy, -1); p.bodies.push_back({});
    for (int i = 0; i < cx; i++) if (x[i] > -1e-9) p.body[i] = 0;
    FlowSolver s(p);
    settle(s, 1e-6, 3000);
    const int i = (int)(std::lower_bound(x.begin(), x.end(), 0.7) - x.begin());
    const double at = (x[i] + x[i + 1]) / 2, u = (s.s.u[0][s.s.at(i, 1, 0)] + s.s.u[0][s.s.at(i + 1, 1, 0)]) / 2, friction = 1e-4 * u / ((p.lines[1][2] - p.lines[1][1]) / 2);
    check("Friction of a thin plate", friction, 0.332 / std::sqrt(at / 1e-4), 0.03);
}
// A wall that suddenly slides, and air that becomes warm: the error function
static void moves(int n) {
    FlowProblem p = flat(even(0, 0.1, 2), even(0, 1, 2 * n));
    p.side[0][0] = p.side[0][1] = FlowProblem::Mirror; p.side[1][0] = p.side[1][1] = FlowProblem::Wall;
    p.slides[1][0] = {0, 0, 0}; p.warm[1][0] = 1; p.viscosity = 0.01; p.conduction = 0.01;
    FlowSolver s(p);
    for (int k = 0; k < 100; k++) s.advance(0.01, 2);
    std::vector<double> y, t;
    for (int j = 0; j < 2 * n; j++) { y.push_back((p.lines[1][j] + p.lines[1][j + 1]) / 2); t.push_back(s.s.t[s.s.at(0, j, 0)]); }
    check("Heat that enters in still air, after 1 s", between(y, t, 0.1), std::erfc(0.1 / 0.2), 0.01);
}
// A fin of metal with a warm end in a wind: all the heat that enters goes with the air
static void fin(int n) {
    FlowProblem p = flat(even(0, 0.3, 3 * n), even(0, 0.1, n));
    p.density = 1.2; p.capacity = 1206; p.viscosity = 1.5e-5 * 10; p.conduction = 0.026; p.air = 20;
    p.wind = {0.5, 0, 0}; p.side[0][0] = FlowProblem::Wind; p.side[1][0] = p.side[1][1] = FlowProblem::Mirror;
    p.bodies.push_back({}); p.bodies[0].conduction = 200; p.bodies[0].watts = 50;
    p.bodies.push_back({}); p.bodies[1].conduction = 1; p.bodies[1].fixed = true; p.bodies[1].temperature = 40;
    for (int j = 0; j < n; j++) for (int i = 0; i < 3 * n; i++) {
        const double x = (i + 0.5) / n / 10, y = (j + 0.5) / n / 10;
        if (y > 0.04 && y < 0.06 && x > 0.05 && x < 0.15) p.body[i + 3 * n * j] = 0;
        if (y < 0.02 && x > 0.05 && x < 0.15) p.body[i + 3 * n * j] = 1;
    }
    FlowSolver s(p);
    settle(s, 1e-6, 3000);
    double out = 0;
    for (int j = 0; j < n; j++) out += 1206 * s.s.u[0][s.s.at(3 * n, j, 0)] * (s.s.t[s.s.at(3 * n - 1, j, 0)] - 20) * 0.1 / n;
    check("Heat that a warm body gives to the air", s.s.bodies[0].gives, 50, 0.002);
    check("Heat that leaves with the wind", out, s.s.bodies[0].gives + s.s.bodies[1].gives, 0.01);
}
// Turbulent air between two plates: the friction of R. B. Dean, 1978, and the one that is not turbulent
static void layers(int n) {
    for (const double re : {200.0, 20000.0, 100000.0}) {
        FlowProblem p = flat(even(0, 60, 60), both(0, 1, n, 0.6));
        p.side[0][0] = FlowProblem::Wind; p.side[1][0] = p.side[1][1] = FlowProblem::Wall;
        p.wind = {1, 0, 0}; p.viscosity = 1 / re; p.model = FlowProblem::Layers;
        FlowSolver s(p);
        settle(s, 1e-6, 2000);
        const double slope = (s.s.p[s.s.at(40, n / 2, 0)] - s.s.p[s.s.at(55, n / 2, 0)]) / 15, friction = slope / 2 / 0.5;
        char t[80]; std::snprintf(t, sizeof t, "Friction between two plates, Reynolds %g", re);
        check(t, friction, re < 1000 ? 12 / re : 0.073 * std::pow(re, -0.25), 0.12);     // LVEL has a little more viscosity than the air alone, so it is about 10 % high in a smooth flow
    }
}

// Only light: the air here almost does not conduct
static FlowProblem dark(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z) {
    FlowProblem p;
    p.lines[0] = x; p.lines[1] = y; p.lines[2] = z;
    p.body.assign((x.size() - 1) * (y.size() - 1) * (z.size() - 1), -1);
    p.conduction = 1e-9; p.air = -273.15 + 1e-3; p.expansion = 0;
    for (auto& d : p.side) d[0] = d[1] = FlowProblem::Wall;
    return p;
}
static void fill(FlowProblem& p, int body, glm::dvec3 a, glm::dvec3 b) {
    int q = 0;
    for (size_t k = 0; k + 1 < p.lines[2].size(); k++) for (size_t j = 0; j + 1 < p.lines[1].size(); j++) for (size_t i = 0; i + 1 < p.lines[0].size(); i++, q++) {
        const glm::dvec3 c((p.lines[0][i] + p.lines[0][i + 1]) / 2, (p.lines[1][j] + p.lines[1][j + 1]) / 2, (p.lines[2][k] + p.lines[2][k + 1]) / 2);
        if (c.x > a.x && c.y > a.y && c.z > a.z && c.x < b.x && c.y < b.y && c.z < b.z) p.body[q] = (short)body;
    }
}
static FlowProblem::Body surface(double kelvin, double emits, bool fixed = true) { FlowProblem::Body b; b.fixed = fixed; b.temperature = kelvin - 273.15; b.emits = emits; b.conduction = 1000; return b; }
static void radiates(int n) {
    const double sigma = 5.670374419e-8, hot = sigma * (std::pow(400, 4) - std::pow(300, 4));
    {
        // Two gray plates without end, and then with a sheet between them
        FlowProblem p = dark(even(0, 1, n), even(0, 1, 10), even(0, 1, n));
        p.bodies = {surface(400, 0.8), surface(300, 0.5)};
        fill(p, 0, {0, 0, 0}, {1, 0.1, 1}); fill(p, 1, {0, 0.9, 0}, {1, 1, 1});
        FlowSolver s(p); settle(s, 1e-9, 60);
        check("Light between two gray plates", s.s.bodies[0].radiates, hot / (1 / 0.8 + 1 / 0.5 - 1), 1e-3);
        check("and the other one receives it", -s.s.bodies[1].radiates, s.s.bodies[0].radiates, 1e-3);
        p.bodies.push_back(surface(300, 0.1, false));
        fill(p, 2, {0, 0.4, 0}, {1, 0.5, 1});
        FlowSolver t(p); settle(t, 1e-9, 300);
        const double with = hot / (1 / 0.8 + 1 / 0.5 - 1 + 2 / 0.1 - 1);
        check("With a bright sheet between them", t.s.bodies[0].radiates, with, 5e-3);
        check("Temperature of the sheet, K", t.s.bodies[2].warm + 273.15, std::pow(std::pow(400, 4) - with * (1 / 0.8 + 1 / 0.1 - 1) / sigma, 0.25), 1e-3);
    }
    {
        // Two black squares, one in front of the other, at the distance of their side
        std::vector<double> y = {-1, -0.001}; for (const double v : even(0, 1, 10)) y.push_back(v); y.push_back(1.001); y.push_back(2);
        std::vector<double> x = {-1}; for (const double v : even(0, 1, n)) x.push_back(v); x.push_back(2);
        FlowProblem p = dark(x, y, x);
        for (auto& d : p.side) d[0] = d[1] = FlowProblem::Open;
        p.bodies = {surface(400, 1), surface(1, 1)};
        fill(p, 0, {0, -0.001, 0}, {1, 0, 1}); fill(p, 1, {0, 1, 0}, {1, 1.001, 1});
        FlowSolver s(p); settle(s, 1e-9, 60);
        check("Part that a square sees of another one", -s.s.bodies[1].radiates / (sigma * std::pow(400, 4)), 0.1998, 0.01);
        // A gray cube in the open: what leaves it does not come back
        p.bodies = {surface(400, 0.6)}; p.air = 26.85; p.body.assign(p.body.size(), -1);
        fill(p, 0, {0, 0, 0}, {1, 1, 1});
        FlowSolver c(p); settle(c, 1e-9, 60);
        check("Gray cube in a room", c.s.bodies[0].radiates, 6 * 0.6 * hot, 1e-3);
    }
}
static void sunny(int n) {
    // A cube and a floor under it, with the sun at 60 degrees. Black, so nothing is given back
    std::vector<double> x = {-4}; for (const double v : even(-3, 3, 6 * n)) x.push_back(v); x.push_back(4);
    std::vector<double> y = {-0.1}; for (const double v : even(0, 2, 2 * n)) y.push_back(v); y.push_back(3);
    FlowProblem p = dark(x, y, x);
    for (auto& d : p.side) d[0] = d[1] = FlowProblem::Open;
    p.bodies = {surface(300, 1), surface(300, 1), surface(300, 1)};
    for (auto& b : p.bodies) b.takes = 1;
    const double h = 60 * 0.017453292519943295;
    p.sun = 800.0 * glm::dvec3(std::cos(h), std::sin(h), 0);
    fill(p, 0, {-3, -0.1, -3}, {3, 0, 3}); fill(p, 1, {-0.5, 0, -0.5}, {0.5, 1, 0.5});
    FlowSolver s(p); s.round(); s.results();
    check("Sun on a cube", s.s.bodies[1].sun, 800 * (std::sin(h) + std::cos(h)), 1e-6);
    // The base of the cube, and its shadow of 1 / tan(60) metres. The sides of the floor are at the light too
    check("Sun on the floor, with its shadow", s.s.bodies[0].sun, 800 * (std::sin(h) * (36 - 1 - 1 / std::tan(h)) + std::cos(h) * 6 * 0.1), 2e-3);
    // Under a roof of glass that leaves 80 %, and gray: a floor alone gives back its part
    fill(p, -1, {-0.5, 0, -0.5}, {0.5, 1, 0.5}); fill(p, 2, {-4, 1.9, -4}, {4, 2, 4});
    p.bodies[2].clear = 0.8; p.bodies[0].takes = 0.6; p.sun = {0, 800, 0};
    FlowSolver g(p); g.round(); g.results();
    check("Sun on a gray floor, through glass", g.s.bodies[0].sun, 0.6 * 0.8 * 800 * 36, 1e-3);
    // A box of black walls with a floor of white: all the light stays inside. With a wall in the light, its temperature is a balance
    FlowProblem q = dark(even(0, 1, n), even(0, 1, 10), even(0, 1, n));
    q.side[1][1] = FlowProblem::Open;
    q.bodies = {surface(300, 0.9, false)}; q.bodies[0].takes = 0.7; q.sun = {0, 500, 0};
    fill(q, 0, {0, 0, 0}, {1, 0.1, 1});
    FlowSolver t(q); settle(t, 1e-9, 300);
    check("Plate that only radiates, K", t.s.bodies[0].hottest + 273.15, std::pow(0.7 * 500 / 0.9 / 5.670374419e-8, 0.25), 1e-3);
    check("All what it takes", t.s.bodies[0].radiates, 350, 1e-3);
}
static void curve(int n) {
    // A fan with a curve, in a duct. The pressure that slow air loses is 12 viscosity speed length / side^2
    FlowProblem p = flat(even(0, 16, 6 * n), even(0, 1, n));
    p.side[1][0] = p.side[1][1] = FlowProblem::Wall; p.viscosity = 2;
    for (int j = 0; j < n; j++) { FlowProblem::Fan f; f.brick = 2 * n + 6 * n * j; f.speed = 2; f.pressure = 100; p.fans.push_back(f); }
    FlowSolver s(p); settle(s, 1e-7, 3000);
    const double speed = 1 / (1 / 2.0 + 12 * 2 * 16 / 100.0);
    check("Working point of a fan in a duct", s.s.fans[0].flow, speed, 0.02);
    check("Its pressure", s.s.fans[0].pressure, 100 * (1 - s.s.fans[0].flow / 2), 1e-6);
    p.side[1][0] = p.side[1][1] = FlowProblem::Mirror; p.viscosity = 1e-3;
    for (auto& f : p.fans) { f.speed = -2; f.pressure = 5; }
    FlowSolver t(p); settle(t, 1e-7, 3000);
    check("Nothing stops it, to the other side", t.s.u[0][t.s.at(n, 1, 0)], -2, 0.01);
}
static void age(int n) {
    FlowProblem p = flat(even(0, 3, 3 * n), even(0, 1, n));
    p.side[0][0] = FlowProblem::Wind; p.wind = {0.5, 0, 0}; p.viscosity = 1e-6; p.conduction = 1e-9;
    FlowSolver s(p); settle(s, 1e-7, 200); s.ages();
    check("Age of the air at the end of a duct", s.s.age[s.s.at(3 * n - 1, 1, 0)], (3 - 0.5 / n) / 0.5, 0.01);
    // A room with a hole at each side, at different heights. What leaves has the mean age volume / flow, for any flow
    p = flat(even(0, 1, n), even(0, 1, n));
    p.viscosity = 5e-3; p.conduction = 5e-3; p.bodies.resize(1);
    p.side[1][0] = p.side[1][1] = FlowProblem::Wall;
    double room = 1, flow = 0, sum = 0;
    for (int j = 0; j < n; j++) for (int i : {0, n - 1}) if (!(i ? j < n / 5 : j >= n - n / 5)) { p.body[i + n * j] = 0; room -= 1.0 / n / n; }
    for (int j = n - n / 5; j < n; j++) { FlowProblem::Fan f; f.brick = 1 + n * j; f.speed = 1; p.fans.push_back(f); }
    FlowSolver r(p); settle(r, 1e-7, 3000); r.ages();
    double mean = 0;
    for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) if (p.body[i + n * j] < 0) mean += r.s.age[r.s.at(i, j, 0)] / n / n / room;
    for (int j = 0; j < n / 5; j++) { const double u = r.s.u[0][r.s.at(n, j, 0)] / n; flow += u; sum += u * r.s.age[r.s.at(n - 1, j, 0)]; }
    check("Age of what leaves a room, volume / flow", sum / flow, room / flow, 2e-3);
    std::printf("   mean age inside %.4g s, and with all the air mixed %.4g\n", mean, room / flow);
}

int main(int count, char** given) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const std::string only = count > 1 ? given[1] : "";
    const int n = count > 2 ? std::atoi(given[2]) : 0;
    const auto run = [&](const char* name, void (*work)(int), int usual) { if (only.empty() || only == name) work(n ? n : usual); };
    run("channel", channel, 40); run("lid", lid, 80); run("warm", warm, 48); run("cube", cube, 32); run("step", step, 40);
    run("plate", plate, 60); run("moves", moves, 40); run("fin", fin, 40); run("layers", layers, 32);
    run("radiates", radiates, 16); run("curve", curve, 20); run("sunny", sunny, 10); run("age", age, 40);
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
