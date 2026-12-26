// Air that moves and heat, against exact solutions and well known results
//   tests_flow [group] [bricks along each side]
#include "../include/flow.h"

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

int main(int count, char** given) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const std::string only = count > 1 ? given[1] : "";
    const int n = count > 2 ? std::atoi(given[2]) : 0;
    const auto run = [&](const char* name, void (*work)(int), int usual) { if (only.empty() || only == name) work(n ? n : usual); };
    run("channel", channel, 40); run("lid", lid, 80); run("warm", warm, 48); run("cube", cube, 32); run("step", step, 40);
    run("plate", plate, 60); run("moves", moves, 40); run("fin", fin, 40); run("layers", layers, 32);
    std::printf("%d of %d checks passed\n", passed, total);
    return passed == total ? 0 : 1;
}
