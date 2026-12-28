// The movement from a Lagrangian or a Hamiltonian, against exact solutions and against the same movement written in another way.
// cmake --build build --target tests_mechanics
#include "document/graph.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>

static const double PI = 3.14159265358979323846;
static int passed = 0, total = 0;

static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    if (std::fabs(value - expected) <= tolerance) passed++;
    else std::printf("FAILED: %s\n   %.15g, expected %.15g, error %.2g\n", name.c_str(), value, expected, std::fabs(value - expected));
}
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED: %s\n", name.c_str()); }

// Lines as in a file: "at_x=1 at_x_t=0 : L = x'^2/2 - x^2/2"
struct Case {
    Graph g;
    std::shared_ptr<Simulation> s;
    double seconds = 0;
    Case(const std::vector<std::string>& lines, const std::string& options = "") {
        g.simulate = true;
        std::istringstream in(options);
        for (std::string w; in >> w;) g.sim.set(w.substr(0, w.find('=')), w.substr(w.find('=') + 1));
        for (const std::string& l : lines) {
            const size_t colon = l.find(" : ");
            g.add(colon == std::string::npos ? l : l.substr(colon + 3));
            if (colon == std::string::npos) continue;
            std::istringstream words(l.substr(0, colon));
            for (std::string w; words >> w;) Graph::setProperty(g.expressions.back(), w.substr(0, w.find('=')), w.substr(w.find('=') + 1));
        }
        g.analyze(); g.wait(); g.analyze();
        if (!g.request) return;
        s = std::make_shared<Simulation>(*g.request);
        const auto start = std::chrono::steady_clock::now();
        s->run();
        seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
    std::string why() const { std::string e; for (const Expression& x : g.expressions) { e += x.error; for (const auto& m : x.missing) e += " " + m; } return s ? e + s->error() : e; }
    bool ok(const std::string& name) { const bool good = s && s->error().empty(); check(name + ": " + why(), good); if (good) tell(name.c_str()); return good; }
    void tell(const char* name) const {
        double most = 0;
        for (int k = 0; k < s->count; k++) most = std::max(most, std::fabs(s->energy(k) - s->energy(0)));
        std::printf("%-34s %-24s %7ld steps %8ld evaluations %6.3f s   energy %.6g, changes %.1e\n", name, s->method(), s->steps(), s->evaluations(), seconds, s->energy(0), most);
    }
    int series(const char* n) const { for (size_t i = 0; i < s->series.size(); i++) if (s->series[i].name == n) return (int)i; return 0; }
    double last(int i) const { return s->last()[i]; }                  // x, x', y, y'...
    double drift() const { double most = 0; for (int k = 0; k < s->count; k++) most = std::max(most, std::fabs(s->energy(k) - s->energy(0))); return most; }
    std::string laws() const { std::string t; for (const Expression& e : g.expressions) for (const std::string& l : e.laws) t += l + ";"; return t; }
    std::string kept() const { std::string t; for (const Expression& e : g.expressions) for (const std::string& l : e.kept) t += l + ";"; return t; }
};

static void simple() {
    Case a({"at_x=1.5 at_x_t=0.4 : L = 1/2 m x'^2 - 1/2 k x^2", "m = 2", "k = 18"}, "time=10");
    if (a.ok("spring")) {
        check("spring, place", a.last(0), 1.5 * std::cos(30.0) + 0.4 / 3 * std::sin(30.0), 1e-10);
        check("spring, speed", a.last(1), -4.5 * std::sin(30.0) + 0.4 * std::cos(30.0), 1e-9);
        check("spring, energy", a.drift(), 0, 1e-10);
        check("spring, law " + a.laws(), a.laws() == "x''=-\\frac{kx}{m};" || a.laws() == "x''=-\\frac{k x}{m};" || a.laws() == "x''=-\\frac{k\\,x}{m};");
        check("spring, kept " + a.kept(), a.kept() == "E;");
    }
    // The energies in other lines, and their names as measures
    Case b({"T = 1/2 m x'^2", "U = 1/2 k x^2", "at_x=1 : L = T - U", "m = 1", "k = 4", "E = T + U"}, "time=5");
    if (b.ok("spring, with T and U")) {
        check("T and U, place", b.last(0), std::cos(10.0), 1e-10);
        check("T and U, E", b.s->frame(b.s->count - 1, b.series("E"))[0], 2, 1e-6);
    }
    // Free: the momentum has all its digits
    Case c({"at_x=0 at_x_t=0.3 : L = m x'^2/2", "m = 1.7"}, "time=20");
    if (c.ok("free")) { check("free, place", c.last(0), 6, 1e-12); check("free, speed", c.last(1), 0.3, 1e-15); check("free, kept " + c.kept(), c.kept() == "mx';E;" || c.kept() == "m x';E;" || c.kept() == "m\\,x';E;"); }
    // Friction and a force
    Case d({"at_x=1 : L = x'^2/2 - 2x^2", "D = b x'^2/2", "b = 0.4"}, "time=8");
    if (d.ok("spring with friction")) {
        const double w = std::sqrt(4 - 0.04), e = std::exp(-0.2 * 8);
        check("friction, place", d.last(0), e * (std::cos(8 * w) + 0.2 / w * std::sin(8 * w)), 1e-10);
        check("friction, kept " + d.kept(), d.kept().empty());
    }
    Case f({"at_x=0 at_x_t=0 : L = x'^2/2 - 2x^2", "Q_x = cos(3t)"}, "time=8");
    if (f.ok("spring with a force")) check("force, place", f.last(0), (std::cos(16.0) - std::cos(24.0)) / 5, 1e-10);
    // Dry friction stops it: 1 m/s and 2 m/s2
    Case h({"at_x=0 at_x_t=1 : L = x'^2/2", "Q = -2 sign(x')"}, "time=0.45");
    if (h.ok("dry friction")) check("dry friction, place", h.last(0), 0.45 - 0.45 * 0.45, 1e-9);
}

static double ellipticK(double k) { double a = 1, g = std::sqrt(1 - k * k); for (int i = 0; i < 40; i++) { const double n = (a + g) / 2; g = std::sqrt(a * g); a = n; } return PI / (2 * a); }

static void pendulums() {
    const double angle = 2.5, period = 4 * std::sqrt(1.3 / 9.77) * ellipticK(std::sin(angle / 2));
    char time[40];
    std::snprintf(time, sizeof time, "time=%.16g", 5 * period);
    Case a({"at_theta=2.5 : L = 1/2 m l^2 theta'^2 + m g l cos(theta)", "m = 0.4", "l = 1.3", "g = 9.77"}, time);
    if (a.ok("pendulum, 5 turns")) { check("pendulum, the same place", a.last(0), angle, 1e-9); check("pendulum, law " + a.laws(), a.laws().find("\\theta''=") == 0 && a.laws().find("m") == std::string::npos); }
    // As two places and a rod. The force of the rod is m g cos + m l w^2
    std::snprintf(time, sizeof time, "time=%.16g", 0.8 * period);
    Case t({"at_theta=2.5 : L = 1/2 m l^2 theta'^2 + m g l cos(theta)", "m = 0.4", "l = 1.3", "g = 9.77"}, time);
    std::snprintf(time, sizeof time, "time=%.16g", 0.8 * period);
    Case b({"at_x=0.7780138874 at_y=1.0414867 : L = 1/2 m (x'^2 + y'^2) - m g y", "sqrt(x^2 + y^2) = l", "m = 0.4", "l = 1.3", "g = 9.77"}, time);
    if (t.ok("pendulum, angle") && b.ok("pendulum, rod")) {
        check("rod, x", b.last(0), 1.3 * std::sin(t.last(0)), 2e-6);
        check("rod, y", b.last(2), -1.3 * std::cos(t.last(0)), 2e-6);
        check("rod, length", std::hypot(b.last(0), b.last(2)), 1.3, 1e-12);
        const double w = t.last(1), pull = 0.4 * (9.77 * std::cos(t.last(0)) + 1.3 * w * w);
        check("rod, its force", b.s->frame(b.s->count - 1, b.series("\xCE\xBB"))[0], pull, 3e-5);
        check("rod, energy", b.drift(), 0, 1e-9);
    }
    // A start that is not on the circle
    Case far({"at_x=1 at_y=1 : L = 1/2 (x'^2 + y'^2) - 9.77 y", "x^2 + y^2 = 4"}, "time=1");
    if (far.ok("a start outside")) { check("a start outside, moved", far.s->moved()); check("a start outside, x", far.s->frame(0, 0)[0], std::sqrt(2.0), 1e-6); }
    // The double one, against its equations
    const std::vector<std::string> equations = {
        "at_start0=2 : a'' = \\frac{-3g sin(a) - g sin(a - 2b) - 2sin(a - b)(b'^2 + a'^2 cos(a - b))}{3 - cos(2a - 2b)}",
        "at_start0=2.5 : b'' = \\frac{2sin(a - b)(2a'^2 + 2g cos(a) + b'^2 cos(a - b))}{3 - cos(2a - 2b)}", "g = 9.77"};
    Case e(equations, "time=4");
    Case l({"at_a=2 at_b=2.5 : L = a'^2 + 1/2 b'^2 + a' b' cos(a - b) + 2g cos(a) + g cos(b)", "g = 9.77"}, "time=4");
    if (e.s && l.ok("double pendulum")) { check("double pendulum, a", l.last(0), e.last(0), 3e-7); check("double pendulum, b", l.last(2), e.last(2), 3e-7); check("double pendulum, energy", l.drift(), 0, 1e-8); }
    // And with four places and two rods
    char start[300];
    std::snprintf(start, sizeof start, "at_x_1=%.15g at_y_1=%.15g at_x_2=%.15g at_y_2=%.15g", std::sin(2.0), -std::cos(2.0), std::sin(2.0) + std::sin(2.5), -std::cos(2.0) - std::cos(2.5));
    Case r({std::string(start) + " : L = 1/2 (x_1'^2 + y_1'^2 + x_2'^2 + y_2'^2) - g(y_1 + y_2)", "x_1^2 + y_1^2 = 1", "(x_2 - x_1)^2 + (y_2 - y_1)^2 = 1", "g = 9.77"}, "time=4");
    if (r.ok("double pendulum, rods") && l.s) {
        check("two rods, x1", r.s->last()[0], std::sin(l.last(0)), 1e-6);
        check("two rods, energy", r.drift(), 0, 1e-8);
    }
    // The support goes up and down very fast, and the pendulum stays up (Kapitza)
    Case k({"at_theta=3 : L = 1/2 l^2 theta'^2 + l a w sin(w t) theta' sin(theta) + g l cos(theta)", "l = 0.5", "a = 0.04", "w = 200", "g = 9.77"}, "time=4");
    if (k.ok("a support that shakes")) { double low = 10; for (int f = 0; f < k.s->count; f++) low = std::min(low, (double)k.s->frame(f, 0)[0]); check("it stays up", low > 2.7); }
}

static void orbits() {
    // Ten turns with an eccentricity of 0.6
    char time[40];
    std::snprintf(time, sizeof time, "time=%.16g", 20 * PI);
    char start[200];
    std::snprintf(start, sizeof start, "at_x=0.4 at_y=0 at_x_t=0 at_y_t=%.16g", 2.0);
    Case a({std::string(start) + " : L = 1/2 (x'^2 + y'^2) + 1/sqrt(x^2 + y^2)", "J = x y' - y x'"}, time);
    if (a.ok("orbit")) {
        check("orbit, x", a.last(0), 0.4, 2e-7); check("orbit, y", a.last(2), 0, 1e-6);
        check("orbit, energy", a.drift(), 0, 1e-9);
        check("orbit, turn", a.last(0) * a.last(3) - a.last(2) * a.last(1), 0.8, 1e-12);
    }
    std::snprintf(start, sizeof start, "at_r=0.4 at_phi=0 at_r_t=0 at_phi_t=%.16g", 5.0);
    Case b({std::string(start) + " : L = 1/2 (r'^2 + r^2 phi'^2) + 1/r"}, time);
    if (b.ok("orbit, polar")) { check("polar, r", b.last(2), 0.4, 1e-7); check("polar, turns", b.last(0), 20 * PI, 2e-6); check("polar, kept " + b.kept(), b.kept().find("r^{2}") != std::string::npos && b.kept().find("E") != std::string::npos); }
    Case h({"at_x=0.4 at_y=0 at_p_x=0 at_p_y=2 : H = (p_x^2 + p_y^2)/2 - 1/sqrt(x^2 + y^2)"}, time);
    if (h.ok("orbit, Hamilton")) { check("Hamilton, x", h.last(0), 0.4, 2e-7); check("Hamilton, energy", h.drift(), 0, 1e-9); }
    // Very narrow: 0.98
    std::snprintf(start, sizeof start, "at_x=0.02 at_y=0 at_x_t=0 at_y_t=%.16g", std::sqrt(1.98 / 0.02));
    std::snprintf(time, sizeof time, "time=%.16g", 4 * PI);
    Case c({std::string(start) + " : L = 1/2 (x'^2 + y'^2) + 1/sqrt(x^2 + y^2)"}, time);
    if (c.ok("comet")) check("comet, x", c.last(0), 0.02, 1e-3);
}

static void others() {
    // A particle in a magnetic field turns: its L has x y'
    Case a({"at_x=1 at_y=0 at_x_t=0 at_y_t=-3 : L = 1/2 (x'^2 + y'^2) + B/2 (x y' - y x')", "B = 3"}, "time=5");
    if (a.ok("magnetic field")) { check("magnetic, x", a.last(0), std::cos(15.0), 1e-9); check("magnetic, y", a.last(2), -std::sin(15.0), 1e-9); }
    // Near the speed of light
    Case b({"at_x=0 at_x_t=0 : L = -c^2 sqrt(1 - x'^2/c^2) + F x", "c = 2", "F = 1"}, "time=6");
    if (b.ok("relativity")) { check("relativity, x", b.last(0), 4 * (std::sqrt(1 + 9.0) - 1), 1e-9); check("relativity, speed", b.last(1), 6 / std::sqrt(1 + 9.0), 1e-9); }
    // On a wire that has a shape, and on one that turns
    Case c({"at_x=1 at_y=1 : L = 1/2 (x'^2 + y'^2) - 9.77 y", "y = x^2"}, "time=3");
    Case d({"at_x=1 : L = 1/2 x'^2 (1 + 4x^2) - 9.77 x^2"}, "time=3");
    if (c.ok("on a parabola") && d.ok("on a parabola, one letter")) { check("parabola, x", c.last(0), d.last(0), 1e-8); check("parabola, y", c.last(2), d.last(0) * d.last(0), 1e-8); }
    Case w({"at_x=1 at_y=0 at_x_t=0 at_y_t=2 : L = 1/2 (x'^2 + y'^2)", "y cos(2t) = x sin(2t)"}, "time=1.5");
    if (w.ok("a wire that turns")) check("a wire that turns, distance", std::hypot(w.last(0), w.last(2)), std::cosh(3.0), 1e-7);
    // A top: two angles do not appear, and their momenta do not change
    Case t({"at_theta=0.5 at_phi=0 at_psi=0 at_psi_t=60 : L = 1/2 I_1 (theta'^2 + phi'^2 sin(theta)^2) + 1/2 I_3 (psi' + phi' cos(theta))^2 - M cos(theta)", "I_1 = 0.02", "I_3 = 0.01", "M = 0.5"}, "time=3");
    if (t.ok("top")) { check("top, energy", t.drift(), 0, 1e-8); int count = 0; for (const char c2 : t.kept()) count += c2 == ';'; check("top, kept " + t.kept(), count == 3); }
    // Hamilton: a well of fourth order, and one coordinate that does not appear
    Case h({"at_x=1 at_p=0 : H = p^2/(2m) + k x^2/2", "m = 2", "k = 8"}, "time=7");
    if (h.ok("spring, Hamilton")) { check("Hamilton, place", h.last(0), std::cos(14.0), 1e-10); check("Hamilton, momentum", h.last(1), -4 * std::sin(14.0), 1e-9); check("Hamilton, laws " + h.laws(), h.laws().find("x'=\\frac{p}{m}") == 0); }
    // A coil and a capacitor with a mass: the charge is one more coordinate
    Case q({"at_q=1 at_q_t=0 : L = 1/2 L_1 q'^2 - q^2/(2C)", "Q = -R q'", "L_1 = 0.5", "C = 0.02", "R = 1"}, "time=2");
    if (q.ok("a circuit")) { const double o = std::sqrt(100 - 1.0); check("circuit, charge", q.last(0), std::exp(-2.0) * (std::cos(2 * o) + std::sin(2 * o) / o), 1e-9); }
    // Many bodies: a chain of six rods
    std::vector<std::string> chain;
    std::string start, kinetic, potential;
    for (int i = 1; i <= 6; i++) {
        const std::string k = std::to_string(i), b4 = std::to_string(i - 1);
        start += "at_x_" + k + "=" + std::to_string(i * 0.2) + " at_y_" + k + "=0 ";
        kinetic += (i > 1 ? " + x_" : "x_") + k + "'^2 + y_" + k + "'^2";
        potential += (i > 1 ? " + y_" : "y_") + k;
        chain.push_back(i > 1 ? "(x_" + k + " - x_" + b4 + ")^2 + (y_" + k + " - y_" + b4 + ")^2 = 0.04" : "x_1^2 + y_1^2 = 0.04");
    }
    chain.insert(chain.begin(), start + ": L = 0.05 (" + kinetic + ") - 0.977 (" + potential + ")");
    Case m(chain, "time=2");
    if (m.ok("chain of six")) check("chain, energy", m.drift(), 0, 1e-7);
}

static void fields() {
    // A string, whose L is the one of each metre
    Case a({"at_u=sin(pi~x) : L = u_t^2/2 - c^2 u_x^2/2", "c = 2"}, "time=1.3 points=401");
    if (a.ok("string")) { double worst = 0; for (size_t i = 0; i < a.s->cells; i++) worst = std::max(worst, std::fabs(a.s->last()[i] - std::sin(PI * a.s->place((int)i)) * std::cos(2 * PI * 1.3))); check("string, " + a.laws(), worst, 0, 2e-4); check("string, law " + a.laws(), a.laws().find("u_{tt}=") == 0); }
    // A beam, and a wave that goes alone (sine-Gordon)
    Case b({"at_u=sin(pi~x) : L = u_t^2/2 - u_xx^2/2"}, "time=0.3 points=101");
    if (b.ok("beam")) check("beam, middle " + b.laws(), b.s->last()[50], std::cos(PI * PI * 0.3), 3e-3);
    Case s({"at_u=4atan(e^(x/0.8)) at_u_t=-2*0.6/0.8/cosh(x/0.8) at_leftedge=1 at_rightedge=1 : L = u_t^2/2 - u_x^2/2 - (1 - cos(u))"}, "time=5 low=-12 high=12 points=801");
    if (s.ok("a wave that goes alone")) { double worst = 0; for (size_t i = 0; i < s.s->cells; i++) worst = std::max(worst, std::fabs(s.s->last()[i] - 4 * std::atan(std::exp((s.s->place((int)i) - 3) / 0.8)))); check("sine-Gordon " + s.laws(), worst, 0, 5e-3); }
    // With friction inside, and two strings that are joined
    Case d({"at_u=sin(pi~x) : L = u_t^2/2 - u_x^2/2", "D = 0.05 u_tx^2"}, "time=2 points=201");
    if (d.ok("friction of what bends")) { const double g = 0.05 * PI * PI, w = std::sqrt(PI * PI - g * g); check("friction inside " + d.laws(), d.s->last()[100], std::exp(-g * 2) * (std::cos(2 * w) + g / w * std::sin(2 * w)), 1e-3); }
    Case j({"at_u=sin(pi~x) at_v=0 : L = u_t^2/2 + v_t^2/2 - u_x^2/2 - v_x^2/2 - 2(u - v)^2"}, "time=1 points=201");
    if (j.ok("two strings")) { const double w = std::sqrt(PI * PI + 8); check("two strings, first", j.s->last()[100], (std::cos(PI) + std::cos(w)) / 2, 1e-3); check("two strings, second", j.s->last()[2 * 201 + 100], (std::cos(PI) - std::cos(w)) / 2, 1e-3); }
    Case m({"at_u=sin(pi~x)sin(pi~y) at_leftedge=0 : L = u_t^2/2 - (u_x^2 + u_y^2)/2"}, "time=0.7 dimensions=2 low=0 high=1 points=81");
    if (m.ok("a drum")) check("drum " + m.laws(), m.s->last()[40 * 81 + 40], std::cos(std::sqrt(2.0) * PI * 0.7), 2e-3);
}

static void mistakes() {
    const auto says = [](const std::vector<std::string>& lines, const char* text) {
        Case c(lines, "time=1");
        check(std::string("\"") + lines[0] + "\" says: " + c.why(), c.why().find(text) != std::string::npos);
    };
    says({"L = x'^2/2 - y^2 + x y'"}, "speed of y");
    says({"L = m x'^2/2 - k x^2/2", "m = 1"}, "k");
    says({"L = (x' + y')^2/2 - x^2"}, "no mass");
    says({"at_x=1 at_y=0 : L = (x'^2 + y'^2)/2", "x^2 + y^2 = 1", "2x^2 + 2y^2 = 2"}, "say the same");
    says({"at_x=0 at_y=0 : L = (x'^2 + y'^2)/2", "x^2 + y^2 = 1"}, "no slope");
    says({"L = (x'^2 + y'^2)/2", "x' = y"}, "");
    says({"at_x=1 : H = p^2/2 + x^2/2", "x = 1"}, "Lagrangian");
    says({"at_x=1 at_x_t=0 : L = x'^2/2 + 1/x"}, "");
    // A length called L is not a Lagrangian, and an L with the equations written is only a value
    Case a({"at_start0=1 : a'' = -(g/L) sin(a)", "L = 0.6", "g = 9.77"}, "time=1");
    check("L as a length: " + a.why(), a.s && a.s->error().empty() && !a.g.request->mechanics);
    Case b({"at_start0=1 : x'' = -x", "L = x'^2/2 - x^2/2"}, "time=1");
    check("L as a value: " + b.why(), b.s && b.s->error().empty() && !b.g.request->mechanics && b.s->series.size() == 3);
    // It falls to the center
    Case c({"at_x=1 at_x_t=-1 : L = x'^2/2 + 1/x"}, "time=5");
    check("it falls: " + c.why(), c.s && c.s->error().find("infinite") != std::string::npos);
}

int main(int count, char** words) {
    const auto on = [&](const char* name) { for (int i = 1; i < count; i++) if (!std::strcmp(words[i], name)) return true; return count < 2; };
    if (on("simple")) simple();
    if (on("pendulums")) pendulums();
    if (on("orbits")) orbits();
    if (on("others")) others();
    if (on("fields")) fields();
    if (on("mistakes")) mistakes();
    std::printf("%d of %d tests passed\n", passed, total);
    return passed == total ? 0 : 1;
}
