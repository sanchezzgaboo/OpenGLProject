// The equations that evolve in time, against exact solutions.
// cmake --build build --target tests_simulation
#include "document/graph.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

static const double PI = 3.14159265358979323846;
static int passed = 0, total = 0;

static void check(const std::string& name, double value, double expected, double tolerance) {
    total++;
    if (std::fabs(value - expected) <= tolerance) passed++;
    else std::printf("FAILED: %s\n   %.12g, expected %.12g, error %.2g\n", name.c_str(), value, expected, std::fabs(value - expected));
}
static void check(const std::string& name, bool good) { total++; if (good) passed++; else std::printf("FAILED: %s\n", name.c_str()); }

// Lines as in a file: "at_start0=x : u_t = u_{xx}"
struct Case {
    Graph g;
    std::shared_ptr<Simulation> s;
    double seconds = 0;
    Case(const std::vector<std::string>& lines, const std::string& options = "", bool run = true) {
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
        if (!run || !g.request) return;
        s = std::make_shared<Simulation>(*g.request);
        const auto start = std::chrono::steady_clock::now();
        s->run();
        seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
    std::string why() const { std::string e; for (const Expression& x : g.expressions) e += x.error; return s ? e + s->error() : e; }
    bool ok(const std::string& name) { const bool good = s && s->error().empty(); check(name + ": " + why(), good); return good; }
    // Largest difference with f(x, y, z) at the end
    template <class F> double worst(const F& f) const {
        double w = 0;
        for (size_t c = 0; c < s->cells; c++) w = std::max(w, std::fabs(s->last()[c] - f(s->place((int)(c % s->size)), s->place((int)(c / s->size % s->size)), s->place((int)(c / s->size / s->size)))));
        return w;
    }
    void tell(const char* name) const { std::printf("%-34s %-32s %6ld steps %7ld evaluations %6.3f s\n", name, s->method(), s->steps(), s->evaluations(), seconds); }
};

// A buck converter in three ways: the formula of the inverse Laplace transform, the differential equations, and QSPICE,
// whose results are in tests/data (see benchmarks/spice/buck.py). f in kHz, L and M in mH, C in mF, time in ms
static void buck(const char* name, const std::vector<std::string>& values, double withSpice, bool inductive = false) {
    std::vector<std::string> lines = {
        "v_a = v_f(t)", "i_a = i_f(t)",
        std::string("at_start0=0 : v' = (i_L - ") + (inductive ? "i_M" : "v/R") + ")/C",
        "at_start0=0 : i_L' = (V s_w - v - r i_L)/L",
        "s_w = {mod(t, T) < D T: 1, 0}",
        "v_f(t) = invlaplace(V H(s) (1 - e^{-D T s})/(s (1 - e^{-T s})))",
        "i_f(t) = invlaplace(V H(s)/Z(s) (1 - e^{-D T s})/(s (1 - e^{-T s})))",
        "H(s) = Z(s)/(Z(s) + r + L s)", inductive ? "Z(s) = (R + M s)/(1 + (R + M s) C s)" : "Z(s) = R/(1 + R C s)", "T = 1/f"};
    if (inductive) lines.push_back("at_start0=0 : i_M' = (v - R i_M)/M");
    lines.insert(lines.end(), values.begin(), values.end());
    Case c(lines, "time=5");
    const std::string title = std::string("buck, ") + name;
    if (!c.ok(title)) return;
    const auto series = [&](const char* n) { for (size_t i = 0; i < c.s->series.size(); i++) if (c.s->series[i].name == n) return (int)i; return 0; };
    const int v = series("v"), i = series("i_L"), va = series("v_a"), ia = series("i_a");
    double equations[2] = {}, spice[2] = {}, squares[2] = {}, size[2] = {};
    for (int k = 0; k < c.s->count; k++) {
        const float* f = c.s->frame(k, 0);
        const double d[2] = {std::fabs((double)f[v] - f[va]), std::fabs((double)f[i] - f[ia])};
        for (int q = 0; q < 2; q++) { equations[q] = std::max(equations[q], std::isfinite(d[q]) ? d[q] : 1e9); size[q] = std::max(size[q], std::fabs((double)f[q ? i : v])); }
    }
    std::ifstream file(std::string(TEST_DATA) + "/buck_" + name + ".csv");
    int count = 0;
    const NodePtr formula[2] = {c.s->request.measures[0].parts[0], c.s->request.measures[1].parts[0]};
    for (std::string line; std::getline(file, line); count++) {
        double t = 0, x[2] = {};
        std::sscanf(line.c_str(), "%lf,%lf,%lf", &t, &x[0], &x[1]);
        Values at = c.s->request.constants;
        at["t"] = t;
        for (int q = 0; q < 2; q++) { const double d = std::fabs(evaluate(formula[q], at, c.s->request.functions) - x[q]); spice[q] = std::max(spice[q], std::isfinite(d) ? d : 1e9); squares[q] += d * d; }
    }
    std::printf("buck %-10s largest difference with the formula: equations %.1e V, %.1e A; QSPICE %.1e V, %.1e A (%.4f %% and %.4f %% of the largest value)\n",
                name, equations[0], equations[1], spice[0], spice[1], 100 * spice[0] / size[0], 100 * spice[1] / size[1]);
    check(title + ": the results of QSPICE", count == 400);
    for (int q = 0; q < 2; q++) {
        check(title + (q ? ": current of the equations" : ": voltage of the equations"), equations[q], 0, 1e-5 * size[q]);
        if (withSpice > 0) check(title + (q ? ": current of QSPICE" : ": voltage of QSPICE"), spice[q], 0, withSpice * size[q]);
    }
}

// The formula of the equations against the steps in time, at 200 times and at the end. with: which lines must have one
static void formulas(const char* name, const std::vector<std::string>& lines, const std::vector<bool>& with, const std::string& options = "time=5") {
    Case c(lines, options);
    if (!c.ok(name)) return;
    for (size_t i = 0; i < with.size(); i++) {
        const Expression& e = c.g.expressions[i];
        if (e.kind != Kind::Evolution) continue;
        check(std::string(name) + (with[i] ? ": there is a formula of " : ": there is no formula of ") + e.name, (e.exactly != nullptr) == with[i] && e.found.empty() != with[i]);
        if (!e.exactly) continue;
        int series = -1;
        for (size_t k = 0; k < c.s->series.size() && series < 0; k++) if (c.s->series[k].unknown && c.s->series[k].id == e.id && !c.s->series[k].part) series = (int)k;
        double worst = 0, size = 0;
        for (int k = 0; k <= 200; k++) {
            const int frame = (int)std::lround(k / 200.0 * (c.s->count - 1));
            const double exact = c.g.exactAt(e, c.s->time(frame)), steps = c.s->frame(frame, series)[0];
            worst = std::max(worst, std::isfinite(exact) ? std::fabs(exact - steps) : INFINITY); size = std::max(size, std::fabs(exact));
        }
        check(std::string(name) + ": " + e.name + " = " + e.found[0].latex, worst / size, 0, 3e-6);
        const double end = c.g.exactAt(e, c.s->request.seconds);
        check(std::string(name) + ": " + e.name + " at the end", c.s->last()[(size_t)series] / size, end / size, 1e-6);
    }
}

int main() {
    // ---------------------------------------------------------- Formulas of the ordinary ones
    formulas("spring", {"at_start0=1 at_start1=0 : x'' = -x - 0.2 x'"}, {true});
    formulas("a fall with drag", {"at_start0=3 : v' = -9.8 - 0.4 v"}, {true});
    formulas("a capacitor", {"R = 1000", "C = 0.001", "at_start0=0 : v' = (5 - v)/(R C)"}, {false, false, true});
    formulas("RLC with a source", {"R = 0.5", "L = 1", "C = 0.2", "w = 2", "at_start0=0 at_start1=0 : q'' = (sin(w t) - R q' - q/C)/L"}, {false, false, false, false, true});
    formulas("at its own frequency", {"at_start0=0 at_start1=0 : x'' = -4 x + cos(2 t)"}, {true});
    formulas("two masses", {"at_start0=1 at_start1=0 : x_1'' = -2 x_1 + x_2", "at_start0=0 at_start1=0 : x_2'' = x_1 - 2 x_2"}, {true, true});
    formulas("growth with a limit", {"at_start0=0.1 : y' = y (1 - y)"}, {true});
    formulas("a chain of decays", {"at_start0=1 : a' = -a", "at_start0=0 : b' = a - 0.5 b", "at_start0=0 : c' = 0.5 b"}, {true, true, true});
    formulas("a pendulum has none", {"at_start0=1 at_start1=0 : a'' = -9.8 sin(a)", "at_start0=2 : u' = -u"}, {false, true});
    formulas("foxes and rabbits have none", {"at_start0=1 : x' = x - x y", "at_start0=2 : y' = x y - y"}, {false, false});
    // ---------------------------------------------------------- Buck converters
    buck("resistor", {"V=24", "D=0.5", "f=20", "L=0.1", "C=0.1", "R=4", "r=0"}, 1e-3);
    buck("low_duty", {"V=12", "D=0.275", "f=10", "L=0.22", "C=0.047", "R=1.5", "r=0"}, 1e-3);
    buck("inductive", {"V=24", "D=0.4", "f=20", "L=0.1", "C=0.1", "R=4", "M=0.5", "r=0"}, 1e-3, true);
    buck("losses", {"V=24", "D=0.5", "f=20", "L=0.1", "C=0.1", "R=4", "r=0.15"}, 1e-3);
    buck("diode", {"V=24", "D=0.5", "f=20", "L=0.1", "C=0.1", "R=4", "r=0"}, 0);        // the formula lets the current go back, and a diode does not
    {   // The equations can have the diode
        Case c({"at_start0=0 : v' = (i_L - v/R)/C", "at_start0=0 : i_L' = {s_w > 0: (V - v)/L, i_L > 0: (-v_d - v)/L, 0}", "v_d = 0.02715 ln(1 + |i_L|/0.000001) + 0.005 i_L", "s_w = {mod(t, T) < D T: 1, 0}",
                "T=1/f", "V=24", "D=0.5", "f=20", "L=0.1", "C=0.1", "R=4"}, "time=5");
        if (c.ok("buck with a diode")) {
            std::ifstream file(TEST_DATA "/buck_diode.csv");
            double worst[2] = {};
            int count = 0;
            for (std::string line; std::getline(file, line); count++) {
                double t = 0, x[2] = {};
                std::sscanf(line.c_str(), "%lf,%lf,%lf", &t, &x[0], &x[1]);
                for (int q = 0; q < 2; q++) worst[q] = std::max(worst[q], std::fabs(c.s->at(t, q, 0) - x[q]));
            }
            std::printf("buck with a diode in the equations: largest difference with QSPICE %.1e V, %.1e A\n", worst[0], worst[1]);
            check("buck with a diode, results of QSPICE", count == 400);
            check("buck with a diode, voltage of QSPICE", worst[0], 0, 0.02); check("buck with a diode, current of QSPICE", worst[1], 0, 0.1);
        }
    }
    // ---------------------------------------------------------- Ordinary equations
    { Case c({"at_start0=1 : x''=-4x"}, "time=10"); if (c.ok("oscillator")) { c.tell("oscillator"); check("oscillator", c.s->last()[0], std::cos(20), 1e-6); check("its speed", c.s->last()[1], -2 * std::sin(20), 1e-6); } }
    { Case c({"k=3", "at_start0=2 : y'=-k y+t"}, "time=2"); if (c.ok("first order")) check("first order", c.s->last()[0], 2.0 / 3 - 1.0 / 9 + (2 + 1.0 / 9) * std::exp(-6), 1e-8); }
    {   // The period of a pendulum of 2 radians has the elliptic integral K(sin(1))
        double a = 1, b = std::cos(1.0);
        for (int i = 0; i < 20; i++) { const double m = (a + b) / 2; b = std::sqrt(a * b); a = m; }
        const double period = 2 * PI / a * std::sqrt(0.6 / 9.77);
        char time[60]; std::snprintf(time, sizeof time, "time=%.15g", 10 * period);
        Case c({"at_start0=2 : \\theta''=-\\frac{9.77}{0.6}\\sin(\\theta)", "E=\\frac{0.36\\theta'^2}{2}-9.77\\cdot0.6\\cos(\\theta)", "(0.6\\sin(\\theta),-0.6\\cos(\\theta))"}, time);
        if (c.ok("pendulum")) {
            c.tell("pendulum, 10 turns");
            check("pendulum after 10 periods", c.s->last()[0], 2, 1e-5);
            check("series of the pendulum", c.s->series.size() == 5);
            const auto energy = c.s->limits(2);
            check("energy of the pendulum", energy.second - energy.first, 0, 1e-5);
            check("its point", c.s->frame(0, 4)[0], -0.6 * std::cos(2.0), 1e-6);
        }
    }
    { Case c({"\\frac{dx}{dt}=y", "\\frac{d y}{d t}=-x"}); check("dx/dt", c.g.expressions[0].kind == Kind::Evolution); }
    { Case c({"at_start0=1 : x_1'=x_2", "at_start0=0 : x_2'=-x_1"}, "time=3"); if (c.ok("x_1'")) check("x_1'", c.s->last()[0], std::cos(3), 1e-7); }
    { Case c({"at_start0=1 : u'=u^2"}, "time=2"); check("it grows without limit: " + c.why(), c.s && c.s->error().find("near t = 1") != std::string::npos); }
    { Case c({"at_start0=1 : u'=-100000(u-\\cos(t))"}, "time=1"); if (c.ok("stiff")) { c.tell("stiff"); check("stiff", c.s->last()[0], std::cos(1), 1e-4); } }
    // As the editor writes them
    { Case c({"u_{t\\ }=-u"}, "", false); check("u_{t }", c.g.expressions[0].kind == Kind::Evolution); }

    // ---------------------------------------------------------- Heat in a rod
    const std::string rod = "at_start0=\\sin(\\pi~x) : u_t=0.1u_{xx}";
    for (const char* n : {"points=26", "points=51", "points=101", "points=201", "points=401"}) {
        Case c({rod}, std::string("time=2 ") + n);
        if (!c.ok("rod")) continue;
        c.tell(("rod, " + std::string(n)).c_str());
        const double h = c.s->step, wrong = c.worst([](double x, double, double) { return std::sin(PI * x) * std::exp(-0.1 * PI * PI * 2); });
        check("rod: the error decreases with h^2, " + std::string(n), std::fabs(wrong / (h * h) - 0.226) < 0.01 + 3e-6 / (h * h));
    }
    { Case c({"at_start0=0 at_left=100 at_right=20 : u_t=u_{xx}"}, "time=3"); if (c.ok("steady rod")) check("steady rod", c.worst([](double x, double, double) { return 100 - 80 * x; }), 0, 1e-3); }
    { Case c({"at_start0=\\cos(\\pi~x)+3 at_leftedge=1 at_rightedge=1 : u_t=0.2u_{xx}"}, "time=1"); if (c.ok("insulated rod")) check("insulated rod", c.worst([](double x, double, double) { return 3 + std::cos(PI * x) * std::exp(-0.2 * PI * PI); }), 0, 1e-4); }
    { Case c({"at_start0=0 at_leftedge=1 at_left=-5 at_right=1 : u_t=u_{xx}"}, "time=6"); if (c.ok("rod with heat at one end")) check("rod with heat at one end", c.worst([](double x, double, double) { return 1 + 5 * (1 - x); }), 0, 1e-3); }
    { Case c({"at_start0=\\sin(2\\pi~x) at_leftedge=2 : u_t=0.05u_{xx}-u_x"}, "time=1"); if (c.ok("ring that moves")) check("ring that moves", c.worst([](double x, double, double) { return std::sin(2 * PI * (x - 1)) * std::exp(-0.05 * 4 * PI * PI); }), 0, 1e-3); }
    { Case c({"at_start0=0 at_left=\\sin(t) : u_t=u_{xx}"}, "time=2"); if (c.ok("moving end")) check("moving end", c.s->last()[0], std::sin(2), 1e-9); }
    { Case c({"at_start0=0 : u_t=u_{xx}+x"}, "time=5"); if (c.ok("source")) check("source", c.worst([](double x, double, double) { return (x - x * x * x) / 6; }), 0, 1e-5); }

    // ---------------------------------------------------------- Waves
    { Case c({"c=2", "at_start0=\\sin(\\pi~x) : u_{tt}=c^2u_{xx}"}, "time=1.3"); if (c.ok("string")) { c.tell("string"); check("string", c.worst([](double x, double, double) { return std::sin(PI * x) * std::cos(2.6 * PI); }), 0, 2e-3); } }
    { Case c({"at_start0=\\sin(2\\pi~x) at_leftedge=2 : E_t=-H_x", "at_start0=\\sin(2\\pi~x) at_leftedge=2 : H_t=-E_x"}, "time=0.8"); if (c.ok("Maxwell in 1D")) { c.tell("Maxwell in 1D"); check("Maxwell in 1D", c.worst([](double x, double, double) { return std::sin(2 * PI * (x - 0.8)); }), 0, 2e-3); } }
    {   // A pulse that returns from a conductor, without leaving a saw behind it
        const std::string pulse = "e^{-8(x+2.5)^2}";
        Case c({"at_start0=" + pulse + " : E_t=-H_x", "at_start0=" + pulse + " at_leftedge=1 at_rightedge=1 : H_t=-E_x"}, "low=-5 high=5 time=12 points=1601");
        if (c.ok("conductor")) { c.tell("conductor"); check("conductor", c.worst([](double x, double, double) { return -std::exp(-8 * std::pow(x - 0.5, 2)); }), 0, 7.5e-3); }     // t h^2 / 6 of the third derivative: 0.0069
    }
    {   // A glass with n = 2 reflects -1/3 and lets 2/3 go through
        const std::string pulse = "e^{-8(x+2.5)^2}";
        Case c({"at_start0=" + pulse + " : E_t=-\\frac{H_x}{n^2}", "at_start0=" + pulse + " at_leftedge=1 at_rightedge=1 : H_t=-E_x", "n=\\left\\{x>0:2,1\\right\\}"}, "low=-5 high=5 time=4 points=1601");
        if (c.ok("glass")) {
            double low = 0, high = 0;
            for (size_t i = 0; i < c.s->cells; i++) { low = std::min(low, c.s->last()[i]); high = std::max(high, c.s->last()[i]); }
            check("glass, reflected", low, -1.0 / 3, 4e-3); check("glass, transmitted", high, 2.0 / 3, 4e-3);
        }
    }
    {   // A wave packet without a potential keeps its probability
        Case c({"at_start0=e^{-x^2}\\cos(5x) : a_t=-\\frac{1}{2}b_{xx}", "at_start0=e^{-x^2}\\sin(5x) : b_t=\\frac{1}{2}a_{xx}", "P=a^2+b^2"}, "low=-10 high=10 time=1 points=401");
        if (c.ok("Schrodinger")) {
            c.tell("Schrodinger");
            const auto sum = [&](int f) { double s = 0; for (size_t i = 0; i < c.s->cells; i++) s += c.s->frame(f, 2)[i]; return s * c.s->step; };
            check("probability", sum(c.s->count - 1), sum(0), 1e-3);
        }
    }
    { Case c({"at_start0=\\sin(\\pi~x) : u_{tt}=-u_{xxxx}"}, "time=0.2 points=41"); if (c.ok("beam")) { c.tell("beam"); check("beam", c.worst([](double x, double, double) { return std::sin(PI * x) * std::cos(PI * PI * 0.2); }), 0, 1e-2); } }

    // ---------------------------------------------------------- Two and three dimensions
    { Case c({"at_start0=\\sin(\\pi~x)\\sin(\\pi~y) : u_t=0.1\\nabla^2u"}, "dimensions=2 low=0 high=1 time=1"); if (c.ok("plate")) { c.tell("plate"); check("plate", c.worst([](double x, double y, double) { return std::sin(PI * x) * std::sin(PI * y) * std::exp(-0.2 * PI * PI); }), 0, 1e-4); } }
    { Case c({"at_start0=\\cos(\\pi~x)\\cos(\\pi~y) at_leftedge=1 : u_{tt}=\\nabla^{2\\ u}"}, "dimensions=2 low=0 high=1 time=1"); if (c.ok("membrane")) { c.tell("membrane"); check("membrane", c.worst([](double x, double y, double) { return std::cos(PI * x) * std::cos(PI * y) * std::cos(std::sqrt(2) * PI); }), 0, 3e-3); } }
    { Case c({"at_start0=\\sin(\\pi~x)\\sin(\\pi~y) : u_t=u_{xy}-u+u"}, "dimensions=2 low=0 high=1 time=0.01"); c.ok("mixed derivative"); }
    { Case c({"at_start0=\\sin(\\pi~x)\\sin(\\pi~y)\\sin(\\pi~z) : u_t=0.1\\nabla^2u"}, "dimensions=3 low=0 high=1 time=1"); if (c.ok("cube")) { c.tell("cube"); check("cube", c.worst([](double x, double y, double z) { return std::sin(PI * x) * std::sin(PI * y) * std::sin(PI * z) * std::exp(-0.3 * PI * PI); }), 0, 1e-3); } }
    { Case c({"u_t=\\operatorname{laplacian}\\left(u\\right)"}, "dimensions=3", false); check("laplacian(u)", c.g.request && c.g.request->dimensions == 3); }
    { Case c({"u_t=u_{xx}+u_{yy}"}); check("the dimensions come from the derivatives", c.g.request && c.g.request->dimensions == 2 && c.g.is3D); }

    // ---------------------------------------------------------- Lines with errors
    { Case c({"u_t=u_{xx}+q"}); check("a letter without a value", c.g.expressions[0].missing == std::vector<std::string>{"q"} && !c.g.request); }
    { Case c({"u_t=u_{xx}", "u_t=1"}); check("two equations of u", !c.g.expressions[1].error.empty()); }
    { Case c({"u_t=u_{tt}"}); check("a higher derivative at the right", !c.g.expressions[0].error.empty()); }
    { Case c({"u_t="}); check("not complete", !c.g.request); }
    { Case c({"a=2", "y=a x^2", "f(x)=x^2"}); check("without equations", !c.g.request && c.g.expressions[1].kind == Kind::CurveY); }
    { Case c({"at_start0=q : u'=-u"}); check("wrong start", !c.g.expressions[0].error.empty()); }
    { Case c({"at_start0=1 : x'=y", "y'=-x", "(x,y)", "y=x^2"}); check("a point, with a curve", c.g.expressions[2].kind == Kind::Measure); }
    // Files
    {
        Case c({"at_start0=\\frac{1}{2}~x at_leftedge=1 : u_t=0.1u_{xx}"}, "time=3 low=-2 high=2");
        c.g.save("simulation_test.txt");
        Graph g; check("load", g.load("simulation_test.txt")); g.analyze();
        std::remove("simulation_test.txt");
        check("the file keeps the problem", g.request && c.g.request && g.request->key == c.g.request->key);
    }
    std::printf("%d of %d\n", passed, total);
    return passed == total ? 0 : 1;
}
